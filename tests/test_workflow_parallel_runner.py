"""Exercise native thread allocation, process selection and result completion."""
from contextlib import redirect_stderr, redirect_stdout
import io
import json
import os
from pathlib import Path
import subprocess
import threading
from types import SimpleNamespace
from unittest.mock import patch

import nibabel as nib
import numpy as np

from test_workflow_guided import GuidedFixture
from vlad.gui.jobs import parse_progress
import vlad.workflow.runner as workflow_runner
from vlad.workflow.runner import (_metabolite_progress, _run_randomise, execute, main,
                                  randomise_command, validate_plan)


class ParallelRunnerTests(GuidedFixture):
    def setUp(self):
        super().setUp()
        cpu = patch('vlad.workflow.parallel.available_cpu_threads', return_value=8)
        cpu.start(); self.addCleanup(cpu.stop)
        runner_cpu = patch('vlad.workflow.runner.available_cpu_threads', return_value=8)
        runner_cpu.start(); self.addCleanup(runner_cpu.stop)

    def threaded_plan(self):
        plan = self.plan()
        plan['randomise'].update(npar=2, nthread=3, permutations=200)
        return plan

    @staticmethod
    def fake_program(name, path=None):
        return f'/fake/{name}'

    @staticmethod
    def save_results(command, **kwargs):
        directory = Path(command[command.index('-o') + 1]).parent
        reference = nib.load(directory / 'population_mask.nii.gz')
        for contrast in range(1, kwargs['contrasts'] + 1):
            for mode in ('tfce', 'vox'):
                result = nib.Nifti1Image(np.ones(reference.shape, dtype=np.float32), reference.affine)
                nib.save(result, directory / f'randomise_{mode}_corrp_tstat{contrast}.nii.gz')
        # Old fragment maps must not become report rows.
        nib.save(result, directory / 'randomise_SEED1_tfce_corrp_tstat1.nii.gz')

    def test_command_selects_native_threads_from_nthread(self):
        plan = self.plan()
        self.assertEqual(randomise_command(plan, 'NAA')[0], 'randomise')
        plan['randomise']['nthread'] = 2
        command = randomise_command(plan, 'NAA')
        self.assertEqual(command[0], 'vlad_randomise')
        self.assertIn('--threads=2', command)

    def test_parallel_tests_share_the_cpu_budget_and_support_study_paths_with_spaces(self):
        plan = self.threaded_plan()
        plan['output_dir'] = str(self.base / 'study with spaces' / 'run one')
        barrier = threading.Barrier(2)
        calls = []
        lock = threading.Lock()

        def run(command, **kwargs):
            with lock:
                calls.append((command, kwargs))
            barrier.wait(timeout=5)
            self.save_results(command, **kwargs)

        captured = io.StringIO()
        with (patch('vlad.workflow.runner.shutil.which', side_effect=self.fake_program),
              patch('vlad.workflow.runner.ensure_threaded_randomise', return_value='/fake/vlad_randomise') as build,
              patch('vlad.workflow.runner._run_randomise', side_effect=run),
              patch('vlad.workflow.report.generate_guided_report', return_value={'report': 'report.html'}),
              patch.dict(os.environ, {'OPENBLAS_NUM_THREADS': '32', 'FSLSUB_PARALLEL': '32'}),
              redirect_stdout(captured)):
            execute(plan)
        self.assertEqual({kwargs['metabolite'] for _, kwargs in calls}, {'NAA', 'CrPCr'})
        self.assertEqual(len(calls), 2)
        build.assert_called_once()
        for command, kwargs in calls:
            self.assertEqual(command[0], '/fake/vlad_randomise')
            self.assertIn('--threads=3', command)
            self.assertNotIn('FSLSUB_PARALLEL', kwargs['environment'])
            self.assertEqual(kwargs['environment']['OMP_NUM_THREADS'], '3')
            self.assertEqual(kwargs['environment']['OMP_THREAD_LIMIT'], '3')
            for variable in ('FSL_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
                             'MKL_NUM_THREADS', 'MKL_DOMAIN_NUM_THREADS', 'GOTO_NUM_THREADS',
                             'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
                self.assertEqual(kwargs['environment'][variable], '1')
            self.assertEqual(command[command.index('-i') + 1],
                             str(Path(plan['output_dir']) / kwargs['metabolite'] / 'signals.nii.gz'))
            self.assertEqual(command[command.index('-d') + 1], str(Path(plan['output_dir']) / 'design.mat'))
            self.assertTrue(kwargs['defer_completion'])
        results = json.loads((Path(plan['output_dir']) / 'results.json').read_text())
        self.assertEqual(results['status'], 'succeeded')
        self.assertEqual(len(results['results']), 8)
        self.assertTrue(all('_SEED' not in row['map'] for row in results['results']))
        events = parse_progress(captured.getvalue())
        self.assertEqual(len(events), 2)
        self.assertTrue(all(event['stage'] == 'Complete' for event in events))

    def test_single_worker_uses_plain_randomise_and_limits_nested_library_threads(self):
        plan = self.plan()
        plan['randomise'].update(npar=1, nthread=1)
        calls = []
        with (patch('vlad.workflow.runner.shutil.which', side_effect=self.fake_program),
              patch('vlad.workflow.runner.ensure_threaded_randomise') as build,
              patch('vlad.workflow.runner._run_randomise', side_effect=lambda command, **kwargs: calls.append((command, kwargs))),
              patch('vlad.workflow.report.generate_guided_report', return_value={'report': 'report.html'}),
              redirect_stdout(io.StringIO())):
            execute(plan)
        build.assert_not_called()
        self.assertEqual(len(calls), 2)
        for command, kwargs in calls:
            self.assertEqual(command[0], '/fake/randomise')
            self.assertNotIn('FSLSUB_PARALLEL', kwargs['environment'])
            self.assertEqual(kwargs['environment']['OMP_NUM_THREADS'], '1')
            self.assertFalse(kwargs['defer_completion'])

    def test_native_build_failure_does_not_create_run_or_silently_fall_back(self):
        plan = self.threaded_plan()
        with (patch('vlad.workflow.runner.ensure_threaded_randomise', side_effect=ValueError('Compiler unavailable')),
              self.assertRaisesRegex(ValueError, 'Compiler unavailable')):
            execute(plan)
        self.assertFalse(Path(plan['output_dir']).exists())

    def test_missing_native_outputs_never_publish_success_or_completion(self):
        plan = self.threaded_plan()
        captured = io.StringIO()
        with (patch('vlad.workflow.runner.shutil.which', side_effect=self.fake_program),
              patch('vlad.workflow.runner.ensure_threaded_randomise', return_value='/fake/vlad_randomise'),
              patch('vlad.workflow.runner._run_randomise'),
              patch('vlad.workflow.report.generate_guided_report') as report,
              redirect_stdout(captured),
              self.assertRaisesRegex(ValueError, 'expected result')):
            execute(plan)
        self.assertFalse((Path(plan['output_dir']) / 'results.json').exists())
        self.assertNotIn('"stage":"Complete"', captured.getvalue())
        report.assert_not_called()

    def test_native_stream_error_raises_even_if_program_exits_zero(self):
        process = SimpleNamespace(stdout=iter(['Generating fragments\n', 'ERROR: merge failed\n', 'Done\n']),
                                  wait=lambda: 0)
        captured = io.StringIO()
        with (patch('vlad.workflow.runner.subprocess.Popen', return_value=process),
              redirect_stdout(captured), self.assertRaises(subprocess.CalledProcessError)):
            _run_randomise(['/fake/vlad_randomise', '--threads=3'], environment={}, metabolite='NAA',
                           permutations=200, contrasts=2)
        self.assertNotIn('"stage":"Complete"', captured.getvalue())

    def test_native_progress_tracks_permutations_before_outputs_are_checked(self):
        process = SimpleNamespace(stdout=iter(['Starting permutation 1\n', 'Starting permutation 100\n']),
                                  wait=lambda: 0)
        captured = io.StringIO()
        with patch('vlad.workflow.runner.subprocess.Popen', return_value=process), redirect_stdout(captured):
            _run_randomise(['/fake/vlad_randomise', '--threads=3'], environment={}, metabolite='NAA',
                           permutations=200, contrasts=2, defer_completion=True)
        event = parse_progress(captured.getvalue())[0]
        self.assertEqual(event['stage'], 'Randomise')
        self.assertEqual((event['current'], event['total']), (100, 400))
        self.assertNotIn('"stage":"Complete"', captured.getvalue())

    def test_progress_uses_actual_counts_for_capped_and_exhaustive_contrasts(self):
        for requested, counts in ((1000, (3, 2)), (0, (1, 3, 2)), (1, (1, 1))):
            with self.subTest(requested=requested, counts=counts):
                lines = []
                for count in counts:
                    lines.append(f'Doing all {count} unique permutations\n')
                    lines.extend(f'Starting permutation {index}\n' for index in range(1, count + 1))
                    # Two-pass normalization is separate work, not a new
                    # contrast or a second set of sampled permutations.
                    lines.append('Starting second-pass 1\n')
                process = SimpleNamespace(stdout=iter(lines), wait=lambda: 0)
                captured = io.StringIO()
                with (patch('vlad.workflow.runner.subprocess.Popen', return_value=process),
                      redirect_stdout(captured)):
                    _run_randomise(['/fake/vlad_randomise', '--threads=3'], environment={},
                                   metabolite='NAA', permutations=requested, contrasts=len(counts))
                events = [json.loads(line[len('VLAD_PROGRESS '):])
                          for line in captured.getvalue().splitlines() if line.startswith('VLAD_PROGRESS ')]
                self.assertEqual((events[-1]['stage'], events[-1]['current'], events[-1]['total']),
                                 ('Complete', sum(counts), sum(counts)))
                # Unknown contrast sizes stay indeterminate; the observed
                # cumulative count never jumps by the original request.
                running = [event for event in events[1:] if event['stage'] == 'Randomise']
                self.assertTrue(any(event['total'] is None for event in running))
                self.assertTrue(all(event['current'] <= sum(counts) for event in running))
                self.assertEqual([event['current'] for event in running],
                                 sorted(event['current'] for event in running))
                self.assertNotIn('Starting permutation', captured.getvalue())

    def test_deferred_progress_returns_actual_random_permutations_across_contrasts(self):
        lines = ['Doing 3 random permutations\n', 'Starting permutation 1\n',
                 'Starting permutation 3\n', 'Doing all 2 unique permutations\n',
                 'Starting permutation 1\n', 'Starting permutation 2\n']
        process = SimpleNamespace(stdout=iter(lines), wait=lambda: 0)
        captured = io.StringIO()
        with patch('vlad.workflow.runner.subprocess.Popen', return_value=process), redirect_stdout(captured):
            completed = _run_randomise(['/fake/vlad_randomise', '--threads=3'], environment={},
                                      metabolite='NAA', permutations=1000, contrasts=2,
                                      defer_completion=True)
        self.assertEqual(completed, 5)
        event = parse_progress(captured.getvalue())[0]
        self.assertEqual((event['current'], event['total']), (5, 5))
        self.assertNotIn('"stage":"Complete"', captured.getvalue())

    def test_progress_prefers_observed_counts_over_rounded_scientific_announcements(self):
        process = SimpleNamespace(stdout=iter(['Doing all 1.67772e+07 unique permutations\n',
                                              'Starting permutation 1\n',
                                              'Starting permutation 16777216\n']), wait=lambda: 0)
        with patch('vlad.workflow.runner.subprocess.Popen', return_value=process), redirect_stdout(io.StringIO()):
            completed = _run_randomise(['/fake/vlad_randomise', '--threads=3'], environment={},
                                      metabolite='NAA', permutations=0, contrasts=1,
                                      defer_completion=True)
        self.assertEqual(completed, 16777216)

    def test_rich_progress_clears_requested_total_until_all_contrast_sizes_are_known(self):
        class Terminal(io.StringIO):
            @staticmethod
            def isatty(): return True

        observed_totals = []

        def lines():
            yield 'Doing all 3 unique permutations\n'
            observed_totals.append(workflow_runner._RICH_PROGRESS.tasks[0].total)
            yield 'Starting permutation 1\n'
            observed_totals.append(workflow_runner._RICH_PROGRESS.tasks[0].total)
            yield 'Starting permutation 3\n'
            yield 'Doing all 2 unique permutations\n'
            observed_totals.append(workflow_runner._RICH_PROGRESS.tasks[0].total)
            yield 'Starting permutation 1\n'
            yield 'Starting permutation 2\n'

        process = SimpleNamespace(stdout=lines(), wait=lambda: 0)
        with (redirect_stdout(Terminal()), _metabolite_progress(['NAA'], 1000, 2),
              patch('vlad.workflow.runner.subprocess.Popen', return_value=process)):
            completed = _run_randomise(['/fake/vlad_randomise', '--threads=3'], environment={},
                                      metabolite='NAA', permutations=1000, contrasts=2,
                                      defer_completion=True)
            task = workflow_runner._RICH_PROGRESS.tasks[0]
            self.assertEqual((completed, task.completed, task.total), (5, 5, 5))
        self.assertEqual(observed_totals, [None, None, 5])

    def test_exhaustive_permutations_accept_native_threads(self):
        plan = self.threaded_plan()
        plan['randomise']['permutations'] = 0
        validate_plan(plan)

    def test_prepare_only_does_not_require_a_native_build(self):
        plan = self.threaded_plan()
        with (patch('vlad.workflow.runner.ensure_threaded_randomise') as build,
              patch('vlad.workflow.report.generate_guided_report', return_value={'report': 'report.html'}),
              redirect_stdout(io.StringIO())):
            execute(plan, prepare_only=True)
        build.assert_not_called()

    def test_cli_overrides_are_passed_to_execution_without_changing_the_source_plan(self):
        plan = self.plan()
        plan['randomise'].pop('npar', None)
        plan['randomise']['nproc'] = 1
        path = self.base / 'reviewed-plan.json'
        original = json.dumps(plan)
        path.write_text(original)
        with (patch('vlad.gui.commands.runtime_environment', return_value={}),
              patch('vlad.workflow.runner.execute') as run):
            self.assertEqual(main(['--plan', str(path), '--npar', '2', '--nthread', '3']), 0)
        options = run.call_args.args[0]['randomise']
        self.assertEqual((options['npar'], options['nthread']), (2, 3))
        self.assertNotIn('nproc', options)
        self.assertEqual(path.read_text(), original)

    def test_report_only_rejects_allocation_overrides(self):
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as error:
            main(['--plan', 'unused.json', '--report-only', '--nthread', '2'])
        self.assertEqual(error.exception.code, 2)
