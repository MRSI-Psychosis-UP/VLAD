"""Exercise allocation, process selection and merged-result completion together."""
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
from vlad.workflow.runner import (_check_parallel_permutations, _run_randomise,
                                  execute, main, randomise_command, validate_plan)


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
    def save_merged(command, **kwargs):
        directory = Path(kwargs['cwd'])
        reference = nib.load(directory / 'population_mask.nii.gz')
        for contrast in range(1, kwargs['contrasts'] + 1):
            for mode in ('tfce', 'vox'):
                result = nib.Nifti1Image(np.ones(reference.shape, dtype=np.float32), reference.affine)
                nib.save(result, directory / f'randomise_{mode}_corrp_tstat{contrast}.nii.gz')
        # Fragment maps left by an interrupted cleanup must not become report rows.
        nib.save(result, directory / 'randomise_SEED1_tfce_corrp_tstat1.nii.gz')

    def test_command_selects_plain_or_parallel_randomise_from_nthread(self):
        plan = self.plan()
        self.assertEqual(randomise_command(plan, 'NAA')[0], 'randomise')
        plan['randomise']['nthread'] = 2
        self.assertEqual(randomise_command(plan, 'NAA')[0], 'randomise_parallel')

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
            self.save_merged(command, **kwargs)

        captured = io.StringIO()
        with (patch('vlad.workflow.runner.shutil.which', side_effect=self.fake_program),
              patch('vlad.workflow.runner._check_parallel_backend'),
              patch('vlad.workflow.runner._check_parallel_permutations'),
              patch('vlad.workflow.runner._run_randomise', side_effect=run),
              patch('vlad.workflow.report.generate_guided_report', return_value={'report': 'report.html'}),
              patch.dict(os.environ, {'OPENBLAS_NUM_THREADS': '32', 'FSLSUB_PARALLEL': '32'}),
              redirect_stdout(captured)):
            execute(plan)
        self.assertEqual({kwargs['metabolite'] for _, kwargs in calls}, {'NAA', 'CrPCr'})
        self.assertEqual(len(calls), 2)
        for command, kwargs in calls:
            self.assertEqual(command[0], '/fake/randomise_parallel')
            self.assertEqual(kwargs['environment']['FSLSUB_PARALLEL'], '3')
            for variable in ('OMP_NUM_THREADS', 'OMP_THREAD_LIMIT', 'OPENBLAS_NUM_THREADS',
                             'MKL_NUM_THREADS', 'MKL_DOMAIN_NUM_THREADS', 'GOTO_NUM_THREADS',
                             'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
                self.assertEqual(kwargs['environment'][variable], '1')
            self.assertEqual(kwargs['cwd'], Path(plan['output_dir']) / kwargs['metabolite'])
            self.assertEqual(command[command.index('-i') + 1], 'signals.nii.gz')
            self.assertEqual(command[command.index('-o') + 1], 'randomise')
            self.assertEqual(command[command.index('-d') + 1], '../design.mat')
            self.assertTrue(all(' ' not in argument for argument in command))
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
              patch('vlad.workflow.runner._check_parallel_backend') as backend,
              patch('vlad.workflow.runner._run_randomise', side_effect=lambda command, **kwargs: calls.append((command, kwargs))),
              patch('vlad.workflow.report.generate_guided_report', return_value={'report': 'report.html'}),
              redirect_stdout(io.StringIO())):
            execute(plan)
        backend.assert_not_called()
        self.assertEqual(len(calls), 2)
        for command, kwargs in calls:
            self.assertEqual(command[0], '/fake/randomise')
            self.assertEqual(kwargs['environment']['FSLSUB_PARALLEL'], '1')
            self.assertEqual(kwargs['environment']['OMP_NUM_THREADS'], '1')
            self.assertIsNone(kwargs['cwd'])

    def test_unavailable_or_nonlocal_parallel_backend_fails_before_creating_run(self):
        plan = self.threaded_plan()
        cases = [
            ('missing wrapper', lambda name, path=None: None, None, 'randomise_parallel'),
            ('missing raw binary', lambda name, path=None: '/fake/randomise_parallel' if name == 'randomise_parallel' else None,
             None, 'randomise is required'),
            ('missing submitter', lambda name, path=None: None if name == 'fsl_sub' else f'/fake/{name}',
             None, 'fsl_sub'),
            ('cluster backend', self.fake_program, 'method: slurm\n', 'method: shell'),
            ('serial shell backend', self.fake_program, 'method: shell\nmethod_opts:\n  shell:\n    run_parallel: false\n', 'run_parallel'),
        ]
        for label, which, config, message in cases:
            with self.subTest(label=label):
                with (patch('vlad.workflow.runner.shutil.which', side_effect=which),
                      patch('vlad.workflow.runner.subprocess.run', return_value=SimpleNamespace(stdout=config)),
                      self.assertRaisesRegex(ValueError, message)):
                    execute(plan)
                self.assertFalse(Path(plan['output_dir']).exists())

    def test_missing_merged_outputs_never_publish_success_or_completion(self):
        plan = self.threaded_plan()
        captured = io.StringIO()
        with (patch('vlad.workflow.runner.shutil.which', side_effect=self.fake_program),
              patch('vlad.workflow.runner._check_parallel_backend'),
              patch('vlad.workflow.runner._check_parallel_permutations'),
              patch('vlad.workflow.runner._run_randomise'),
              patch('vlad.workflow.report.generate_guided_report') as report,
              redirect_stdout(captured),
              self.assertRaisesRegex(ValueError, 'merged result')):
            execute(plan)
        self.assertFalse((Path(plan['output_dir']) / 'results.json').exists())
        self.assertNotIn('"stage":"Complete"', captured.getvalue())
        report.assert_not_called()

    def test_parallel_stream_error_raises_even_if_wrapper_exits_zero(self):
        process = SimpleNamespace(stdout=iter(['Generating fragments\n', 'ERROR: merge failed\n', 'Done\n']),
                                  wait=lambda: 0)
        captured = io.StringIO()
        with (patch('vlad.workflow.runner.subprocess.Popen', return_value=process),
              redirect_stdout(captured), self.assertRaises(subprocess.CalledProcessError)):
            _run_randomise(['/fake/randomise_parallel'], environment={}, metabolite='NAA',
                           permutations=200, contrasts=2)
        self.assertNotIn('"stage":"Complete"', captured.getvalue())

    def test_parallel_progress_stays_indeterminate_until_merged_outputs_are_checked(self):
        process = SimpleNamespace(stdout=iter(['Generating fragments\n', 'Merging stat images\n', 'Done\n']),
                                  wait=lambda: 0)
        captured = io.StringIO()
        with patch('vlad.workflow.runner.subprocess.Popen', return_value=process), redirect_stdout(captured):
            _run_randomise(['/fake/randomise_parallel'], environment={}, metabolite='NAA',
                           permutations=200, contrasts=2)
        event = parse_progress(captured.getvalue())[0]
        self.assertEqual(event['stage'], 'Randomise')
        self.assertIsNone(event['total'])
        self.assertNotIn('"stage":"Complete"', captured.getvalue())

    def test_exhaustive_permutations_require_one_worker_per_test(self):
        plan = self.threaded_plan()
        plan['randomise']['permutations'] = 0
        with self.assertRaisesRegex(ValueError, 'require nthread=1'):
            validate_plan(plan)
        plan['randomise']['nthread'] = 1
        validate_plan(plan)

    def test_finite_permutation_preflight_checks_every_contrast_and_fragment_size(self):
        command = ['randomise_parallel', '-i', 'signals.nii.gz', '-n', '200']
        cases = [
            ('1000 permutations required for exhaustive test\n', '200 1 randomise 100', True),
            ('256 sign-flips required for exhaustive test\n', '200 1 randomise 100', True),
            ('50 sign-flips required for exhaustive test\n', '20 1 randomise 100', False),
            ('100 permutations required for exhaustive test\n', '200 1 randomise 100', False),
            ('1000 permutations required for exhaustive test\n50 permutations required for exhaustive test\n',
             '200 2 randomise 100', False),
        ]
        for query, info, safe in cases:
            with self.subTest(query=query, info=info):
                with (patch('vlad.workflow.runner.shutil.which', return_value='/fake/randomise'),
                      patch('vlad.workflow.runner.subprocess.run', side_effect=[
                          SimpleNamespace(stdout=info), SimpleNamespace(stdout=query)]) as run):
                    if safe:
                        _check_parallel_permutations(command, {}, self.base)
                    else:
                        with self.assertRaisesRegex(ValueError, 'too few unique permutations'):
                            _check_parallel_permutations(command, {}, self.base)
                    self.assertEqual([call.args[0][-1] for call in run.call_args_list], ['-Q', '-q'])
                    self.assertTrue(all(call.kwargs['cwd'] == self.base for call in run.call_args_list))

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
