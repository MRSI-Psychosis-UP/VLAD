"""Allocation limits must hold independently of the host running the tests."""
from contextlib import ExitStack
from pathlib import Path
import unittest
from unittest.mock import patch

from vlad.workflow.parallel import available_cpu_threads, parallel_settings


class ParallelSettingsTests(unittest.TestCase):
    def test_defaults_allocate_one_test_with_one_worker(self):
        self.assertEqual(parallel_settings({}, cpu_limit=1), (1, 1))

    def test_old_nproc_plans_keep_their_parallel_test_count(self):
        self.assertEqual(parallel_settings({'nproc': 3}, cpu_limit=8), (3, 1))

    def test_explicit_npar_takes_precedence_over_legacy_nproc(self):
        self.assertEqual(parallel_settings({'npar': 2, 'nproc': 99, 'nthread': 4},
                                           cpu_limit=8), (2, 4))

    def test_each_parameter_requires_a_positive_integer(self):
        for name in ('npar', 'nthread'):
            for value in (0, -1, 1.5, '2', None, True, False):
                with self.subTest(name=name, value=value):
                    with self.assertRaisesRegex(ValueError, name):
                        parallel_settings({name: value}, cpu_limit=8)
        with self.assertRaisesRegex(ValueError, 'nproc'):
            parallel_settings({'nproc': 0}, cpu_limit=8)

    def test_product_at_the_available_cpu_limit_is_valid(self):
        self.assertEqual(parallel_settings({'npar': 3, 'nthread': 4}, cpu_limit=12),
                         (3, 4))

    def test_requested_product_above_the_limit_is_rejected(self):
        for options in ({'npar': 3, 'nthread': 3}, {'npar': 9}, {'nthread': 9}):
            with self.subTest(options=options):
                with self.assertRaisesRegex(ValueError, '8 available CPU threads'):
                    parallel_settings(options, cpu_limit=8)

    def test_current_cpu_capacity_is_checked_when_no_override_is_supplied(self):
        with patch('vlad.workflow.parallel.available_cpu_threads', return_value=4):
            self.assertEqual(parallel_settings({'npar': 2, 'nthread': 2}), (2, 2))
            with self.assertRaisesRegex(ValueError, '4 available CPU threads'):
                parallel_settings({'npar': 2, 'nthread': 3})


class AvailableCpuThreadsTests(unittest.TestCase):
    def cpu_count(self, *, total=32, affinity=32, process_count=None, files=None):
        """Expose a synthetic OS and cgroup tree without reading host limits."""
        files = files or {}

        def read_text(path, *args, **kwargs):
            try:
                return files[str(path)]
            except KeyError:
                raise FileNotFoundError(path)

        with ExitStack() as stack:
            stack.enter_context(patch('vlad.workflow.parallel.os.cpu_count', return_value=total))
            stack.enter_context(patch('vlad.workflow.parallel.os.process_cpu_count',
                                      return_value=process_count, create=True))
            affinity_kwargs = ({'side_effect': affinity} if isinstance(affinity, Exception)
                               else {'return_value': set(range(affinity))})
            stack.enter_context(patch('vlad.workflow.parallel.os.sched_getaffinity',
                                      create=True, **affinity_kwargs))
            stack.enter_context(patch.object(Path, 'read_text', read_text))
            return available_cpu_threads()

    def test_host_count_is_fallback_when_affinity_and_cgroups_are_unavailable(self):
        self.assertEqual(self.cpu_count(total=12, affinity=OSError('unsupported')), 12)
        self.assertEqual(self.cpu_count(total=None, affinity=AttributeError('unsupported')), 1)

    def test_process_affinity_limits_a_larger_host(self):
        self.assertEqual(self.cpu_count(total=32, affinity=6), 6)

    def test_python_process_cpu_count_also_limits_the_allocation(self):
        self.assertEqual(self.cpu_count(total=32, affinity=12, process_count=4), 4)

    def test_root_cgroup_quota_applies_in_a_container_namespace(self):
        self.assertEqual(self.cpu_count(files={'/sys/fs/cgroup/cpu.max': '200000 100000\n'}), 2)

    def test_nested_v2_cgroup_uses_the_tightest_ancestor_quota(self):
        self.assertEqual(self.cpu_count(files={
            '/proc/self/cgroup': '0::/user.slice/vlad.scope\n',
            '/sys/fs/cgroup/cpu.max': 'max 100000\n',
            '/sys/fs/cgroup/user.slice/cpu.max': '300000 100000\n',
            '/sys/fs/cgroup/user.slice/vlad.scope/cpu.max': '700000 100000\n',
        }), 3)

    def test_fractional_quota_rounds_down_without_allocating_zero_workers(self):
        for quota, expected in ((250000, 2), (50000, 1)):
            with self.subTest(quota=quota):
                self.assertEqual(self.cpu_count(files={
                    '/sys/fs/cgroup/cpu.max': f'{quota} 100000\n',
                }), expected)

    def test_v1_cpu_controller_quota_is_respected(self):
        self.assertEqual(self.cpu_count(files={
            '/proc/self/cgroup': '2:memory:/vlad\n3:cpu,cpuacct:/vlad\n',
            '/sys/fs/cgroup/cpu/cpu.cfs_quota_us': '-1\n',
            '/sys/fs/cgroup/cpu/cpu.cfs_period_us': '100000\n',
            '/sys/fs/cgroup/cpu/vlad/cpu.cfs_quota_us': '400000\n',
            '/sys/fs/cgroup/cpu/vlad/cpu.cfs_period_us': '100000\n',
        }), 4)

    def test_v1_combined_cpu_and_accounting_mount_is_respected(self):
        self.assertEqual(self.cpu_count(files={
            '/proc/self/cgroup': '3:cpu,cpuacct:/vlad\n',
            '/sys/fs/cgroup/cpu,cpuacct/vlad/cpu.cfs_quota_us': '300000\n',
            '/sys/fs/cgroup/cpu,cpuacct/vlad/cpu.cfs_period_us': '100000\n',
        }), 3)

    def test_bad_or_unlimited_cgroup_data_keeps_the_affinity_limit(self):
        for value in ('max 100000', 'invalid', '100000 0', '-1 100000'):
            with self.subTest(value=value):
                self.assertEqual(self.cpu_count(affinity=5, files={
                    '/proc/self/cgroup': 'invalid cgroup line',
                    '/sys/fs/cgroup/cpu.max': value,
                }), 5)


if __name__ == '__main__':
    unittest.main()
