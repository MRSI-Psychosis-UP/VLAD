"""CPU allocation shared by the guided settings and execution paths."""
from __future__ import annotations

import os
from pathlib import Path


def available_cpu_threads():
    """Count logical CPUs available to this process, including Linux CPU limits."""
    limits = [os.cpu_count() or 1]
    try:
        limits.append(len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        pass
    process_count = getattr(os, 'process_cpu_count', lambda: None)()
    if process_count:
        limits.append(process_count)

    # Check this process's cgroup and its parents: a parent can impose a tighter
    # quota than the leaf. The root also covers container cgroup namespaces.
    groups = [(Path('/sys/fs/cgroup'), 'cpu.max')]
    try:
        for line in Path('/proc/self/cgroup').read_text().splitlines():
            _, controllers, relative = line.split(':', 2)
            if not controllers:
                roots, filename = [Path('/sys/fs/cgroup')], 'cpu.max'
            elif 'cpu' in controllers.split(','):
                roots = [Path('/sys/fs/cgroup') / name for name in ('cpu', 'cpu,cpuacct')]
                filename = 'cpu.cfs_quota_us'
            else:
                continue
            for root in roots:
                group = root / relative.lstrip('/')
                if '..' in group.parts:
                    continue
                groups.extend((parent, filename) for parent in (group, *group.parents)
                              if parent == root or root in parent.parents)
    except (OSError, ValueError):
        pass
    for group, filename in set(groups):
        try:
            if filename == 'cpu.max':
                quota, period = (group / filename).read_text().split()
            else:
                quota = (group / filename).read_text().strip()
                period = (group / 'cpu.cfs_period_us').read_text().strip()
            if int(quota) > 0 and int(period) > 0:
                limits.append(max(1, int(quota) // int(period)))
        except (OSError, ValueError):
            pass
    return max(1, min(limits))


def parallel_settings(options, *, cpu_limit=None):
    """Validate the requested allocation, accepting nproc in older saved plans."""
    npar = options.get('npar', options.get('nproc', 1))
    nthread = options.get('nthread', 1)
    for name, value in (('npar', npar), ('nthread', nthread)):
        if type(value) is not int or value < 1:
            legacy = ' (formerly nproc)' if name == 'npar' else ''
            raise ValueError(f'{name}{legacy} must be a positive integer.')
    capacity = available_cpu_threads() if cpu_limit is None else cpu_limit
    if npar * nthread > capacity:
        raise ValueError(f'npar × nthread ({npar} × {nthread} = {npar * nthread}) exceeds '
                         f'the {capacity} available CPU threads. Reduce npar or nthread.')
    return npar, nthread
