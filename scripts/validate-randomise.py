#!/usr/bin/env python3
"""Compare native threaded Randomise with stock FSL on deterministic fixtures.

Run with VLAD's Python environment. No study data or installed FSL files change.
By default every output array and numeric text file must match exactly.
"""
from __future__ import annotations

import argparse
from contextlib import nullcontext
from dataclasses import dataclass
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

import nibabel as nib
import numpy as np


@dataclass(frozen=True)
class Case:
    name: str
    image: str
    arguments: tuple[str, ...]


def vest(path, matrix, *, contrasts=False):
    matrix = np.atleast_2d(matrix)
    count = 'NumContrasts' if contrasts else 'NumPoints'
    path.write_text(f'/NumWaves\t{matrix.shape[1]}\n/{count}\t{matrix.shape[0]}\n\n/Matrix\n'
                    + '\n'.join(' '.join(f'{value:.12g}' for value in row) for row in matrix) + '\n')


def fixtures(directory):
    rng = np.random.default_rng(87461)
    age = np.linspace(-1, 1, 12)
    group = np.tile([-.5, .5], 6)
    grid = np.indices((4, 4, 4)).sum(axis=0)
    signal = (4. + age * (1. + grid[..., None] * .03)
              + group * (1.4 - grid[..., None] * .02)
              + rng.normal(0, .7, (4, 4, 4, 12))).astype(np.float32)
    affine = np.diag([2., 2., 2., 1.])
    nib.save(nib.Nifti1Image(signal, affine), directory / 'signals.nii.gz')
    signs = rng.normal(.35, 1., (4, 4, 4, 5)).astype(np.float32)
    nib.save(nib.Nifti1Image(signs, affine), directory / 'signs.nii.gz')
    nib.save(nib.Nifti1Image(np.ones((4, 4, 4), dtype=np.uint8), affine), directory / 'mask.nii.gz')
    vest(directory / 'design.mat', np.column_stack([np.ones(12), age, group]))
    vest(directory / 'design.con', [[0, 1, 0], [0, -1, 0], [0, 0, 1]], contrasts=True)
    vest(directory / 'design.fts', [[1, 0, 1]], contrasts=True)
    vest(directory / 'blocks.grp', np.repeat(np.arange(1, 7), 2)[:, None])
    generic = ('-d', 'design.mat', '-t', 'design.con')
    inference = ('-x', '--uncorrp', '-P', '-N')
    return [
        Case('t_tfce', 'signals.nii.gz', (*generic, '-n', '37', '-T', *inference)),
        Case('t_smoothing', 'signals.nii.gz', (*generic, '-n', '37', '-T', '-v', '1.2', *inference)),
        Case('t_blocks', 'signals.nii.gz', (*generic, '-n', '37', '-T', '-e', 'blocks.grp', *inference)),
        Case('f_tfce', 'signals.nii.gz', (*generic, '-f', 'design.fts', '--fonly', '-n', '37', '-T', *inference)),
        Case('t_exhaustive_blocks', 'signals.nii.gz', (*generic, '-n', '0', '-T', '-e', 'blocks.grp', *inference)),
        Case('signflip_exhaustive', 'signs.nii.gz', ('-1', '-n', '0', '-T', *inference)),
        Case('signflip_capped', 'signs.nii.gz', ('-1', '-n', '101', '-T', *inference)),
        Case('clusters', 'signals.nii.gz', (*generic, '-n', '31', '-c', '2', '-C', '2.5', *inference)),
        Case('twopass_tfce', 'signals.nii.gz', (*generic, '-n', '31', '-T', '--twopass', *inference)),
    ]


def run(executable, case, directory, *, threads=None, seed=42):
    directory.mkdir()
    args = [str(executable), '-i', str(directory.parent.parent / case.image),
            '-o', str(directory / 'out'), '-m', str(directory.parent.parent / 'mask.nii.gz')]
    # Design filenames refer to the shared fixture directory, so every child can
    # run independently without shell interpolation or changing process cwd.
    path_flags = {'-d', '-t', '-f', '-e'}
    previous = None
    for argument in case.arguments:
        args.append(str(directory.parent.parent / argument) if previous in path_flags else argument)
        previous = argument
    args.append(f'--seed={seed}')
    if threads is not None:
        args.append(f'--threads={threads}')
    environment = dict(os.environ, FSLOUTPUTTYPE='NIFTI_GZ', FSL_NUM_THREADS='1')
    for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                     'MKL_DOMAIN_NUM_THREADS', 'GOTO_NUM_THREADS', 'BLIS_NUM_THREADS',
                     'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        environment[variable] = '1'
    started = time.monotonic()
    result = subprocess.run(args, env=environment, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    (directory / 'run.log').write_text(result.stdout)
    if result.returncode:
        raise RuntimeError(f'{case.name}, threads={threads}: {result.stdout[-6000:]}')
    return time.monotonic() - started


def compare(reference, candidate, tolerance):
    def outputs(directory):
        return {path.name: path for path in directory.glob('out*') if path.is_file()}

    expected, actual = outputs(reference), outputs(candidate)
    if expected.keys() != actual.keys():
        raise AssertionError(f'Output names differ: missing={sorted(expected.keys() - actual.keys())}, '
                             f'extra={sorted(actual.keys() - expected.keys())}')
    if not expected:
        raise AssertionError('Randomise produced no statistical outputs.')
    exact, largest = True, 0.
    for name, reference_path in expected.items():
        if name.endswith(('.nii', '.nii.gz')):
            left_image, right_image = nib.load(reference_path), nib.load(actual[name])
            np.testing.assert_array_equal(left_image.affine, right_image.affine,
                                          err_msg=f'{name}: different image coordinates')
            left, right = left_image.get_fdata(), right_image.get_fdata()
        else:
            left, right = np.loadtxt(reference_path), np.loadtxt(actual[name])
        if left.shape != right.shape:
            raise AssertionError(f'{name}: shape {right.shape} differs from {left.shape}')
        same = np.array_equal(left, right, equal_nan=True)
        exact &= same
        if not same:
            difference = float(np.nanmax(np.abs(left - right)))
            largest = max(largest, difference)
            np.testing.assert_allclose(right, left, atol=tolerance, rtol=0,
                                       err_msg=f'{name}: candidate differs from stock Randomise')
    return {'outputs': len(expected), 'exact': bool(exact), 'max_absolute_difference': largest}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate', required=True, type=Path)
    parser.add_argument('--reference', type=Path,
                        default=Path(shutil.which('randomise') or '/missing/randomise'))
    parser.add_argument('--threads', nargs='+', type=int, default=[1, 2, 4])
    parser.add_argument('--case', action='append', dest='cases', help='Run only the named case(s).')
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--tolerance', type=float, default=0., help='Absolute tolerance; default requires exact equality.')
    parser.add_argument('--work-dir', type=Path, help='Use a new directory here and retain fixtures, outputs and logs.')
    args = parser.parse_args()
    if any(value < 1 for value in args.threads):
        parser.error('--threads must be positive.')
    if args.tolerance < 0:
        parser.error('--tolerance must be nonnegative.')
    if not args.candidate.is_file() or not args.reference.is_file():
        parser.error('--candidate and --reference must be executable files.')
    if args.work_dir:
        args.work_dir.mkdir(parents=True, exist_ok=False)
    manager = (nullcontext(str(args.work_dir.resolve())) if args.work_dir
               else tempfile.TemporaryDirectory(prefix='vlad-native-validation-'))
    with manager as work_dir:
        root = Path(work_dir)
        cases = fixtures(root)
        if args.cases:
            known = {case.name for case in cases}
            if unknown := set(args.cases) - known:
                parser.error(f'Unknown cases: {sorted(unknown)}; choose from {sorted(known)}')
            cases = [case for case in cases if case.name in args.cases]
        for case in cases:
            case_root = root / case.name
            case_root.mkdir()
            reference = case_root / 'reference'
            reference_seconds = run(args.reference.resolve(), case, reference, seed=args.seed)
            for threads in args.threads:
                candidate = case_root / f'threads-{threads}'
                seconds = run(args.candidate.resolve(), case, candidate, threads=threads, seed=args.seed)
                result = compare(reference, candidate, args.tolerance)
                print(json.dumps({'case': case.name, 'threads': threads,
                                  'reference_seconds': round(reference_seconds, 4),
                                  'candidate_seconds': round(seconds, 4), **result}), flush=True)


if __name__ == '__main__':
    main()
