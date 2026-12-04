"""Build an isolated threaded Randomise against an existing FSL installation.

Only the supported upstream source revision is patched. The FSL installation is
read-only; generated source, compiler logs and binaries belong to VLAD's cache.
"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import sys

from vlad.paths import project_root


SOURCE_VERSION = '2203.3'
SOURCE_COMMIT = '9c5dbb11cfefadb85746402220d81036aabd5603'
SOURCE_DIGESTS = {
    'randomise.cc': '34923a40d7445a42af7f1c2782c91169b3bd0be5b7b710919d9e51e98d5c3197',
    'ranopts.cc': '88683a716a319098356637a86b8a5b5ef44d461cd3b59dad9803b98decec73e2',
    'ranopts.h': '77d68709f35dfb80ca97234352f6414a973c1150f52dce151cab22495431bba6',
}
PATCH_PATH = Path(__file__).parent / 'patches' / 'randomise-threaded.patch'
LIBRARIES = ('fsl-newimage', 'fsl-miscmaths', 'fsl-utils', 'fsl-NewNifti',
             'fsl-znz', 'fsl-cprob', 'lapack', 'blas')
BUILD_FLAGS = ('-std=c++17', '-O3', '-fopenmp', '-pthread')


def _fsl_directory(environment):
    configured = environment.get('FSLDIR')
    if configured:
        directory = Path(configured).expanduser().resolve()
    else:
        executable = shutil.which('randomise', path=environment.get('PATH'))
        if not executable:
            raise ValueError('Native threaded Randomise needs FSL. Configure FSLDIR first.')
        # FSL entry points live in either bin/ or share/fsl/bin/.
        entry = Path(executable).absolute()
        directory = entry.parents[3] if entry.parent.parts[-3:] == ('share', 'fsl', 'bin') else entry.parent.parent
    if not (directory / 'include' / 'newimage' / 'newimageall.h').is_file():
        raise ValueError(f'FSL C++ headers were not found under {directory}. '
                         'Install a complete FSL installation or correct FSLDIR.')
    return directory


def _source_directory(fsldir, environment):
    configured = environment.get('VLAD_RANDOMISE_SOURCE')
    candidates = ([Path(configured).expanduser()] if configured else
                  [fsldir / 'src' / 'fsl-randomise', fsldir / 'src' / 'randomise'])
    for directory in candidates:
        if all((directory / name).is_file() for name in SOURCE_DIGESTS):
            for name, expected in SOURCE_DIGESTS.items():
                actual = hashlib.sha256((directory / name).read_bytes()).hexdigest()
                if actual != expected:
                    raise ValueError(f'Unsupported FSL Randomise source: {directory / name}. '
                                     f'VLAD requires unchanged fsl-randomise {SOURCE_VERSION} '
                                     f'(commit {SOURCE_COMMIT[:8]}). Set VLAD_RANDOMISE_SOURCE '
                                     'to that source checkout, or use nthread=1.')
            return directory.resolve()
    raise ValueError(f'FSL Randomise C++ source was not found under {fsldir / "src"}. '
                     f'Obtain fsl-randomise {SOURCE_VERSION} and set VLAD_RANDOMISE_SOURCE '
                     'to its directory, or use nthread=1.')


def _compiler(fsldir, environment):
    configured = environment.get('VLAD_RANDOMISE_CXX') or environment.get('CXX')
    if configured:
        command = shlex.split(configured)
        if not command or not shutil.which(command[0], path=environment.get('PATH')):
            raise ValueError(f'The configured C++ compiler is unavailable: {configured}. '
                             'Set VLAD_RANDOMISE_CXX to an OpenMP-enabled C++ compiler.')
        return command
    for name in ('g++', 'clang++', 'c++'):
        candidate = fsldir / 'bin' / name
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return [str(candidate)]
    for name in ('g++', 'clang++', 'c++'):
        executable = shutil.which(name, path=environment.get('PATH'))
        if executable:
            return [executable]
    raise ValueError('Native threaded Randomise needs an OpenMP-enabled C++ compiler. '
                     'Install GCC or Clang with OpenMP, or use nthread=1.')


def _cache_root(environment):
    configured = environment.get('VLAD_RANDOMISE_CACHE')
    if configured:
        return Path(configured).expanduser().resolve()
    try:
        root = project_root()
        if os.access(root, os.W_OK):
            return root / '.local' / 'native-randomise'
    except RuntimeError:
        pass
    return Path(environment.get('XDG_CACHE_HOME') or Path.home() / '.cache') / 'vlad' / 'native-randomise'


def _build_identity(fsldir, source, compiler, environment):
    version = subprocess.run([*compiler, '--version'], env=environment, text=True,
                             capture_output=True, check=True).stdout
    library_stamps = []
    for name in LIBRARIES:
        for path in sorted((fsldir / 'lib').glob(f'lib{name}.*')):
            if path.is_file():
                stat = path.stat()
                library_stamps.append((path.name, stat.st_size, stat.st_mtime_ns))
    identity = {'upstream': SOURCE_COMMIT, 'source': str(source), 'fsl': str(fsldir),
                'patch': hashlib.sha256(PATCH_PATH.read_bytes()).hexdigest(),
                'compiler': compiler, 'compiler_version': version,
                'flags': BUILD_FLAGS, 'libraries': library_stamps,
                'platform': platform.platform(), 'machine': platform.machine()}
    fingerprint = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:20]
    return fingerprint, identity


@contextmanager
def _build_lock(path):
    with path.open('a') as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(stream, fcntl.LOCK_UN)


def ensure_threaded_randomise(environment=None):
    """Return a cached native executable, compiling it once when needed.

    VLAD_RANDOMISE_SOURCE, VLAD_RANDOMISE_CXX and VLAD_RANDOMISE_CACHE can
    override the source checkout, compiler command and local cache directory.
    """
    environment = dict(os.environ if environment is None else environment)
    fsldir = _fsl_directory(environment)
    source = _source_directory(fsldir, environment)
    compiler = _compiler(fsldir, environment)
    if not PATCH_PATH.is_file():
        raise ValueError('The native Randomise source patch is missing. Reinstall VLAD.')
    patch = shutil.which('patch', path=environment.get('PATH'))
    if not patch:
        raise ValueError('Building native threaded Randomise requires the patch command. '
                         'Install patch or use nthread=1.')
    try:
        fingerprint, identity = _build_identity(fsldir, source, compiler, environment)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise ValueError(f'Could not inspect the C++ compiler: {exc}') from exc
    cache = _cache_root(environment)
    cache.mkdir(parents=True, exist_ok=True)
    destination = cache / fingerprint
    executable = destination / 'bin' / 'vlad_randomise'
    with _build_lock(cache / f'{fingerprint}.lock'):
        if executable.is_file() and os.access(executable, os.X_OK):
            return str(executable)
        working = destination / 'src'
        working.mkdir(parents=True, exist_ok=True)
        executable.parent.mkdir(parents=True, exist_ok=True)
        for name in SOURCE_DIGESTS:
            shutil.copyfile(source / name, working / name)
        log = destination / 'build.log'
        temporary = executable.with_name('vlad_randomise.building')
        command = [*compiler, *BUILD_FLAGS, '-I', str(fsldir / 'include'),
                   str(working / 'randomise.cc'), str(working / 'ranopts.cc'),
                   '-L', str(fsldir / 'lib'), f'-Wl,-rpath,{fsldir / "lib"}',
                   *(f'-l{name}' for name in LIBRARIES), '-o', str(temporary)]
        print(f'Building native threaded Randomise ({SOURCE_VERSION}); log: {log}', flush=True)
        try:
            with log.open('w') as stream:
                stream.write(shlex.join(command) + '\n')
                stream.flush()
                subprocess.run([patch, '--batch', '--fuzz=0', '-p1', '-i', str(PATCH_PATH.resolve())],
                               cwd=working, env=environment, stdout=stream,
                               stderr=subprocess.STDOUT, check=True)
                subprocess.run(command, env=environment, stdout=stream,
                               stderr=subprocess.STDOUT, check=True)
            temporary.chmod(0o755)
            os.replace(temporary, executable)
            (destination / 'build.json').write_text(json.dumps(identity, indent=2) + '\n')
        except (OSError, subprocess.CalledProcessError) as exc:
            temporary.unlink(missing_ok=True)
            raise ValueError(f'Could not build native threaded Randomise. See {log}. '
                             'An OpenMP-enabled C++ compiler and FSL development libraries '
                             'are required; use nthread=1 until the build is available.') from exc
    return str(executable)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fsl-dir', type=Path, help='FSL installation to compile against.')
    parser.add_argument('--source', type=Path, help='Unmodified supported Randomise source directory.')
    parser.add_argument('--cache-dir', type=Path, help='Directory for generated sources and executables.')
    args = parser.parse_args(argv)
    environment = dict(os.environ)
    for argument, variable in ((args.fsl_dir, 'FSLDIR'), (args.source, 'VLAD_RANDOMISE_SOURCE'),
                               (args.cache_dir, 'VLAD_RANDOMISE_CACHE')):
        if argument is not None:
            environment[variable] = str(argument)
    try:
        print(ensure_threaded_randomise(environment))
        return 0
    except (OSError, ValueError) as exc:
        print(f'Native Randomise build failed: {exc}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
