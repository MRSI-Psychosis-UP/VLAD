"""Native builds stay isolated, pinned and reusable across analysis runs."""
from contextlib import redirect_stdout
import hashlib
import io
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from vlad.native_randomise import build


class NativeRandomiseBuildTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='vlad-native-build-')
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.fsldir = self.directory / 'FSL installation'
        self.source = self.fsldir / 'src' / 'fsl-randomise'
        self.source.mkdir(parents=True)
        include = self.fsldir / 'include' / 'newimage'
        include.mkdir(parents=True)
        (include / 'newimageall.h').write_text('// test headers\n')
        library = self.fsldir / 'lib'
        library.mkdir()
        self.library = library / 'libfsl-newimage.so'
        self.library.write_bytes(b'test library')
        sources = {'randomise.cc': 'int main() { return 0; }\n',
                   'ranopts.cc': '// options\n', 'ranopts.h': '// header\n'}
        for name, content in sources.items():
            (self.source / name).write_text(content)
        self.digests = {name: hashlib.sha256(content.encode()).hexdigest()
                        for name, content in sources.items()}
        self.patch = self.directory / 'native.patch'
        self.patch.write_text('--- a/randomise.cc\n+++ b/randomise.cc\n@@ -1 +1 @@\n'
                              '-int main() { return 0; }\n+int main() { return 1; }\n')
        self.compiler = self.directory / 'test compiler'
        self.compiler.write_text('#!/bin/sh\nexit 1\n')
        self.compiler.chmod(0o755)
        self.cache = self.directory / 'build cache'
        self.environment = dict(os.environ, FSLDIR=str(self.fsldir),
                                VLAD_RANDOMISE_CXX=str(self.compiler).replace(' ', r'\ '),
                                VLAD_RANDOMISE_CACHE=str(self.cache))
        for target, value in (('SOURCE_DIGESTS', self.digests), ('PATCH_PATH', self.patch)):
            mocked = patch.object(build, target, value)
            mocked.start(); self.addCleanup(mocked.stop)
        self.compile_calls = []
        self.real_run = subprocess.run

    def run_compiler(self, command, **kwargs):
        if Path(command[0]) != self.compiler:
            return self.real_run(command, **kwargs)
        if command[-1] == '--version':
            return subprocess.CompletedProcess(command, 0, stdout='Test compiler 1.0\n', stderr='')
        self.compile_calls.append(command)
        binary = Path(command[command.index('-o') + 1])
        binary.write_text('#!/bin/sh\nexit 0\n')
        return subprocess.CompletedProcess(command, 0)

    def ensure(self):
        with redirect_stdout(io.StringIO()):
            return Path(build.ensure_threaded_randomise(self.environment))

    def test_successful_build_patches_a_copy_and_reuses_the_cached_binary(self):
        with patch.object(build.subprocess, 'run', side_effect=self.run_compiler):
            first = self.ensure()
            second = self.ensure()
        self.assertEqual(first, second)
        self.assertTrue(os.access(first, os.X_OK))
        self.assertEqual(len(self.compile_calls), 1)
        self.assertEqual((self.source / 'randomise.cc').read_text(), 'int main() { return 0; }\n')
        copied = first.parent.parent / 'src' / 'randomise.cc'
        self.assertEqual(copied.read_text(), 'int main() { return 1; }\n')
        self.assertTrue((first.parent.parent / 'build.json').is_file())

    def test_source_changes_are_rejected_before_any_patch_or_compiler_runs(self):
        (self.source / 'ranopts.h').write_text('// locally altered source\n')
        with patch.object(build.subprocess, 'run') as run:
            with self.assertRaisesRegex(ValueError, 'Unsupported FSL Randomise source'):
                self.ensure()
        run.assert_not_called()
        self.assertFalse(self.cache.exists())

    def test_missing_source_is_reported_with_the_supported_version(self):
        (self.source / 'randomise.cc').unlink()
        with self.assertRaisesRegex(ValueError, 'source was not found.*2203.3'):
            self.ensure()

    def test_missing_compiler_explains_how_to_select_one(self):
        self.environment['VLAD_RANDOMISE_CXX'] = '/nonexistent/compiler'
        with self.assertRaisesRegex(ValueError, 'Set VLAD_RANDOMISE_CXX'):
            self.ensure()

    def test_patch_change_builds_a_new_executable(self):
        with patch.object(build.subprocess, 'run', side_effect=self.run_compiler):
            first = self.ensure()
            self.patch.write_text(self.patch.read_text() + '\n')
            second = self.ensure()
        self.assertNotEqual(first, second)
        self.assertTrue(first.is_file())
        self.assertTrue(second.is_file())
        self.assertEqual(len(self.compile_calls), 2)

    def test_fsl_library_update_invalidates_the_compiled_cache(self):
        with patch.object(build.subprocess, 'run', side_effect=self.run_compiler):
            first = self.ensure()
            self.library.write_bytes(b'updated test library')
            second = self.ensure()
        self.assertNotEqual(first, second)
        self.assertEqual(len(self.compile_calls), 2)

    def test_compile_failure_keeps_the_log_and_never_publishes_a_binary(self):
        def fail_compile(command, **kwargs):
            if Path(command[0]) == self.compiler and '-o' in command:
                partial = Path(command[command.index('-o') + 1])
                partial.write_bytes(b'partial binary')
                kwargs['stdout'].write('error: OpenMP runtime unavailable\n')
                raise subprocess.CalledProcessError(1, command)
            return self.run_compiler(command, **kwargs)

        with patch.object(build.subprocess, 'run', side_effect=fail_compile):
            with self.assertRaisesRegex(ValueError, 'See .*build.log.*OpenMP-enabled'):
                self.ensure()
        self.assertFalse(list(self.cache.glob('*/bin/vlad_randomise*')))
        logs = list(self.cache.glob('*/build.log'))
        self.assertEqual(len(logs), 1)
        self.assertIn('OpenMP runtime unavailable', logs[0].read_text())


if __name__ == '__main__':
    unittest.main()
