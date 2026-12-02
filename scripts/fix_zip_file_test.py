# Copyright 2026 Google LLC.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions
# are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
#    this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright
#    notice, this list of conditions and the following disclaimer in the
#    documentation and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from this
#    software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.

import os
import pathlib
import stat
from unittest import mock

from absl.testing import absltest
from absl.testing import parameterized

from deepvariant.opensource_only.scripts import fix_zip_file

_BAZEL_MAIN_PY = (
    'import os\n'
    'import subprocess\n'
    'import zipfile\n'
    '\n'
    'def ExtractZip(zip_path, dest_dir):\n'
    '  with zipfile.ZipFile(zip_path) as zf:\n'
    '    for info in zf.infolist():\n'
    '      zf.extract(info, dest_dir)\n'
    '      # UNC-prefixed paths must be absolute/normalized. See\n'
    '      file_path = os.path.abspath(os.path.join(dest_dir, info.filename))\n'
    '      os.chmod(file_path, 0o755)\n'
)


def _write_file(
    path: pathlib.Path, content: str | bytes, mode: int | None = None
) -> None:
  """Creates parent directories for `path`, writes `content`, and sets `mode`."""
  path.parent.mkdir(parents=True, exist_ok=True)
  if isinstance(content, bytes):
    path.write_bytes(content)
  else:
    path.write_text(content, encoding='utf-8')
  if mode is not None:
    path.chmod(mode)


class FixZipFileTest(parameterized.TestCase):

  def test_restores_relative_symlinks_and_patches_readonly_main(self):
    work_dir = pathlib.Path(self.create_tempdir().full_path)
    target_so = (
        work_dir
        / 'runfiles/com_google_protobuf/python/google/protobuf/pyext/_message.so'
    )
    so_shallow = (
        work_dir / 'runfiles/com_google_deepvariant/deepvariant/python/a.so'
    )
    so_deep = (
        work_dir
        / 'runfiles/com_google_deepvariant/deepvariant/realigner/python/b.so'
    )
    non_so = (
        work_dir / 'runfiles/com_google_deepvariant/deepvariant/python/util.py'
    )
    other_repo_so = work_dir / 'runfiles/other_repo/keep.so'
    main_py = work_dir / '__main__.py'

    _write_file(target_so, b'protobuf-so')
    _write_file(so_shallow, b'copied-a')
    _write_file(so_deep, b'copied-b')
    _write_file(non_so, '# keep\n')
    _write_file(other_repo_so, b'keep-other')
    _write_file(main_py, _BAZEL_MAIN_PY, mode=0o555)
    self.addCleanup(main_py.chmod, 0o644)

    fix_zip_file.fix_extracted_zip_dir(work_dir)

    self.assertTrue(so_shallow.is_symlink())
    self.assertEqual(
        os.readlink(so_shallow),
        '../../../com_google_protobuf/python/google/protobuf/pyext/_message.so',
    )
    self.assertEqual(so_shallow.read_bytes(), b'protobuf-so')

    self.assertTrue(so_deep.is_symlink())
    self.assertEqual(
        os.readlink(so_deep),
        '../../../../com_google_protobuf/python/google/protobuf/pyext/_message.so',
    )
    self.assertEqual(so_deep.read_bytes(), b'protobuf-so')

    self.assertFalse(non_so.is_symlink())
    self.assertEqual(non_so.read_text(encoding='utf-8'), '# keep\n')
    self.assertFalse(other_repo_so.is_symlink())
    self.assertEqual(other_repo_so.read_bytes(), b'keep-other')

    self.assertEqual(stat.S_IMODE(main_py.stat().st_mode), 0o555)
    patched = main_py.read_text(encoding='utf-8')
    namespace: dict[str, object] = {}
    exec(compile(patched, str(main_py), 'exec'), namespace)  # pylint: disable=exec-used
    extract_zip = namespace['ExtractZip']
    self.assertTrue(callable(extract_zip))

    with mock.patch('subprocess.call', side_effect=[0, 1, 2]) as mock_call:
      extract_zip('bin.zip', '/tmp/dest')
      extract_zip('self_exec_bin', '/tmp/dest')
      with self.assertRaisesRegex(RuntimeError, 'unzip failed: bad.zip'):
        extract_zip('bad.zip', '/tmp/dest')
    self.assertEqual(
        mock_call.call_args_list,
        [
            mock.call(['unzip', '-qq', 'bin.zip', '-d', '/tmp/dest']),
            mock.call(['unzip', '-qq', 'self_exec_bin', '-d', '/tmp/dest']),
            mock.call(['unzip', '-qq', 'bad.zip', '-d', '/tmp/dest']),
        ],
    )

  @parameterized.named_parameters(
      ('missing_runfiles_dir', False),
      ('runfiles_without_so_files', True),
  )
  def test_succeeds_without_deepvariant_so_files(self, create_runfiles: bool):
    work_dir = pathlib.Path(self.create_tempdir().full_path)
    if create_runfiles:
      _write_file(
          work_dir / 'runfiles/com_google_deepvariant/only_py.py', 'x = 1\n'
      )
    _write_file(work_dir / '__main__.py', _BAZEL_MAIN_PY)

    fix_zip_file.fix_extracted_zip_dir(work_dir)

    self.assertIn(
        'subprocess.call(["unzip", "-qq", zip_path, "-d", dest_dir])',
        (work_dir / '__main__.py').read_text(encoding='utf-8'),
    )

  def test_raises_when_protobuf_extension_missing(self):
    work_dir = pathlib.Path(self.create_tempdir().full_path)
    _write_file(
        work_dir / 'runfiles/com_google_deepvariant/deepvariant/python/a.so',
        b'copied',
    )
    _write_file(work_dir / '__main__.py', _BAZEL_MAIN_PY)

    with self.assertRaisesRegex(FileNotFoundError, '_message\\.so'):
      fix_zip_file.fix_extracted_zip_dir(work_dir)

  def test_raises_when_main_py_lacks_expected_pattern(self):
    work_dir = pathlib.Path(self.create_tempdir().full_path)
    incomplete_main = _BAZEL_MAIN_PY.replace('  zf.extract(info, dest_dir)', '')
    _write_file(work_dir / '__main__.py', incomplete_main)

    with self.assertRaisesRegex(RuntimeError, 'zf\\.extract'):
      fix_zip_file.fix_extracted_zip_dir(work_dir)
    self.assertEqual(
        (work_dir / '__main__.py').read_text(encoding='utf-8'), incomplete_main
    )

  def test_main_validates_flags_and_applies_work_dir(self):
    work_dir = pathlib.Path(self.create_tempdir().full_path)
    _write_file(work_dir / '__main__.py', _BAZEL_MAIN_PY)

    with self.assertRaises(SystemExit):
      fix_zip_file.main([])
    with self.assertRaises(SystemExit):
      fix_zip_file.main([f'--work_dir={work_dir}', 'unexpected'])

    fix_zip_file.main([f'--work_dir={work_dir}'])
    self.assertIn(
        'subprocess.call(["unzip", "-qq", zip_path, "-d", dest_dir])',
        (work_dir / '__main__.py').read_text(encoding='utf-8'),
    )


if __name__ == '__main__':
  absltest.main()
