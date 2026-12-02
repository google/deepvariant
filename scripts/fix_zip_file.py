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
"""Restores protobuf symlinks and unzip extraction in Bazel Python zips.

Bazel's `--build_python_zip` replaces symbolic links with file copies, and its
generated `__main__.py` uses `zipfile`, which drops symbolic links during
extraction. `build_release_binaries.sh` runs this script on each unpacked
archive directory before re-packing it with `zip --symlinks`.
"""

import argparse
from collections.abc import Sequence
import os
import pathlib

_DEEPVARIANT_RUNFILES_DIR = pathlib.Path('runfiles/com_google_deepvariant')
_PROTOBUF_MESSAGE_SO = pathlib.Path(
    'runfiles/com_google_protobuf/python/google/protobuf/pyext/_message.so'
)

# Replace __main__.py's zipfile loop (which drops symlinks) with unzip.
# Info-ZIP unzip returns 1 (warning) when extracting a self-executable zip with
# a prepended Python shebang.
_MAIN_PY_REPLACEMENTS: tuple[tuple[str, str], ...] = (
    ('  with zipfile.ZipFile(zip_path) as zf:', '  if True:'),
    ('  for info in zf.infolist():', '  if True:'),
    (
        '  zf.extract(info, dest_dir)',
        (
            '  if subprocess.call(["unzip", "-qq", zip_path, "-d", dest_dir])'
            ' not in (0, 1): raise RuntimeError("unzip failed: " + zip_path)'
        ),
    ),
    ('  # UNC-prefixed paths must be absolute/normalized. See', '  return'),
)


def _restore_protobuf_symlinks(work_dir: pathlib.Path) -> None:
  """Replaces `.so` copies under `work_dir` with `_PROTOBUF_MESSAGE_SO` links.

  Walks `work_dir` / `_DEEPVARIANT_RUNFILES_DIR` to collect `*.so` paths in
  `so_files` and replaces each `so_path` with a relative symlink to `target_so`
  (`work_dir` / `_PROTOBUF_MESSAGE_SO`).

  Args:
    work_dir: Resolved root of the unpacked Bazel zip directory.

  Raises:
    FileNotFoundError: If `so_files` is non-empty and `target_so` is missing.
  """
  runfiles_dir = work_dir / _DEEPVARIANT_RUNFILES_DIR
  so_files: list[pathlib.Path] = []
  for dirpath, _, filenames in os.walk(runfiles_dir):
    dir_path = pathlib.Path(dirpath)
    for filename in filenames:
      if filename.endswith('.so'):
        so_files.append(dir_path / filename)
  target_so = work_dir / _PROTOBUF_MESSAGE_SO
  if so_files and not target_so.exists():
    raise FileNotFoundError(f'Expected protobuf extension at {target_so}')
  for so_path in so_files:
    so_path.unlink()
    os.symlink(os.path.relpath(target_so, so_path.parent), so_path)


def _patch_main_py(main_py: pathlib.Path) -> None:
  """Patches `main_py` with `_MAIN_PY_REPLACEMENTS`, preserving `orig_mode`.

  Unlinks `main_py` before writing `out_lines` so read-only (`0555`) files
  extracted by non-root users can be updated, then restores `orig_mode`.

  Args:
    main_py: Path to `__main__.py` inside the unpacked Bazel zip directory.

  Raises:
    RuntimeError: If any `(old, _)` entry in `_MAIN_PY_REPLACEMENTS` is missing
      from `matched`.
  """
  matched: set[str] = set()
  out_lines: list[str] = []
  for line in main_py.read_text(encoding='utf-8').splitlines(keepends=True):
    for old, new in _MAIN_PY_REPLACEMENTS:
      if old in line:
        line = line.replace(old, new, 1)
        matched.add(old)
    out_lines.append(line)
  if len(matched) != len(_MAIN_PY_REPLACEMENTS):
    missing = [old for old, _ in _MAIN_PY_REPLACEMENTS if old not in matched]
    raise RuntimeError(f'Failed to patch {main_py}; unmatched: {missing}')
  orig_mode = main_py.stat().st_mode
  main_py.unlink()
  main_py.write_text(''.join(out_lines), encoding='utf-8')
  main_py.chmod(orig_mode)


def fix_extracted_zip_dir(work_dir: str | os.PathLike[str]) -> None:
  """Restores `.so` symlinks and patches `__main__.py` inside `work_dir`.

  Resolves `work_dir` to `root_dir`, replaces copied DeepVariant `.so` files
  under `_DEEPVARIANT_RUNFILES_DIR` with relative symlinks to
  `_PROTOBUF_MESSAGE_SO`, and rewrites `root_dir / '__main__.py'` to extract
  archives via `unzip`.

  Args:
    work_dir: Path to an unpacked Bazel `--build_python_zip` directory.

  Raises:
    FileNotFoundError: If `__main__.py` is missing, or if DeepVariant `.so`
      files exist without `_PROTOBUF_MESSAGE_SO`.
    RuntimeError: If `__main__.py` does not match all `_MAIN_PY_REPLACEMENTS`.
  """
  root_dir = pathlib.Path(work_dir).resolve()
  _restore_protobuf_symlinks(root_dir)
  _patch_main_py(root_dir / '__main__.py')


def main(argv: Sequence[str] | None = None) -> None:
  """Parses `argv` (`sys.argv[1:]` when `None`) and fixes `--work_dir`."""
  # Use stdlib argparse so build_release_binaries.sh works with a plain host
  # Python 3 interpreter before third-party packages are installed.
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
      '--work_dir',
      required=True,
      help='Directory containing an unpacked Bazel --build_python_zip archive.',
  )
  args = parser.parse_args(argv)
  fix_extracted_zip_dir(args.work_dir)


if __name__ == '__main__':
  main()
