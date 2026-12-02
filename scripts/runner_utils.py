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
"""Shared path-override and small-model JSON helpers for runner scripts."""

from collections.abc import Mapping
import json
import os
import shlex
from typing import Any

DEFAULT_BIN_PATH = '/opt/deepvariant/bin'
DEFAULT_MODELS_PATH = '/opt/models'
DEFAULT_SMALLMODELS_PATH = '/opt/smallmodels'


def bin_path(binary: str, bazel_relpath: str | None = None) -> str:
  """Returns shell-quoted path to `binary` under `DV_BIN_PATH` or default.

  Args:
    binary: Binary path relative to `DEFAULT_BIN_PATH` (Docker layout).
    bazel_relpath: Optional path relative to `DV_BIN_PATH` in a `bazel-bin`
      build tree, used when `DV_BIN_PATH` is set and `binary` is absent at the
      default relative path; if None, no `bazel-bin` fallback is checked.

  Returns:
    Shell-quoted path to the resolved executable.
  """
  override_dir = os.environ.get('DV_BIN_PATH')
  bin_dir = (override_dir or DEFAULT_BIN_PATH).rstrip('/') or '/'
  path = os.path.join(bin_dir, binary)
  if (
      override_dir
      and bazel_relpath
      and not os.path.exists(path)
      and (
          not bazel_relpath.startswith('..')
          or os.path.basename(bin_dir) == 'deepvariant'
      )
  ):
    alt_path = os.path.normpath(os.path.join(bin_dir, bazel_relpath))
    if os.path.exists(alt_path):
      path = alt_path
  return shlex.quote(path)


def rebase_path(path: str, default_root: str, env_var: str) -> str:
  """Rebases `path` from `default_root` onto the directory in `env_var`.

  Args:
    path: Default or model-configured filesystem path to potentially rebase.
    default_root: Root prefix (e.g. `DEFAULT_MODELS_PATH`) to replace.
    env_var: Environment variable name holding the replacement root directory.

  Returns:
    `path` rebased under `os.environ[env_var]` when `env_var` is non-empty and
    `path` is located under `default_root`; otherwise `path` unchanged.
  """
  override_root = os.environ.get(env_var)
  norm_path = os.path.normpath(path)
  if not override_root or (
      norm_path != default_root and not norm_path.startswith(default_root + '/')
  ):
    return path
  override_root = override_root.rstrip('/') or '/'
  rel_path = os.path.relpath(norm_path, default_root)
  return (
      override_root
      if rel_path == '.'
      else os.path.join(override_root, rel_path)
  )


def get_calling_flags_from_json(
    model_ckpt_json: str | None,
    gfile_module: Any,
) -> dict[str, Any]:
  """Returns `flags_for_calling` mapping from `model_ckpt_json`, if present.

  Args:
    model_ckpt_json: Path to `model.example_info.json`, or None to skip reading.
    gfile_module: File I/O module providing `exists` and `GFile` (such as
      `tf.io.gfile`).

  Returns:
    Dictionary of `flags_for_calling` entries, or an empty dict when
    `model_ckpt_json` is None, does not exist, or omits `flags_for_calling`.
  """
  if model_ckpt_json and gfile_module.exists(model_ckpt_json):
    with gfile_module.GFile(model_ckpt_json) as json_file:
      return json.load(json_file).get('flags_for_calling', {})
  return {}


def use_small_model(
    disable_small_model: bool,
    customized_small_model: str | None,
    calling_flags: Mapping[str, Any],
) -> bool:
  """Determines if the small model is enabled from flags and `calling_flags`.

  Args:
    disable_small_model: True if `--disable_small_model` was set.
    customized_small_model: User-supplied `--customized_small_model` path, or
      None when unset.
    calling_flags: Parsed `flags_for_calling` mapping from
      `model.example_info.json`.

  Returns:
    True when small-model calling should be enabled; False otherwise.
  """
  if disable_small_model:
    return False
  if customized_small_model:
    return True
  return bool(calling_flags.get('trained_small_model_path'))


def set_small_model_config(
    special_args: dict[str, Any],
    disable_small_model: bool,
    customized_small_model: str | None,
    calling_flags: Mapping[str, Any],
    *,
    track_ref_reads_for_customized: bool = False,
    emit_all_candidates: bool = False,
) -> None:
  """Populates small-model calling flags in `special_args`.

  Args:
    special_args: Mutable `make_examples` flag dictionary updated in place.
    disable_small_model: True if `--disable_small_model` was set.
    customized_small_model: User-supplied `--customized_small_model` path, or
      None when unset.
    calling_flags: Parsed `flags_for_calling` mapping from
      `model.example_info.json`.
    track_ref_reads_for_customized: If True and `customized_small_model` is set,
      also enables `track_ref_reads` in `special_args`.
    emit_all_candidates: If True while the small model is enabled, sets
      `small_model_emit_all_candidates` in `special_args`.
  """
  if not use_small_model(
      disable_small_model, customized_small_model, calling_flags
  ):
    special_args['call_small_model_examples'] = False
    return
  special_args['call_small_model_examples'] = True
  if customized_small_model:
    special_args['trained_small_model_path'] = customized_small_model
    if track_ref_reads_for_customized:
      special_args['track_ref_reads'] = True
  elif os.environ.get('DV_SMALLMODELS_PATH'):
    json_small_model_path = calling_flags.get('trained_small_model_path')
    if json_small_model_path:
      rebased_path = rebase_path(
          json_small_model_path,
          DEFAULT_SMALLMODELS_PATH,
          'DV_SMALLMODELS_PATH',
      )
      if rebased_path != json_small_model_path:
        special_args['trained_small_model_path'] = rebased_path
  if emit_all_candidates:
    special_args['small_model_emit_all_candidates'] = True
