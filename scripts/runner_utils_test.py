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

import io
import json
import os
from unittest import mock

from absl.testing import absltest
from absl.testing import parameterized

try:
  import runner_utils
except ModuleNotFoundError:
  from scripts import runner_utils


class RunnerUtilsTest(parameterized.TestCase):

  @parameterized.named_parameters(
      dict(
          testcase_name='default_bin_dir',
          env={},
          binary='make_examples',
          expected='/opt/deepvariant/bin/make_examples',
      ),
      dict(
          testcase_name='empty_override_uses_default',
          env={'DV_BIN_PATH': ''},
          binary='call_variants',
          expected='/opt/deepvariant/bin/call_variants',
      ),
      dict(
          testcase_name='custom_dir_strips_trailing_slash_and_quotes_spaces',
          env={'DV_BIN_PATH': '/my dir/bin/'},
          binary='postprocess_variants',
          expected="'/my dir/bin/postprocess_variants'",
      ),
      dict(
          testcase_name='root_slash_override',
          env={'DV_BIN_PATH': '/'},
          binary='make_examples',
          expected='/make_examples',
      ),
  )
  def test_bin_path_resolution(self, env, binary, expected):
    with mock.patch.dict(os.environ, env, clear=True):
      self.assertEqual(runner_utils.bin_path(binary), expected)

  def test_bin_path_bazel_relpath_fallback_and_parent_guard(self):
    root = self.create_tempdir()
    dv_dir = os.path.join(root.full_path, 'deepvariant')
    dt_bin = root.create_file('deeptrio/make_examples').full_path
    gbz_bin = root.create_file(
        'deepvariant/gbz_base/construct_gbz_base_db'
    ).full_path

    with mock.patch.dict(os.environ, {'DV_BIN_PATH': dv_dir}, clear=True):
      self.assertEqual(
          runner_utils.bin_path(
              'deeptrio/make_examples', '../deeptrio/make_examples'
          ),
          dt_bin,
      )
      self.assertEqual(
          runner_utils.bin_path(
              'construct_gbz_base_db', 'gbz_base/construct_gbz_base_db'
          ),
          gbz_bin,
      )

    # Parent-directory fallback (`..`) only triggers when basename is
    # `deepvariant`, avoiding escapes from flat custom bin directories.
    flat_dir = os.path.join(root.full_path, 'custom_bin')
    os.makedirs(flat_dir)
    with mock.patch.dict(os.environ, {'DV_BIN_PATH': flat_dir}, clear=True):
      self.assertEqual(
          runner_utils.bin_path(
              'deeptrio/make_examples', '../deeptrio/make_examples'
          ),
          os.path.join(flat_dir, 'deeptrio/make_examples'),
      )

  @parameterized.named_parameters(
      dict(
          testcase_name='unset_env_keeps_original',
          env={},
          path='/opt/models/wgs',
          expected='/opt/models/wgs',
      ),
      dict(
          testcase_name='rebases_subpath_and_strips_slash',
          env={'DV_MODELS_PATH': '/home/user/models/'},
          path='/opt/models/wgs',
          expected='/home/user/models/wgs',
      ),
      dict(
          testcase_name='rebases_exact_root',
          env={'DV_MODELS_PATH': '/home/user/models/'},
          path='/opt/models',
          expected='/home/user/models',
      ),
      dict(
          testcase_name='ignores_prefix_collision_and_user_paths',
          env={'DV_MODELS_PATH': '/home/user/models'},
          path='/opt/models_extra/wgs',
          expected='/opt/models_extra/wgs',
      ),
  )
  def test_rebase_path(self, env, path, expected):
    with mock.patch.dict(os.environ, env, clear=True):
      self.assertEqual(
          runner_utils.rebase_path(
              path, runner_utils.DEFAULT_MODELS_PATH, 'DV_MODELS_PATH'
          ),
          expected,
      )

  def test_get_calling_flags_from_json(self):
    fake_gfile = mock.MagicMock()
    fake_gfile.exists.return_value = True
    fake_gfile.GFile.return_value = io.StringIO(
        json.dumps({'flags_for_calling': {'trained_small_model_path': '/sm'}})
    )
    self.assertEqual(
        runner_utils.get_calling_flags_from_json('/m/info.json', fake_gfile),
        {'trained_small_model_path': '/sm'},
    )
    fake_gfile.GFile.assert_called_once_with('/m/info.json')

    fake_gfile.exists.return_value = False
    self.assertEqual(
        runner_utils.get_calling_flags_from_json('/missing.json', fake_gfile),
        {},
    )
    self.assertEqual(
        runner_utils.get_calling_flags_from_json(None, fake_gfile),
        {},
    )

  @parameterized.named_parameters(
      dict(
          testcase_name='disabled_overrides_all',
          disable=True,
          custom='/custom/sm',
          calling_flags={'trained_small_model_path': '/opt/smallmodels/wgs'},
          env={'DV_SMALLMODELS_PATH': '/my/sm'},
          track_ref=True,
          emit_all=True,
          expected={'call_small_model_examples': False},
      ),
      dict(
          testcase_name='customized_with_track_ref_and_emit_all',
          disable=False,
          custom='/custom/sm',
          calling_flags={},
          env={'DV_SMALLMODELS_PATH': '/my/sm'},
          track_ref=True,
          emit_all=True,
          expected={
              'call_small_model_examples': True,
              'trained_small_model_path': '/custom/sm',
              'track_ref_reads': True,
              'small_model_emit_all_candidates': True,
          },
      ),
      dict(
          testcase_name='json_rebased_via_env',
          disable=False,
          custom=None,
          calling_flags={
              'trained_small_model_path': '/opt/smallmodels/wgs/model.keras'
          },
          env={'DV_SMALLMODELS_PATH': '/my/sm/'},
          track_ref=False,
          emit_all=False,
          expected={
              'call_small_model_examples': True,
              'trained_small_model_path': '/my/sm/wgs/model.keras',
          },
      ),
      dict(
          testcase_name='json_outside_default_root_not_overridden',
          disable=False,
          custom=None,
          calling_flags={'trained_small_model_path': '/user/sm/model.keras'},
          env={'DV_SMALLMODELS_PATH': '/my/sm'},
          track_ref=False,
          emit_all=False,
          expected={'call_small_model_examples': True},
      ),
  )
  def test_set_small_model_config(
      self,
      disable,
      custom,
      calling_flags,
      env,
      track_ref,
      emit_all,
      expected,
  ):
    special_args = {}
    with mock.patch.dict(os.environ, env, clear=True):
      runner_utils.set_small_model_config(
          special_args,
          disable,
          custom,
          calling_flags,
          track_ref_reads_for_customized=track_ref,
          emit_all_candidates=emit_all,
      )
    self.assertEqual(special_args, expected)


if __name__ == '__main__':
  absltest.main()
