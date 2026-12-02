# Copyright 2024 Google LLC.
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
import importlib
import os
from unittest import mock
from absl.testing import absltest
from absl.testing import parameterized
import keras
import numpy as np
import tensorflow as tf
from deepvariant.protos import deepvariant_pb2
from deepvariant.python import deep_variant_call_struct
from deepvariant.small_model import inference
from deepvariant.small_model import keras_config
from deepvariant.small_model import make_small_model_examples
from third_party.nucleus.io.python import variant_struct
from third_party.nucleus.protos import struct_pb2
from third_party.nucleus.protos import variants_pb2

FAKE_VARIANT_CALL_1 = deepvariant_pb2.DeepVariantCall(
    variant=variants_pb2.Variant(
        reference_name="chr9",
        reference_bases="A",
        alternate_bases=["C"],
        calls=[variants_pb2.VariantCall(genotype=[-1])],
    )
)
FAKE_VARIANT_CALL_2 = deepvariant_pb2.DeepVariantCall(
    variant=variants_pb2.Variant(
        reference_name="chr10",
        reference_bases="T",
        alternate_bases=["C"],
        calls=[variants_pb2.VariantCall(genotype=[-1])],
    )
)
FAKE_VARIANT_CALL_INSERTION = deepvariant_pb2.DeepVariantCall(
    variant=variants_pb2.Variant(
        reference_name="chr11",
        reference_bases="T",
        alternate_bases=["CCT"],
        calls=[variants_pb2.VariantCall(genotype=[-1])],
    )
)
FAKE_VARIANT_CALL_DELETION = deepvariant_pb2.DeepVariantCall(
    variant=variants_pb2.Variant(
        reference_name="chr11",
        reference_bases="TCC",
        alternate_bases=["T"],
        calls=[variants_pb2.VariantCall(genotype=[-1])],
    )
)
FAKE_EXAMPLE = tf.train.Example(
    features=tf.train.Features(
        feature={
            make_small_model_examples.FEATURES_ENCODED: tf.train.Feature(
                int64_list=tf.train.Int64List(value=[])
            ),
        }
    )
)


class SmallModelVariantCallerTest(parameterized.TestCase):

  def setUp(self):
    super().setUp()
    self.mock_classifier = mock.create_autospec(
        tf.lite.Interpreter, instance=True
    )
    self.mock_classifier.get_input_details.return_value = [
        {"index": 0, "shape": np.array([0, 0])}
    ]
    self.mock_classifier.get_output_details.return_value = [{"index": 1}]
    self.mock_classifier.get_tensor.return_value = np.array([
        (0.0, 0.999, 0.0),
        (0.0, 0.0, 0.1),
        (0.0, 0.0, 0.999),
        (0.1, 0.0, 0.0),
    ])
    self.variant_caller = inference.SmallModelVariantCaller(
        classifier=self.mock_classifier,
        snp_gq_threshold=10,
        indel_gq_threshold=10,
        batch_size=4,
    )

  def test_call_variants(self):
    call_variant_outputs, filtered_candidates = (
        self.variant_caller.call_variants(
            candidates_with_alt_allele_indices=[
                (
                    FAKE_VARIANT_CALL_1,
                    make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
                ),
                (
                    FAKE_VARIANT_CALL_2,
                    make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
                ),
                (
                    FAKE_VARIANT_CALL_INSERTION,
                    make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
                ),
                (
                    FAKE_VARIANT_CALL_DELETION,
                    make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
                ),
            ],
            examples=[
                [1, 2, 3],
                [4, 5, 6],
                [7, 8, 9],
                [10, 11, 12],
            ],
        )
    )
    self.assertEqual(
        call_variant_outputs,
        [
            deepvariant_pb2.CallVariantsOutput(
                variant=variants_pb2.Variant(
                    reference_name=FAKE_VARIANT_CALL_1.variant.reference_name,
                    reference_bases="A",
                    alternate_bases=["C"],
                    calls=[
                        variants_pb2.VariantCall(
                            genotype=[-1],
                            info={
                                "MID": struct_pb2.ListValue(
                                    values=[
                                        struct_pb2.Value(
                                            string_value=inference.SMALL_MODEL_ID
                                        )
                                    ]
                                )
                            },
                        )
                    ],
                ),
                genotype_probabilities=[0, 0.999, 0],
                debug_info=None,
                alt_allele_indices=deepvariant_pb2.CallVariantsOutput.AltAlleleIndices(
                    indices=[0]
                ),
            ),
            deepvariant_pb2.CallVariantsOutput(
                variant=variants_pb2.Variant(
                    reference_name=FAKE_VARIANT_CALL_INSERTION.variant.reference_name,
                    reference_bases="T",
                    alternate_bases=["CCT"],
                    calls=[
                        variants_pb2.VariantCall(
                            genotype=[-1],
                            info={
                                "MID": struct_pb2.ListValue(
                                    values=[
                                        struct_pb2.Value(
                                            string_value=inference.SMALL_MODEL_ID
                                        )
                                    ]
                                )
                            },
                        )
                    ],
                ),
                genotype_probabilities=[0, 0, 0.999],
                debug_info=None,
                alt_allele_indices=deepvariant_pb2.CallVariantsOutput.AltAlleleIndices(
                    indices=[0]
                ),
            ),
        ],
    )
    self.assertEqual(
        filtered_candidates, [FAKE_VARIANT_CALL_2, FAKE_VARIANT_CALL_DELETION]
    )

  def test_call_variants_small_batch(self):
    self.mock_classifier.get_tensor.return_value = np.array([
        (0.0, 0.999, 0.0),
        (0.0, 0.0, 0.1),
    ])
    call_variant_outputs, filtered_candidates = (
        self.variant_caller.call_variants(
            candidates_with_alt_allele_indices=[
                (
                    FAKE_VARIANT_CALL_1,
                    make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
                ),
                (
                    FAKE_VARIANT_CALL_2,
                    make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
                ),
            ],
            examples=[
                [1, 2, 3],
                [4, 5, 6],
            ],
        )
    )
    self.assertLen(call_variant_outputs, 1)
    self.assertLen(filtered_candidates, 1)

  def test_emit_all_candidates_enabled(self):
    variant_caller = inference.SmallModelVariantCaller(
        classifier=self.mock_classifier,
        snp_gq_threshold=100,
        indel_gq_threshold=100,
        batch_size=4,
        emit_all_candidates=True,
    )
    call_variant_outputs, candidates_not_called = variant_caller.call_variants(
        candidates_with_alt_allele_indices=[
            (
                FAKE_VARIANT_CALL_1,
                make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
            ),
            (
                FAKE_VARIANT_CALL_2,
                make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
            ),
            (
                FAKE_VARIANT_CALL_INSERTION,
                make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
            ),
            (
                FAKE_VARIANT_CALL_DELETION,
                make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
            ),
        ],
        examples=[
            [1, 2, 3],
            [4, 5, 6],
            [7, 8, 9],
            [10, 11, 12],
        ],
    )
    self.assertLen(call_variant_outputs, 4)
    self.assertLen(candidates_not_called, 4)

  def test_call_variants_struct_sets_model_id_in_place(self):
    candidate_struct = deep_variant_call_struct.DeepVariantCallStruct(
        variant=variant_struct.VariantStruct(
            reference_name="chr9",
            reference_bases="A",
            alternate_bases=["C"],
            calls=[variant_struct.VariantCallStruct(genotype=[-1])],
        )
    )
    self.mock_classifier.get_tensor.return_value = np.array([(0.0, 0.999, 0.0)])
    call_variant_outputs, _ = self.variant_caller.call_variants(
        candidates_with_alt_allele_indices=[
            (
                candidate_struct,
                make_small_model_examples.DEFAULT_ALT_ALLELE_INDICES,
            ),
        ],
        examples=[[1, 2, 3]],
    )
    self.assertLen(call_variant_outputs, 1)
    self.assertEqual(
        candidate_struct.variant.calls[0].info["MID"],
        [inference.SMALL_MODEL_ID],
    )

  @parameterized.named_parameters(
      ("default_cpu", None, "cpu"),
      ("preserves_existing", "cpu,tpu", "cpu,tpu"),
      ("preserves_empty_auto_backend", "", ""),
  )
  def test_jax_platforms_env_default(self, initial_value, expected_value):
    with mock.patch.dict(os.environ, {}, clear=False):
      if initial_value is None:
        os.environ.pop("JAX_PLATFORMS", None)
      else:
        os.environ["JAX_PLATFORMS"] = initial_value
      importlib.reload(inference)
      self.assertEqual(os.environ.get("JAX_PLATFORMS"), expected_value)

  def test_from_model_path_keras_and_tflite(self):
    norm_layer = keras.layers.Normalization()
    norm_layer.adapt(np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]))
    model = keras.Sequential([
        keras.layers.Input(shape=(3,)),
        norm_layer,
        keras.layers.Dense(8, activation="relu"),
        keras.layers.LayerNormalization(),
        keras.layers.Dropout(0.2),
        keras.layers.Dense(3, activation="softmax"),
    ])
    temp_dir = self.create_tempdir().full_path
    keras_path = os.path.join(temp_dir, "model.keras")
    model.save(keras_path)

    # 1. Load directly from .keras (converted in-memory to TFLite).
    caller_from_keras = inference.SmallModelVariantCaller.from_model_path(
        model_path=keras_path,
        snp_gq_threshold=0,
        indel_gq_threshold=0,
        batch_size=4,
    )
    self.assertIsInstance(caller_from_keras.classifier, tf.lite.Interpreter)

    # 2. Export to .tflite (default sibling path and explicit path) and load
    # both directly from .tflite and via sibling .tflite discovery from .keras.
    tflite_path = keras_config.export_keras_to_tflite(keras_path)
    self.assertEqual(tflite_path, os.path.join(temp_dir, "model.tflite"))
    custom_tflite_path = keras_config.export_keras_to_tflite(
        keras_path, tflite_path=os.path.join(temp_dir, "custom.tflite")
    )
    self.assertTrue(tf.io.gfile.exists(custom_tflite_path))
    caller_from_tflite = inference.SmallModelVariantCaller.from_model_path(
        model_path=tflite_path,
        snp_gq_threshold=0,
        indel_gq_threshold=0,
        batch_size=4,
    )
    self.assertIsInstance(caller_from_tflite.classifier, tf.lite.Interpreter)
    with mock.patch.object(
        keras_config, "load_keras_model"
    ) as mock_load_keras_model:
      caller_from_sibling = inference.SmallModelVariantCaller.from_model_path(
          model_path=keras_path,
          snp_gq_threshold=0,
          indel_gq_threshold=0,
          batch_size=4,
      )
      mock_load_keras_model.assert_not_called()
    self.assertIsInstance(caller_from_sibling.classifier, tf.lite.Interpreter)

    # Verify numerical parity across different batch sizes (N=1, repeated N=1
    # without tensor resize, N=3, and chunked N=9 > 2 * batch_size=4).
    for idx, examples in enumerate((
        [[1, 2, 3]],
        [[4, 5, 6]],
        [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
        [[i, i + 1, i + 2] for i in range(9)],
    )):
      expected = model.predict(np.array(examples), verbose=0)
      actual_keras = inference.classify(
          caller_from_keras.classifier, np.array(examples), batch_size=4
      )
      with (
          mock.patch.object(
              caller_from_tflite.classifier,
              "resize_tensor_input",
              wraps=caller_from_tflite.classifier.resize_tensor_input,
          ) as mock_resize,
          mock.patch.object(
              caller_from_tflite.classifier,
              "allocate_tensors",
              wraps=caller_from_tflite.classifier.allocate_tensors,
          ) as mock_allocate,
      ):
        actual_tflite = inference.classify(
            caller_from_tflite.classifier, np.array(examples), batch_size=4
        )
        if idx == 1:
          mock_resize.assert_not_called()
          mock_allocate.assert_not_called()
        elif idx == 3:
          # For N=9 with batch_size=4 (chunks of 4, 4, 1), only the first
          # 4-example chunk and the trailing 1-example chunk resize tensors.
          self.assertEqual(mock_resize.call_count, 2)
          self.assertEqual(mock_allocate.call_count, 2)
      actual_sibling = inference.classify(
          caller_from_sibling.classifier, np.array(examples), batch_size=4
      )
      np.testing.assert_allclose(actual_keras, expected, atol=1e-5)
      np.testing.assert_allclose(actual_tflite, expected, atol=1e-5)
      np.testing.assert_allclose(actual_sibling, expected, atol=1e-5)

    # Verify empty batch and invalid rank handling.
    empty_output = inference.classify(
        caller_from_tflite.classifier, np.empty((0, 3)), batch_size=4
    )
    self.assertEqual(empty_output.shape, (0, 3))
    with self.assertRaises(ValueError):
      inference.classify(
          caller_from_tflite.classifier, np.array([1, 2, 3]), batch_size=4
      )


class XlaFlagsTest(parameterized.TestCase):

  @parameterized.named_parameters(
      dict(
          testcase_name="unset",
          xla_flags="",
          expected="--xla_cpu_multi_thread_eigen=false",
      ),
      dict(
          testcase_name="appends_to_unrelated_flags",
          xla_flags="--xla_dump_to=/tmp/xla",
          expected="--xla_dump_to=/tmp/xla --xla_cpu_multi_thread_eigen=false",
      ),
      dict(
          testcase_name="keeps_explicit_true",
          xla_flags="--xla_cpu_multi_thread_eigen=true",
          expected="--xla_cpu_multi_thread_eigen=true",
      ),
      dict(
          testcase_name="keeps_explicit_false",
          xla_flags="--xla_dump_to=/tmp/xla --xla_cpu_multi_thread_eigen=false",
          expected="--xla_dump_to=/tmp/xla --xla_cpu_multi_thread_eigen=false",
      ),
  )
  def test_with_single_threaded_eigen(self, xla_flags, expected):
    self.assertEqual(inference._with_single_threaded_eigen(xla_flags), expected)

  def test_import_disables_eigen_multithreading(self):
    self.assertIn("xla_cpu_multi_thread_eigen", os.environ["XLA_FLAGS"])


if __name__ == "__main__":
  absltest.main()
