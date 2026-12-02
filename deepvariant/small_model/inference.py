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
"""Module for calling variants on examples using a trained TFLite model."""

from collections.abc import Sequence
import os
# pylint: disable=g-import-not-at-top
os.environ["CUDA_VISIBLE_DEVICES"] = "-1"
os.environ.setdefault("JAX_PLATFORMS", "cpu")


# make_examples runs one shard process per vCPU; default XLA, PJRT, and Eigen to
# single-threaded execution so N parallel shards do not spawn 4*N^2 CPU threads.
# XLA_FLAGS may already be set for unrelated reasons (e.g. --xla_dump_to), in
# which case setdefault() would silently leave Eigen multithreading enabled.
# Append the flag unless the caller set xla_cpu_multi_thread_eigen explicitly.
def _with_single_threaded_eigen(xla_flags: str) -> str:
  """Returns `xla_flags` with Eigen multithreading disabled by default.

  Args:
    xla_flags: Existing value of the XLA_FLAGS environment variable ("" when
      unset).

  Returns:
    `xla_flags` unchanged when it already sets `xla_cpu_multi_thread_eigen`;
    otherwise `xla_flags` with `--xla_cpu_multi_thread_eigen=false` appended.
  """
  if "xla_cpu_multi_thread_eigen" in xla_flags:
    return xla_flags
  return f"{xla_flags} --xla_cpu_multi_thread_eigen=false".strip()


os.environ["XLA_FLAGS"] = _with_single_threaded_eigen(
    os.environ.get("XLA_FLAGS", "")
)
os.environ.setdefault("PJRT_NPROC", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import tensorflow as tf
from deepvariant.protos import deepvariant_pb2
from deepvariant.python import deep_variant_call_struct
from deepvariant.small_model import make_small_model_examples
from third_party.nucleus.util import genomics_math
from third_party.nucleus.util import variant_utils
from third_party.nucleus.util import variantcall_utils


SMALL_MODEL_ID = "small_model"
_MAX_CONFIDENCE = 1 - 1e-7

GENOTYPE_BY_ENCODING = {
    make_small_model_examples.GenotypeEncoding.REF.value: (0, 0),
    make_small_model_examples.GenotypeEncoding.HET.value: (0, 1),
    make_small_model_examples.GenotypeEncoding.HOM_ALT.value: (1, 1),
}


def passes_confidence_threshold(
    class_probabilities: Sequence[float],
    threshold: float,
) -> bool:
  """Returns True if the probability is above the threshold."""
  return (
      genomics_math.ptrue_to_bounded_phred(
          max(class_probabilities), _MAX_CONFIDENCE
      )
      >= threshold
  )


def classify(
    classifier: tf.lite.Interpreter,
    examples: np.ndarray,
    batch_size: int,
) -> np.ndarray:
  """Classifies the given examples using a TFLite interpreter."""
  input_details = classifier.get_input_details()[0]
  output_details = classifier.get_output_details()[0]
  examples = np.asarray(examples, dtype=input_details.get("dtype", np.float32))
  if examples.ndim != 2:
    raise ValueError(f"Expected 2D examples array, got shape {examples.shape}")
  if examples.shape[0] == 0:
    return np.empty(
        (0, len(GENOTYPE_BY_ENCODING)),
        dtype=np.float32,
    )
  input_index = input_details["index"]
  output_index = output_details["index"]
  current_shape = tuple(int(dim) for dim in input_details["shape"])
  outputs = []
  for start in range(0, examples.shape[0], batch_size):
    batch = examples[start : start + batch_size]
    if current_shape != batch.shape:
      classifier.resize_tensor_input(input_index, batch.shape)
      classifier.allocate_tensors()
      current_shape = batch.shape
    classifier.set_tensor(input_index, batch)
    classifier.invoke()
    outputs.append(classifier.get_tensor(output_index))
  return np.concatenate(outputs, axis=0)


class SmallModelVariantCaller:
  """Class responsible for calling variants on candidate examples.

  It is a stateful object that loads the trained model from `model_path`
  and holds a set of quality predicates that are applied to each call result to
  determine if we can accept to write it as CVO directly or if it should be
  passed to the regular DeepVariant model as a pileup image.
  """

  def __init__(
      self,
      classifier: tf.lite.Interpreter,
      snp_gq_threshold: float,
      indel_gq_threshold: float,
      batch_size: int,
      emit_all_candidates: bool = False,
  ):
    self.classifier = classifier
    self.snp_gq_threshold = snp_gq_threshold
    self.indel_gq_threshold = indel_gq_threshold
    self.batch_size = batch_size
    self.emit_all_candidates = emit_all_candidates

  @classmethod
  def from_model_path(
      cls,
      model_path: str,
      snp_gq_threshold: float,
      indel_gq_threshold: float,
      batch_size: int,
      emit_all_candidates: bool = False,
  ) -> "SmallModelVariantCaller":
    """Init class with a path to a TFLite or Keras model."""
    from deepvariant.small_model import keras_config  # pylint: disable=g-import-not-at-top

    return cls(
        keras_config.load_tflite_model(model_path),
        snp_gq_threshold,
        indel_gq_threshold,
        batch_size,
        emit_all_candidates,
    )

  def _accept_call_result(
      self,
      candidate: (
          deepvariant_pb2.DeepVariantCall
          | deep_variant_call_struct.DeepVariantCallStruct
      ),
      alt_allele_indices: tuple[int, ...],
      class_probabilities: Sequence[float],
  ) -> bool:
    """Determine if the given probability is above the GQ threshold."""
    if variant_utils.is_snp(
        candidate.variant,
        exclude_alleles=make_small_model_examples.get_exclude_alleles(
            candidate, alt_allele_indices
        ),
    ):
      threshold = self.snp_gq_threshold
    else:
      threshold = self.indel_gq_threshold
    return passes_confidence_threshold(class_probabilities, threshold)

  def _get_call_variant_outputs(
      self,
      candidate: (
          deepvariant_pb2.DeepVariantCall
          | deep_variant_call_struct.DeepVariantCallStruct
      ),
      genotype_probabilities: Sequence[float],
      alt_allele_indices: tuple[int, ...],
  ) -> deepvariant_pb2.CallVariantsOutput:
    """Returns a CallVariantsOutput for the given candidate and prediction."""
    if hasattr(candidate.variant, "to_proto"):
      variantcall_utils.set_model_id(candidate.variant.calls[0], SMALL_MODEL_ID)
      variant = candidate.variant.to_proto()
    else:
      variant = candidate.variant
      variant_call = variant.calls[0]
      variantcall_utils.set_model_id(variant_call, SMALL_MODEL_ID)
      del variant.calls[:]
      variant.calls.append(variant_call)
    return deepvariant_pb2.CallVariantsOutput(
        variant=variant,
        genotype_probabilities=genotype_probabilities,
        debug_info=None,
        alt_allele_indices=deepvariant_pb2.CallVariantsOutput.AltAlleleIndices(
            indices=alt_allele_indices
        ),
    )

  def call_variants(
      self,
      candidates_with_alt_allele_indices: Sequence[
          tuple[
              deepvariant_pb2.DeepVariantCall
              | deep_variant_call_struct.DeepVariantCallStruct,
              tuple[int, ...],
          ]
      ],
      examples: Sequence[Sequence[int]],
  ) -> tuple[
      list[deepvariant_pb2.CallVariantsOutput],
      list[
          deepvariant_pb2.DeepVariantCall
          | deep_variant_call_struct.DeepVariantCallStruct
      ],
  ]:
    """Calls variants on the given examples."""
    genotype_probabilities = classify(
        self.classifier, np.asarray(examples, dtype=np.float32), self.batch_size
    )

    call_variant_outputs = []
    candidates_not_called_by_id = {}
    for (candidate, alt_allele_indices), probability in zip(
        candidates_with_alt_allele_indices,
        genotype_probabilities,
    ):
      accept_call_result = self._accept_call_result(
          candidate, alt_allele_indices, probability
      )
      if accept_call_result or self.emit_all_candidates:
        call_variant_outputs.append(
            self._get_call_variant_outputs(
                candidate, probability, alt_allele_indices
            )
        )
      if not accept_call_result or self.emit_all_candidates:
        if hasattr(candidate, "to_proto"):
          candidate.make_examples_alt_allele_indices = list(  # pyrefly: ignore[bad-assignment]
              candidate.make_examples_alt_allele_indices
          ) + [
              deep_variant_call_struct.AltAlleleIndicesStruct(
                  indices=list(alt_allele_indices)
              )
          ]
        else:
          candidate.make_examples_alt_allele_indices.append(
              deepvariant_pb2.CallVariantsOutput.AltAlleleIndices(
                  indices=alt_allele_indices
              )
          )
        candidates_not_called_by_id[id(candidate)] = candidate

    candidates_not_called = list(candidates_not_called_by_id.values())
    return call_variant_outputs, candidates_not_called
