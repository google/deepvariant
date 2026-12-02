# Copyright 2018 Google LLC.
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
"""VariantCall utilities."""
from third_party.nucleus.protos import variants_pb2
from third_party.nucleus.util import struct_utils
from third_party.nucleus.util import vcf_constants

# Special-cased FORMAT fields that are first-class fields in the VariantCall.
_GL = 'GL'
_GT = 'GT'
_MF = 'MF'
_MT = 'MT'
_MI = 'MI'
_NAD = 'NAD'
_NDP = 'NDP'
_NAF = 'NAF'
_AD_HP1 = 'AD_HP1'
_AD_HP2 = 'AD_HP2'

# The max number of regions we can expect to be processed by a single shard.
_MAX_REGIONS_INSIDE_SHARD = 100_000

def set_format(variant_call, field_name, value, vcf_object=None):
  """Sets a field of the info map of the `VariantCall` to the given value(s).

  `variant_call.info` is analogous to the FORMAT field of a VCF call.

  Example usage:
  with vcf.VcfReader('/path/to/my.vcf') as vcf_reader:
    for variant in vcf_reader:
      first_call = variant.calls[0]
      # Type can be inferred for reserved VCF fields.
      set_format(first_call, 'AD', 25)
      # Specify the reader explicitly for unknown fields.
      set_format(first_call, 'MYFIELD', 30, vcf_reader)

  Args:
    variant_call: VariantCall proto. The VariantCall to modify.
    field_name: str. The name of the field to set.
    value: A single value or list of values to update the VariantCall with. The
      type of the value is determined by the `vcf_object` if one is given,
      otherwise is looked up based on the reserved FORMAT fields in the VCF
      specification.
    vcf_object: (Optional) A VcfReader or VcfWriter object. If not None, the
      type of the field is inferred from the associated VcfReader or VcfWriter
      based on its name. Otherwise, the type is inferred if it is a reserved
      field.
  """
  if hasattr(variant_call, 'set_info'):
    if field_name == _GL:
      variant_call.genotype_likelihood = list(value)
      return
    if field_name == _GT:
      variant_call.genotype = list(value)
      return
    variant_call.set_info(field_name, value)
    return
  if field_name == _GL:
    set_gl(variant_call, value)
    return
  if field_name == _GT:
    set_gt(variant_call, value)
    return
  if field_name == _MT:
    set_mt(variant_call, value)
    return
  if field_name == _NAD:
    set_nad(variant_call, value)
    return
  if field_name == _NDP:
    set_ndp(variant_call, value)
    return
  if field_name == _NAF:
    set_naf(variant_call, value)
    return
  if field_name == _AD_HP1:
    set_ad_hp1(variant_call, value)
    return
  if field_name == _AD_HP2:
    set_ad_hp2(variant_call, value)
    return

  if vcf_object is None:
    set_field_fn = vcf_constants.reserved_format_field_set_fn(field_name)
  else:
    set_field_fn = vcf_object.field_access_cache.format_field_set_fn(field_name)
  set_field_fn(variant_call.info, field_name, value)

def get_format(variant_call, field_name, vcf_object=None):
  """Returns the value of the `field_name` FORMAT field.

  The `vcf_object` is used to determine the type of the resulting value. If it
  is a single value or a Flag, that single value will be returned. Otherwise,
  the list of values is returned.

  Args:
    variant_call: VariantCall proto. The VariantCall of interest.
    field_name: str. The name of the field to retrieve values from.
    vcf_object: (Optional) A VcfReader or VcfWriter object. If not None, the
      type of the field is inferred from the associated VcfReader or VcfWriter
      based on its name. Otherwise, the type is inferred if it is a reserved
      field.
  """
  if field_name == _GL:
    return get_gl(variant_call)
  elif field_name == _GT:
    return get_gt(variant_call)
  elif field_name == _MF:
    return get_mf(variant_call)
  elif field_name == _MT:
    return get_mt(variant_call)
  elif field_name == _MI:
    return get_mi(variant_call)
  elif field_name == _NAD:
    return get_nad(variant_call)
  elif field_name == _NDP:
    return get_ndp(variant_call)
  elif field_name == _NAF:
    return get_naf(variant_call)
  elif field_name == _AD_HP1:
    return get_ad_hp1(variant_call)
  elif field_name == _AD_HP2:
    return get_ad_hp2(variant_call)

  if hasattr(variant_call, 'info') and isinstance(variant_call.info, dict):
    vals = variant_call.info.get(field_name, [])
    if not vals:
      return None
    if field_name in ('DP', 'GQ'):
      return int(vals[0])
    if field_name == 'AD':
      return [int(x) for x in vals]
    if field_name == 'VAF':
      return [float(x) for x in vals]
    return vals

  if vcf_object is None:
    get_field_fn = vcf_constants.reserved_format_field_get_fn(field_name)
  else:
    get_field_fn = vcf_object.field_access_cache.format_field_get_fn(field_name)
  return get_field_fn(variant_call.info, field_name)

# The following functions are convenience methods for getting/setting some
# reserved FORMAT fields of a VariantCall as well as some non-reserved FORMAT
# fields used by DeepVariant. Note that these functions will use the types of
# each field as defined by the VCF 4.3 specification, mirrored in
# vcf_constants.py, so if you have redefined any of these fields to have
# different types these functions will not do what you want.
def set_ad(variant_call, ad):
  """Sets the allele depth of the VariantCall."""
  set_format(variant_call, 'AD', ad)

def get_ad(variant_call):
  """Gets the allele depth of the VariantCall."""
  return get_format(variant_call, 'AD')

def set_gl(variant_call, gl):
  """Sets the genotype likelihoods of the VariantCall.

  Args:
    variant_call: VariantCall proto. The VariantCall to modify.
    gl: list(float). The list of genotype likelihoods for the VariantCall.
  """
  # Note: genotype_likelihood is extracted to a first-class field within
  # VariantCall. Consequently, we just set its value directly here.
  if hasattr(variant_call, 'to_proto'):
    variant_call.genotype_likelihood = list(gl)
  else:
    variant_call.genotype_likelihood[:] = gl

def get_gl(variant_call):
  """Returns the genotype likelihoods of the VariantCall.

  Args:
    variant_call: VariantCall proto. The VariantCall for which to return GLs.

  Returns:
    A list of floats representing the genotype likelihoods of this call.
  """
  return variant_call.genotype_likelihood

def set_gt(variant_call, gt):
  """Sets the genotypes of the VariantCall.

  Args:
    variant_call: VariantCall proto. The VariantCall to modify.
    gt: list(int). The list of genotypes for the VariantCall.
  """
  # Note: genotype is extracted to a first-class field within
  # VariantCall. Consequently, we just set its value directly here.
  if hasattr(variant_call, 'to_proto'):
    variant_call.genotype = list(gt)
  else:
    variant_call.genotype[:] = gt

def get_gt(variant_call):
  """Returns the genotypes of the VariantCall.

  Args:
    variant_call: VariantCall proto. The VariantCall for which to return GTs.

  Returns:
    A list of ints representing the genotype indices of this call.
  """
  return variant_call.genotype

def set_gq(variant_call, gq):
  """Sets the genotype quality of the VariantCall."""
  set_format(variant_call, 'GQ', gq)

def get_gq(variant_call):
  """Gets the genotype quality of the VariantCall."""
  return get_format(variant_call, 'GQ')

def set_med_dp(variant_call, med_dp):
  """Sets the 'MED_DP' field of the VariantCall."""
  if hasattr(variant_call, 'set_info'):
    variant_call.set_info('MED_DP', med_dp)
    return
  struct_utils.set_int_field(variant_call.info, 'MED_DP', med_dp)

def get_med_dp(variant_call):
  """Gets the 'MED_DP' field of the VariantCall."""
  if hasattr(variant_call, 'info') and isinstance(variant_call.info, dict):
    return int(variant_call.info['MED_DP'][0])
  return struct_utils.get_int_field(
      variant_call.info, 'MED_DP', is_single_field=True
  )

def set_min_dp(variant_call, min_dp):
  """Sets the 'MIN_DP' field of the VariantCall."""
  if hasattr(variant_call, 'set_info'):
    variant_call.set_info('MIN_DP', min_dp)
    return
  struct_utils.set_int_field(variant_call.info, 'MIN_DP', min_dp)

def set_model_id(variant_call, model_id):
  """Sets the 'MID' (Model ID) field of the VariantCall."""
  set_format(variant_call, 'MID', model_id)

def get_model_id(variant_call):
  """Gets the 'MID' (Model ID) field of the VariantCall."""
  return get_format(variant_call, 'MID')

def get_min_dp(variant_call):
  """Gets the 'MIN_DP' field of the VariantCall."""
  if hasattr(variant_call, 'info') and isinstance(variant_call.info, dict):
    return int(variant_call.info['MIN_DP'][0])
  return struct_utils.get_int_field(
      variant_call.info, 'MIN_DP', is_single_field=True
  )

def set_bam_fname(variant_call, bam_fname):
  """Sets 'BAM_FNAME' field of the VariantCall."""
  if hasattr(variant_call, 'set_info'):
    variant_call.set_info('BAM_FNAME', bam_fname)
    return
  return struct_utils.set_string_field(
      variant_call.info, 'BAM_FNAME', bam_fname
  )

def set_ps(variant_call, first_variant_in_phase_set: variants_pb2.Variant):
  """Sets the 'PS' field of the VariantCall."""
  set_format(variant_call, 'PS', first_variant_in_phase_set.start + 1)

def get_ad_hp1(variant_call):
  """Gets the 'AD_HP1' field of the VariantCall."""
  if hasattr(variant_call, 'info') and isinstance(variant_call.info, dict):
    return [int(x) for x in variant_call.info.get('AD_HP1', [])]
  return struct_utils.get_int_field(
      variant_call.info, 'AD_HP1', is_single_field=False
  )

def get_ad_hp2(variant_call):
  """Gets the 'AD_HP2' field of the VariantCall."""
  if hasattr(variant_call, 'info') and isinstance(variant_call.info, dict):
    return [int(x) for x in variant_call.info.get('AD_HP2', [])]
  return struct_utils.get_int_field(
      variant_call.info, 'AD_HP2', is_single_field=False
  )

def set_ad_hp1(variant_call, ad_hp1):
  """Sets the 'AD_HP1' field of the VariantCall."""
  if hasattr(variant_call, 'set_info'):
    variant_call.set_info('AD_HP1', ad_hp1)
    return
  struct_utils.set_int_field(variant_call.info, 'AD_HP1', ad_hp1)

def set_ad_hp2(variant_call, ad_hp2):
  """Sets the 'AD_HP2' field of the VariantCall."""
  if hasattr(variant_call, 'set_info'):
    variant_call.set_info('AD_HP2', ad_hp2)
    return
  struct_utils.set_int_field(variant_call.info, 'AD_HP2', ad_hp2)

def has_genotypes(variant_call):
  """Returns True iff the VariantCall has one or more called genotypes.

  Args:
    variant_call: VariantCall proto. The VariantCall to evaluate.

  Returns:
    True if the VariantCall has one or more called genotypes, False otherwise.
  """
  return any(gt >= 0 for gt in variant_call.genotype)

def has_full_genotypes(variant_call):
  """Returns True iff the VariantCall has only known genotypes.

  Args:
    variant_call: VariantCall proto. The VariantCall to evaluate.

  Returns:
    True if all `genotype` fields are known genotypes.
  """
  return all(gt >= 0 for gt in variant_call.genotype)

def ploidy(variant_call):
  """Returns the ploidy of the VariantCall.

  Args:
    variant_call: VariantCall proto. The VariantCall to evaluate.

  Returns:
    The ploidy of the call (a non-negative integer).
  """
  # Unknown genotypes are represented as -1 in VariantCall protos. When
  # a VCF is parsed that contains multiple ploidies in different samples,
  # a separate padding value of -2**30 - 1 is inserted into the calls.
  return sum(gt >= -1 for gt in variant_call.genotype)

def has_variation(variant_call):
  """Returns True if and only if the call has a non-reference genotype.

  Args:
    variant_call: VariantCall proto. The VariantCall to evaluate.

  Returns:
    True if and only if the call has a non-reference genotype.
  """
  return any(gt > 0 for gt in variant_call.genotype)

def is_heterozygous(variant_call):
  """Returns True if and only if the call is heterozygous.

  Args:
    variant_call: VariantCall proto. The VariantCall to evaluate.

  Returns:
    True if and only if the call is heterozygous.
  """
  return len({gt for gt in variant_call.genotype if gt >= 0}) >= 2

def get_mt(variant_call):
  """Returns the methylation type (MT) of the VariantCall.

  Args:
      variant_call: VariantCall proto. The VariantCall to retrieve MT from.

  Returns:
      A string representing the methylation type (e.g., "0/0", "0/1", "1/1").
      Returns an empty string if MT is not present.
  """
  if not variant_call.info or 'MT' not in variant_call.info:
    return ''
  if isinstance(variant_call.info, dict):
    return str(variant_call.info['MT'][0])
  return variant_call.info['MT'].values[0].string_value

def set_mt(variant_call, mt_value):
  """Sets the methylation type (MT) in VariantCall.

  Args:
      variant_call: VariantCall proto. The VariantCall to modify.
      mt_value: str. The methylation type (e.g., "0/0", "0/1", "1/1").
  """
  if hasattr(variant_call, 'set_info'):
    set_format(variant_call, 'MT', mt_value)
    return
  struct_utils.set_string_field(variant_call.info, 'MT', mt_value)

def get_mf(variant_call):
  """Returns the methylation depth (MD) of the VariantCall.

  Args:
      variant_call: VariantCall proto. The VariantCall to retrieve MD from.
  """
  if not variant_call.info or 'MF' not in variant_call.info:
    return []
  if isinstance(variant_call.info, dict):
    return [float(x) for x in variant_call.info['MF']]

  mf_values = variant_call.info['MF'].values
  return [val.number_value for val in mf_values if hasattr(val, 'number_value')]

def get_mi(variant_call):
  """Returns the p-value for allele-specific methylation sites (MI).

  The p-value is calculated using a Wilcoxon Rank-Sum Test based on the observed
  difference in methylation across idenfied haplotypes.

  Args:
      variant_call: VariantCall proto. The VariantCall to retrieve MI from.
  """
  if not variant_call.info or 'MI' not in variant_call.info:
    return []
  if isinstance(variant_call.info, dict):
    return float(variant_call.info['MI'][0])

  return variant_call.info['MI'].values[0].number_value

def set_mi(variant_call, mi_value):
  """Sets the p-value for allele-specific methylation sites (MI) in VariantCall.

  Args:
      variant_call: VariantCall proto. The VariantCall to modify.
      mi_value: float. The p-value for allele-specific methylation sites.
  """
  if hasattr(variant_call, 'set_info'):
    set_format(variant_call, 'MI', mi_value)
    return
  struct_utils.set_number_field(variant_call.info, 'MI', mi_value)

def get_nad(variant_call):
  """Returns the number of reads supporting each allele in the normal sample.

  Args:
      variant_call: VariantCall proto. The VariantCall to retrieve NAD from.
  """
  if not variant_call.info or 'NAD' not in variant_call.info:
    return []
  if isinstance(variant_call.info, dict):
    return [int(x) for x in variant_call.info['NAD']]

  return [
      x.int_value
      for x in variant_call.info['NAD'].values
      if hasattr(x, 'int_value')
  ]

def set_nad(variant_call, ad_n_value):
  """Sets the number of reads supporting each allele in the normal sample.

  Args:
      variant_call: VariantCall proto. The VariantCall to modify.
      ad_n_value: int. The number of reads supporting each allele in the normal
        sample.
  """
  if hasattr(variant_call, 'set_info'):
    set_format(variant_call, 'NAD', ad_n_value)
    return
  struct_utils.set_int_field(variant_call.info, 'NAD', ad_n_value)

def get_ndp(variant_call):
  """Returns the total depth observed in the normal sample.

  Args:
      variant_call: VariantCall proto. The VariantCall to retrieve NDP from.
  """
  if not variant_call.info or 'NDP' not in variant_call.info:
    return []
  if isinstance(variant_call.info, dict):
    return int(variant_call.info['NDP'][0])

  return variant_call.info['NDP'].values[0].int_value

def set_ndp(variant_call, dp_n_value):
  """Sets the number of reads observed in the normal sample.

  Args:
      variant_call: VariantCall proto. The VariantCall to modify.
      dp_n_value: int. The number of reads supporting the reference allele.
  """
  if hasattr(variant_call, 'set_info'):
    set_format(variant_call, 'NDP', dp_n_value)
    return
  struct_utils.set_int_field(variant_call.info, 'NDP', dp_n_value)

def get_naf(variant_call):
  """Returns the number of reads supporting the reference allele.

  Args:
      variant_call: VariantCall proto. The VariantCall to retrieve NAF from.
  """
  if not variant_call.info or 'NAF' not in variant_call.info:
    return []
  if isinstance(variant_call.info, dict):
    return float(variant_call.info['NAF'][0])

  return variant_call.info['NAF'].values[0].number_value

def set_naf(variant_call, vaf_n_value):
  """Sets the number of reads supporting the reference allele (NAF) in VariantCall.

  Args:
      variant_call: VariantCall proto. The VariantCall to modify.
      vaf_n_value: float. The number of reads supporting the reference allele.
  """
  if hasattr(variant_call, 'set_info'):
    set_format(variant_call, 'NAF', vaf_n_value)
    return
  struct_utils.set_number_field(variant_call.info, 'NAF', vaf_n_value)

def determine_methylation_type(
    mf_values, low_threshold=0.2, high_threshold=0.8
):
  """Determines the methylation type (MT) based on methylation fraction (MF) values.

  Args:
    mf_values (list[float]): List of methylation fractions.
    low_threshold (float): Upper bound for unmethylated classification.
    high_threshold (float): Lower bound for methylated classification.

  Returns:
    str: Methylation type as "0/0" (Unmethylated), "0/1" (Heterozygous), or
    "1/1" (Methylated).
  """
  if not mf_values:
    return ''

  below_low = any(mf <= low_threshold for mf in mf_values)
  above_high = any(mf >= high_threshold for mf in mf_values)

  if below_low and above_high:
    return '0/1'  # Heterozygous methylation (one allele low, one high)
  elif above_high:
    return '1/1'  # Fully methylated
  else:
    return '0/0'  # Unmethylated
