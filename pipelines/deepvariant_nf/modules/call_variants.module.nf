/*
 * Copyright 2026 Google LLC.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its
 *    contributors may be used to endorse or promote products derived from this
 *    software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */
/*
    Call Variants step of DeepVariant module
    =============================================
*/

include { set_flag; get_customized_model_config; } from '../../_modules/util/util.module.nf'

/*-----------------
CALL_VARIANTS PROCESS
------------------*/
process run_call_variants {
  /*
  Runs DeepVariant using the `run_deepvariant` command.
  */

  label params.label ?: 'xl'
  tag { "${uid}" }
  stageInMode { task.executor == 'local' ? 'symlink' : 'copy' }
  container { "${docker_image}" }

  publishDir "${params.output_dir}/${uid}"

  input:
    tuple val(uid), \
          val(sample), \
          val(bam), \
          val(bam_index), \
          val(model_type), \
          path(model_files), \
          path(small_model_file), \
          val(extra_args_flags), \
          val(disable_small_model_flag), \
          val(keep_intermediate_results), \
          val(make_examples_extra_args_flag), \
          val(call_variants_extra_args_flag), \
          val(postprocess_variants_extra_args_flag), \
          val(docker_image), \
          val(region_flag), \
          path(region_file), \
          val(ref), \
          val(ref_fai), \
          val(haploid_contigs_flag), \
          path(par_regions_bed), \
          val(customized_model_flag), \
          val(customized_small_model_flag), \
          path(patch_script), \
          val(instance_index), \
          val(num_instances), \
          val(shards_count), \
          path(examples, stageAs: 'intermediate_results/*'), \
          path(example_info_files, stageAs: 'intermediate_results/*'), \
          path(call_variants_outputs, stageAs: 'intermediate_results/*'), \
          path(gvcf_files, stageAs: 'intermediate_results/*'), \
          path(phasing_files, stageAs: 'intermediate_results/*')

  output:
    tuple val(uid), \
          val(num_instances), \
          val(shards_count), \
          path('intermediate_results/call_variants_output*.tfrecord.gz'), \
          path('intermediate_results/make_examples_call_variant_outputs*.gz', includeInputs: true), \
          path('intermediate_results/gvcf.tfrecord*.gz', includeInputs: true), \
          path('intermediate_results/read-phasing_debug*.tsv', includeInputs: true), emit: 'to_post_processing'
    path("call_variants.log"), optional: true

  script:
    // If the zero example info file is missing, copy the first example info file.
    def num_shards = shards_count * num_instances
    def first_example_info_file = "intermediate_results/make_examples.tfrecord-00000-of-${String.format("%05d", num_shards)}.gz.example_info.json"
    def any_example_info_file = example_info_files.find { it.name.endsWith('.example_info.json') }?.getName() ?: ""

    def bam_names = bam.toString().split(',').collect { file(it.trim()).name }.join(',')
    def ref_name = file(ref).name
    def model_setup_bash = get_customized_model_config(model_files)[1]
    def par_regions_bed_local = par_regions_bed.getName().startsWith("NO_FILE") ? "" : par_regions_bed
    def par_regions_bed_flag = set_flag("par_regions_bed", par_regions_bed_local)
    def run_deepvariant_cmd = patch_script.getName().startsWith("NO_FILE") ? "run_deepvariant" : "python3 ${patch_script}"

  """
    # Hack to avoid error when copying the zero example info file.
    if [ ! -f ${first_example_info_file} ] && [ -n "${any_example_info_file}" ]; then
      cp ${any_example_info_file} ${first_example_info_file}
    fi

    ${model_setup_bash}

    # This instance only holds its own example shards. call_variants in
    # DeepVariant 1.11 and later needs every shard of the @N spec to exist, so
    # stand in empty shards for the ones made on other instances.
    stage_call_variants_shards.sh add_placeholder_shards intermediate_results \\
      make_examples.tfrecord "${num_shards}" placeholder_example_shards.txt

    ${run_deepvariant_cmd} \\
      --steps=call_variants \\
      --model_type="${model_type}" \\
      ${customized_model_flag} \\
      ${customized_small_model_flag} \\
      --ref="${ref_name}" \\
      --reads="${bam_names}" \\
      --sample_name=${sample} \\
      --output_vcf=${uid}_${sample}.deepvariant.vcf.gz \\
      --output_gvcf=${uid}_${sample}.deepvariant.g.vcf.gz \\
      --num_shards ${num_shards} \\
      --postprocess_cpus ${task.cpus} \\
      ${region_flag} \\
      ${extra_args_flags} \\
      ${disable_small_model_flag} \\
      ${make_examples_extra_args_flag} \\
      ${call_variants_extra_args_flag} \\
      ${postprocess_variants_extra_args_flag} \\
      ${haploid_contigs_flag} \\
      ${par_regions_bed_flag} \\
      --novcf_stats_report \\
      --intermediate_results_dir=intermediate_results \\
      --logging_dir=. | tee deepvariant.call_variants.log

    rm -f ${first_example_info_file}
    stage_call_variants_shards.sh remove_placeholder_shards placeholder_example_shards.txt
    stage_call_variants_shards.sh stage_instance intermediate_results "${instance_index}" "${num_instances}"
  """

}
