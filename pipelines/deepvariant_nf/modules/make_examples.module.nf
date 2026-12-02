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
    Make examples step of DeepVariant process.
    =============================================
*/

include { set_flag; get_customized_model_config; } from '../../_modules/util/util.module.nf'

/*-----------------
MAKE_EXAMPLES PROCESS
------------------*/
process run_make_examples {
  /*
  Runs DeepVariant using the `run_deepvariant` command.
  */

  label params.label ?: 'xl'
  tag { "${uid}" }
  stageInMode { task.executor == 'local' ? 'symlink' : 'copy' }
  container { "${docker_image}" }

  publishDir "${params.output_dir}/${uid}"

  input:
    tuple val(examples_key), \
          val(uid), \
          val(sample), \
          path(bam), \
          path(bam_index), \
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
          path(ref), \
          path(ref_fai), \
          val(haploid_contigs_flag), \
          path(par_regions_bed), \
          val(customized_model_flag), \
          val(customized_small_model_flag), \
          path(patch_script), \
          val(instance_index), \
          val(num_instances)

  output:
    tuple val(examples_key), \
          val(instance_index), \
          val(num_instances), \
          val(shards_count), \
          path('intermediate_results/make_examples.tfrecord*.gz'), \
          path('intermediate_results/make_examples.tfrecord*.gz.example_info.json'), \
          path('intermediate_results/make_examples_call_variant_outputs*.gz'), \
          path('intermediate_results/gvcf.tfrecord*.gz'), \
          path('intermediate_results/read-phasing_debug*.tsv'), emit: 'to_call_variants'
    path("make_examples.log"), optional: true

  script:
    // Calculate sharding parameters (shards_count is emitted in output):
    shards_count = task.cpus
    def num_shards = shards_count * num_instances
    def shards_offset = instance_index * shards_count
    def model_setup_bash = get_customized_model_config(model_files)[1]
    def par_regions_bed_local = par_regions_bed.getName().startsWith("NO_FILE") ? "" : par_regions_bed
    def par_regions_bed_flag = set_flag("par_regions_bed", par_regions_bed_local)
    def run_deepvariant_cmd = patch_script.getName().startsWith("NO_FILE") ? "run_deepvariant" : "python3 ${patch_script}"

  """
    ${model_setup_bash}

    ${run_deepvariant_cmd} \\
      --steps=make_examples \\
      --model_type="${model_type}" \\
      ${customized_model_flag} \\
      ${customized_small_model_flag} \\
      --ref="${ref}" \\
      --reads=${bam} \\
      --sample_name=${sample} \\
      --output_vcf=NO_FILE \\
      --output_gvcf=${uid}_${sample}.deepvariant.g.vcf.gz \\
      --num_shards ${num_shards} \\
      --make_examples_shards_offset=${shards_offset} \\
      --make_examples_shards_count=${shards_count} \\
      --intermediate_results_dir=intermediate_results \\
      ${region_flag} \\
      ${extra_args_flags} \\
      ${disable_small_model_flag} \\
      ${make_examples_extra_args_flag} \\
      ${haploid_contigs_flag} \\
      ${par_regions_bed_flag} \\
      --logging_dir=. | tee deepvariant.make_examples.log

     ls intermediate_results/make_examples_call_variant_outputs*.gz \\
      || touch intermediate_results/make_examples_call_variant_outputs.${instance_index}.NO_FILE.gz
     ls intermediate_results/read-phasing_debug*.tsv \\
      || touch intermediate_results/read-phasing_debug.${instance_index}.NO_FILE.tsv
  """

}
