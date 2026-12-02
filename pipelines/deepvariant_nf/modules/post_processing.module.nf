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
    DeepVariant module
    =============================================
*/

include { set_flag; get_customized_model_config; } from '../../_modules/util/util.module.nf'

/*-----------------
POST_PROCESSING PROCESS
------------------*/
process run_post_processing {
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
          path(ref), \
          path(ref_fai), \
          val(haploid_contigs_flag), \
          path(par_regions_bed), \
          val(customized_model_flag), \
          val(customized_small_model_flag), \
          path(patch_script), \
          val(num_instances), \
          val(shards_per_instance), \
          path(call_variants_output_files, stageAs: 'intermediate_results/*'), \
          path(make_examples_call_variant_outputs, stageAs: 'intermediate_results/*'), \
          path(gvcf_files, stageAs: 'intermediate_results/*'), \
          path(phasing_files, stageAs: 'intermediate_results/*')
  output:
    tuple val(uid), \
          val(sample), \
          path("${uid}_${sample}.deepvariant.vcf.gz"), \
          path("${uid}_${sample}.deepvariant.vcf.gz.tbi"), emit: 'to_happy'
    tuple path("${uid}_${sample}.deepvariant.g.vcf.gz"), \
          path("${uid}_${sample}.deepvariant.g.vcf.gz.tbi"), optional: true
    tuple path("${uid}_${sample}.runtimes.tsv"), \
          path("${uid}_${sample}.md5sum.txt"), emit: 'to_aggregate'
    tuple path("postprocess_variants.log"), \
          path("vcf_stats_report.log"), optional: true
    path("${uid}_${sample}.deepvariant.visual_report.html"), optional: true

  script:
    def bam_names = bam.toString().split(',').collect { file(it.trim()).name }.join(',')
    def model_setup_bash = get_customized_model_config(model_files)[1]
    def par_regions_bed_local = par_regions_bed.getName().startsWith("NO_FILE") ? "" : par_regions_bed
    def par_regions_bed_flag = set_flag("par_regions_bed", par_regions_bed_local)
    def run_deepvariant_cmd = patch_script.getName().startsWith("NO_FILE") ? "run_deepvariant" : "python3 ${patch_script}"
    def gvcf_file_list = gvcf_files instanceof Collection ? (gvcf_files as List) : [gvcf_files]
    def has_gvcf = gvcf_file_list && !gvcf_file_list[0].toString().contains("NO_FILE")
    def output_gvcf_flag = has_gvcf ? "--output_gvcf=${uid}_${sample}.deepvariant.g.vcf.gz" : ""
    // Strip --num_call_variants_shards so run_deepvariant passes unsharded
    // call_variants_output.tfrecord.gz for dynamic resolution of merged shards.
    def cvo_shards_flag_re = "(?:^|\\s+)-+num_call_variants_shards(?:=|\\s+)(?:\\x22[^\\x22]*\\x22|\\x27[^\\x27]*\\x27|\\S+)"
    def postprocess_extra_args_flags = (extra_args_flags ?: "").toString().replaceAll(cvo_shards_flag_re, "").trim()

  """
    stage_call_variants_shards.sh merge_shards intermediate_results

    ${model_setup_bash}

    ${run_deepvariant_cmd} \\
      --steps=postprocess_variants \\
      --model_type="${model_type}" \\
      ${customized_model_flag} \\
      ${customized_small_model_flag} \\
      --ref="${ref}" \\
      --reads="${bam_names}" \\
      --sample_name=${sample} \\
      --output_vcf=${uid}_${sample}.deepvariant.vcf.gz \\
      ${output_gvcf_flag} \\
      --num_shards ${shards_per_instance * num_instances} \\
      --postprocess_cpus ${task.cpus} \\
      ${region_flag} \\
      ${postprocess_extra_args_flags} \\
      ${disable_small_model_flag} \\
      ${make_examples_extra_args_flag} \\
      ${call_variants_extra_args_flag} \\
      ${postprocess_variants_extra_args_flag} \\
      ${haploid_contigs_flag} \\
      ${par_regions_bed_flag} \\
      --vcf_stats_report true \\
      --intermediate_results_dir=intermediate_results \\
      --logging_dir=. | tee deepvariant.postprocess_variants.log

    touch make_examples.log call_variants.log
    collect_runtimes.py "${uid}_${sample}"
    md5sum ${uid}_${sample}.deepvariant.vcf.gz > ${uid}_${sample}.md5sum.txt
  """

}
