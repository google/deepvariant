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
include { is_real_file; set_flag; get_customized_model_flag; get_make_examples_extra_args_flag; } from '../../_modules/util/util.module.nf'
include { run_make_examples; } from './make_examples.module.nf'
include { run_call_variants; } from './call_variants.module.nf'
include { run_post_processing; } from './post_processing.module.nf'

/**
 * Normalize inputs for DeepVariant parallel processing.
 *
 * IMPORTANT: Keep this input destructuring and flag normalization in sync with
 * `run_deepvariant` in `modules/deepvariant.module.nf`.
 */
def normalize_inputs(List row) {
    def (uid,
         sample,
         bam,
         bam_index,
         model_type,
         model_files,
         small_model_file,
         extra_args,
         disable_small_model,
         keep_intermediate_results,
         make_examples_extra_args,
         call_variants_extra_args,
         postprocess_variants_extra_args,
         docker_image,
         region_str,
         region_file,
         ref,
         ref_fai,
         haploid_contigs,
         par_regions_bed,
         patch_script) = row

    def extra_args_flag = extra_args ? extra_args.join(" ") : ""

    def disable_small_model_flag = disable_small_model ? "--disable_small_model" : "--nodisable_small_model"

    def region_file_list = region_file instanceof Collection ? (region_file as List) : [region_file]
    def region_bed = is_real_file(region_file_list[0]) ? file(region_file_list[0]).name : ""
    def all_regions = "${region_str.join(" ")} ${region_bed}".trim()
    def region_flag = all_regions ? "--regions=\"${all_regions}\"" : ""

    def model_files_objs = (model_files instanceof List ? model_files : [model_files]).collect { file(it) }
    def make_examples_extra_args_flag = get_make_examples_extra_args_flag(model_files_objs, make_examples_extra_args)

    def call_variants_extra_args_flag = set_flag("call_variants_extra_args", call_variants_extra_args)
    def postprocess_variants_extra_args_flag = set_flag("postprocess_variants_extra_args", postprocess_variants_extra_args)

    def customized_model_flag = get_customized_model_flag(model_files_objs)
    def customized_small_model_flag = is_real_file(small_model_file) ? "--customized_small_model=${file(small_model_file).getName()}/model.keras" : ""
    def haploid_contigs_flag = set_flag("haploid_contigs", haploid_contigs)

    def example_info_content = "DEFAULT_MODEL_${model_type}"
    if (is_real_file(model_files_objs[0])) {
      def info_file = model_files_objs.find { it.name == "model.example_info.json" || it.name == "example_info.json" }
      if (info_file && info_file.exists()) {
        example_info_content = info_file.text.trim()
      } else {
        example_info_content = model_files_objs.collect { it.toUriString() }.join(",")
      }
    }

    def raw_examples_key = [
      sample,
      bam,
      model_type,
      docker_image,
      ref,
      region_flag,
      region_file_list.collect { file(it).toUriString() }.join(","),
      make_examples_extra_args_flag,
      disable_small_model_flag,
      customized_small_model_flag,
      extra_args_flag,
      haploid_contigs_flag,
      file(par_regions_bed).toUriString(),
      file(patch_script).toUriString(),
      keep_intermediate_results ? uid : "",
      example_info_content
    ].join("|")
    def examples_key = java.security.MessageDigest.getInstance("MD5")
                           .digest(raw_examples_key.bytes)
                           .encodeHex()
                           .toString()

    [
      uid,
      sample,
      bam,
      bam_index,
      model_type,
      model_files,
      small_model_file,
      extra_args_flag,
      disable_small_model_flag,
      keep_intermediate_results,
      make_examples_extra_args_flag,
      call_variants_extra_args_flag,
      postprocess_variants_extra_args_flag,
      docker_image,
      region_flag,
      region_file,
      ref,
      ref_fai,
      haploid_contigs_flag,
      par_regions_bed,
      customized_model_flag,
      customized_small_model_flag,
      patch_script,
      examples_key
    ]
}

workflow run_deepvariant_parallel {
  take:
    rows_input
    num_instances

  main:
      // Process the input rows to normalize flags and check input files.
      normalized_input = rows_input.map { normalize_inputs(it) }

      // Deduplicate make_examples input rows by examples_key so that models
      // sharing the same sample, BAM, regions, and model.example_info.json
      // configuration only run make_examples once.
      unique_examples_input = normalized_input
          .map { row ->
            def examples_key = row[-1]
            [examples_key] + row[0..-2]
          }
          .unique { it[0] }

      // Add instance index and num_instances to each unique make_examples row.
      def rows_with_instance_index = unique_examples_input
          .combine(Channel.of(0..<num_instances))
          .map(v -> tuple(*v, num_instances))

      // Run make_examples in parallel across num_instances shards.
      run_make_examples(rows_with_instance_index)

      // Join generated examples by examples_key back to all model evaluation rows.
      call_variants_input = normalized_input
          .map { row ->
            def examples_key = row[-1]
            [examples_key, row[0..-2]]
          }
          .combine(run_make_examples.out.to_call_variants.map { [it[0], it[1..-1]] }, by: 0)
          .map { examples_key, eval_row, examples_row ->
            eval_row + examples_row
          }

      run_call_variants(call_variants_input)

      // Group the outputs from call_variants by uid and flatten the list to
      // prepare for the post_processing step.
      to_post_processing_grouped = run_call_variants.out.to_post_processing
      .groupTuple(by: 0, size: num_instances)
      .map{uid, \
        num_instances, \
        shards_count, \
        intermediate_results, \
        make_examples_call_variant_outputs, \
        gvcf_files, \
        phasing_files ->
        [ uid, \
          num_instances[0], \
          shards_count[0], \
          intermediate_results.flatten(), \
          make_examples_call_variant_outputs.flatten(), \
          gvcf_files.flatten(), \
          phasing_files.flatten() \
        ]
      }

      run_post_processing(
        normalized_input
        .map { row -> row[0..-2] }
        .combine(to_post_processing_grouped, by: 0))

      emit:
        to_happy = run_post_processing.out.to_happy
        to_aggregate = run_post_processing.out.to_aggregate
}
