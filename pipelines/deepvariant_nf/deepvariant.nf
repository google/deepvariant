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
    Run DeepVariant
    ===============
*/
import groovy.yaml.YamlSlurper

// Global Params --> These are not added to sample rows.
params.output_dir=""
params.sample_sheet=""
params.happy_bench_inventory=""
params.n_trials=1
params.limit=-1
// Do not manually specify params.overrides.
// This is used to indicate non-default values passed in via command line.
params.override_vars=""
params.label=""


// Params
params.uid="" // A unique id for the set of parameters for the given sample.
params.uid_filter="" // If specified, only run the specified uids.
params.sample=""
params.ref=""
params.model="" // Path to model.
params.small_model="" // Path to small model.
params.bam=""
params.regions=""
params.capture_bed=""
params.truth_vcf=""
params.truth_bed=""
params.stratification=""
params.docker_image=""
params.keep_intermediate_results=false // Passed to run_deepvariant.
params.ignore_model_example_info=false // Use to disable checking for model.example_info.json.
params.run_happy = true
params.preprocess_truth = false
params.run_aardvark = true
params.run_happy_bench = false
params.num_instances = 1
// When true, passes `bin_scripts/run_deepvariant` (a standalone patch script
// supporting `--steps` on older images like `deepvariant:1.10.0`) into the
// parallel step processes instead of using the container's built-in
// `/opt/deepvariant/bin/run_deepvariant`. When false, a placeholder is passed
// and the container's built-in `run_deepvariant` binary is used.
params.use_patch_script = true

// run_deepvariant params; For convenience:
params.disable_small_model=""

params.extra_args=""

// Passing Extra Params DeepVariant params.
params.make_examples_extra_args = ""
params.call_variants_extra_args = ""
params.postprocess_variants_extra_args = ""
params.model_type=""
params.haploid_contigs=""
params.par_regions_bed=""
params.shared_memory_size_gb=12

// Nested make_examples flags.
// When set in the YAML under `make_examples_args:`, these are automatically
// merged into make_examples_extra_args. Any valid make_examples flag can be
// used without modifying this file. Example YAML usage:
//   make_examples_args:
//     min_mapping_quality: 0
//     normalize_reads: true
params.make_examples_args=[:]

// Module imports
include { resolve_model_files;
          resolve_small_model_files;
          resolve_bam_index;
          resolve_vcf_index;
          parse_regions;
          prepare_regions;
          save_params;
          create_placeholder_file;
          parse_sample_sheet;
          field_is_set;
          get_field;
          is_real_file;
          set_flag;
          parse_extra_args;
          parse_extra_args_map;
          parse_happy_bench_inventory } from '../_modules/util/util.module.nf'
include { run_deepvariant;
          run_pangenome_aware_deepvariant } from './modules/deepvariant.module.nf'
include { run_deepvariant_parallel; normalize_inputs } from './modules/deepvariant_parallel.module.nf'
include { run_happy; } from '../_modules/happy/happy.module.nf'
include { run_aardvark; } from '../_modules/aardvark/aardvark.module.nf'
include { aggregate; } from '../_modules/aggregate.module.nf'
include { multiqc; } from '../_modules/multiqc.module.nf'

// Constants
DELIM = "\t"

workflow {

  // `bam` and `docker_image` are required for rows that run DeepVariant; they
  // are validated per row below rather than through `required_fields`.
  required_fields = ['uid',
                     'sample',
                     'ref']
  allowed_fields = ['bam',
                    'docker_image',
                    'pangenome_graph',
                    'regions',
                    'run_happy',
                    'preprocess_truth',
                    'run_aardvark',
                    'model_type',
                    'small_model',
                    'num_instances',
                    'use_patch_script',
                    'extra_args',
                    'disable_small_model',
                    'keep_intermediate_results',
                    'make_examples_args',
                    'make_examples_extra_args',
                    'call_variants_extra_args',
                    'postprocess_variants_extra_args',
                    'haploid_contigs',
                    'par_regions_bed',
                    'capture_bed',
                    'truth_vcf',
                    'truth_bed',
                    'ignore_model_example_info'] + required_fields + params.keySet()
  sample_sheet = parse_sample_sheet(sample_sheet=params.sample_sheet,
                                    output_dir=params.output_dir,
                                    uid_filter=params.uid_filter,
                                    n_trials=params.n_trials,
                                    limit=params.limit,
                                    required_fields=required_fields,
                                    allowed_fields=allowed_fields).map {
                 row ->
                 row = row.clone()
                 def runs_caller = true
                 def requires_docker_image = true
                 if (params.check_for_errors && runs_caller) {
                   if (!field_is_set(row, 'bam')) {
                     exit 1, "[${row.uid}] Field 'bam' is required but is not set."
                   }
                   if (requires_docker_image && !field_is_set(row, 'docker_image')) {
                     exit 1, "[${row.uid}] Field 'docker_image' is required but is not set."
                   }
                 }
                 // Resolve bam index only for caller rows.
                 if (runs_caller) {
                   row.bam_index = row.bam_index ?: resolve_bam_index(row.bam)
                 }
                 row
                 }

  regions_in = prepare_regions(sample_sheet)
  reference_in = sample_sheet.map { [it.uid, it.ref, "${it.ref}.fai"] }

  // Route rows by caller. DeepVariant rows are split further below into
  // linear and pangenome-aware DeepVariant.
  callers = sample_sheet.branch { row ->
    deepvariant: true
  }

  callers.deepvariant.map { [it.uid, it] }.join(regions_in, by: 0).map { uid, row, region_str, region_bed ->
    row = row.clone()
    row.model = resolve_model_files(row.model, row.ignore_model_example_info)
    row.small_model = resolve_small_model_files(row.small_model)
    def is_custom_model = row.model && !file(row.model[0]).name.startsWith("NO_FILE")
    if (is_custom_model && !row.ignore_model_example_info) {
      def model_file_list = (row.model instanceof List ? row.model : [row.model]).collect { file(it) }
      def info_file = model_file_list.find { it.name == "model.example_info.json" }
      if (!info_file || !info_file.exists()) {
        exit 1, "[${row.uid}] model.example_info.json is missing for custom model: ${row.model[0]}"
      }
      def parsed_info = new groovy.json.JsonSlurper().parseText(info_file.text)
      def flags_calling = parsed_info?.flags_for_calling
      if (flags_calling == null || flags_calling.isEmpty()) {
        exit 1, "[${row.uid}] model.example_info.json lacks 'flags_for_calling' for custom model: ${info_file}"
      }
    }
    // Format extra_args using `--` prefix for flags if not present.
    def extra_args = parse_extra_args(row.extra_args)

    // Merge nested make_examples_args YAML fields into make_examples_extra_args.
    def me_args = row.make_examples_args
    if (me_args instanceof Map && me_args) {
      def me_flags = me_args.collect { k, v -> "${k}=${v}" }.join(",")
      def existing = row.make_examples_extra_args ?: ""
      row.make_examples_extra_args = [existing, me_flags].findAll { it }.join(",")
    }

    def use_patch_script = row.containsKey('use_patch_script') ? row.use_patch_script.toString().toBoolean() : params.use_patch_script.toString().toBoolean()
    def patch_script = use_patch_script ? file("${projectDir}/bin_scripts/run_deepvariant") : create_placeholder_file("patch_script")

    def make_examples_extra_args = get_field(row, 'make_examples_extra_args')

    [
      row.uid,
      row.sample,
      row.bam,
      row.bam_index,
      row.model_type,
      row.model,
      row.small_model,
      extra_args,
      row.disable_small_model,
      row.keep_intermediate_results,
      make_examples_extra_args,
      get_field(row, 'call_variants_extra_args'),
      get_field(row, 'postprocess_variants_extra_args'),
      row.docker_image,
      region_str,
      region_bed,
      row.ref,
      "${row.ref}.fai",
      row.haploid_contigs,
      get_field(row, 'par_regions_bed', "", true),
      patch_script,
      get_field(row, 'shared_memory_size_gb', 12),
      row.pangenome_graph
    ]
  }.branch { row ->
    to_deepvariant: !row[-1]
      // Remove the last two elements (shared_memory_size_gb, pangenome_graph).
      return row[0..row.size() - 3]
    to_pangenome: row[-1]
      // Remove patch_script (element at index 20).
      return row[0..19] + row[21..-1]
  }.set { rows_input }

  if (params.num_instances > 1) {
    print("Running in parallel on ${params.num_instances} instances.")
    run_deepvariant_parallel(rows_input.to_deepvariant, params.num_instances)
    dv_out = run_deepvariant_parallel.out
  } else {
    run_deepvariant(rows_input.to_deepvariant.map { it[0..-2] })
    dv_out = run_deepvariant.out
  }

  run_pangenome_aware_deepvariant(rows_input.to_pangenome)

  // VCFs to evaluate with hap.py / aardvark: [uid, sample, vcf, vcf_index].
  vcfs_to_evaluate = dv_out.to_happy \
    .concat(run_pangenome_aware_deepvariant.out.to_happy)

  if (params.run_happy_bench) {
    /* This option can run multiple evaluations for a single sample. */
    def inventory_path = params.happy_bench_inventory
    if (!inventory_path) {
      def default_inventory = file("${projectDir}/case_studies_internal/inventory/happy_bench_inventory.yaml")
      if (default_inventory.exists()) {
        inventory_path = default_inventory.toString()
      } else {
        error "When --run_happy_bench is enabled, --happy_bench_inventory must be specified with a valid inventory YAML file."
      }
    }
    happy_bench_inventory = parse_happy_bench_inventory(inventory_path)
    truth_in_happy = sample_sheet.filter { row -> row.run_happy }
                .map { [it.sample, it.uid, it.haploid_contigs ?: "", get_field(it, 'par_regions_bed', "", true), get_field(it, 'preprocess_truth', params.preprocess_truth).toString().toBoolean()] }
                .combine(happy_bench_inventory, by: 0)
                .map { sample, uid, haploid_contigs, par_regions_bed, preprocess_truth, dataset_name, truth_vcf, truth_vcf_index, truth_bed ->
                  [
                    uid,
                    sample,
                    dataset_name,
                    truth_vcf,
                    truth_vcf_index,
                    truth_bed,
                    haploid_contigs,
                    par_regions_bed,
                    create_placeholder_file("stratification"),
                    preprocess_truth
                  ]
                }
    truth_in_aardvark = sample_sheet.filter { row -> row.run_aardvark }
                .map { [it.sample, it.uid, it.haploid_contigs ?: "", get_field(it, 'par_regions_bed', "", true)] }
                .combine(happy_bench_inventory, by: 0)
                .map { sample, uid, haploid_contigs, par_regions_bed, dataset_name, truth_vcf, truth_vcf_index, truth_bed ->
                  [
                    uid,
                    sample,
                    dataset_name,
                    truth_vcf,
                    truth_vcf_index,
                    truth_bed,
                    haploid_contigs,
                    par_regions_bed
                  ]
                }
  } else {
    truth_in_happy = sample_sheet.filter { row ->
      // Check if the truth VCF is not specified or if we have disabled running happy.
      row.truth_vcf && row.run_happy
      }.map { row ->
      [
        row.uid,
        row.sample,
        null, // dataset_name
        row.truth_vcf,
        resolve_vcf_index(row.truth_vcf),
        row.truth_bed,
        row.haploid_contigs ?: "",
        get_field(row, 'par_regions_bed', "", true),
        get_field(row, 'stratification', params.stratification ?: "", true),
        get_field(row, 'preprocess_truth', params.preprocess_truth).toString().toBoolean()
      ]
    }
    truth_in_aardvark = sample_sheet.filter { row ->
      // Check if the truth VCF is not specified or if we have disabled running aardvark.
      row.truth_vcf && row.run_aardvark
      }.map { row ->
      [
        row.uid,
        row.sample,
        null, // dataset_name
        row.truth_vcf,
        resolve_vcf_index(row.truth_vcf),
        row.truth_bed,
        row.haploid_contigs ?: "",
        get_field(row, 'par_regions_bed', "", true)
      ]
    }
  }

  happy_in = vcfs_to_evaluate \
    .combine(truth_in_happy, by: [0, 1] /* Join on uid, sample */) \
    .combine(reference_in, by: 0 /* Join on uid */) \
    .combine(regions_in, by: 0) \
    .map {
      uid, sample, input_vcf, input_vcf_index,
      dataset_name, truth_vcf, truth_vcf_index, truth_bed, haploid_contigs, par_regions_bed, stratification_tar, preprocess_truth,
      ref, ref_fai,
      regions_str, regions_bed ->
      [
        uid, sample, input_vcf, input_vcf_index,
        dataset_name, truth_vcf, truth_vcf_index, truth_bed,
        ref, ref_fai,
        regions_str, regions_bed,
        haploid_contigs, par_regions_bed, stratification_tar, preprocess_truth
      ]
    }

  run_happy(happy_in)
  multiqc(run_happy.out.summary.collect())

  aardvark_in = vcfs_to_evaluate \
    .combine(truth_in_aardvark, by: [0, 1] /* Join on uid, sample */) \
    .combine(reference_in, by: 0 /* Join on uid */) \
    .combine(regions_in, by: 0) \
    .map {
      uid, sample, input_vcf, input_vcf_index,
      dataset_name, truth_vcf, truth_vcf_index, truth_bed, haploid_contigs, par_regions_bed,
      ref, ref_fai,
      regions_str, regions_bed ->
      [
        uid, sample, input_vcf, input_vcf_index,
        dataset_name, truth_vcf, truth_vcf_index, truth_bed,
        ref, ref_fai,
        regions_str, regions_bed,
        haploid_contigs, par_regions_bed,
        create_placeholder_file("stratification_tsv"),
        [create_placeholder_file("strat_bed")]
      ]
    }

  run_aardvark(aardvark_in)

  caller_outputs_to_aggregate = dv_out.to_aggregate \
                  .concat(run_pangenome_aware_deepvariant.out.to_aggregate)
  aggregate_in = caller_outputs_to_aggregate \
                  .concat(run_happy.out.summary) \
                  .concat(run_aardvark.out.summary) \
                  .collect()
  aggregate(aggregate_in)


}

workflow.onComplete {
  if (workflow.success) {
    if (file(params.output_dir + "/happy.summary.md").exists()) {
      log.info "\nHappy Results: ${params.output_dir}/happy.summary.tsv\n"
      print(file(params.output_dir + "/happy.summary.md").text)
    }


    if (file(params.output_dir + "/happy.error_counts.md").exists()) {
      log.info "\nHappy Error Counts: ${params.output_dir}/happy.error_counts.tsv\n"
      print(file(params.output_dir + "/happy.error_counts.md").text)
    }

    if (file(params.output_dir + "/aardvark.summary.md").exists()) {
      log.info "\nAardvark Results: ${params.output_dir}/aardvark.summary.tsv\n"
      print(file(params.output_dir + "/aardvark.summary.md").text)
    }

    if (file(params.output_dir + "/aardvark.error_counts.md").exists()) {
      log.info "\nAardvark Error Counts: ${params.output_dir}/aardvark.error_counts.tsv\n"
      print(file(params.output_dir + "/aardvark.error_counts.md").text)
    }

    if (file(params.output_dir + "/runtimes.md").exists()) {
      log.info "\nRuntimes: ${params.output_dir}/runtimes.tsv\n"
      print(file(params.output_dir + "/runtimes.md").text)
    }

    if (file(params.output_dir + "/md5sums.md").exists()) {
      log.info "\nmd5Sums: ${params.output_dir}/md5sums.tsv\n"
      print(file(params.output_dir + "/md5sums.md").text)
    }
  }
}
