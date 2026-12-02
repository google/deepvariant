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

def has_real_file(files) {
  // True if `files` (a path, string, or collection of them) has a file that
  // is not a NO_FILE placeholder.
  (files instanceof Collection ? files : [files]).any { f ->
    f && !(f instanceof CharSequence ? file(f) : f).getName().startsWith("NO_FILE")
  }
}

process make_aardvark_regions {
  /*
    Builds the BED of regions that aardvark evaluates.

    aardvark accepts a single --regions BED, so this intersects the truth BED,
    the region BED (e.g. capture_bed) and the union of region strings (e.g.
    chr20). This approximates run_happy's --false-positives, --target-regions
    and --location. aardvark drops variants that are not fully contained in
    --regions, while hap.py uses overlap, so small boundary differences vs
    hap.py are expected.

    run_aardvark only sends rows with region strings or a region BED here;
    other rows use the truth BED as is.

    An empty intersection fails the task, rather than letting aardvark report
    all-zero metrics (e.g. a `chr20` vs `20` naming mismatch). With the default
    errorStrategy this stops the whole run; use --ignore_errors to keep the
    other rows going.

    Input:
      key: Join key [uid, sample, dataset_name or ""], passed through.
      uid, sample, dataset_name: Used for the output file name.
      truth_bed: Truth confident regions, or a NO_FILE placeholder.
      reference_fai: Reference index, used to convert region strings.
      region_str: Collection of region strings (chr20, chr20:1-1000).
      region_file: Region BED (e.g. capture_bed), or a NO_FILE placeholder.
    Output:
      (key, BED)
  */

  tag { "${output_fname}" }

  label 'sm'

  container 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_0'
  shell = ['/bin/bash', '-euo', 'pipefail']

  publishDir "${params.output_dir}/${uid}", pattern: "*.aardvark.eval_regions.bed*"

  input:
      tuple val(key), \
            val(uid), \
            val(sample), \
            val(dataset_name), \
            path(truth_bed), \
            path(reference_fai), \
            val(region_str), \
            path(region_file)

  output:
      tuple val(key), path("${regions_out}")

  script:
    output_fname = dataset_name ? "${uid}_${sample}_${dataset_name}" : "${uid}_${sample}"
    def has_truth_bed = !truth_bed.getName().startsWith("NO_FILE")
    def has_region_file = !region_file.getName().startsWith("NO_FILE")
    def regions = (region_str ?: []) as List
    regions_out = "${output_fname}.aardvark.eval_regions.bed"
    def beds = []
    if (has_truth_bed) { beds << truth_bed }
    if (has_region_file) { beds << region_file }
    def regions_cmd = ""
    if (regions) {
      def quoted = regions.collect { r -> "'${r}'" }.join(" ")
      regions_cmd = "regions_to_bed.sh ${reference_fai} ${quoted} > regions_str.bed"
      beds << "regions_str.bed"
    }

    """
    ${regions_cmd}
    bedtools sort -i ${beds[0]} | bedtools merge -i stdin > acc.bed
    for bed in ${beds.drop(1).join(" ")}; do
      bedtools intersect -a acc.bed -b "\$bed" | bedtools sort -i stdin | bedtools merge -i stdin > next.bed
      mv next.bed acc.bed
    done
    if [[ ! -s acc.bed ]]; then
      echo "ERROR: aardvark evaluation regions are empty for ${output_fname}." >&2
      echo "  truth_bed: ${has_truth_bed ? truth_bed : 'none'}" >&2
      echo "  region_file: ${has_region_file ? region_file : 'none'}" >&2
      echo "  region strings: ${regions ? regions.join(' ') : 'none'}" >&2
      exit 1
    fi
    mv acc.bed ${regions_out}
    """

  stub:
    output_fname = dataset_name ? "${uid}_${sample}_${dataset_name}" : "${uid}_${sample}"
    regions_out = "${output_fname}.aardvark.eval_regions.bed"
    """
    touch ${regions_out}
    """
}

process aardvark_compare {
  /*
    Runs aardvark compare, restricted to eval_regions unless it is a NO_FILE
    placeholder.
  */

  tag { "${output_fname}" }

  label 'md'

  errorStrategy 'retry'
  maxRetries 2
  container 'quay.io/biocontainers/aardvark:0.10.5--h4349ce8_0'
  shell = ['/bin/bash', '-euo', 'pipefail']

  publishDir "${params.output_dir}/${uid}", pattern: "*aardvark*"

  input:
      tuple val(uid), \
            val(sample), \
            path(input_vcf), \
            path(input_vcf_index), \
            val(dataset_name), \
            path(truth_vcf), \
            path(truth_vcf_index), \
            path(reference), \
            path(reference_fai), \
            path(eval_regions), \
            path(stratification_tsv), \
            path(strat_beds)

  output:
      tuple path("${output_fname}.aardvark.summary.tsv"), \
            path("${output_fname}.aardvark.info.tsv"), emit: summary
      path("${output_fname}.aardvark*")

  script:
    regions_flag = eval_regions.getName().startsWith("NO_FILE") ? "" : "--regions ${eval_regions}"

    if (stratification_tsv.getName().startsWith("NO_FILE") ? "" : stratification_tsv) {
      prepare_strat_cmd = "prepare_stratification.sh \"${stratification_tsv}\" strat_local.tsv"
      strat_flag = "--stratification strat_local.tsv"
    } else {
      prepare_strat_cmd = ""
      strat_flag = ""
    }

    // If dataset_name is specified, use it as part of the output file name.
    output_fname = dataset_name ? "${uid}_${sample}_${dataset_name}" : "${uid}_${sample}"

  """
  ${prepare_strat_cmd}

  mkdir -p aardvark_out
  aardvark compare \\
      --reference ${reference} \\
      --truth-vcf ${truth_vcf} \\
      --query-vcf ${input_vcf} \\
      ${regions_flag} \\
      ${strat_flag} \\
      --compare-label "${output_fname}" \\
      --threads ${task.cpus} \\
      --output-dir aardvark_out

  mv aardvark_out/summary.tsv ${output_fname}.aardvark.summary.tsv

  for f in aardvark_out/*; do
    if [[ -f "\$f" ]]; then
      mv "\$f" "${output_fname}.aardvark.\$(basename "\$f")"
    fi
  done

  echo -e "${uid}\\t${sample}\\t${dataset_name}\\t${output_fname}.aardvark.summary.tsv" > ${output_fname}.aardvark.info.tsv
  """

  stub:
    output_fname = dataset_name ? "${uid}_${sample}_${dataset_name}" : "${uid}_${sample}"
    """
    touch ${output_fname}.aardvark.summary.tsv
    touch ${output_fname}.aardvark.info.tsv
    """

}

workflow run_aardvark {
  /*
    Runs aardvark compare on each row, restricted to its evaluation regions
    (see make_aardvark_regions).

    take:
      aardvark_in: Tuples of (uid, sample, input_vcf, input_vcf_index,
        dataset_name, truth_vcf, truth_vcf_index, truth_bed, reference,
        reference_fai, region_str, region_file, haploid_contigs,
        par_regions_bed, stratification_tsv, strat_beds).
    emit:
      summary: (summary.tsv, info.tsv) per row.
  */

  take:
    aardvark_in

  main:
    // Key rows by (uid, sample, dataset_name): truth_bed differs per dataset
    // when happy_bench_inventory is used.
    keyed = aardvark_in.map { row -> [[row[0], row[1], row[4] ?: ""]] + row }

    // Only rows with region strings or a region BED need make_aardvark_regions.
    // Other rows (e.g. WGS) pass truth_bed (or NO_FILE) straight through.
    rows = keyed.branch { row ->
      restrict: row[11] || has_real_file(row[12])
      as_is: true
    }

    make_aardvark_regions(rows.restrict.map {
      key, uid, sample, _input_vcf, _input_vcf_index,
      dataset_name, _truth_vcf, _truth_vcf_index, truth_bed,
      _reference, reference_fai, region_str, region_file,
      _haploid_contigs, _par_regions_bed, _strat_tsv, _strat_beds ->
      [key, uid, sample, dataset_name, truth_bed, reference_fai, region_str, region_file]
    })

    eval_regions = make_aardvark_regions.out.mix(
      rows.as_is.map { row -> [row[0], row[8]] })

    aardvark_compare(keyed.join(eval_regions).map {
      _key, uid, sample, input_vcf, input_vcf_index,
      dataset_name, truth_vcf, truth_vcf_index, _truth_bed,
      reference, reference_fai, _region_str, _region_file,
      _haploid_contigs, _par_regions_bed, strat_tsv, strat_beds, eval_regions ->
      [uid, sample, input_vcf, input_vcf_index, dataset_name,
       truth_vcf, truth_vcf_index, reference, reference_fai, eval_regions,
       strat_tsv, strat_beds]
    })

  emit:
    summary = aardvark_compare.out.summary
}
