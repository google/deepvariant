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
    Utilities Module
    ================

    This module contains general utilities.
*/
import groovy.json.JsonOutput
import groovy.yaml.YamlSlurper
import org.yaml.snakeyaml.Yaml
import org.yaml.snakeyaml.DumperOptions
import groovy.transform.Memoized

process save_params {

    executor 'local'

    publishDir "${params.output_dir}", mode: 'copy'

    output:
        path('params.json')

    script:
      "echo '${JsonOutput.prettyPrint(JsonOutput.toJson(params))}' > params.json"
}

process samtools_index {
  /*
    Args:
      input_bam: Path to input bam file.
      index_type: Type of index to create. Must be 'csi' or 'bai'.
      output_path: Directory to publish index file, relative to the output_dir.
                   The same basename will be used.
  */

  container 'quay.io/biocontainers/samtools:1.15.1--h6899075_1'

  publishDir "${params.output_dir}/${output_path}", mode: 'copy'

  input:
      path(input_bam)
      val(index_type)
      val(output_path)

  output:
      path(output_vcf_idx)

  script:
    def index_flag = ""
    if (index_type == 'csi') {
      output_vcf_idx = "${input_bam}.csi"
      index_flag = "-c"
    } else if (index_type == 'bai') {
      output_vcf_idx = "${input_bam}.bai"
      index_flag = "-b"
    } else {
      exit 1, "Unsupported index type: ${index_type}; Must be 'csi' or 'bai'"
    }

  """
  samtools index ${index_flag} -@ ${task.cpus} ${input_bam}
  """

}

process bcftools_index {
  /*
    Args:
      input_bam: Path to input vcf/bcf file.
      index_type: Type of index to create. Must be 'csi' or 'tbi'.
      output_path: Directory to publish index file, relative to the output_dir.
                   The same basename will be used.
  */

  container 'quay.io/biocontainers/bcftools:1.19--h8b25389_0'

  publishDir "${params.output_dir}/${output_path}", mode: 'copy'

  input:
      path(input_vcf)
      val(index_type)
      val(output_path)

  output:
      path(output_vcf_idx)

  script:
    def index_flag = ""
    if (index_type == 'csi') {
      output_vcf_idx = "${input_vcf}.csi"
      index_flag = "--csi"
    } else if (index_type == 'tbi') {
      output_vcf_idx = "${input_vcf}.tbi"
      index_flag = "--tbi"
    } else {
      exit 1, "Unsupported index type: ${index_type}"
    }

  """
  bcftools index ${index_flag} --threads ${task.cpus} ${input_vcf}
  """

}

@Memoized
def resolve_vcf_index(vcf) {
  /*
  Args:
    vcf: Path to vcf file.

  Returns:
    An associated index file.
  */
  // Return null if called with null or empty input.
  if (!vcf) {
    return null
  }

  def idx
  if (file("${vcf}.tbi").exists()) {
      idx = "${vcf}.tbi"
  } else if (file("${vcf}.csi").exists()) {
      idx = "${vcf}.csi"
  } else {
    exit 1, "No index file found for vcf: ${vcf}"
  }
  idx
}



@Memoized
def resolve_bam_index(bam) {
  /*
  Args:
    bam: Path to bam or cram file.

  Returns:
    An associated index file.
  */

  // Return null if called with null input.
  if (bam == null) {
    return null
  }

  def idx

  if (file(bam).getName().startsWith("NO_FILE")) {
    idx = create_placeholder_file("bam_index")
  }
  if (file("${bam}.bai").exists()) {
      idx = "${bam}.bai"
  } else if (bam.endsWith(".bam") && file(bam.replace("bam", "bai")).exists()) {
      idx = bam.replaceAll('\\.bam$', '.bai')
  } else if (file("${bam}.csi").exists()) {
      idx = "${bam}.csi"
  } else if (bam.endsWith(".cram") && file("${bam}.crai").exists()) {
      idx = "${bam}.crai"
  } else {
    if (params.check_for_errors) {
      throw new IllegalArgumentException("No index file found for bam: ${bam}")
    }
  }
  return idx
}

@Memoized
def resolve_fai_index(ref) {
  /*
  Args:
    ref: Path to ref file.

  Returns:
    The fai index file path.
  */
  def fai = file("${ref}.fai")
  if (!fai.exists()) {
    throw new IllegalArgumentException("No .fai index file found for ref: ${ref}")
  }
  return fai.toUriString()
}

@Memoized
def resolve_gzi_index(ref) {
  /*
  Args:
    ref: Path to ref file.

  Returns:
    The gzi index file path if the reference is compressed, otherwise null.
  */
  if (file(ref).getName().endsWith(".gz")) {
    def gzi = file("${ref}.gzi")
    if (!gzi.exists()) {
      throw new IllegalArgumentException("No .gzi index file found for compressed ref: ${ref}")
    }
    return gzi.toUriString()
  }
  return null
}


@Memoized
def resolve_model_files(model_path, ignore_model_example_info_json=false, placeholder_name="model") {
  // Allow for a model to be specified using its checkpoint filename.
  // If revert_to_example_info_json is true, then the example_info.json file will
  // be used instead of the model.example_info.json file.
  //
  // If ignore_model_example_info_json is true, then the model.example_info.json
  // file will not be checked for existence. This is useful for older models.
  if (!model_path) {
    return [create_placeholder_file(placeholder_name)]
  }

  def model_files = [] as List
  def model_file = file(model_path.replaceAll(/\/+$/, ""))
  def parent_dir = ""
  if (model_file.name.endsWith("savedmodel") || model_file.name.endsWith("saved_model.pb")) {
    // Saved Model
    parent_dir = model_file.parent.toUriString()
    model_files.add("${parent_dir}saved_model.pb")
    model_files.add("${parent_dir}variables")
  } else {
    // Checkpoint
    def model_fname = ""
    if (model_file.isDirectory()) {
      // If a directory is specified then we expect a single checkpoint
      model_fname = ""
      parent_dir = model_file.toUriString()
    } else if (model_file.name == "checkpoint") {
      // If the file is named 'checkpoint', then we expect a single checkpoint.
      model_fname = ""
      parent_dir = model_file.parent.toUriString()
    } else {
      // If a prefix is provided, we will use that to glob the appropriate
      // checkpoint.
      model_fname = model_file.name
      parent_dir = model_file.parent.toUriString()
    }

    def data_file_list = file("${parent_dir}/${model_fname}*.data-*")
    def index_file_list = file("${parent_dir}/${model_fname}*.index")

    if (params.check_for_errors) {
      if (data_file_list.size() == 0) {
        throw new Exception("Data file not found for model: ${model_file.toUriString()}")
      }
      if (index_file_list.size() == 0) {
        throw new Exception("Index file not found for model: ${model_file.toUriString()}")
      }
      if (index_file_list.size() > 1) {
        throw new Exception("Multiple index files found for model: ${model_file.toUriString()}. Please specify a more unique model_path.")
      }
    }

    for (def data_file : data_file_list) {
      model_files.add(data_file.toUriString())
    }
    def index_file = index_file_list.size() > 0 ? index_file_list[0] : null
    if (index_file != null) {
      model_files.add(index_file.toUriString())
    }
  }

  // Optional Files:
  def meta_file = file("${parent_dir}/*.meta")
  meta_file = meta_file.size() > 0 ? meta_file[0] : null
  def example_info_json = "${parent_dir}/example_info.json"
  def model_example_info_json = file("${parent_dir}/model.example_info.json")
  if (params.check_for_errors) {
    if (!model_example_info_json.exists() && !ignore_model_example_info_json) {
      throw new Exception("Model example info json file not found: ${model_example_info_json.toUriString()}")
    }
  }

  def optional_files = [model_example_info_json, example_info_json, meta_file]
  for (def optional_file : optional_files) {
    if (optional_file == null) continue
    def current_file = file(optional_file)
    if (current_file.exists()) {
      model_files.add(current_file.toUriString())
    }
  }
  return model_files as List
}

@Memoized
def resolve_small_model_files(small_model_path, placeholder_name="small_model") {
  /*
  Allow a custom small model to be specified.
  */
  if (!small_model_path) {
    return create_placeholder_file(placeholder_name)
  }
  if (params.check_for_errors) {
    if (!file(small_model_path + "/model.keras").exists() && !file(small_model_path + "/fingerprint.pb").exists()) {
      throw new Exception("Small model files not found. Checked for newer setup: model.keras and older setup: fingerprint.pb at '${small_model_path}'")
    }
  }
  return file(small_model_path)
}

@Memoized
def create_placeholder_file(name) {
  /*
  Placeholder files are used to enable optional file inputs.
  Because the location needs to be constant, placeholder files are created
  in the `workDir`.
  */
  def placeholder_path = "${workDir.toUriString()}/placeholder_files/NO_FILE_${name}"
  def placeholder_file = file(placeholder_path)
  if (!placeholder_file.exists()) {
    println("Creating placeholder file: ${placeholder_path}")
    file(placeholder_path).getParent().mkdirs()
    placeholder_file.withWriter { writer ->
        writer.write("")
    }
  }
  placeholder_file
}

@Memoized
def parse_regions(String inputString) {
  /*
  This utility function parses regions into strings and files and returns
  a tuple of [region_str, region_file].

  Regions can be specified as:
  - A single string (e.g. chr1)
  - A space delimited list of chroms/regions (e.g. "chr1 chr2:1-100,000")
  - A path to a bed Files (e.g. "gs://path/to/bed")
  - A mixture of regions and bed files (e.g. "chr1 chr2:chr2:1-100,000 gs://path/to/bed")

  * For convenience, regions can contain commas.
  * Only one bed file can be specified.
  */

  // 1. Split the string by spaces to get all individual tokens.
  // .trim() removes leading/trailing whitespace from each token.
  // .findAll { it } filters out any empty strings that might result from multiple spaces.
  inputString = inputString ?: ""
  def allTokens = inputString.split(' ').collect { it.trim() }.findAll { it }

  // 2. Initialize the two sets
  def regionStr = [] as Set // Will contain both chr:start-end and chrX
  def regionFiles = [] as Set

  // 3. Process and classify each token
  allTokens.each { token ->
      // Check for file paths first
      if (token.startsWith('gs://') || token.endsWith('.bed') || token.endsWith('.bed.gz')) {
          regionFiles.add(file(token))
      } else {
          // Remove commas from region strings.
          def sanitizedRegion = token.replaceAll(',', '')
          regionStr.add(sanitizedRegion)
      }
  }

  if (regionFiles.size() > 1) {
    exit 1, "Only one region bed file is supported."
  }

  if (regionFiles.size() == 0) {
    regionFiles.add(create_placeholder_file("region"))
  }

  return [regionStr, regionFiles]
}


def field_is_set(item, field) {
  /*
  Checks whether a field exists in a row and is not empty.
  */
  item.containsKey(field) && item[field] != "" && item[field] != null
}

def get_field(row, field, value="", placeholder=false) {
  /*
  Returns value if a field is set.
  Args:
    row - The groovy Map (dictionary) to check.
    field - The field to check.
    value - The default value to return if the field is not set.
    placeholder - If true, then a placeholder file will be returned based on the field name.
  Returns:
    The value of the field if it is set, otherwise the value is returned.
  */
  if (field_is_set(row, field)) {
    return row[field]
  } else {
    if (placeholder) {
      return create_placeholder_file(field)
    }
    return value
  }
}

def get_bool_field(row, field, default_val = false) {
  /*
  Returns a boolean field from a row, falling back to default_val if unset or blank.
  */
  def raw = get_field(row, field, default_val)
  def text = raw != null ? raw.toString().trim() : ""
  return !text.isEmpty() ? text.toBoolean() : (default_val?.toString()?.trim() ?: "false").toBoolean()
}


def parse_sample_sheet(sample_sheet,
                       output_dir,
                       uid_filter = "",
                       n_trials = 1,
                       limit = -1,
                       required_fields = [],
                       allowed_fields = [],
                       delim= "\t" ) {
  /*
  This function is used to:
  - intake sample sheets,
  - override values passed in as params,
  - validate required fields are present.
  - (optionally) validate whether a specified field is allowed.
  - (optionally) filter by uids.
  - (optionally) duplicate sample sheet rows for n_trials.
  - (optionally) limit the number of samples to process.

  This function is long, but it standardizes the way sample sheets are
  specified and handled across pipelines. The intention after parsing a sample
  sheet is to use a `.map` function to pick out fields and construct inputs
  for downstream processes.

  Sample sheets can be provided as a YAML or TSV.
  This function will read in the sample sheet, and override it with any
  manually passed arguments (params.<x>). Then it will check that all
  `required_fields` are present.

  Every row of a sample sheet *must* contain a uid column, and that column
  must be unique.

  Optionally, this function can also create n_trials of each sample by setting
  `params.n_trials`.

  Args:
    sample_sheet - The path to the sample sheet (TSV or YAML).
    output_dir - The directory to write the resolved sample sheet to.
    uid_filter - A comma-separated list of UIDs to filter (matches expanded
                 `<uid>_<caller>` UIDs as well as the base `uid` when `callers`
                 is set).
    n_trials - An integer number of trials to duplicate for each sample.
    limit - Maximum number of sample rows to emit (`-1` for no limit).
    required_fields - List of field names that must be present on every row.
    allowed_fields - List of allowed field names (empty list disables check).
    delim - The delimiter to use for TSV sample sheets (default: "\t").

  Returns:
    A Nextflow Channel emitting resolved sample sheet row Maps.
  */

  def GLOBAL_FIELDS = [
    'uid_filter',
    'run_name',
    'sample_sheet',
    'output_dir',
    'n_trials',
    'debug',
    'limit',
    'override_vars',
  ]

  // Read in YAML or TSV sample sheet.
  def sample_sheet_list
  if (sample_sheet == "") {
    throw new IllegalArgumentException("Must specify a sample sheet --sample_sheet.")
  } else if (sample_sheet.endsWith(".yaml")) {
    print("Reading sample sheet as YAML")
    def sample_sheet_in = new YamlSlurper().parse(file(sample_sheet));
    if (sample_sheet_in instanceof Map) {
      sample_sheet_in = [sample_sheet_in]
    }
    sample_sheet_list = Channel.fromList(sample_sheet_in)
  } else {
    print("Reading sample sheet as TSV")
    sample_sheet_list = Channel.fromPath(sample_sheet,
                                          checkIfExists: true)
                                .splitCsv(sep: delim,
                                          header: true)
  }

  // Use a shared set to track which fields have been reported as overridden.
  def reportedOverrides = new HashSet()

  // Apply --limit to the input sample-sheet records before expanding multi-caller
  // rows when --uid_filter is not set, so `--limit=1` on a row with
  // `callers: [deepvariant, clair3]` runs all callers for that 1 sample-sheet
  // record instead of truncating after the first expanded caller. When
  // --uid_filter is set, filter at the record level first (matching either the
  // record's uid or any of its expanded `<uid>_<caller>` UIDs) before `.take(limit)`.
  def init_override_vars = params.override_vars ? params.override_vars.toString().split(",") : []
  def allowed_uids_set = (uid_filter.toString() != "") ? (uid_filter.toString().split(",").collect { it.trim() } as Set) : ([] as Set)
  if (!allowed_uids_set.isEmpty()) {
    sample_sheet_list = sample_sheet_list.filter { row ->
      def row_uid = row.uid?.toString() ?: ""
      if (allowed_uids_set.contains(row_uid)) {
        return true
      }
      return false
    }
  }
  sample_sheet_list = sample_sheet_list.take(limit)

  // Read in Sample Sheet.
  def sample_sheet_0 = sample_sheet_list
                        .filter { if (uid_filter.toString() != "") {
                                      def allowed_uids = uid_filter.toString().split(",").collect { it.trim() }
                                      def matches = allowed_uids.contains(it.uid.toString())
                                      matches
                                  } else { true }
                                }
                        .map { row ->
                          /*
                          Override params from the sample sheet if specified.

                          Values are specified in the following order:
                          - 1. If a field is specified on the command-line, it will be used.
                          - 2. Use value if specified in sample sheet.
                          - 3. Finally, if a default value is specified as param.key=<default> in `.nf` file, use that.

                          Nextflow allows params to be specified using
                          params.value=<default>, and params can be overridden
                          by passing in `--my_value=new_value` to the command-line.
                          However, nextflow does not tell you whether a default
                          value has been changed, which makes it difficult to
                          override defaults. Therefore, we pass in an extra
                          field to indicate which fields are explicitly set
                          so they will be overridden when not set in a sample
                          sheet.

                          If additional global parameters are defined outside
                          the standard set, it is possible they will be added to
                          the sample sheet, but they should not interfere with
                          thedownstream processes since process inputs are
                          defined by picking out specific fields.
                          */
                          def override_vars = params.override_vars.split(",") ?: []
                          for (param in params) {
                            def field = param.key
                            if (GLOBAL_FIELDS.contains(field)) {
                              // Global fields are not added to the sample sheet.
                              continue
                            }
                            if (override_vars.contains(field)) {
                              // This is an override. Log it only once per field.
                              if (!reportedOverrides.contains(field)) {
                                println("\033[1mOverriding field params.${field}=${row[field]} => ${param.value}\033[0m")
                                reportedOverrides.add(field)
                              }
                              row[field] = param.value
                            } else {
                              if (!row.containsKey(field) && param.value) {
                                // Set the default value if it is not specified.
                                row[field] = param.value
                              }
                            }
                          }
                          row
                        }

  // Check for errors in the sample sheet.
  if (params.check_for_errors) {
    // Check if the sample sheet is empty.
    sample_sheet_0.ifEmpty {
      throw new IllegalArgumentException("No rows found. Check your sample sheet and filters.")
    }

    // Validate sample sheet fields by checking required / allowed fields.
    sample_sheet_0.map { row ->
      if (required_fields.size() > 0) {
        for (field in required_fields) {
          if (!row.containsKey(field)) {
            throw new IllegalArgumentException("Field '${field}' is required but is not set.")
          }
        }
      }
      if (allowed_fields.size() > 0) {
        for (field in row.keySet()) {
          if (!allowed_fields.contains(field)) {
            throw new IllegalArgumentException("Field: '${field}' is set but is not an allowed field.")
          }
        }
      }
      if (row.uid.toString().contains("-trial")) {
        throw new IllegalArgumentException("uid column cannot contain the substring '-trial'.")
      }
    }
  }

  // Duplicate sample sheet rows for n trials.
  def sample_sheet_out = sample_sheet_0.map { row ->
      (1..n_trials).toList().collect {
        def rc = row.clone();
        if (it > 1) {
          // Only append after first trial; This way we can leverage caching
          // if we choose to run trials *after* an initial run.
          rc.uid = "${rc.uid}-trial${it}";
        };
        rc }
  }.flatten()

  // Write the sample in YAML format to the output directory (with overrides).
  //def builder = new YamlBuilder()
  println("Writing sample sheet to ${params.output_dir}/sample_sheet.yaml")
  def options = new DumperOptions()
  options.setDefaultFlowStyle(DumperOptions.FlowStyle.BLOCK)
  options.setPrettyFlow(true)
  def yaml = new Yaml(options)
  sample_sheet_out.collect().map { rows -> yaml.dump(rows.collect { new LinkedHashMap(it) }) }
              .collectFile(name: "sample_sheet.yaml",
                           storeDir: output_dir,
                           newLine: true,
                           keepHeader: false,
                           sort: 'index')

  if (params.check_for_errors) {
    // Check UIDs are unique.
    def uids_ch = sample_sheet_out.map { it.uid }
    uids_ch.unique().count().join(uids_ch.count()).ifEmpty {
      throw new IllegalArgumentException("The uid column in your sample sheet must be unique.")
    }
  }

  return sample_sheet_out

}


def parse_happy_bench_inventory(happy_bench_inventory_path) {
  /*
  This function is used to parse the happy_bench_inventory file.
  */
  if (happy_bench_inventory_path == "") {
    throw new IllegalArgumentException("Must specify a happy_bench_inventory file.")
  }
  def happy_bench_inventory_in = new YamlSlurper().parse(file(happy_bench_inventory_path));
  // Nest sample sheet in a list if its a single-record file.
  if (happy_bench_inventory_in instanceof Map) {
    happy_bench_inventory_in = [happy_bench_inventory_in]
  }
  def happy_bench_inventory_list = Channel.fromList(happy_bench_inventory_in)
                                      .map { row ->
                                            [
                                              row.sample,
                                              row.dataset_name,
                                              row.truth_vcf,
                                              resolve_vcf_index(row.truth_vcf),
                                              row.truth_bed
                                            ]
                                          }
  return happy_bench_inventory_list
}


def set_flag(flag, value) {
  if (value) {
    return "--${flag}=\"${value}\""
  } else {
    return ""
  }
}

def split_extra_args_string(raw_str) {
  /*
  Splits a comma- or whitespace-separated CLI arguments string into individual
  raw tokens while preserving commas inside flag values (such as
  `--ctg_name=chr20,chr21` or `--vals=1,2,3`).

  Args:
    raw_str: CLI arguments string.

  Returns:
    List of raw token strings.
  */
  def s = raw_str == null ? "" : raw_str.toString().trim()
  if (!s) {
    return []
  }
  def comma_split_pattern = /,(?=-{0,2}[A-Za-z_][A-Za-z0-9_-]*=|-{1,2}[A-Za-z_][A-Za-z0-9_-]*(?:=|$|,)|(?!(?:chr)?[0-9XYM]+(?:$|,))[A-Za-z_][A-Za-z0-9_-]*(?:$|,))/
  if (s.contains(" ") || s.contains("\t")) {
    return s.split(/\s+/).collectMany { tok ->
      tok.contains(",") ? tok.split(comma_split_pattern).collect { it.trim() }.findAll { it } : [tok]
    }
  }
  if (s.contains(",")) {
    return s.split(comma_split_pattern).collect { it.trim() }.findAll { it }
  }
  return [s]
}

def parse_extra_args_map(raw_args) {
  /*
  Parses extra CLI arguments from a YAML Map, a YAML List of strings or
  single-entry Maps, or a comma-/whitespace-separated string into a LinkedHashMap
  mapping each flag token (e.g. `a`, `-b`, `--c`) to its value (`true` for bare
  boolean flags).

  Args:
    raw_args: Map, Collection, CharSequence, or null.

  Returns:
    LinkedHashMap of flag names to values.
  */
  LinkedHashMap result = [:]
  if (raw_args == null) {
    return result
  }
  if (raw_args instanceof Map) {
    raw_args.each { k, v ->
      def key = k == null ? "" : k.toString().trim()
      if (key) {
        result[key] = v
      }
    }
    return result
  }
  if (raw_args instanceof Collection) {
    for (item in raw_args) {
      if (item instanceof Map || item instanceof Collection) {
        result.putAll(parse_extra_args_map(item))
      } else if (item != null) {
        result.putAll(parse_extra_args_map(item.toString()))
      }
    }
    return result
  }
  for (tok in split_extra_args_string(raw_args)) {
    def eq_idx = tok.indexOf("=")
    if (eq_idx > 0) {
      def k = tok.substring(0, eq_idx).trim()
      def v = tok.substring(eq_idx + 1).trim()
      result[k] = v
    } else {
      result[tok] = true
    }
  }
  return result
}

def parse_extra_args(raw_args) {
  /*
  Normalizes extra CLI arguments from a YAML Map, a YAML List of strings or
  Maps, or a comma-/whitespace-separated string into a list of CLI flag strings.

  Supports:
    1. A YAML Map (e.g. `[a: 1, b: true, "-x": 2]` -> `["--a=1", "--b", "-x=2"]`),
    2. A YAML List of strings or Maps (e.g. `["--longphase_for_phasing", [a: 1]]`),
    3. A comma- or whitespace-separated string (e.g. `"--a=1,-b=2,c=3"` ->
       `["--a=1", "-b=2", "--c=3"]`).

  Args:
    raw_args: Map, Collection, CharSequence, or null.

  Returns:
    List of normalized CLI argument strings.
  */
  def args_map = parse_extra_args_map(raw_args)
  def result = []
  args_map.each { k, v ->
    if (v == null || v == false) {
      return
    }
    def flag = k.startsWith("-") ? k : "--${k}"
    if (v == true) {
      result.add(flag)
    } else {
      result.add("${flag}=${v}")
    }
  }
  return result
}

def get_make_examples_extra_args_flag(model_files, make_examples_extra_args) {
  def files = (model_files instanceof List ? model_files : [model_files]).collect {
    it instanceof CharSequence ? file(it) : it
  }
  def is_custom_model = !files[0].getName().startsWith("NO_FILE")
  def current_make_examples_extra_args = make_examples_extra_args
  if (is_custom_model) {
    // Set shape flags when using a custom model.
    def has_model_example_info = files.any { it.getName() == 'model.example_info.json' }
    def has_example_info = files.any { it.getName() == 'example_info.json' }
    if (!has_model_example_info && has_example_info) {
      // If no model.example_info.json, and an example_info.json file exists,
      // then we can extract the shape flags from it.
      // This is done for backward compatibility with older models.
      current_make_examples_extra_args = "\$(get_shape_flags.sh),${make_examples_extra_args}".strip(",")
    }
  }
  return set_flag("make_examples_extra_args", current_make_examples_extra_args)
}

def is_real_file(input) {
    if (!input) {
      return false
    }
    def f = input instanceof CharSequence ? file(input) : input
    !f.getName().startsWith("NO_FILE")
}

def get_customized_model_config(model_files, subpath = "", flag_name = "customized_model") {
  /*
  Resolves the customized model flag and backward-compatibility setup
  commands for checkpoints or SavedModels.

  Args:
    model_files: List of model files staged into the task workDir.
    subpath: Optional subdirectory where files were staged (e.g. "model_child").
    flag_name: Flag name to use (e.g. "customized_model", "customized_model_child").

  Returns:
    A tuple of [customized_model_flag, model_setup_bash]
  */
  if (!model_files) {
    return ["", ""]
  }
  def files = (model_files instanceof List ? model_files : [model_files]).collect {
    it instanceof CharSequence ? file(it) : it
  }
  if (files.size() == 0 || !is_real_file(files[0])) {
    return ["", ""]
  }

  def prefix_path = subpath ? "${subpath}/" : ""

  if (files[0].name.endsWith("savedmodel") || files[0].name.endsWith("saved_model.pb")) {
    def target = files[0].name.endsWith("saved_model.pb") ? "." : "${prefix_path}${files[0].name}"
    return ["--${flag_name}=${target}", ""]
  }

  def index_file = files.find { it.name.endsWith('.index') }
  def model_prefix = index_file ? index_file.name.replaceAll(/\.index$/, '') : 'model.ckpt'
  def flag = "--${flag_name}=./${prefix_path}${model_prefix}"

  def bash_setup = """
    if [[ ! -f "./${prefix_path}${model_prefix}.data-00000-of-00001" ]]; then
      first_shard=\$(ls ./${prefix_path}${model_prefix}.data-* 2>/dev/null | head -n 1)
      if [[ -n "\$first_shard" ]]; then
        ln -s "\$first_shard" "./${prefix_path}${model_prefix}.data-00000-of-00001"
      fi
    fi
  """.stripIndent().trim()

  return [flag, bash_setup]
}

def get_customized_model_flag(model_files, subpath = "", flag_name = "customized_model") {
  get_customized_model_config(model_files, subpath, flag_name)[0]
}

process intersect_regions {
  tag { "${intersect_key}" }
  label 'sm'
  container 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_0'
  shell = ['/bin/bash', '-euo', 'pipefail']

  input:
    tuple val(intersect_key), path(target_bed), val(regions_str), path(ref_fai)

  output:
    tuple val(intersect_key), path("${output_bed}")

  script:
    output_bed = "intersected_regions_${intersect_key}.bed"
    """
    # 1. Clean target BED (stripping header/track lines).
    zcat -f "${target_bed}" | \\
      awk 'NF >= 3 && \$1 !~ /^(#|track|browser)/ && \$2 ~ /^[0-9]+\$/ && \$3 ~ /^[0-9]+\$/ { print \$1, \$2, \$3 }' OFS='\\t' > clean_target.bed

    # 2. Convert contig/interval tokens to BED intervals using ref_fai.
    : > filter.bed
    for token in ${regions_str}; do
      token=\$(echo "\${token}" | tr -d ',')
      if [[ "\${token}" =~ ^([^:]+):([0-9]+)-([0-9]+)\$ ]]; then
        chrom="\${BASH_REMATCH[1]}"
        start="\${BASH_REMATCH[2]}"
        end="\${BASH_REMATCH[3]}"
        bed_start=\$(( start > 0 ? start - 1 : 0 ))
        echo -e "\${chrom}\\t\${bed_start}\\t\${end}" >> filter.bed
      elif [[ "\${token}" =~ ^([^:]+):([0-9]+)\$ ]]; then
        chrom="\${BASH_REMATCH[1]}"
        pos="\${BASH_REMATCH[2]}"
        bed_start=\$(( pos > 0 ? pos - 1 : 0 ))
        echo -e "\${chrom}\\t\${bed_start}\\t\${pos}" >> filter.bed
      else
        line=\$(awk -v c="\${token}" -v OFS='\\t' '\$1 == c { print \$1, 0, \$2 }' "${ref_fai}")
        if [[ -z "\${line}" ]]; then
          echo "ERROR: Region contig '\${token}' not found in ${ref_fai}" >&2
          exit 1
        fi
        echo "\${line}" >> filter.bed
      fi
    done

    # 3. Intersect, sort, and merge.
    bedtools intersect -a clean_target.bed -b filter.bed | \\
      bedtools sort -i stdin | \\
      bedtools merge -i stdin > "${output_bed}"

    if [[ ! -s "${output_bed}" ]]; then
      echo "ERROR: Intersection of ${target_bed} and regions '${regions_str}' is empty." >&2
      exit 1
    fi
    """

  stub:
    output_bed = "intersected_regions_${intersect_key}.bed"
    """
    echo -e "chr20\\t0\\t1000" > "${output_bed}"
    """
}

workflow prepare_regions {
  take:
    sample_sheet

  main:
    parsed = sample_sheet.map { row ->
      def has_capture = field_is_set(row, 'capture_bed')
      def (regions_str, regions_files) = parse_regions(get_field(row, 'regions'))
      def has_regions_bed = is_real_file(regions_files[0])
      if (has_capture && has_regions_bed) {
        exit 1, "[${row.uid}] Cannot specify both 'capture_bed' and a BED file in 'regions'."
      }
      def target_bed = has_capture ? file(row.capture_bed) : (has_regions_bed ? regions_files[0] : null)
      [row, regions_str, target_bed]
    }.branch { row, regions_str, target_bed ->
      needs_intersect: target_bed != null && regions_str
      no_intersect: true
    }

    no_intersect_regions = parsed.no_intersect.map { row, regions_str, target_bed ->
      [row.uid, regions_str, [target_bed ?: create_placeholder_file("region")] as Set]
    }

    intersect_rows = parsed.needs_intersect.map { row, regions_str, target_bed ->
      def ref_fai = file("${row.ref}.fai")
      def raw_key = "${target_bed.toUriString()}|${regions_str.join(' ')}|${ref_fai.toUriString()}"
      def intersect_key = java.security.MessageDigest.getInstance("MD5")
                            .digest(raw_key.bytes)
                            .encodeHex()
                            .toString()
                            .take(8)
      [intersect_key, row.uid, target_bed, regions_str.join(" "), ref_fai]
    }

    intersect_regions_in = intersect_rows
      .map { intersect_key, uid, target_bed, regions_str_joined, ref_fai ->
        [intersect_key, target_bed, regions_str_joined, ref_fai]
      }
      .unique { it[0] }

    intersect_regions(intersect_regions_in)

    intersected_out = intersect_rows
      .map { intersect_key, uid, target_bed, regions_str_joined, ref_fai ->
        [intersect_key, uid]
      }
      .combine(intersect_regions.out, by: 0)
      .map { intersect_key, uid, bed ->
        [uid, [] as Set, [bed] as Set]
      }

    regions_out = no_intersect_regions.mix(intersected_out)

  emit:
    regions_in = regions_out
}
