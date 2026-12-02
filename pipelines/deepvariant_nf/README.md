
# DeepVariant Nextflow Pipeline

This directory contains the Nextflow pipeline for running DeepVariant. It allows
you to run DeepVariant in a highly scalable and reproducible manner, supporting
both local execution and parallelization.

## Prerequisites

To run this pipeline, you need:

1.  **Nextflow** (version 23.04 or later recommended):
    [Installation instructions](https://www.nextflow.io/docs/latest/getstarted.html#installation)
2.  **Docker**: [Installation instructions](https://docs.docker.com/get-docker/)
3.  **Java** (version 11 or 17, required by Nextflow).

## Directory Structure

*   `deepvariant.nf`: The main Nextflow pipeline script.
*   `nextflow.config`: Configuration file with default settings (Docker enabled,
    local executor).
*   `modules/`: Pipeline-specific submodules.
*   `case_studies/`: Curated sample sheets for standard benchmark case studies
    and quickstart tests.
    *   `deepvariant/`: Linear reference DeepVariant benchmarks.
        *   `hg003_v421/`: HG003 sample evaluated against GIAB v4.2.1 truth set
            (per-platform YAMLs and `all.yaml`).
        *   `hg002_t2t/`: HG002 sample evaluated against GIAB v5.0q T2T truth
            set (per-platform YAMLs and `all.yaml`).
    *   `pangenome/`: Pangenome-aware DeepVariant benchmarks.
        *   `hg003_v421/`: HG003 sample evaluated against GIAB v4.2.1 truth set.
        *   `hg002_t2t/`: HG002 sample evaluated against GIAB v5.0q T2T truth
            set.
    *   `quickstart/`: Fast chr20 test configurations
        (`quickstart_deepvariant.yaml`,
        `quickstart_pangenome.yaml`).

## Quick Start (Local Run)

1.  **Prepare your input data**: You need a reference genome (FASTA), a BAM/CRAM
    file with aligned reads, and optionally truth VCF/BED files for evaluation.
2.  **Create a sample sheet**: A sample sheet is a YAML file that specifies one
    or more analysis runs. See
    [Sample Sheet Specification](#sample-sheet-specification) below for all
    supported fields and multi-run configurations. Example `sample_sheet.yaml`:

    ```yaml
    uid: sample-wgs
    sample: HG003
    bam: /path/to/HG003.bam
    model_type: WGS
    ref: /path/to/GRCh38.fa
    # Optional for evaluation
    truth_vcf: /path/to/truth.vcf.gz
    truth_bed: /path/to/truth.bed
    docker_image: google/deepvariant:1.10.0
    ```

3.  **Run the pipeline**:

    ```bash
    NXF_VER=25.04.2 nextflow run pipelines/deepvariant_nf/deepvariant.nf \
      -config pipelines/nextflow.config \
      --sample_sheet sample_sheet.yaml \
      --output_dir output_dir
    ```

## Sample Sheet Specification

A **sample sheet** is a YAML file that specifies one or more analysis runs. It
defines the input data, reference genome, model configuration, and optional
evaluation parameters for each run.

(In contrast, a **case study** refers to a well-defined run used specifically
for benchmarking model accuracy and runtime. Case studies are authored as
curated sample sheets—used internally by our team for benchmarking, and
distributed publicly in `case_studies/` for others to reproduce release
benchmarks.)

### Specifying Multiple Runs (`---`)

A single sample sheet YAML file can define multiple analysis runs by separating
them with `---` (the standard YAML document separator). Each document represents
an independent analysis run executed by the pipeline.

Every run **must** have a unique `uid` (e.g. `wgs`, `exome`, `pacbio`). The
pipeline uses the `uid` to namespace output directories, logs, and report
summaries (e.g., `output/<uid>/`).

Example multi-run sample sheet (`sample_sheet.yaml`):

```yaml
uid: hg003-wgs
sample: HG003
bam: gs://deepvariant/case-study-testdata/HG003.novaseq.pcr-free.35x.dedup.grch38_no_alt.bam
model_type: WGS
ref: gs://deepvariant/case-study-testdata/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
docker_image: google/deepvariant:1.10.0
truth_vcf: gs://deepvariant/case-study-testdata/HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
truth_bed: gs://deepvariant/case-study-testdata/HG003_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed
haploid_contigs: chrX,chrY
par_regions_bed: gs://deepvariant/case-study-testdata/GRCh38_PAR.bed
---
uid: hg003-wes
sample: HG003
bam: gs://deepvariant/exome-case-study-testdata/HG003.novaseq.wes_idt.100x.dedup.bam
model_type: WES
ref: gs://deepvariant/case-study-testdata/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
capture_bed: gs://deepvariant/exome-case-study-testdata/idt_capture_novogene.grch38.bed
docker_image: google/deepvariant:1.10.0
truth_vcf: gs://deepvariant/case-study-testdata/HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
truth_bed: gs://deepvariant/case-study-testdata/HG003_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed
```

### Filtering Runs (`--uid_filter`)

When running a sample sheet that contains multiple runs, you can run a subset of
them by passing `--uid_filter` with a comma-separated list of `uid`s:

```bash
NXF_VER=25.04.2 nextflow run pipelines/deepvariant_nf/deepvariant.nf \
  -config pipelines/nextflow.config \
  --sample_sheet pipelines/deepvariant_nf/case_studies_public/deepvariant/hg003_v421/all.yaml \
  --uid_filter wgs,exome \
  --output_dir output_filtered
```

### Supported YAML Fields

<!-- mdformat: keep-sorted start -->

#### Required Fields

Field          | Description
:------------- | :----------
`uid`          | **Required**. A unique identifier for the analysis run (e.g. `wgs`, `pacbio`).
`sample`       | **Required**. Sample name (e.g. `HG003`), used in output file names.
`bam`          | **Required**. Path to the input BAM or CRAM file (local path or `gs://` URI). An accompanying `.bai` or `.crai` index file must exist alongside or in the same directory.
`ref`          | **Required**. Path to the reference genome FASTA file (`.fa` or `.fna`, local or `gs://`). An accompanying `.fai` index must be present.
`docker_image` | **Required**. Docker container image to use for DeepVariant (e.g., `google/deepvariant:1.10.0`).

#### Model and Sequencing Options

Field                       | Description
:-------------------------- | :----------
`model_type`                | Model preset string: `WGS`, `WES`, `PACBIO`, `ONT_R104` (linear DeepVariant), `ONT` (pangenome-aware DeepVariant), or `HYBRID_PACBIO_ILLUMINA`.
`model`                     | Path to a custom model checkpoint directory or file prefix (e.g., `gs://path/to/model.ckpt`). Defaults to the model included in the Docker image.
`small_model`               | Path to a custom small model checkpoint directory or prefix.
`disable_small_model`       | Set to `true` to disable small model inference in `make_examples` (default: `false`).
`ignore_model_example_info` | Set to `true` to ignore a missing `model.example_info.json` (needed for checkpoints from version <= 1.9).

#### Genomic Regions and Sex Contigs

Field             | Description
:---------------- | :----------
`regions`         | Space-delimited list of regions (e.g., `chr20` or `"chr20:10,000,000-11,000,000"`) or path to a BED file. Treated as synonymous with `capture_bed` if a BED file is provided. If both a BED file in `regions` and `capture_bed` are specified, an error is thrown.
`capture_bed`     | Path to a target capture BED file (commonly used for WES). When string `regions` (e.g. `chr20:1-10000`) are also specified, the intersection of the two is computed and used for calling and for hap.py evaluation. Supplying two BED files (`capture_bed` and a BED in `regions`) will throw an error.
`haploid_contigs` | Comma-separated list of contigs to treat as haploid (e.g., `'chrX,chrY'`). Heterozygous variants on these contigs are re-genotyped to most likely homozygous alt or ref.
`par_regions_bed` | Path to a pseudoautosomal region (PAR) BED file excluded from haploid treatment.

#### Evaluation and Benchmarking

Field              | Description
:----------------- | :----------
`truth_vcf`        | Path to benchmark truth VCF (`.vcf.gz`) for evaluation with hap.py.
`truth_bed`        | Path to benchmark confident regions BED (`.bed`) for evaluation with hap.py.
`run_happy`        | Set to `false` to disable hap.py benchmarking even when truth files are provided (default: `true`).
`preprocess_truth` | Set to `true` to pass `--preprocess-truth` to hap.py (default: `false`).

#### Pangenome-Aware Options

Field             | Description
:---------------- | :----------
`pangenome_graph` | Path to a `.gbz` or `.gbz.db` pangenome graph. When specified, runs pangenome-aware DeepVariant.

#### Advanced Stage Arguments

Field                             | Description
:-------------------------------- | :----------
`make_examples_args`              | Nested YAML map of arbitrary flags passed directly to `make_examples` (e.g., `min_mapping_quality: 0`, `normalize_reads: true`).
`make_examples_extra_args`        | Additional CLI arguments string passed directly to `make_examples`.
`call_variants_extra_args`        | Additional CLI arguments string passed directly to `call_variants`.
`postprocess_variants_extra_args` | Additional CLI arguments string passed directly to `postprocess_variants`.
`extra_args`                      | Additional CLI arguments string passed directly to `run_deepvariant`.
`keep_intermediate_results`       | Set to `true` to keep intermediate TFRecord and temporary files (default: `false`).

<!-- mdformat: keep-sorted end -->

## Parallel Execution

DeepVariant can be computationally intensive. This pipeline supports
parallelizing the `make_examples` step by splitting the genome into chunks and
running them concurrently.

To enable parallel execution, use the `--num_instances` parameter:

```bash
NXF_VER=25.04.2 nextflow run pipelines/deepvariant_nf/deepvariant.nf \
  -config pipelines/nextflow.config \
  --sample_sheet sample_sheet.yaml \
  --num_instances 4 \
  --output_dir output_dir_parallel
```

This will split the work for each uid into 4 parallel instances, significantly
reducing runtime if your machine has sufficient CPU and memory.

## Configuring Nextflow (`nextflow.config`)

Nextflow uses config files to control execution behavior, compute allocations,
and other aspects of pipeline runs. We distribute an example `nextflow.config`
with the pipeline. Config files can contain 'profiles' which allow for
environment-specific settings (e.g. you can run pipelines locally or in a cloud
environment).

See the
[Nextflow config documentation](https://www.nextflow.io/docs/latest/config.html)
for full details.

### Execution Profiles

Nextflow configuration profiles specify environment-specific settings. You
select a profile at runtime using the `-profile` command-line option:

```bash
NXF_VER=25.04.2 nextflow run pipelines/deepvariant_nf/deepvariant.nf \
  -config pipelines/nextflow.config \
  -profile <profile_name> \
  --sample_sheet <sample_sheet.yaml> \
  --output_dir <output_dir>
```

We provide two built-in profiles in `pipelines/nextflow.config`, but you can
also define your own.

#### 1. `local` Profile (Default)

The `local` profile runs all pipeline tasks directly on the host machine using
the local executor (`executor = 'local'`) and Docker. This can be very helpful
for debugging purposes.

#### 2. `gcs` Profile (Google Cloud Batch)

The `gcs` profile will run pipelines on the Google Cloud Batch executor
(`executor = 'google-batch'`).

### Process Resource Labels

Pipeline processes do not hardcode fixed CPU or memory numbers. Instead, we use
T-shirt size 'labels' to specify resource requirements for each Nextflow process
(e.g., `label 'md'`). This design allows you to tune resource requirements based
on where you run the pipeline.

<!-- mdformat: keep-sorted start -->

Label | Purpose / Example Stages                                      | `local` Allocation | `gcs` Machine Type | `gcs` CPUs / RAM
:---- | :------------------------------------------------------------ | :----------------- | :----------------- | :---------------
`xs`  | Utility tasks, index generation, simple file manipulation     | 1 CPU, 4 GB        | `e2-standard-2`    | 2 CPUs, 8 GB
`sm`  | Light processing, small data filtering                        | 2 CPUs, 8 GB       | `e2-standard-8`    | 8 CPUs, 32 GB
`md`  | VCF merging, hap.py benchmarking, postprocessing              | 4 CPUs, 16 GB      | `e2-standard-16`   | 16 CPUs, 64 GB
`lg`  | Medium-scale `make_examples`, intermediate calling            | 8 CPUs, 32 GB      | `e2-standard-32`   | 32 CPUs, 128 GB
`xl`  | Whole-genome `make_examples`, high-throughput sharded calling | 16 CPUs, 64 GB     | `n2-standard-96`   | 96 CPUs, 384 GB
`xxl` | Heavy whole-genome runs, high-coverage BAMs                   | 16 CPUs, 64 GB     | `n2-standard-96`   | 96 CPUs, 384 GB

<!-- mdformat: keep-sorted end -->

> [!NOTE] On the `local` profile, all allocations listed above represent upper
> limits; they are automatically capped by `resourceLimits` if the host machine
> has fewer cores or less RAM. On `gcs`, `task.cpus` is passed directly to CLI
> tools (such as `--num_shards ${task.cpus}`) to maximize hardware utilization
> on each node.

### Configuring Google Cloud Batch (`gcs` profile)

Before running with `-profile gcs`, you must configure your Google Cloud project
settings. To do this, you will need to edit `pipelines/nextflow.config`.

```groovy
profiles {
    gcs {
        workDir = 'gs://my-genomics-bucket/nextflow-work'

        google {
            project  = 'my-gcp-project-id'
            location = 'us-central1'

            batch {
                serviceAccountEmail = 'nextflow-batch-runner@my-gcp-project-id.iam.gserviceaccount.com'
                installGpuDrivers   = true
            }
        }
    }
}
```

Required GCP Settings:

1.  **`workDir`**: A GCS bucket path accessible by your user account and the
    Batch service account.
2.  **`google.project`**: Your Google Cloud project ID.
3.  **`google.location`**: The GCP region where Batch jobs will run (e.g.,
    `us-central1`, `us-east4`).
4.  **`google.batch.serviceAccountEmail`**: A service account with permissions:
    *   `roles/batch.agentReporter`
    *   `roles/storage.objectAdmin`
    *   `roles/logging.logWriter`

### Container Configuration (Docker)

Docker container execution is enabled globally in `nextflow.config`:

```groovy
docker {
    enabled      = true
    fixOwnership = true
    runOptions   = '-u $(id -u):$(id -g)'
}
```

*   `fixOwnership = true`: Automatically restores file ownership of container
    outputs to the host user rather than `root`.
*   `runOptions = '-u $(id -u):$(id -g)'`: Runs the container with your current
    UID and GID so that outputs written to host-mounted directories are directly
    editable.

### Execution Metrics and Reports

Pipeline runs automatically generate execution metrics and summary reports in
the current working directory:

*   `pipeline_report.html`: HTML execution report summarizing task runtimes,
    resource usage, and exit statuses.
*   `pipeline_timeline.html`: Interactive timeline graph visualizing process
    concurrency and execution phases.
*   `pipeline_trace.txt`: Tab-delimited trace file containing detailed execution
    statistics (realtime, %CPU, peak RSS, peak VMem, I/O read/write).

## Running Case Studies

A **case study** is a well-defined analysis run used for benchmarking model
accuracy and runtime. We provide pre-configured sample sheets in `case_studies/`
that reference public datasets hosted on Google Cloud Storage. These case
studies are used by our team for benchmarking, and distributed publicly for
others to test their installation or reproduce release benchmarks.

Note: Running these requires internet access and the ability of Docker to access
public GCS buckets.

Example running the WGS Illumina case study (HG003, v4.2.1 truth):

```bash
NXF_VER=25.04.2 nextflow run pipelines/deepvariant_nf/deepvariant.nf \
  -config pipelines/nextflow.config \
  --sample_sheet pipelines/deepvariant_nf/case_studies_public/deepvariant/hg003_v421/wgs_illumina.yaml \
  --output_dir output_wgs_test
```

Example running quickstart smoke tests on chr20:

```bash
NXF_VER=25.04.2 nextflow run pipelines/deepvariant_nf/deepvariant.nf \
  -config pipelines/nextflow.config \
  --sample_sheet pipelines/deepvariant_nf/case_studies_public/quickstart/quickstart_deepvariant.yaml \
  --output_dir output_quickstart_test
```

## Pipeline Outputs

The pipeline organizes all results within the specified `--output_dir`. Outputs
include primary variant calls, quality control reports, per-stage runtime logs,
and aggregated benchmarking metrics across all runs in the sample sheet.

### Directory Structure Overview

```
<output_dir>/
├── <uid>/                                          # Per-run directory (namespaced by `uid`)
│   ├── <uid>_<sample>.deepvariant.vcf.gz           # Final variant calls (VCF)
│   ├── <uid>_<sample>.deepvariant.vcf.gz.tbi       # VCF tabix index
│   ├── <uid>_<sample>.deepvariant.g.vcf.gz         # Genomic VCF (gVCF)
│   ├── <uid>_<sample>.deepvariant.g.vcf.gz.tbi     # gVCF tabix index
│   ├── <uid>_<sample>.deepvariant.visual_report.html # Interactive HTML QC report
│   ├── <uid>_<sample>.runtimes.tsv                 # Per-stage execution times for this run
│   ├── <uid>_<sample>.md5sum.txt                   # VCF determinism MD5 checksum
│   ├── deepvariant.log                             # Runner orchestration log
│   ├── make_examples.log                           # Candidate generation log
│   ├── call_variants.log                           # Model inference log
│   ├── postprocess_variants.log                    # Variant postprocessing log
│   ├── vcf_stats_report.log                        # VCF statistics calculation log
│   │
│   # Present when truth evaluation (hap.py) is enabled:
│   ├── <uid>_<sample>.happy.summary.csv            # Benchmarking metrics (Recall, Precision, F1)
│   ├── <uid>_<sample>.happy.extended.csv           # Detailed variant stratifications
│   ├── <uid>_<sample>.happy.vcf.gz                 # Annotated evaluation VCF (TP, FP, FN tags)
│   ├── <uid>_<sample>.happy.vcf.gz.tbi
│   ├── <uid>_<sample>.happy.roc.all.csv.gz         # hap.py ROC / precision-recall tables ranked by --happy_roc (QUAL)
│   ├── <uid>_<sample>.happy.roc.Locations.{SNP,INDEL}[.PASS].csv.gz
│   ├── <uid>_<sample>.happy.metrics.json.gz        # All hap.py metrics (machine-readable)
│   └── <uid>_<sample>.happy.runinfo.json           # hap.py version and command line
│
# Root of <output_dir> (Aggregated across all runs in the sample sheet):
├── runtimes.md / runtimes.tsv                      # Aggregated per-stage and total runtime tables
├── md5sums.md / md5sums.tsv                        # Cross-run MD5 checksums for verification
├── happy.summary.md / happy.summary.tsv            # Cross-run benchmarking summary comparison table
├── happy.error_counts.md / happy.error_counts.tsv  # Breakdown of false positives and false negatives
├── happy.extended.tsv                              # Aggregated extended stratification table
└── multiqc_report.html                             # MultiQC report aggregating hap.py statistics
```

### Primary Variant Calling Outputs

Each run defined in the sample sheet publishes its outputs into a dedicated
subdirectory named after its `uid` (`<output_dir>/<uid>/`):

*   **`<uid>_<sample>.deepvariant.vcf.gz`**: The primary VCF file containing all
    called and filtered variant sites, compressed with BGZF and indexed with
    Tabix (`.tbi`).
*   **`<uid>_<sample>.deepvariant.g.vcf.gz`**: Genomic VCF (gVCF) containing
    record blocks for all genomic positions, including non-variant sites with
    reference genotype likelihoods for joint genotyping.
*   **`<uid>_<sample>.deepvariant.visual_report.html`**: A standalone,
    interactive HTML report summarizing variant counts, variant types, Ti/Tv
    ratios, indel length distributions, and quality metrics calculated by
    `vcf_stats_report`.
*   **Execution Logs**: Detailed logs for each phase (`make_examples.log`,
    `call_variants.log`, `postprocess_variants.log`, `vcf_stats_report.log`,
    `deepvariant.log`) allowing granular inspection and debugging.

### Benchmarking Outputs (`hap.py`)

When `truth_vcf` and `truth_bed` are provided in the sample sheet (and
`run_happy` is not disabled), the pipeline automatically benchmarks called
variants using `hap.py`:

*   **`<uid>_<sample>.happy.summary.csv`**: Standard GIAB benchmark summary
    reporting SNP and INDEL Recall, Precision, and F1-score for all and PASS
    variants.
*   **`<uid>_<sample>.happy.extended.csv`**: Extended stratifications by variant
    size, context, and genomic feature.
*   **`<uid>_<sample>.happy.vcf.gz`**: Annotated evaluation VCF with site-level
    truth classifications (`TP`, `FP`, `FN`, `UNK`).
*   **`<uid>_<sample>.happy.roc.*.csv.gz`**: hap.py ROC / precision-recall
    tables (`roc.all`, and `roc.Locations.{SNP,INDEL}` for all and `PASS`
    records), ranked by the feature given with `--happy_roc` (default `QUAL`;
    pass `--happy_roc ""` to disable ROC output).
*   **`<uid>_<sample>.happy.metrics.json.gz`** / **`.happy.runinfo.json`**: all
    hap.py metrics in machine-readable form and the hap.py version / command
    line.

### Aggregated Multi-Run Reports

When processing multi-sample or multi-model sample sheets, the pipeline's
`aggregate` and `multiqc` processes combine individual results at the root of
`--output_dir`:

*   **`happy.summary.md` / `.tsv`**: Combined accuracy table comparing all runs
    side-by-side.
*   **`happy.error_counts.md` / `.tsv`**: Combined breakdown of classification
    errors across runs.
*   **`runtimes.md` / `.tsv`**: Summary table detailing mean and per-stage
    runtimes (`make_examples`, `call_variants`, `postprocess_variants`,
    `vcf_stats`) and total execution duration.
*   **`md5sums.md` / `.tsv`**: Checksums of output VCFs to verify bit-for-bit
    reproducibility across runs.
*   **`multiqc_report.html`**: An interactive MultiQC dashboard compiling
    quality control and benchmarking statistics across all evaluated samples.
