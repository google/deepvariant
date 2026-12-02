# DeepVariant quick start

This is an explanation of how to use DeepVariant. There are two ways to run this
quickstart: a step-by-step process using Docker or Singularity (detailed below),
and a
[streamlined Nextflow pipeline](#running-with-the-deepvariant_nf-nextflow-pipeline)
(`deepvariant_nf`) that automates data staging, variant calling, and evaluation.

## Background

To get started, you'll need the DeepVariant programs (and some packages they
depend on), some test data, and of course a place to run them.

We've provided a Docker image, and some test data in a bucket on Google Cloud
Storage. The instructions below show how to download the data through the
corresponding public URLs from these data.

This setup requires a machine with the AVX instruction set. To see if your
machine meets this requirement, you can check the `/proc/cpuinfo` file, which
lists this information under "flags". If you do not have the necessary
instructions, see the next section for more information on how to build your own
Docker image.

### Use Docker to run DeepVariant in one command.

Starting from the 0.8 release, we introduced one convenient command that will
run through all 3 steps that are required to go from a BAM file to the VCF/gVCF
output files. You can still read about the r0.7 approach in
[Quick Start in r0.7].

If you want to compile the DeepVariant binaries for yourself, we also have a
[Dockerfile] that you can use to build your own Docker image. You can read the
[docker build] documentation on how to build.

## Get Docker image, models, and test data

### Get Docker image

```bash
BIN_VERSION="1.10.0"

sudo apt -y update
sudo apt-get -y install docker.io
sudo docker pull google/deepvariant:"${BIN_VERSION}"
```

### Download test data

Before you start running, you need to have the following input files:

1.  A reference genome in [FASTA] format and its corresponding index file
    (.fai).

1.  An aligned reads file in [BAM] format and its corresponding index file
    (.bai). You get this by aligning the reads from a sequencing instrument,
    using an aligner like [BWA] for example.

We've prepared a small test data bundle for use in this quick start guide that
can be downloaded to your instance from the public URLs.

Download the test bundle:

```bash
INPUT_DIR="${PWD}/quickstart-testdata"
DATA_HTTP_DIR="https://storage.googleapis.com/deepvariant/quickstart-testdata"

mkdir -p ${INPUT_DIR}
wget -P ${INPUT_DIR} "${DATA_HTTP_DIR}"/NA12878_S1.chr20.10_10p1mb.bam
wget -P ${INPUT_DIR} "${DATA_HTTP_DIR}"/NA12878_S1.chr20.10_10p1mb.bam.bai
wget -P ${INPUT_DIR} "${DATA_HTTP_DIR}"/test_nist.b37_chr20_100kbp_at_10mb.bed
wget -P ${INPUT_DIR} "${DATA_HTTP_DIR}"/test_nist.b37_chr20_100kbp_at_10mb.vcf.gz
wget -P ${INPUT_DIR} "${DATA_HTTP_DIR}"/test_nist.b37_chr20_100kbp_at_10mb.vcf.gz.tbi
wget -P ${INPUT_DIR} "${DATA_HTTP_DIR}"/ucsc.hg19.chr20.unittest.fasta
wget -P ${INPUT_DIR} "${DATA_HTTP_DIR}"/ucsc.hg19.chr20.unittest.fasta.fai
wget -P ${INPUT_DIR} "${DATA_HTTP_DIR}"/ucsc.hg19.chr20.unittest.fasta.gz
wget -P ${INPUT_DIR} "${DATA_HTTP_DIR}"/ucsc.hg19.chr20.unittest.fasta.gz.fai
wget -P ${INPUT_DIR} "${DATA_HTTP_DIR}"/ucsc.hg19.chr20.unittest.fasta.gz.gzi
```

This should create a subdirectory in the current directory containing the actual
data files:

```bash
ls -1 ${INPUT_DIR}
```

outputting:

```
NA12878_S1.chr20.10_10p1mb.bam
NA12878_S1.chr20.10_10p1mb.bam.bai
test_nist.b37_chr20_100kbp_at_10mb.bed
test_nist.b37_chr20_100kbp_at_10mb.vcf.gz
test_nist.b37_chr20_100kbp_at_10mb.vcf.gz.tbi
ucsc.hg19.chr20.unittest.fasta
ucsc.hg19.chr20.unittest.fasta.fai
ucsc.hg19.chr20.unittest.fasta.gz
ucsc.hg19.chr20.unittest.fasta.gz.fai
ucsc.hg19.chr20.unittest.fasta.gz.gzi
```

### Model location (optional)

Starting from r0.8, we put the model files inside the released Docker images. So
there is no need to download model files anymore. If you want to find the model
files of all releases, you can find them in our bucket on the Google Cloud
Storage. You can view them in the browser:
https://console.cloud.google.com/storage/browser/deepvariant/models/DeepVariant

## Run DeepVariant with one command

DeepVariant consists of 3 main binaries: `make_examples`, `call_variants`, and
`postprocess_variants`. To make it easier to run, we create one entrypoint that
can be directly run as a docker command. If you want to see the details, you can
read through [run_deepvariant.py].

```bash
OUTPUT_DIR="${PWD}/quickstart-output"
mkdir -p "${OUTPUT_DIR}"
```

You can run everything with the following command:

```bash
sudo docker run \
  -v "${INPUT_DIR}":"/input" \
  -v "${OUTPUT_DIR}":"/output" \
  google/deepvariant:"${BIN_VERSION}" \
  /opt/deepvariant/bin/run_deepvariant \
  --model_type=WGS \
  --vcf_stats_report=true \
  --ref=/input/ucsc.hg19.chr20.unittest.fasta \
  --reads=/input/NA12878_S1.chr20.10_10p1mb.bam \
  --regions "chr20:10,000,000-10,010,000" \
  --output_vcf=/output/output.vcf.gz \
  --output_gvcf=/output/output.g.vcf.gz \
  --intermediate_results_dir /output/intermediate_results_dir \
  --num_shards=1
```

NOTE: If you want to look at all the commands being run, you can add
`--dry_run=true` to the command above, which will print out all the commands but
not execute them.

This will generate 5 files and 1 directory in `${OUTPUT_DIR}`:

```bash
ls -1 ${OUTPUT_DIR}
```

outputting:

```
intermediate_results_dir
output.g.vcf.gz
output.g.vcf.gz.tbi
output.vcf.gz
output.vcf.gz.tbi
output.visual_report.html
```

The directory "intermediate_results_dir" exists because
`--intermediate_results_dir /output/intermediate_results_dir` is specified. This
directory contains the intermediate output of make_examples and call_variants
steps.

For more information about `output.visual_report.html`, see the
[VCF stats report documentation](deepvariant-vcf-stats-report.md).

## Notes on GPU image

If you are using GPUs, you can pull the GPU version, and make sure you run with
`--gpus 1`. `call_variants` is the only step that uses the GPU, and can only use
one at a time. `make_examples` and `postprocess_variants` do not run on GPU.

For an example to install GPU driver and docker, see [install_nvidia_docker.sh].

```bash
sudo docker run --gpus 1 \
  -v "${INPUT_DIR}":"/input" \
  -v "${OUTPUT_DIR}:/output" \
  google/deepvariant:"${BIN_VERSION}-gpu" \
  /opt/deepvariant/bin/run_deepvariant \
  ...
```

## Notes on Singularity

### CPU version

```
# Pull the image.
singularity pull docker://google/deepvariant:"${BIN_VERSION}"

# Run DeepVariant.
singularity run -B /usr/lib/locale/:/usr/lib/locale/ \
  docker://google/deepvariant:"${BIN_VERSION}" \
  /opt/deepvariant/bin/run_deepvariant \
  --model_type=WGS \ **Replace this string with exactly one of the following [WGS,WES,PACBIO,ONT_R104,HYBRID_PACBIO_ILLUMINA]**
  --vcf_stats_report=true \
  --ref="${INPUT_DIR}"/ucsc.hg19.chr20.unittest.fasta \
  --reads="${INPUT_DIR}"/NA12878_S1.chr20.10_10p1mb.bam \
  --regions "chr20:10,000,000-10,010,000" \
  --output_vcf="${OUTPUT_DIR}"/output.vcf.gz \
  --output_gvcf="${OUTPUT_DIR}"/output.g.vcf.gz \
  --intermediate_results_dir "${OUTPUT_DIR}/intermediate_results_dir" \ **Optional.
  --num_shards=1 \ **How many cores the `make_examples` step uses. Change it to the number of CPU cores you have.**
```

### GPU version

```
# Pull the image.
singularity pull docker://google/deepvariant:"${BIN_VERSION}-gpu"

# Run DeepVariant.
# Using "--nv" and "${BIN_VERSION}-gpu" is important.
singularity run --nv -B /usr/lib/locale/:/usr/lib/locale/ \
  docker://google/deepvariant:"${BIN_VERSION}-gpu" \
  /opt/deepvariant/bin/run_deepvariant \
  ...
```

### Addressing compatibility issues

The default behavior of Singularity is to pass all environment variables of the
host system to the container at run time. This can lead to version compatibility
issues with Python and its libraries when running DeepVariant.

If such compatibility issues are encountered, you can try the `--cleanenv` flag.
From the
[docs](https://docs.sylabs.io/guides/3.0/user-guide/environment_and_metadata.html#environment-and-metadata),
this option can be used to remove the host environment and execute a container
with a minimal environment.

```
# Run DeepVariant with "--cleanenv"
singularity run --cleanenv -B /usr/lib/locale/:/usr/lib/locale/ \
  docker://google/deepvariant:"${BIN_VERSION}" \
  /opt/deepvariant/bin/run_deepvariant \
  ...
```

## Evaluating the results

Here we use the `hap.py`
([https://github.com/Illumina/hap.py](https://github.com/Illumina/hap.py))
program from Illumina to evaluate the resulting 10 kilobase vcf file. This
serves as a quick check to ensure the three DeepVariant commands ran correctly.

```bash
sudo docker pull jmcdani20/hap.py:v0.3.12
sudo docker run -it \
  -v "${INPUT_DIR}":"/input" \
  -v "${OUTPUT_DIR}:/output" \
  jmcdani20/hap.py:v0.3.12 /opt/hap.py/bin/hap.py \
  /input/test_nist.b37_chr20_100kbp_at_10mb.vcf.gz \
  /output/output.vcf.gz \
  -f "/input/test_nist.b37_chr20_100kbp_at_10mb.bed" \
  -r "/input/ucsc.hg19.chr20.unittest.fasta" \
  -o "/output/happy.output" \
  --engine=vcfeval \
  --pass-only \
  -l chr20:10000000-10010000
```

You can view the benchmarking summary with:

```bash
cat "${OUTPUT_DIR}/happy.output.summary.csv"
```

## Running with the `deepvariant_nf` nextflow pipeline

You can also run DeepVariant and evaluate the results automatically using our
[deepvariant-nf Nextflow pipeline](https://github.com/google/deepvariant/blob/r1.10/pipelines/deepvariant_nf/README.md).

Running this pipeline requires
[Nextflow](https://docs.seqera.io/nextflow/install). If executing locally,
ensure [Docker](https://docs.docker.com/get-started/get-docker/) is also
installed and running.

Create a sample sheet (`quickstart.yaml`):

```yaml
uid: quickstart-wgs
sample: NA12878
bam: gs://deepvariant/quickstart-testdata/NA12878_S1.chr20.10_10p1mb.bam
model_type: WGS
ref: gs://deepvariant/quickstart-testdata/ucsc.hg19.chr20.unittest.fasta
regions: "chr20:10,000,000-10,010,000"
truth_vcf: gs://deepvariant/quickstart-testdata/test_nist.b37_chr20_100kbp_at_10mb.vcf.gz
truth_bed: gs://deepvariant/quickstart-testdata/test_nist.b37_chr20_100kbp_at_10mb.bed
docker_image: google/deepvariant:1.10.0
```

Run the pipeline locally with Docker (or use `-profile gcs` to run on Google
Cloud Batch):

```bash
NXF_VER=25.04.2 nextflow run pipelines/deepvariant_nf/deepvariant.nf \
  -config pipelines/nextflow.config \
  -profile local \
  --sample_sheet quickstart.yaml \
  --output_dir ./quickstart-nf-output
```

## Results

After the pipeline completes, you can inspect the accuracy summary table in the
output directory.

```bash
cat quickstart-nf-output/happy.summary.md
```

<!-- mdformat: keep-sorted start -->

uid            | sample  | Type  | TRUTH.TOTAL | TRUTH.TP | TRUTH.FN | QUERY.TOTAL | QUERY.FP | Recall | Precision | F1_Score
:------------- | :------ | :---- | ----------: | -------: | -------: | ----------: | -------: | -----: | --------: | -------:
quickstart-wgs | NA12878 | INDEL | 4           | 4        | 0        | 13          | 0        | 1.0    | 1.0       | 1.0
quickstart-wgs | NA12878 | SNP   | 44          | 44       | 0        | 60          | 0        | 1.0    | 1.0       | 1.0

<!-- mdformat: keep-sorted end -->

[BAM]: http://genome.sph.umich.edu/wiki/BAM
[BWA]: https://academic.oup.com/bioinformatics/article/25/14/1754/225615/Fast-and-accurate-short-read-alignment-with
[docker build]: https://docs.docker.com/engine/reference/commandline/build/
[Dockerfile]: https://github.com/google/deepvariant/blob/r1.10/Dockerfile
[FASTA]: https://en.wikipedia.org/wiki/FASTA_format
[Quick Start in r0.7]: https://github.com/google/deepvariant/blob/r0.7/docs/deepvariant-quick-start.md
[run_deepvariant.py]: ../scripts/run_deepvariant.py
[install_nvidia_docker.sh]: ../scripts/install_nvidia_docker.sh
