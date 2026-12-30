# PacBio HiFi variant calling pipeline

![Nextflow](https://img.shields.io/badge/Nextflow-DSL2-24B064?logo=nextflow&logoColor=white)
![Sequencing](https://img.shields.io/badge/Sequencing-PacBio%20HiFi-305A91)
![References](https://img.shields.io/badge/Reference-Linear%20%7C%20Pangenome-596579)
![Status](https://img.shields.io/badge/Status-In%20development-E6A23C)

A modular Nextflow pipeline for analysing PacBio HiFi sequencing data against linear and pangenomic references. It integrates complementary methods for variant detection, haplotype phasing, annotation and quality control.

The two workflows are selected using `--linear` and are executed independently. Each caller retains its own VCF output rather than contributing to a merged consensus callset.

![Pipeline workflow](./assets/workflow.svg)

## Workflows

| Analysis | Linear reference | Pangenome |
| --- | --- | --- |
| Alignment | PBMM2 | VG Giraffe |
| Small variants | DeepVariant | VG Call |
| Structural variants | PBSV | VG Call |
| Tandem repeats | TRGT | — |
| Mobile-element insertions | sTELLeR | — |
| Highly homologous loci | Paraphase | — |
| Haplotype phasing | HiPhase | — |
| Repeat-locus annotation | TRANNOTATE (STRchive) | — |
| Functional and clinical annotation | VEP + ClinVar | VEP + ClinVar |
| Quality control | Samtools, Mosdepth, Bcftools and MultiQC | — |

The pangenome workflow uses VG Giraffe, Augment, Pack and Call to align reads, incorporate supported sequence variation into the graph and genotype variants. Annotation is optional and requires compatible reference coordinates.

## Installation

### Requirements

- Linux, [Nextflow](https://www.nextflow.io/) >= 26.04.6 and a compatible Java runtime (Java 17 or newer).
- [Conda](https://docs.conda.io/) or Miniforge, available on `PATH`.
- Docker, or another supported container engine, when DeepVariant is enabled.
- Git and Bash, with internet access for the initial download of the pipeline and software dependencies.
- Sufficient CPU, RAM and disk space for the dataset and selected analyses.

Nextflow creates the Conda environments specified by each module. DeepVariant uses a container instead. The benchmark preparation script has its own environment, independent of the pipeline environments.

### Running from GitHub

The pipeline can be downloaded and executed without cloning the repository:

```bash
nextflow pull mario-alaber/pacbio-hifi-pipeline
```

Run commands from a writable analysis directory. Input data, work files and results can be stored separately from the source code. Repeat `nextflow pull` to update the cached pipeline.

### Cloning the repository

For development or local changes:

```bash
git clone --recurse-submodules https://github.com/mario-alaber/pacbio-hifi-pipeline.git
cd pacbio-hifi-pipeline
```

For an existing checkout, initialise the sTELLeR submodule with:

```bash
git submodule update --init --recursive
```

The sTELLeR source is required only when that analysis is enabled. For remote runs, submodule retrieval is configured in [`nextflow.config`](nextflow.config).

## Benchmark: step-by-step guide

The benchmark profiles use HG002 PacBio HiFi whole-genome reads, GRCh38 and, for the pangenome workflow, the HPRC v1.1 minigraph-cactus graph. GIAB v5.0q truth sets and confidence regions are prepared for subsequent evaluation.

The following commands can be copied directly into a Bash terminal. No repository clone or manual editing of file paths is required. Run all steps from the same directory.

### 1. Check requirements

| Profile | Enabled analyses | CPUs | Configured RAM | Suggested node RAM |
| --- | --- | ---: | ---: | ---: |
| `benchmark_linear` | PBMM2, TRGT, DeepVariant, PBSV, HiPhase and QC | 16 | 60 GB | At least 64 GB |
| `benchmark_pangenome` | Giraffe, Augment, Pack and Call | 16 | 240 GB | At least 256 GB |

These are local-executor resource budgets, not experimentally established minimum requirements. Graph preparation also requires substantial memory. Make sure that the filesystem used below has enough free space for whole-genome reads, graph indexes, intermediate files and results. The linear profile enables Docker automatically; Docker must be installed and accessible to your user.

If Nextflow is not already installed, install it in a dedicated Conda environment:

```bash
conda create -y -n nextflow -c conda-forge -c bioconda 'nextflow>=26.04.6'
conda activate nextflow
```

### 2. Set up the benchmark directory

From a writable directory on a filesystem with sufficient free space:

```bash
mkdir -p pacbio-benchmark
cd pacbio-benchmark
wget -O benchmark_environment.yml https://raw.githubusercontent.com/mario-alaber/pacbio-hifi-pipeline/main/benchmark_environment.yml
wget -O download_benchmark.sh https://raw.githubusercontent.com/mario-alaber/pacbio-hifi-pipeline/main/download_benchmark.sh
conda env create -f benchmark_environment.yml
nextflow pull mario-alaber/pacbio-hifi-pipeline -r main
```

The Conda environment is named `benchmark_data` and includes the tools needed to prepare the data. The pipeline creates its own module-specific environments separately. If `benchmark_data` already exists, use `conda env update -n benchmark_data -f benchmark_environment.yml` instead of creating it again.

### 3. Download and prepare the data

To prepare both workflows:

```bash
conda run --no-capture-output -n benchmark_data env THREADS=16 bash download_benchmark.sh both
```

Alternatively, prepare only the linear workflow:

```bash
conda run --no-capture-output -n benchmark_data env THREADS=16 bash download_benchmark.sh linear
```

Or only the pangenome workflow:

```bash
conda run --no-capture-output -n benchmark_data env THREADS=16 bash download_benchmark.sh pangenome
```

Choose one of these three commands. The data are stored automatically in `data/`. The script downloads the reference, reads and truth sets, and prepares the relevant BED files, FASTQ and graph indexes for the chosen workflow. For a fresh pangenome run, leave graph preparation enabled (the default).

### 4. Run the linear benchmark

If you prepared the linear data, check Docker access and run:

```bash
unset BENCHMARK_DATA
docker info
nextflow run mario-alaber/pacbio-hifi-pipeline -r main -profile benchmark_linear
```

### 5. Run the pangenome benchmark

If you prepared the pangenome data, run:

```bash
unset BENCHMARK_DATA
nextflow run mario-alaber/pacbio-hifi-pipeline -r main -profile benchmark_pangenome
```

The pangenome benchmark profile supplies all graph index paths explicitly, so no additional arguments are required. Run the benchmarks sequentially when using the same node. The profiles are alternatives and should not be combined. Optional annotation and specialised linear callers are disabled to avoid additional data dependencies.

### 6. Inspect results

If both workflows were prepared and executed, the benchmark directory will contain:

```text
pacbio-benchmark/
├── benchmark_environment.yml
├── download_benchmark.sh
├── data/
│   ├── wgs/
│   └── pangenome/
├── results/
│   ├── linear/
│   └── pangenome/
├── work/
│   ├── linear/
│   └── pangenome/
├── report_wgs_linear.html
├── trace_wgs_linear.tsv
├── report_benchmark_pangenome.html
└── trace_benchmark_pangenome.tsv
```

To resume either run, use the corresponding command below from the same directory:

```bash
nextflow run mario-alaber/pacbio-hifi-pipeline -r main -profile benchmark_linear -resume
```

```bash
nextflow run mario-alaber/pacbio-hifi-pipeline -r main -profile benchmark_pangenome -resume
```

The benchmark profiles run variant calling and collect execution statistics. Comparison against truth sets and calculation of accuracy metrics are separate steps. The prepared TRGT benchmark regions are provisional, and phase information must be checked before phasing evaluation.

### Optional: store benchmark data separately

By default, the benchmark profiles read from `data/` in the launch directory. If you prefer a different directory, use the second argument of `download_benchmark.sh` and set `BENCHMARK_DATA` to the same location when running Nextflow. For example, from `pacbio-benchmark/`, the following commands prepare and run the linear benchmark in a different data directory instead of the default one:

```bash
conda run --no-capture-output -n benchmark_data env THREADS=16 bash download_benchmark.sh linear "$PWD/benchmark-data"
BENCHMARK_DATA="$PWD/benchmark-data" nextflow run mario-alaber/pacbio-hifi-pipeline -r main -profile benchmark_linear -o results/linear -w work/linear
```

This is an alternative to the default setup, not an additional required download. `BENCHMARK_DATA` must point to the directory containing `wgs/` and/or `pangenome/`. To store data on a different disk, start the guide from a writable directory on that disk or supply its actual location as the second argument.

## Usage with your own data

The following examples use ordinary relative filenames. Unlike the benchmark guide, they require you to supply your own input files in `data/` (or change the filenames to match existing inputs).

### Linear workflow

The default workflow runs PBMM2 and PBSV. Other analyses are opt-in. Provide a PacBio HiFi uBAM and the reference FASTA with its adjacent `.fai` index.

```bash
nextflow run mario-alaber/pacbio-hifi-pipeline \
    --bam data/sample.bam \
    --fasta data/GRCh38.fasta \
    -o results -w work
```

For example, to enable tandem repeat calling, phasing and STRchive annotation as well:

```bash
nextflow run mario-alaber/pacbio-hifi-pipeline \
    --bam data/sample.bam \
    --fasta data/GRCh38.fasta \
    --trgt true --bed_trgt data/repeats.bed \
    --hiphase true \
    --trannotate true --strchive data/strchive.bed
```

To include DeepVariant, add `--dv true -with-docker`. To enable QC, supply `--qc true --bed_reg data/regions.bed`.

### Pangenome workflow

Create a parameter file containing the graph, its three long-read indexes and the reference FASTA:

```bash
cat > pangenome.yml <<'EOF'
linear: false
fastq: data/sample.fastq.gz
fasta: data/reference.fasta
ref: data/graph.gbz
pg: data/graph.pg
dist: data/graph.dist
min: data/graph.longread.withzip.min
zipcodes: data/graph.longread.zipcodes
ref_path: GRCh38
EOF

nextflow run mario-alaber/pacbio-hifi-pipeline -params-file pangenome.yml
```

The FASTA and its index must match the selected graph reference. `ref_path` identifies the reference path or reference sample used by VG; replace `GRCh38` with the appropriate value for the graph.

The distance, minimizer and zipcodes indexes must all be supplied explicitly and must be compatible with the GBZ. Their filenames are not inferred. The PackedGraph must preserve compatible graph topology and node identifiers for augmentation.

### Custom parameters and resources

No profile is required for regular analyses. For repeated runs, store analysis parameters in a YAML file and computational settings in a separate Nextflow config:

```bash
nextflow run mario-alaber/pacbio-hifi-pipeline \
    -params-file analysis.yml \
    -c resources.config \
    -o results -w work
```

Create `analysis.yml` with your own input filenames and enabled analyses, and `resources.config` with your resource overrides. Add `-resume` to reuse eligible cached tasks. Use `-r` with a release tag or commit ID to select a fixed pipeline revision.

## Parameters

Defaults are defined in [`conf/params.config`](conf/params.config). File and directory parameters are unset (`null`) unless provided by the user or a benchmark profile. Use YAML boolean values (`true` and `false`) in a parameter file, or booleans in a Nextflow configuration file, to avoid ambiguity when passing boolean values on the command line.

### General inputs

| Parameter | Default | Description |
| --- | --- | --- |
| `--linear` | `true` | Select linear mode; `false` selects pangenome mode |
| `--datadir` | `null` | Directory containing input reads when explicit paths are not supplied |
| `--bam` | `null` | HiFi uBAM or glob (linear) |
| `--fastq` | `null` | HiFi FASTQ or glob (pangenome) |
| `--fasta` | `null` | Reference FASTA with an adjacent `.fai` index (both modes) |

### Linear analyses

| Parameter | Default | Description |
| --- | --- | --- |
| `--pbsv` | `true` | Enable structural variant calling |
| `--trgt` | `false` | Enable tandem repeat calling |
| `--dv` | `false` | Enable small variant calling with DeepVariant |
| `--hiphase` | `false` | Enable joint phasing of selected variant callers |
| `--steller` | `false` | Enable mobile-element insertion calling after HiPhase |
| `--paraphase` | `false` | Enable highly homologous locus analysis |
| `--bed_trgt` | `null` | TRGT repeat catalogue BED |
| `--te` | `null` | Transposable-element sequence FASTA |
| `--trannotate` | `false` | Annotate TRGT loci using STRchive |
| `--strchive` | `null` | STRchive disease-associated repeat catalogue BED |
| `--qc` | `false` | Enable quality control and MultiQC |
| `--bed_reg` | `null` | Coverage region BED |

### Pangenome inputs

| Parameter | Default | Description |
| --- | --- | --- |
| `--ref` | `null` | GBZ graph |
| `--pg` | `null` | Compatible PackedGraph |
| `--ref_path` | `null` | Reference path or reference sample name |
| `--dist` | `null` | Distance index (required in pangenome mode) |
| `--min` | `null` | Long-read minimizer index (required in pangenome mode) |
| `--zipcodes` | `null` | Long-read zipcodes index (required in pangenome mode) |

### Variant annotation

| Parameter | Default | Description |
| --- | --- | --- |
| `--vep` | `false` | Enable functional and clinical variant annotation in either workflow |
| `--vep_cache` | `null` | Local Ensembl VEP cache directory |
| `--clinvar` | `null` | ClinVar VCF (`.vcf.gz`) with an adjacent `.tbi` index |

VEP runs offline with human GRCh38 settings by default. Supply an assembly-compatible cache matching the installed VEP release and a ClinVar VCF on the same assembly. The benchmark download script does not prepare these resources or STRchive. TRANNOTATE reports overlapping disease-associated repeat loci, not allele-level pathogenicity. VEP consequences and ClinVar records provide evidence for interpretation, not a clinical diagnosis.

### Conditional requirements

| Analysis | Additional requirements |
| --- | --- |
| TRGT | `--bed_trgt` |
| DeepVariant | Enabled container engine |
| HiPhase | At least one of TRGT, DeepVariant or PBSV |
| sTELLeR | HiPhase, `--te` and the sTELLeR submodule |
| Paraphase | A compatible human reference and supported loci |
| TRANNOTATE | TRGT and `--strchive` |
| QC | `--bed_reg` |
| VEP | Variant calls, `--vep_cache`, `--clinvar` and the corresponding index |

The workflow checks the dependencies between TRGT and TRANNOTATE, the linear variant callers and HiPhase, and HiPhase and sTELLeR. Input files are handled by Nextflow. Users must ensure assembly, graph and biological compatibility.

## Configuration

| File | Purpose |
| --- | --- |
| [`nextflow.config`](nextflow.config) | Global settings, version requirement and profile registration |
| [`conf/params.config`](conf/params.config) | Default analysis parameters |
| [`conf/base.config`](conf/base.config) | Default per-task CPU and RAM requests |
| [`conf/modules.config`](conf/modules.config) | Tool-specific options (`task.ext.args`) |
| [`conf/profiles/benchmark_linear.config`](conf/profiles/benchmark_linear.config) | Linear WGS benchmark settings |
| [`conf/profiles/benchmark_pangenome.config`](conf/profiles/benchmark_pangenome.config) | Pangenome WGS benchmark settings |
| [`conf/multiqc_config.yml`](conf/multiqc_config.yml) | MultiQC report organisation |
| `modules/*/environment.yml` | Software dependencies for individual modules |
| `modules/*/meta.yml` | Module input and output documentation |

The default executor is local. Base resource requests are intended for small datasets and should be adapted to larger analyses. Use `-c resources.config` to override per-process resources, local concurrency or the executor for a cluster. The only built-in profiles are the two benchmarks.

For a local checkout, check the scripts and resolved configuration before running:

```bash
nextflow lint .
nextflow config . -flat
nextflow config . -profile benchmark_linear -flat
nextflow config . -profile benchmark_pangenome -flat
```

## Output structure

Results are copied into `results/` and intermediate files are retained in `work/` by default. Only directories corresponding to produced results are created.

```text
results/
├── <sample>/
│   ├── alignment/          # Aligned and haplotagged BAMs or GAM alignments
│   ├── vcfs/               # Caller-specific VCFs and indexes
│   │   └── annotated/
│   │       ├── trannotate/  # STRchive locus annotations
│   │       └── vep/         # VEP-annotated VCFs
│   ├── trgt/               # Spanning-read BAMs
│   ├── paraphase/          # Alignments and JSON results
│   └── graph/              # Augmented graph in GFA format
└── qc/                    # MultiQC HTML report and data directory
```

Benchmark profiles use `results/linear/` or `results/pangenome/` and corresponding work subdirectories. Their Nextflow execution reports and trace files are written in the launch directory. Override the output and work locations with `-o` and `-w`.

Keep the work directory and `.nextflow` cache in the launch directory for resumable execution. For reproducible analyses, record the pipeline revision, software versions, parameter file and reference/database releases.

## Status

The pipeline is under development. Small synthetic datasets are useful for testing technical execution and expected variant recovery, but they do not establish whole-genome accuracy or clinical validity.