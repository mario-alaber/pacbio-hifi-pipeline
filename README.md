# PacBio HiFi variant calling pipeline

![Nextflow](https://img.shields.io/badge/Nextflow-DSL2-24B064?logo=nextflow&logoColor=white)
![Sequencing](https://img.shields.io/badge/Sequencing-PacBio%20HiFi-305A91)
![References](https://img.shields.io/badge/Reference-Linear%20%7C%20Pangenome-596579)
![Status](https://img.shields.io/badge/Status-In%20development-E6A23C)

A modular Nextflow pipeline for long-read sequencing data analysis, specifically designed for PacBio HiFi reads, supporting both linear and pangenome graph-based references.

The pipeline integrates complementary variant callers for the detection and characterisation of small variants, structural variants, tandem repeats and complex genomic loci, with optional haplotype phasing and quality control in the linear workflow, and functional annotation with VEP and ClinVar in both workflows.

The two analysis modes can be run independently and are selected through a single configuration parameter (`--linear`). Variant calls are preserved as tool-specific VCF files rather than merged into a consensus callset, retaining the specialised information provided by each caller.

![Pipeline workflow](./assets/workflow.svg)

## Installation

### Cloning the repository

```bash
git clone --recurse-submodules https://github.com/mario-alaber/pacbio-hifi-pipeline.git
cd pacbio-hifi-pipeline
```

For an existing clone, retrieve the sTELLeR dependency with:

```bash
git submodule update --init --recursive
```

Conda integration is enabled in [`nextflow.config`](nextflow.config). The pipeline creates the individual environments from the module definitions as needed.

### Data

Download the setup files:

```bash
wget https://raw.githubusercontent.com/mario-alaber/pacbio-hifi-pipeline/main/benchmark_environment.yml

wget https://raw.githubusercontent.com/mario-alaber/pacbio-hifi-pipeline/main/download_benchmark.sh
```

Create the enviroment and download the data files:

```bash
conda env create -f benchmark_environment.yml
conda activate benchmark_data

bash download_benchmark.sh both

conda deactivate
```

Replace `both` with `linear` or `pangenome` to prepare only the corresponding workflow. The script uses `data/` relative to the current directory.

## Usage

Once the required data have been downloaded and prepared, run the pipeline using the corresponding benchmarking profile:

```bash
nextflow pull mario-alaber/pacbio-hifi-pipeline

# Linear workflow
nextflow run mario-alaber/pacbio-hifi-pipeline -profile benchmark_linear

# Pangenome workflow
nextflow run mario-alaber/pacbio-hifi-pipeline -profile benchmark_pangenome
```

Both workflows can be executed independently. Add the `-resume` option to resume a previous execution and reuse cached results.

## Parameters

Defaults below follow [`conf/params.config`](conf/params.config). Paths may need overriding for a different installation.

| Parameter | Default | Description |
| --- | --- | --- |
| `--linear` | `true` | Select linear mode; `false` selects pangenome mode |
| `--datadir` | `./data` | Input directory when explicit reads are not provided |
| `--bam` | `null` | Input BAM or glob (linear) |
| `--fastq` | `null` | Input FASTQ or glob (pangenome) |
| `--fasta` | `./data/GRCh38.fasta` | Indexed reference FASTA |
| `--trgt` | `true` | Enable TRGT |
| `--dv` | `false` | Enable DeepVariant |
| `--pbsv` | `true` | Enable PBSV |
| `--hiphase` | `true` | Enable joint phasing of selected callers |
| `--steller` | `true` | Enable sTELLeR after HiPhase |
| `--paraphase` | `true` | Enable Paraphase |
| `--bed_trgt` | `./data/repeats.bed` | Repeat catalogue |
| `--te` | `./data/TEsequences.fasta` | Mobile-element FASTA |
| `--vep` | `true` | Enable functional annotation in both workflows |
| `--vep_cache` | Local path in config | Override with your local VEP cache |
| `--clinvar` | `./data/clinvar/clinvar.vcf.gz` | Indexed GRCh38 ClinVar VCF for clinical annotation with VEP (requires the accompanying `.tbi` index) |
| `--qc` | `true` | Enable MultiQC-based quality control |
| `--bed_reg` | `.data/regions.bed` | Coverage BED (current default has a path typo; pass explicitly) |
| `--ref` | `data/mhc.gbz` | GBZ graph |
| `--pg` | `data/mhc.pg` | Packed graph |
| `--ref_path` | `MHC-GRCh38#0#MHC` | Graph reference path |

## Configuration

| File | Purpose |
| --- | --- |
| [`nextflow.config`](nextflow.config) | Global settings, environment activation and profile declarations |
| [`conf/params.config`](conf/params.config) | Default pipeline parameters |
| [`conf/modules.config`](conf/modules.config) | Tool-specific command-line options (`task.ext.args`) |
| [`conf/profiles/standard.config`](conf/profiles/standard.config) | CPU, memory and concurrency settings, with local resource budget of 3 CPUs and 9 GB RAM  |
| [`conf/profiles/benchmark_linear.config`](conf/profiles/benchmark_linear.config) | For evaluation of PBMM2, TRGT, DeepVariant, PBSV and HiPhase |
| [`conf/profiles/benchmark_pangenome.config`](conf/profiles/benchmark_pangenome.config) | For evaluation of the whole pangenome workflow |
| [`conf/multiqc_config.yml`](conf/multiqc_config.yml) | MultiQC report organization and sample-name rules |

## Output structure

Results are copied into `results/` by default. Directories are created according to the analyses performed.

```text
results/
├── <sample>/
│   ├── alignment/          # Aligned and haplotagged BAMs, or GAM alignments
│   ├── vcfs/               # Tool-specific compressed VCFs and indexes
│   │   └── annotated/      # VEP output, if enabled
│   ├── trgt/               # TRGT spanning-read BAM output
│   ├── paraphase/          # Paraphase alignments and JSON results
│   └── graph/              # Augmented graph in GFA format
└── qc/                    # Run-level MultiQC HTML report and data directory
```