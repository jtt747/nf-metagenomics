# Metagenomics Processing Pipeline v1.3.4

Nextflow pipeline for shotgun metagenomic analysis with support for Woltka, MetaPhlAn, and HUMAnN classification methods.

## Table of Contents

- [Overview](#overview)
- [Pipeline Steps](#pipeline-steps)
- [Features](#features)
- [Repository Structure](#repository-structure)
- [Prerequisites](#prerequisites)
  - [Required Software](#required-software)
  - [Conda Environments](#conda-environments)
- [Installation](#installation)
  - [Installing Conda](#installing-conda)
  - [Installing Nextflow](#installing-nextflow)
  - [Creating Conda Environments](#creating-conda-environments)
  - [Verifying Installation](#verifying-installation)
- [Configuration](#configuration)
  - [Config Files](#config-files)
  - [TSCC Directory Structure](#tscc-directory-structure)
- [Quick Start](#quick-start)
  - [TSCC Users](#tscc-users)
  - [Non-TSCC Users](#non-tscc-users)
  - [Makefile Commands (Local Development)](#makefile-commands-local-development)
  - [Resuming Interrupted Pipelines](#resuming-interrupted-pipelines)
- [Analysis Methods](#analysis-methods)
  - [Woltka Analysis](#woltka-analysis)
  - [Woltka + Functional Analysis](#woltka--functional-analysis)
  - [MetaPhlAn Analysis](#metaphlan-analysis)
  - [HUMAnN Functional Profiling](#humann-functional-profiling)
  - [Host Depletion Only (SRA)](#host-depletion-only-sra)
- [Progressive Cleanup](#progressive-cleanup)
- [Output Files](#output-files)
  - [Main Output Structure](#main-output-structure)
  - [Analysis-Specific Outputs](#analysis-specific-outputs)
  - [Reports and Logs](#reports-and-logs)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)

## Overview

This pipeline processes shotgun metagenomic data with automated quality filtering, host removal, read mapping, and taxonomic/functional classification. It supports multiple analysis methods optimized for different research needs and can run on SLURM clusters (TSCC) or locally.

```bash
nextflow run /path/to/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /path/to/FASTQ \
  --outdir /path/to/results \
  --filter_script /path/to/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  -c /path/to/nf-metagenomics/conf/conda.config \
  -c /path/to/nf-metagenomics/conf/tscc.config -resume
```

```bash
nextflow run /path/to/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf --help
```

## Pipeline Steps

1. **Sample Detection** -- Automatic discovery and validation of paired-end FASTQ files (`*_R1.fastq.gz` / `*_R2.fastq.gz`)
2. **Quality Filtering & Host Removal** -- fastp for adapter/quality trimming, minimap2 for host genome decontamination
3. **Analysis** -- Choose one of five methods:
   - **Woltka** -- Bowtie2 read mapping + WoL2 taxonomic classification
   - **Woltka + Functional** -- Taxonomic classification plus MetaCyc functional profiling with optional stratification
   - **MetaPhlAn** -- Marker gene-based taxonomic profiling (supports MetaPhlAn 4.1 and 4.2)
   - **HUMAnN** -- Functional profiling with HUMAnN 3.9 or 4 (includes MetaPhlAn taxonomic profiling)
   - **Host Depletion Only** -- Host removal without quality trimming, for SRA deposition
4. **Results Compilation** -- Merged tables, BIOM outputs, and a processing summary CSV

## Features

- **Multi-method analysis**: Woltka, Woltka + Functional, MetaPhlAn, HUMAnN, and Host Depletion Only in a single pipeline
- **HUMAnN 3.9 and 4 support**: Use `--humann.humann_version "3"` for HUMAnN 3.9 (`humann3` env) or `"4"` (default) for HUMAnN 4
- **MetaPhlAn 4.1 and 4.2 support**: Use `--metaphlan.metaphlan_version "4.2"` for the vJan25 database; defaults to 4.1
- **Advanced functional profiling**: Complete MetaCyc functional hierarchy (up to 18 levels) with optional taxonomic stratification
- **SRA-ready host depletion**: `host_depletion` method runs minimap2 on raw reads only (no fastp) for public data submission
- **Flexible host filtering**: Human (GRCh38-T2T), mouse (GRCm39), and PhiX-only filter scripts; hostonly variants available for SRA use
- **StrainPhlAn compatibility**: `--metaphlan.keep_alignments true` retains bowtie2/SAM artifacts for downstream strain analysis
- **BIOM table generation**: Configurable coverage thresholds for Woltka analysis
- **Progressive cleanup**: Optional intermediate file removal to conserve disk space
- **Resume capability**: Nextflow `-resume` for interrupted runs
- **Comprehensive reporting**: Timeline, execution report, trace, and DAG under `results/pipeline_info/`

## Repository Structure

```
nf-metagenomics/
├── nextflow_scripts/
│   ├── metagenomics_pipeline.nf        # Main Nextflow pipeline
│   ├── submit_pipeline.sh              # Example SLURM submission script
│   ├── common/
│   │   ├── grch38-t2ty-phix-filter.sh      # Human host + PhiX removal (with fastp)
│   │   ├── grch38-t2ty-phix-hostonly.sh    # Human host + PhiX removal (no fastp, SRA)
│   │   ├── GRCm39-phix-filter.sh           # Mouse host + PhiX removal (with fastp)
│   │   ├── GRCm39-phix-hostonly.sh         # Mouse host + PhiX removal (no fastp, SRA)
│   │   ├── phix-filter.sh                  # PhiX-only removal (with fastp)
│   │   ├── phix-hostonly.sh                # PhiX-only removal (no fastp, SRA)
│   │   ├── generate_sample_list.py         # Paired FASTQ discovery
│   │   └── processing_summary.py           # Summary CSV generator
│   ├── woltka/
│   │   ├── bowtie2-woltka-coverage.sh  # Bowtie2 → Woltka classify
│   │   ├── woltka-functional-profiling.sh
│   │   ├── concat.py                   # Merge taxonomy BIOMs
│   │   └── concat_functional.py        # Merge functional BIOMs
│   ├── metaphlan/
│   │   ├── metaphlan-profiling.sh      # MetaPhlAn run
│   │   └── metaphlan_merge.py          # Merge profiles
│   └── humann/
│       ├── humann-profiling.sh         # HUMAnN run
│       └── humann_merge.py             # Merge HUMAnN tables
├── conf/
│   ├── conda.config                    # Activate pre-existing conda envs
│   ├── tscc.config                     # SLURM settings for TSCC
│   ├── local.config                    # Local defaults
│   ├── docker.config                   # Docker (stub)
│   └── singularity.config              # Singularity (stub)
├── envs/
│   ├── woltka.yml                      # nf-woltka env (QC, host filter, Woltka)
│   ├── mpa.yml                         # mpa env (MetaPhlAn 4.1)
│   ├── mpa42.yml                       # mpa42 env (MetaPhlAn 4.2)
│   ├── humann.yml                      # humann env (HUMAnN 4 + MetaPhlAn 4.1)
│   └── humann3.yml                     # humann3 env (HUMAnN 3.9 + MetaPhlAn 4.1)
├── docs/
│   └── USAGE.md                        # Complete parameters reference
├── nextflow.config                     # Base config (resources, reports)
├── nextflow_schema.json                # Parameter schema
├── Makefile                            # Local dev helpers
├── CHANGELOG.md
├── CITATION.cff
├── CONTRIBUTING.md
└── .github/
    └── ISSUE_TEMPLATE/
        └── bug_report.md
```

## Prerequisites

### Required Software

1. **Conda** (see [Installing Conda](#installing-conda) if not already installed)
2. **Nextflow** with Java 11+ (see [Installing Nextflow](#installing-nextflow))
3. **TSCC access** with appropriate project permissions (for TSCC users)

### Conda Environments

The pipeline uses pre-built named conda environments activated via `conf/conda.config`. Which environments you need depends on your chosen analysis method.

| Env Name | YAML File | Used By | Key Software |
|----------|-----------|---------|--------------|
| `nf-woltka` | `envs/woltka.yml` | All methods (QC, host filter, Woltka, host_depletion, merge, summary) | Python 3.9, fastp 0.22, minimap2 2.22, samtools 1.15, woltka 0.1.6, biom-format 2.1.15 |
| `mpa` | `envs/mpa.yml` | MetaPhlAn 4.1 | Python 3.8, MetaPhlAn 4.1.1, bowtie2 2.5.4, diamond 2.1.11, biom-format 2.1.16 |
| `mpa42` | `envs/mpa42.yml` | MetaPhlAn 4.2 | Python 3.10, MetaPhlAn 4.2.4, bowtie2 2.5.4, minimap2, diamond 2.1.11, biom-format 2.1.16 |
| `humann` | `envs/humann.yml` | HUMAnN 4 | Python 3.10, HUMAnN 4.0.0a1, MetaPhlAn 4.1.1, bowtie2 2.5.4, diamond 2.1.11, biom-format 2.1.16 |
| `humann3` | `envs/humann3.yml` | HUMAnN 3.9 | Python 3.10, HUMAnN 3.9, MetaPhlAn 4.1.1, bowtie2 2.5.4, diamond 2.1.11, biom-format 2.1.16 |

> **Note:** The `humann.yml` file defines `name: humann-test` but the pipeline expects the environment to be named `humann`. Either rename after creation (`conda rename -n humann-test humann`) or create with an explicit name: `conda env create -f envs/humann.yml -n humann`.

## Installation

### Installing Conda

```bash
mkdir -p ~/miniconda3
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O ~/miniconda3/miniconda.sh
bash ~/miniconda3/miniconda.sh -b -u -p ~/miniconda3
rm -rf ~/miniconda3/miniconda.sh
~/miniconda3/bin/conda init bash
source ~/.bashrc
conda update --all
```

### Installing Nextflow

```bash
cd ~
curl -s https://get.nextflow.io | bash
chmod +x nextflow
mkdir -p ~/bin
mv nextflow ~/bin/
echo 'export PATH=$PATH:~/bin' >> ~/.bashrc
source ~/.bashrc
```

**Java compatibility** -- choose one approach:

```bash
# Option A: Pin Nextflow to a Java 11-compatible version
echo 'export NXF_VER=24.10.5' >> ~/.bashrc

# Option B: Use a newer Nextflow with Java 17
conda create -n nxf17 -y -c conda-forge openjdk=17
echo 'export NXF_JAVA_HOME=$HOME/miniconda3/envs/nxf17' >> ~/.bashrc
```

### Creating Conda Environments

Create the environments you need based on your analysis method:

```bash
# Required for all methods (QC, host filtering, Woltka, host_depletion)
conda env create -f envs/woltka.yml

# Required for MetaPhlAn 4.1 analysis (and HUMAnN which uses MetaPhlAn internally)
conda env create -f envs/mpa.yml

# Required for MetaPhlAn 4.2 analysis (vJan25 database)
conda env create -f envs/mpa42.yml

# Required for HUMAnN 4 analysis (create with correct name)
conda env create -f envs/humann.yml -n humann

# Required for HUMAnN 3.9 analysis
conda env create -f envs/humann3.yml
```

### Verifying Installation

```bash
nextflow -version

conda activate nf-woltka
fastp --version && minimap2 --version && woltka --version

conda activate mpa
metaphlan --version

conda activate humann
humann --version
```

## Configuration

### Config Files

The pipeline is configured by passing one or more config files via `-c`. Typical usage combines the conda config with a cluster or local config:

| File | Purpose |
|------|---------|
| `conf/conda.config` | Activates pre-existing named conda envs (`nf-woltka`, `mpa`, `mpa42`, `humann`) per process label. Includes `nextflow.config` as base. |
| `conf/tscc.config` | SLURM executor, `condo` partition, per-label CPU/memory/time settings, default `databases_dir`. |
| `conf/local.config` | Local execution defaults (includes `nextflow.config`). |
| `conf/docker.config` | Docker stub (includes `nextflow.config`; no images defined yet). |
| `conf/singularity.config` | Singularity stub (includes `nextflow.config`; no images defined yet). |
| `nextflow.config` | Base config: default params, process label resources, and report/timeline/trace/DAG output. |

For the complete parameters reference, see [`docs/USAGE.md`](docs/USAGE.md).

### TSCC Directory Structure

| Location | Purpose |
|----------|---------|
| `/tscc/projects/ps-gilbertlab/nf-metagenomics` | Gilbert Lab pipeline installation |
| `/tscc/projects/ps-gilbertlab/databases` | Shared reference databases |
| `/tscc/lustre/ddn/scratch/<AD_username>` | Scratch space for active work (cleared every 90 days) |
| `~` (`/tscc/nfs/home/<AD_username>`) | Home directory (100 GB, for installs and small tasks) |

## Quick Start

### TSCC Users

**Option 1: Submit via the SLURM helper script**

Edit `nextflow_scripts/submit_pipeline.sh` with your project paths, then:

```bash
mkdir -p logs
sbatch /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/submit_pipeline.sh
```

**Option 2: Run Nextflow directly**

```bash
mkdir -p logs

nextflow -log logs/nextflow.log run \
  /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
```

**Important notes:**
- Use absolute paths for the pipeline, configs, and `--filter_script` when running from a separate project directory.
- Set `--filter_script` to match your host organism: `grch38-t2ty-phix-filter.sh` (human), `GRCm39-phix-filter.sh` (mouse), or `phix-filter.sh` (PhiX only).
- Ensure `--outdir` points to a writable path (e.g., scratch space).
- Only parameters relevant to the chosen `--analysis_method` are applied.

**Helpful commands:**

```bash
# Print usage and available flags
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf --help

# Validate and print resolved params without executing
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf --validate_params
```

### Non-TSCC Users

Replace paths with your own clone location, databases, and cluster config:

```bash
nextflow run /path/to/your/clone/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /path/to/your/project/FASTQ \
  --outdir /path/to/your/project/results \
  --filter_script /path/to/your/clone/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /path/to/your/databases \
  -c /path/to/your/clone/conf/conda.config \
  -c /path/to/your/cluster/config.conf -resume
```

- Ensure databases are accessible and update `--databases_dir` accordingly.
- If your cluster uses SLURM/SGE/PBS, provide your own config via `-c`.
- Conda environment names default to `nf-woltka`, `mpa`, `mpa42`, and `humann`; adjust in your config if your envs differ.

### Makefile Commands (Local Development)

```bash
# Create a tiny stub dataset (3 empty paired samples)
make demo

# Local stub test (no real data needed)
make test

# Real conda run (example: Woltka with test data)
make run-conda MODE=woltka FASTQ_DIR=$(pwd)/assets/test

# Clean all work directories and results
make clean
```

Makefile-driven runs write to `runs/<timestamp>/` containing `logs/`, `work/`, and `results/`.

### Resuming Interrupted Pipelines

Append `-resume` to any `nextflow run` command. Nextflow will skip processes that completed successfully and re-run only what is needed.

## Analysis Methods

For full per-method command examples, see [`docs/USAGE.md`](docs/USAGE.md).

### Woltka Analysis

Taxonomic classification using the Web of Life 2 (WoL2) database via Bowtie2 + Woltka.

**Output files:**
- `combined-coverage-X.biom` -- BIOM tables at each coverage threshold (default: 0, 1, 5, 10, 15, 20)
- Per-sample taxonomic profiles and coverage statistics

**Key parameters:**
- `--coverage_thresholds "0,1,5,10,15,20"` -- comma-separated coverage thresholds

### Woltka + Functional Analysis

Combines Woltka taxonomic classification with MetaCyc functional profiling (Method I).

**Functional hierarchy levels:** Gene, Protein, Functional Gene, Pathway, Enzymatic Reaction, Reaction, Super Pathway, Pathway Type, Left/Right Compounds, Compound Types, Regulation, Regulator, GO terms, EC numbers, and pathway coverage.

**Stratification options:** When enabled, functional profiles are stratified by taxonomic rank:
- `none` -- Genome-level (maximum resolution)
- `free` -- LCA-based (recommended; handles gene homology)
- `species` / `genus` / `family` -- Broader taxonomic levels

**Key parameters:**
- `--woltka.functional.stratification_enabled true`
- `--woltka.functional.stratification_rank free`

### MetaPhlAn Analysis

Marker gene-based taxonomic profiling with MetaPhlAn 4.

**MetaPhlAn version selection:**
- `--metaphlan.metaphlan_version "4.1"` (default) -- Uses the `mpa` conda env, compatible with HUMAnN
- `--metaphlan.metaphlan_version "4.2"` -- Uses the `mpa42` conda env, required for the vJan25 database (`mpa_vJan25_CHOCOPhlAnSGB_202503`)

> **Note:** Do not set `metaphlan_version` to `"4.2"` when `--analysis_method humann` -- HUMAnN is not yet compatible with MetaPhlAn 4.2 or the vJan25 database.

**Output files:**
- `{sample}_profile.txt` -- Individual sample profiles
- `combined-merged_profiles.txt` -- Merged profile across all samples
- Optional GTDB-converted profiles (`--metaphlan.use_gtdb_taxonomy true`)

**Key parameters:**
- `--metaphlan.add_viruses true` -- Include viral profiling (MetaPhlAn 4.1 only; ignored in 4.2)
- `--metaphlan.unclassified_estimation true` -- Estimate unclassified fraction
- `--metaphlan.use_gtdb_taxonomy true` -- Convert merged SGB profiles to GTDB taxonomy
- `--metaphlan.keep_alignments true` -- Retain bowtie2/SAM outputs for StrainPhlAn

### HUMAnN Functional Profiling

Comprehensive functional profiling combining MetaPhlAn taxonomic profiling with HUMAnN functional analysis. Supports both HUMAnN 3.9 and HUMAnN 4.

**HUMAnN version selection:**
- `--humann.humann_version "4"` (default) -- Uses the `humann` conda env, ChocoPhlAn paired with `mpa_vOct22_CHOCOPhlAnSGB_202403`
- `--humann.humann_version "3"` -- Uses the `humann3` conda env, ChocoPhlAn paired with `mpa_vJun23_CHOCOPhlAnSGB_202307`

All version differences (output naming, normalization flags, MetaPhlAn profile extraction) are handled internally -- downstream merging is unaffected regardless of which version is used.

**Analysis workflow:**
1. Quality filtering and host removal (same as other methods)
2. MetaPhlAn taxonomic profiling (internal to HUMAnN)
3. Functional mapping against ChocoPhlAn + UniRef databases
4. Gene family, pathway, and reaction/coverage quantification
5. Cross-sample merging

**Per-sample output files** (both versions use this naming):
- `{sample}_0.log` -- Runtime log
- `{sample}_1_metaphlan_profile.tsv` -- Taxonomic profile
- `{sample}_2_genefamilies.tsv` -- Gene family abundances
- `{sample}_4_pathabundance.tsv` -- Pathway abundances
- `{sample}_3_reactions.tsv` -- Reaction abundances (HUMAnN 4 only)
- `{sample}_3_pathcoverage.tsv` -- Pathway coverage fractions (HUMAnN 3 only)

**Merged output files:**
- HUMAnN 4: `merged_genefamilies.tsv`, `merged_reactions.tsv`, `merged_pathabundance.tsv`
- HUMAnN 3: `merged_genefamilies.tsv`, `merged_pathcoverage.tsv`, `merged_pathabundance.tsv`

**Key parameters:**
- `--humann.humann_version "3"` -- Use HUMAnN 3.9 instead of HUMAnN 4
- `--humann.metaphlan_index "mpa_vJun23_CHOCOPhlAnSGB_202307"` -- MetaPhlAn index for HUMAnN 3.9
- `--humann.metaphlan_index "mpa_vOct22_CHOCOPhlAnSGB_202403"` -- MetaPhlAn index for HUMAnN 4 (default)
- `--humann.count_normalization "Adjusted CPMs"` -- Normalization mode (`"Adjusted CPMs"`, `"Adjusted RPKs"`, `"RPKs"`, `"Counts"`)
- `--humann.memory_use maximum` -- Memory profile (`minimum`, `maximum`)
- `--humann.merge_metaphlan_profiles true` -- Also merge MetaPhlAn profiles from HUMAnN runs

> **Configuration note:** Overriding map params (e.g., `params.humann`) in a `-c` config file replaces the whole map. Omitted keys become null. Prefer passing individual keys on the CLI (e.g., `--humann.nucleotide_db /path/...`) to avoid this.

### Host Depletion Only (SRA)

Removes host reads from raw FASTQ files **without** fastp quality trimming, producing reads suitable for public deposition to NCBI SRA or equivalent repositories.

**Why a separate method?** Standard pipeline runs (all other methods) apply fastp quality trimming before host removal. SRA submission guidelines require host-depleted reads that have not been quality-processed. This method preserves the original base qualities and read lengths while only removing human/mouse/PhiX sequences.

**Filter scripts for this method** (use the `*-hostonly.sh` variants, not the standard `*-filter.sh` scripts):

| Host | Filter script |
|------|--------------|
| Human (GRCh38 + T2T-Y + PhiX) | `nextflow_scripts/common/grch38-t2ty-phix-hostonly.sh` |
| Mouse (GRCm39 + PhiX) | `nextflow_scripts/common/GRCm39-phix-hostonly.sh` |
| PhiX only | `nextflow_scripts/common/phix-hostonly.sh` |

**Example command (TSCC, human samples):**

```bash
nextflow -log logs/nextflow.log run \
  /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method host_depletion \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-hostonly.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config
```

**Output files:**
- `host-depleted-fastq/{sample}_R1.hostdepleted.fastq.gz`
- `host-depleted-fastq/{sample}_R2.hostdepleted.fastq.gz`
- `processing_summary.csv` -- read counts before and after host removal per sample

No profiling, merging, or BIOM generation is performed.

## Progressive Cleanup

Enable automatic removal of intermediate files during pipeline execution to conserve disk space:

```bash
--cleanup_intermediate true   # enabled by default
```

**Removed files:** Temporary SAM/BAM files, intermediate FASTQs, bowtie2 index files, and HUMAnN temp directories. All final analysis results, logs, and summaries are preserved.

## Output Files

### Main Output Structure

```
results/
├── sample_list.tsv                     # Detected input samples
├── processing_summary.csv              # Overall statistics
├── {filter}-filtered-fastq/            # Quality-filtered reads (fastp + host removal)
├── host-depleted-fastq/                # Host-only-removed reads (host_depletion method)
├── {method}/                           # Analysis results (woltka/metaphlan/humann)
├── reports/                            # Detailed logs and metrics
└── pipeline_info/                      # Nextflow timeline, report, trace, DAG
```

### Analysis-Specific Outputs

**Woltka:**
- `woltka/taxonomy/combined-coverage-X.biom` -- BIOM tables at each coverage threshold
- `woltka/taxonomy/{sample}/` -- Per-sample taxonomic profiles
- `woltka/taxonomy/{sample}_processed.cov` -- Coverage statistics

**Woltka + Functional:**
- All Woltka taxonomic outputs above
- `woltka/functional_merged/merged_*.biom` -- Cross-sample functional tables (18 levels)
- `woltka/functional/{sample}/metacyc/` -- Per-sample functional BIOMs (pathway, protein, reaction, compound, pathway_coverage, enzrxn, regulation, GO, EC, etc.)

**MetaPhlAn:**
- `metaphlan/{sample}_profile.txt` -- Individual profiles
- `metaphlan/combined-merged_profiles.txt` -- Merged profile

**HUMAnN 4:**
- `humann/{sample}_2_genefamilies.tsv` -- Gene family abundances
- `humann/{sample}_3_reactions.tsv` -- Reaction abundances
- `humann/{sample}_4_pathabundance.tsv` -- Pathway abundances
- `humann/merged/merged_genefamilies.tsv`, `merged_reactions.tsv`, `merged_pathabundance.tsv`
- `metaphlan/{sample}_profile.tsv` -- MetaPhlAn profiles from HUMAnN

**HUMAnN 3:**
- `humann/{sample}_2_genefamilies.tsv` -- Gene family abundances
- `humann/{sample}_3_pathcoverage.tsv` -- Pathway coverage fractions
- `humann/{sample}_4_pathabundance.tsv` -- Pathway abundances
- `humann/merged/merged_genefamilies.tsv`, `merged_pathcoverage.tsv`, `merged_pathabundance.tsv`
- `metaphlan/{sample}_profile.tsv` -- MetaPhlAn profiles from HUMAnN

**Host Depletion Only:**
- `host-depleted-fastq/{sample}_R1.hostdepleted.fastq.gz`
- `host-depleted-fastq/{sample}_R2.hostdepleted.fastq.gz`

### Reports and Logs

- `reports/QUALITY_FILTERING_AND_HOST_REMOVAL/` -- Filtering statistics
- `reports/{METHOD}_*/` -- Analysis-specific logs
- `reports/CLEANUP/` -- Progressive cleanup logs (if enabled)
- `pipeline_info/` -- Nextflow timeline, execution report, trace, and DAG

## Troubleshooting

**Common issues:**

| Problem | Solution |
|---------|----------|
| `ERROR ~ /abs` or path errors | Ensure `--outdir` points to a writable location (e.g., scratch space) |
| File not found for filter script | Use absolute path to the filter script under `nextflow_scripts/common/` |
| Missing conda environments | Run the appropriate `conda env create -f envs/<file>.yml` command |
| FASTQ files not detected | Verify files follow the `{sample}_R1.fastq.gz` / `{sample}_R2.fastq.gz` naming pattern |
| Low alignment rates | Verify you selected the correct host filter for your sample organism |
| Empty BIOM tables | Check that coverage thresholds are appropriate for your data depth |
| HUMAnN map param nulls | Override individual keys on the CLI instead of replacing the whole map in a config file |
| HUMAnN 3 MetaPhlAn index not found | Ensure `--humann.metaphlan_index` matches the actual index in your database dir (e.g. `mpa_vJun23_CHOCOPhlAnSGB_202307`) |
| Wrong merged file for HUMAnN 3 | HUMAnN 3 produces `merged_pathcoverage.tsv`, not `merged_reactions.tsv` -- this is expected and correct |

**Debugging tips:**
- Run `--validate_params` to print all resolved parameters before launch
- Check `.nextflow.log` (or `logs/nextflow.log`) for pipeline execution details
- Review SLURM `.out` / `.err` files for cluster job errors
- Use `-resume` to avoid re-running completed steps after fixing an issue

**Performance tips:**
- Enable progressive cleanup (`--cleanup_intermediate true`) for large datasets
- Adjust `--CPUS_PER_TASK` and `--TOTAL_CPUS` based on your cluster allocation
- Choose the analysis method that fits your research question:
  - **Woltka** for detailed taxonomic resolution
  - **Woltka + Functional** for combined taxonomic and functional analysis
  - **MetaPhlAn** for fast taxonomic profiling
  - **HUMAnN** for comprehensive functional analysis with gene families and pathways
  - **Host Depletion Only** when you only need SRA-ready host-removed reads (fastest, no profiling)

## Citation

If you use this pipeline, please cite it. See [`CITATION.cff`](CITATION.cff) for the software citation metadata.

> This pipeline was developed collaboratively with AI assistance. The implementation focuses on reproducible, scalable metagenomics analysis workflows.
