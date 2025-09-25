# Metagenomics Processing Pipeline v1.3.4
Nextflow pipeline for metagenomic analysis with support for Woltka, MetaPhlan, and HUMAnN classification methods.

## Table of Contents
- [Metagenomics Processing Pipeline v1.3.4](#metagenomics-processing-pipeline-v134)
  - [Table of Contents](#table-of-contents)
  - [Overview](#overview)
  - [Features](#features)
  - [Prerequisites](#prerequisites)
    - [Required Software](#required-software)
    - [Conda Environments](#conda-environments)
  - [Installation](#installation)
    - [Installing Conda](#installing-conda)
    - [Quick Installation (All-in-One)](#quick-installation-all-in-one)
    - [MetaPhlan Installation](#metaphlan-installation)
    - [HUMAnN4 Installation](#humann4-installation)
  - [TSCC Directory Structure](#tscc-directory-structure)
  - [Pipeline Directory Structure](#pipeline-directory-structure)
    - [TSCC Installation Structure](#tscc-installation-structure)
    - [User Project Structure](#user-project-structure)
  - [Pipeline Setup](#pipeline-setup)
    - [Quick Start (Recommended)](#quick-start-recommended)
    - [Interactive Setup Wizard](#interactive-setup-wizard)
    - [Manual Configuration (Advanced Users)](#manual-configuration-advanced-users)
  - [Usage](#usage)
    - [Running the Pipeline](#running-the-pipeline)
      - [Option 1: Using Generated Submit Script (Recommended)](#option-1-using-generated-submit-script-recommended)
      - [Option 2: Interactive Run with Configuration File](#option-2-interactive-run-with-configuration-file)
      - [Option 3: Direct Command-Line Execution](#option-3-direct-command-line-execution)
    - [Resuming Interrupted Pipelines](#resuming-interrupted-pipelines)
    - [Woltka Analysis](#woltka-analysis)
    - [MetaPhlan Analysis](#metaphlan-analysis)
      - [MetaPhlan Configuration](#metaphlan-configuration)
    - [HUMAnN Functional Profiling Analysis](#humann-functional-profiling-analysis)
      - [HUMAnN Output Files](#humann-output-files)
      - [Advanced HUMAnN Configuration](#advanced-humann-configuration)
    - [Progressive Cleanup Feature](#progressive-cleanup-feature)
  - [Output Files](#output-files)
    - [Main Output Structure](#main-output-structure)
    - [Analysis-Specific Outputs](#analysis-specific-outputs)
    - [Reports and Logs](#reports-and-logs)
  - [Troubleshooting](#troubleshooting)
    - [Common Issues](#common-issues)
    - [Getting Help](#getting-help)
    - [Performance Tips](#performance-tips)

## Overview

This pipeline (version 1.3.4) processes shotgun metagenomic data with automated quality filtering, host removal, read mapping, and taxonomic classification. It supports multiple analysis methods optimized for different research needs and runs on clusters and locally. Now includes standard profiles (local/conda/docker/singularity), `--outdir` support, CI-ready stub tests, and emitted reports (timeline/report/trace/DAG) under `results/pipeline_info/`.

Quick usage

```bash
nextflow run $(pwd)/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /path/to/FASTQ \
  --outdir $(pwd)/results \
  --filter_script $(pwd)/nextflow_scripts/common/phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases
```

Show help

```bash
nextflow run nextflow_scripts/metagenomics_pipeline.nf --help
```

## Run directory layout

All Makefile-driven runs write to `runs/<timestamp>/`:

- `runs/<timestamp>/logs/nextflow.log` – Nextflow log
- `runs/<timestamp>/work/` – Nextflow work dir (NXF_WORK)
- `runs/<timestamp>/results/` – Pipeline outputs (`--outdir`)
- `runs/<timestamp>/results/pipeline_info/` – timeline, report, trace, DAG

## Profiles and configs

This repo includes ready-to-use configuration profiles under `conf/`:

- `conf/local.config` – local defaults
- `conf/conda.config` – activate pre-existing conda envs (`nf-woltka`, `mpa`, `humann`)
- `conf/docker.config` – containerized runs
- `conf/singularity.config` – containerized runs
- `conf/tscc.config` – SLURM defaults for TSCC

See `docs/USAGE.md` for the complete parameters reference, TSCC command examples, and guidance for non-TSCC users.

## Makefile commands

Create tiny dataset:

```bash
make demo
```

Local stub test:

```bash
make test
```

Real conda run (example: Woltka):

```bash
make run-conda MODE=woltka FASTQ_DIR=$(pwd)/assets/test
```

> **Note**: This pipeline was developed collaboratively with AI assistance. The implementation focuses on reproducible, scalable metagenomics analysis workflows.

**Key Pipeline Steps:**
1. **Sample Detection**: Automatic detection and validation of paired-end FASTQ files
2. **Quality Filtering & Host Removal**: Uses fastp for quality filtering and minimap2 for host genome removal
3. **Analysis**: Choose from four methods:
   - **Woltka**: Read mapping with bowtie2 and taxonomic classification using WoL2 database
   - **Woltka + Functional**: Taxonomic classification plus comprehensive MetaCyc functional profiling with optional stratification
   - **MetaPhlan**: Marker gene-based taxonomic profiling with MetaPhlan 4
   - **HUMAnN**: Functional profiling with HUMAnN4 (includes MetaPhlan taxonomic profiling)
4. **Results Compilation**: Generates merged tables and comprehensive processing summaries


## Features

- **Multi-method Analysis**: Woltka (taxonomic), Woltka + Functional (taxonomic + functional), MetaPhlan, and HUMAnN4 support in a single pipeline
- **Advanced Functional Profiling**: Complete MetaCyc functional hierarchy (up to 18 functional levels) with optional taxonomic stratification
- **Interactive Setup**: Guided wizard handles all configuration automatically
- **Flexible Host Filtering**: Support for human (GRCh38), mouse (GRCm39), and phiX filtering
- **BIOM Table Generation**: Configurable coverage thresholds for Woltka analysis
- **Taxonomic Stratification**: Optional Method I stratification for combined taxonomic-functional analysis
- **Comprehensive Reporting**: Detailed logs and processing statistics
- **Resource Optimization**: Dynamic CPU allocation and memory management
- **Progressive Cleanup**: Optional intermediate file removal to save disk space
- **Resume Capability**: Nextflow resume functionality for interrupted runs

## Prerequisites

### Required Software

Before starting, ensure you have the following:

1. **Access to the TSCC cluster** with appropriate project permissions
2. **Conda installed** (see [Installing Conda](#installing-conda) if you don't have it)
3. **Nextflow**
   - Works with Java 11 when pinned: `export NXF_VER=24.10.5`
   - Or with newer Nextflow using Java 17+: set `export NXF_JAVA_HOME=$HOME/miniconda3/envs/nxf17` (see below)

The pipeline automatically manages all other dependencies through conda environments.

### Conda Environments

The pipeline uses three conda environments depending on your analysis method:

**Primary Environment (`nf-woltka`):**
- Python 3.9.19
- fastp 0.22.0
- minimap2 2.22
- samtools 1.15.1
- seqtk (latest)
- numpy 1.26.4
- scipy 1.12.0
- pandas 2.2.1
- woltka 0.1.6
- biom-format 2.1.15

**MetaPhlan Environment (`mpa`):**
- Python 3.8.20
- MetaPhlan 4.1.1
- bowtie2 2.5.4
- diamond 2.1.11
- numpy 1.24.4
- pandas 2.0.3
- scipy 1.10.1
- biom-format 2.1.16

**HUMAnN Environment (`humann`):**
- Python 3.7.12
- HUMAnN 4.0.0a1
- MetaPhlan 4.1.1
- bowtie2 2.5.4
- diamond 2.1.11
- numpy 1.21.6
- pandas 1.3.5
- scipy 1.7.3
- biom-format 2.1.16

**Additional Tools (available via TSCC modules):**
- bowtie2 2.4.2 (for Woltka analysis)

## Installation

### Installing Conda

If you don't have Conda installed, you can install it using the following steps:

```bash
# Make miniconda3 directory
mkdir -p ~/miniconda3

# Download the installer
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O ~/miniconda3/miniconda.sh

# Run the installer (agree to terms and confirm download location when prompted)
bash ~/miniconda3/miniconda.sh -b -u -p ~/miniconda3

# Remove installer
rm -rf ~/miniconda3/miniconda.sh

# Initialize conda in your bash shell
~/miniconda3/bin/conda init bash

# Source bashrc to activate changes
source ~/.bashrc

# Update all conda packages
conda update --all
```

### Quick Installation (All-in-One)

The pipeline includes environment files for easy installation. Create the required environments based on your analysis needs:

1. **Primary Environment (Required for all analyses):**
   ```bash
   conda env create -f envs/woltka.yml
   ```

2. **MetaPhlan Environment (Required for MetaPhlan and HUMAnN):**
   ```bash
   conda env create -f envs/mpa.yml
   ```

3. **HUMAnN Environment (Required for HUMAnN analysis):**
   ```bash
   conda env create -f envs/humann.yml
   ```

4. **Install Nextflow (pick one):**
   ```bash
   cd ~
   curl -s https://get.nextflow.io | bash
   chmod +x nextflow
   mkdir -p ~/bin
   mv nextflow ~/bin/
   echo 'export PATH=$PATH:~/bin' >> ~/.bashrc
   source ~/.bashrc
   # Option A: Java 11 compatible Nextflow
   echo 'export NXF_VER=24.10.5' >> ~/.bashrc
   # Option B: Use Java 17 for newer Nextflow
   conda create -n nxf17 -y -c conda-forge openjdk=17
   echo 'export NXF_JAVA_HOME=$HOME/miniconda3/envs/nxf17' >> ~/.bashrc
   ```

5. **Verify Installation:**
   ```bash
   # Check Nextflow
   nextflow -version
   
   # Check primary environment
   conda activate nf-woltka
   fastp --version
   minimap2 --version
   samtools --version
   woltka --version
   python -c "import numpy, scipy, pandas, biom; print('All packages available')"
   
   # Check MetaPhlan environment (if needed)
   conda activate mpa
   metaphlan --version
   
   # Check HUMAnN environment (if needed)
   conda activate humann
   humann --version
   ```

### MetaPhlAn Installation

The MetaPhlAn database and environment are already set up on TSCC. To use MetaPhlAn in the pipeline, you just need to create the conda environment:

```bash
# The envs/mpa.yml file is included
conda env create -f envs/mpa.yml

# Activate the environment
conda activate mpa
```

This will create an environment with the following exact versions:
- Python 3.8.20
- MetaPhlAn 4.1.1
- Bowtie2 2.5.4
- Diamond 2.1.11
- NumPy 1.24.4
- Pandas 2.0.3
- SciPy 1.10.1
- BIOM-format 2.1.16

The pipeline is already configured to use the lab's MetaPhlan database and settings. No additional configuration is needed.

To verify your installation, run these commands:
```bash
# Check MetaPhlAn version
metaphlan --version

# Check Python packages
python -c "import numpy; print('NumPy version:', numpy.__version__)"
python -c "import pandas; print('Pandas version:', pandas.__version__)"
python -c "import scipy; print('SciPy version:', scipy.__version__)"
python -c "import biom; print('BIOM-format version:', biom.__version__)"

# Check bowtie2 version
bowtie2 --version | head -n 1

# Check diamond version
diamond --version
```

### HUMAnN4 Installation

To run the functional profiling portion of the pipeline, you'll need to create a HUMAnN4 conda environment. The pipeline is configured to use an environment named `humann`.

```bash
# The envs/humann.yml file is included
conda env create -f envs/humann.yml

# Activate the environment
conda activate humann
```

This will create an environment with the following exact versions:
- Python 3.7.12
- HUMAnN 4.0.0.alpha.1 (via pip)
- MetaPhlAn 4.1.1 (via pip)
- Bowtie2 2.5.4
- Diamond 2.1.11
- NumPy 1.21.6
- Pandas 1.3.5
- SciPy 1.7.3
- BIOM-format 2.1.16

The pipeline is already configured to use the lab's HUMAnN databases and settings. No additional configuration is needed.

To verify your installation, run these commands:
```bash
# Check HUMAnN version
humann --version

# Check MetaPhlAn version
metaphlan --version

# Check Python packages
python -c "import numpy; print('NumPy version:', numpy.__version__)"
python -c "import pandas; print('Pandas version:', pandas.__version__)"
python -c "import scipy; print('SciPy version:', scipy.__version__)"
python -c "import biom; print('BIOM-format version:', biom.__version__)"

# Check bowtie2 version
bowtie2 --version | head -n 1

# Check diamond version
diamond --version
```

## TSCC Directory Structure

Before you begin, it's important to understand the directory structure on TSCC:

1. Shared projects space (databases, scripts, code examples, etc.):
   `/tscc/projects/ps-gilbertlab`

2. Scratch space (active workspace, cleared every 90 days):
   `/tscc/lustre/ddn/scratch/AD_username` Example: `/tscc/lustre/ddn/scratch/jtt009`

3. Home directory (100GB, for installing things, very small tasks):
   `/tscc/nfs/home/jtt009` or `~`

When running the pipeline, make sure you're working in the appropriate directory, typically the scratch space for active work.

## Pipeline Directory Structure

### TSCC Installation Structure

```
/tscc/projects/ps-gilbertlab/nf-metagenomics/
├── README.md                       # This documentation
├── docs/
│   └── USAGE.md                    # Complete usage and parameters reference
├── conf/                           # Execution configs
│   ├── conda.config
│   ├── docker.config
│   ├── local.config
│   ├── singularity.config
│   └── tscc.config
├── envs/                           # Conda environment definitions
│   ├── woltka.yml
│   ├── mpa.yml
│   └── humann.yml
├── nextflow_scripts/               # Pipeline scripts
│   ├── metagenomics_pipeline.nf    # Main Nextflow pipeline
│   ├── submit_pipeline.sh          # Example SLURM submission helper
│   ├── common/
│   ├── woltka/
│   ├── metaphlan/
│   └── humann/
├── nextflow.config                 # Base Nextflow config
├── nextflow_schema.json            # Parameters schema
├── Makefile                        # Local helpers (demo, test, run-conda)
└── assets/
    └── test/                       # Tiny demo dataset
```

### User Project Structure

When you set up a project, the wizard creates this structure:

```
your_project/
├── FASTQ/                          # Input directory (you create)
│   ├── sample1_R1.fastq.gz
│   ├── sample1_R2.fastq.gz
│   └── ...
├── setup_pipeline.py               # Copied from lab installation
├── validate_setup.py               # Copied from lab installation
├── PROJECT_config.config           # Generated by wizard
├── PROJECT_method_submit.sh        # Generated SLURM script
└── results/                        # Output directory (auto-created)
    ├── sample_list.tsv
    ├── processing_summary.csv
    ├── grch38-t2ty-phix-filtered-fastq/  # Filtered reads
    ├── woltka/                     # or metaphlan/ or humann/
    └── reports/                    # Detailed logs
```

## Pipeline Setup
### Quick start (TSCC)
```bash
# Create a logs directory for clean stdout/err and Nextflow driver log
mkdir -p logs

# Submit the sbatch helper (stdout/err will go to logs/, driver log to logs/nextflow.log)
sbatch /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/submit_pipeline.sh

# Or run Nextflow directly (no sbatch; logs still go to ./logs)
nextflow -log logs/nextflow.log run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
```

### Helpful commands
```bash
# Full flag list below; inline help also available
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf --help

# Validate and print current params (no execution)
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf --validate_params
```

### Notes
- Gilbert Lab install path for this repository: `/tscc/projects/ps-gilbertlab/nf-metagenomics`. External users should replace this with the absolute path to their own clone on their system/cluster.
- Use absolute paths for the pipeline, configs, and `--filter_script` when running from a separate project directory.
- Set `--filter_script` to match your host: `grch38-t2ty-phix-filter.sh` (human), `GRCm39-phix-filter.sh` (mouse), or `phix-filter.sh`.
- Use `-c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config` to activate lab conda envs (`nf-woltka`, `mpa`, `humann`) and `-c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config` for SLURM on TSCC.
- Only parameters relevant to the chosen `--analysis_method` are applied.
- Ensure `--outdir` points to a writable path (e.g., `/tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results`).

### For non-TSCC users
```bash
# Replace /path/to/your/clone with the absolute path to your repo clone
nextflow run /path/to/your/clone/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /path/to/your/project/FASTQ \
  --outdir /path/to/your/project/results \
  --filter_script /path/to/your/clone/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  -c /path/to/your/clone/conf/conda.config \
  -c /path/to/your/cluster/config.conf -resume
```
Notes for non-TSCC
- Ensure databases are accessible and update `--databases_dir` accordingly.
- If your cluster uses SLURM/SGE/etc., provide your own profile or config via `-c`.
- Conda environment names are `nf-woltka`, `mpa`, and `humann` by default; adjust if your envs differ.

### Full parameters and examples
For the complete parameters reference and examples for each method (Woltka, Woltka + Functional, MetaPhlAn, HUMAnN), see `docs/USAGE.md`.

## Usage

For the most up-to-date run instructions, validated parameters, and per-method examples, see `docs/USAGE.md`. To resume an interrupted run, append `-resume` to your command.


### Woltka Analysis

Woltka analysis provides taxonomic classification using the Web of Life (WoL2) database:

**Features:**
- Coverage statistics for each taxon
- Multiple BIOM table formats with different coverage thresholds
- Compatible with QIIME2, phyloseq, and other downstream analysis tools

**Output Files:**
- `combined-coverage-X.biom` - BIOM tables at different coverage thresholds
- Individual sample taxonomic profiles
- Coverage statistics per sample

**Configuration Options:**
- Coverage thresholds: `0,1,5,10,15,20` (default)
- Customizable through setup wizard

### Woltka + Functional Analysis

Woltka + Functional analysis combines taxonomic classification with comprehensive functional profiling using the MetaCyc database:

**Features:**
- Complete MetaCyc functional hierarchy (up to 18 functional levels)
- Taxonomic classification using WoL2 database (same as standard Woltka)
- Optional taxonomic stratification (Method I) for combined taxonomic-functional analysis
- Coord-match gene-level profiling for high-resolution functional assignment

**Functional Hierarchy Levels:**
The pipeline generates functional profiles across the complete MetaCyc hierarchy:
- **Core pathway analysis**: Gene → Protein → Functional Gene → Pathway
- **Enzyme analysis**: Protein → Enzymatic Reaction → Reaction
- **Pathway organization**: Pathway → Super Pathway → Pathway Type
- **Chemical compounds**: Reaction → Left/Right Compounds → Compound Types
- **Regulatory networks**: Enzyme → Regulation → Regulator
- **Cross-references**: Gene Ontology (GO) terms, EC numbers
- **Pathway coverage**: Quantitative pathway completeness assessment

**Stratification Options:**
When stratification is enabled, functional profiles are stratified by taxonomic rank:
- **Genome-level (none)**: Maximum resolution, strain-specific functional analysis
- **LCA-based (free)**: Biologically informed assignment that handles gene homology (RECOMMENDED)
- **Species-level**: Good balance of resolution and interpretability
- **Genus/Family-level**: Broader functional patterns

**Output Files:**
- **Taxonomic results**: Same as standard Woltka analysis
- **Functional results**: `functional_merged/merged_*.biom` tables for each functional level
- **Per-sample functional directories**: `woltka/functional/{sample}/metacyc/` containing:
  - `{sample}_pathway.biom` - Primary pathway abundances
  - `{sample}_protein.biom` - Protein-level abundances
  - `{sample}_reaction.biom` - Reaction-level abundances
  - `{sample}_compound.biom` - Chemical compound abundances
  - `{sample}_pathway_coverage.biom` - Pathway completeness metrics
  - Additional hierarchy levels (enzrxn, regulation, GO, EC, etc.)

**Configuration Options:**
- Stratification enabled/disabled via setup wizard
- Taxonomic rank selection for stratification
- All standard Woltka coverage thresholds apply to taxonomic results

### MetaPhlan Analysis  

MetaPhlan provides efficient marker-gene based taxonomic profiling:

**Features:**
- Fast taxonomic classification using unique clade markers
- Species-level resolution in most cases  
- Optional viral organism inclusion
- Support for GTDB taxonomy conversion
- Merged profile generation across all samples

**Output Files:**
- Individual sample profiles: `{sample}_profile.txt`
- Merged profile: `combined-merged_profiles.txt`
- Optional GTDB-converted profiles

#### MetaPhlan Configuration

MetaPhlan settings are configured through the setup wizard or can be customized in configuration files:

- **Database**: Uses lab's MetaPhlan database (automatically detected)
- **Index**: `latest` (automatically selects most recent available)
- **Viral inclusion**: Optional (configure via wizard)
- **Unclassified estimation**: Enabled by default
- **GTDB taxonomy**: Optional conversion for merged results

### HUMAnN Functional Profiling Analysis

HUMAnN provides comprehensive functional profiling of microbial communities, combining taxonomic and functional analysis:

**Features:**
- Integrated MetaPhlan4 taxonomic profiling
- Gene family abundance quantification
- Metabolic pathway reconstruction
- Reaction abundance estimation
- Multiple normalization options
- Cross-sample comparison capabilities

**Analysis Workflow:**
1. **Quality Control**: Same as other methods (fastp + host removal)
2. **Taxonomic Profiling**: MetaPhlan4 generates species profiles
3. **Functional Mapping**: Unmapped reads aligned to functional databases
4. **Quantification**: Gene families, pathways, and reactions quantified
5. **Merging**: Results combined across all samples

#### HUMAnN Output Files

**Per-sample files:**
- `{sample}_0.log` - Runtime log and statistics
- `{sample}_1_metaphlan_profile.tsv` - Taxonomic profile
- `{sample}_2_genefamilies.tsv` - Gene family abundances (CPM normalized)
- `{sample}_3_reactions.tsv` - Reaction abundances
- `{sample}_4_pathabundance.tsv` - Pathway abundances

**Merged files:**
- `merged_genefamilies.tsv` - Gene families across all samples
- `merged_reactions.tsv` - Reactions across all samples  
- `merged_pathabundance.tsv` - Pathways across all samples

**Optional MetaPhlan profiles:**
- Individual taxonomic profiles in `metaphlan/` directory
- Merged taxonomic profile (if enabled via setup wizard)

#### Advanced HUMAnN Configuration

HUMAnN settings are configured through the setup wizard with the following options:

- **Normalization** (use HUMAnN CLI strings; quote values with spaces):
  - "Adjusted CPMs" (default)
  - "Adjusted RPKs"
  - "RPKs"
  - "Counts"
- **Memory Usage**: `minimum` or `maximum`
- **MetaPhlan Profile Merging**: Optional generation of merged taxonomic profiles
- **Database Paths**: Automatically configured for lab's HUMAnN4 installation
  
Legacy note: Legacy tokens are no longer supported; use the exact HUMAnN strings.

### Progressive Cleanup Feature

The pipeline includes an optional progressive cleanup feature to manage disk space efficiently:

**How It Works:**
- Removes intermediate files immediately after they're no longer needed
- Maintains all final output files and important logs
- Runs throughout pipeline execution, not just at the end
- Provides detailed cleanup logging for transparency

**Files Removed:**
- Temporary SAM/BAM files from read mapping
- Intermediate FASTQ files from filtering steps  
- Temporary bowtie2 index files
- HUMAnN temporary directories after processing

**Configuration:**
Progressive cleanup is configured during the setup wizard or can be enabled in configuration files:
```bash
# In configuration file
params.cleanup_intermediate = true
```

**Monitoring:**
Check cleanup progress in the generated reports:
```bash
tail -f results/reports/CLEANUP/progressive_cleanup.log
```

**Important:** All final analysis results, logs, and summary files are preserved regardless of cleanup settings.

## Output Files

The pipeline creates a well-organized output structure in your specified results directory:

### Main Output Structure
```
results/
├── sample_list.tsv                 # Detected input samples
├── processing_summary.csv          # Overall statistics
├── {filter}-filtered-fastq/        # Quality-filtered reads
├── {method}/                       # Analysis results (woltka/metaphlan/humann)
└── reports/                        # Detailed logs and metrics
```

### Analysis-Specific Outputs

**Woltka Analysis:**
- `woltka/taxonomy/combined-coverage-X.biom` - BIOM tables at different coverage thresholds
- `woltka/taxonomy/{sample}/` - Individual sample taxonomic profiles
- `woltka/taxonomy/{sample}_processed.cov` - Coverage statistics

**Woltka + Functional Analysis:**
- **Taxonomic outputs**: Same as standard Woltka analysis in `woltka/taxonomy/`
- **Functional outputs**:
  - `woltka/functional_merged/merged_*.biom` - Cross-sample functional tables (18 levels)
  - `woltka/functional/{sample}/metacyc/` - Per-sample functional results:
    - `{sample}_pathway.biom` - Primary pathway abundances  
    - `{sample}_protein.biom` - Protein-level abundances
    - `{sample}_reaction.biom` - Reaction-level abundances
    - `{sample}_compound.biom` - Chemical compound abundances
    - `{sample}_pathway_coverage.biom` - Pathway completeness
    - Additional levels: enzrxn, regulation, GO, EC, super_pathway, pathway_type, etc.

**MetaPhlan Analysis:**
- `metaphlan/{sample}_profile.txt` - Individual taxonomic profiles
- `metaphlan/combined-merged_profiles.txt` - Merged profile across samples

**HUMAnN Analysis:**
- `humann/{sample}_2_genefamilies.tsv` - Gene family abundances
- `humann/{sample}_3_reactions.tsv` - Reaction abundances 
- `humann/{sample}_4_pathabundance.tsv` - Pathway abundances
- `humann/merged/merged_*.tsv` - Cross-sample merged results
- `metaphlan/{sample}_profile.tsv` - Taxonomic profiles from HUMAnN

### Reports and Logs
- `reports/QUALITY_FILTERING_AND_HOST_REMOVAL/` - Filtering statistics
- `reports/{METHOD}_*/` - Analysis-specific logs
- `reports/CLEANUP/` - Progressive cleanup logs (if enabled)

## Troubleshooting

### Common Issues

**Setup and Configuration:**
- **Missing environments**: Run the setup wizard, which will show exact `conda env create` commands for missing environments
- **File not found errors**: Ensure FASTQ files follow the pattern `{sample}_R1.fastq.gz` and `{sample}_R2.fastq.gz`
- **Permission errors**: Check that you have write access to your output directory

**Runtime Issues:**
- **Memory errors**: The pipeline auto-configures memory; contact your system administrator if persistent
- **SLURM job failures**: Check `.out` and `.err` files for SLURM-specific issues
- **Resume failures**: Use `-resume` flag to continue interrupted pipelines

**Analysis-Specific:**
- **Low alignment rates**: Verify you selected the correct host filter for your sample type
- **Empty BIOM tables**: Check coverage thresholds are appropriate for your data
- **Missing merged files**: Ensure you have multiple samples for merging processes

### Getting Help

1. **Check the setup wizard output** for environment and configuration issues
2. **Review SLURM logs** (`.out` and `.err` files) for job-specific errors  
3. **Examine Nextflow logs** (`.nextflow.log`) for pipeline execution details
4. **Contact your system administrator** for cluster-specific issues

### Performance Tips

- Use the setup wizard's resource recommendations for your sample count
- Enable progressive cleanup for large datasets to save disk space
- Use the resume functionality (`-resume`) for interrupted runs
- Consider the analysis method based on your research goals:
  - **Woltka**: Most detailed taxonomic resolution
  - **Woltka + Functional**: Combined taxonomic and functional analysis with MetaCyc database
  - **MetaPhlan**: Fastest taxonomic profiling  
  - **HUMAnN**: Comprehensive functional analysis with gene families and pathways

## Continuous Integration

This repository includes CI that performs linting and stub-run tests on every push/PR:

- ShellCheck over scripts under `nextflow_scripts/`
- YAML linting for repository YAML
- Stub-run execution via Nextflow with `-profile test,conda` and `-profile test,docker`

See `.github/workflows/ci.yml` for details.

## Citation

If you use this pipeline, please cite it. See `CITATION.cff` for the software citation metadata.