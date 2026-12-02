#!/bin/bash
#SBATCH --job-name=PROJECT_host_depletion
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=1
#SBATCH --mem=64G
#SBATCH -p condo
#SBATCH -q condo
#SBATCH -A csd775
#SBATCH --mail-type=BEGIN,END
#SBATCH --mail-user=YOUR_EMAIL@ucsd.edu
#SBATCH --output=logs/PROJECT_host_depletion_%j.out
#SBATCH --error=logs/PROJECT_host_depletion_%j.err

# Change PROJECT, YOUR_EMAIL, YOUR_USERNAME, and PROJECT in the paths below.
# This method needs a *-hostonly.sh filter (no fastp). Human default:
#   mouse  GRCm39-phix-hostonly.sh
#   cow    cow-taurus-indicus-hostonly.sh
#   PhiX   phix-hostonly.sh

mkdir -p logs

nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method host_depletion \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-hostonly.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --max_concurrent_samples 4 \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
