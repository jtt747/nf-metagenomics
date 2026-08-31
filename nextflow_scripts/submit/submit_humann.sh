#!/bin/bash
#SBATCH --job-name=PROJECT_humann
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=72:00:00
#SBATCH --array=1
#SBATCH --mem=64G
#SBATCH -p condo
#SBATCH -q condo
#SBATCH -A csd775
#SBATCH --mail-type=BEGIN,END
#SBATCH --mail-user=YOUR_EMAIL@ucsd.edu
#SBATCH --output=logs/PROJECT_humann_%j.out
#SBATCH --error=logs/PROJECT_humann_%j.err

# Change PROJECT, YOUR_EMAIL, YOUR_USERNAME, and PROJECT in the paths below.
# Host filter (human default):
#   mouse  GRCm39-phix-filter.sh
#   PhiX   phix-filter.sh
#
# humann_version + metaphlan_index must match:
#   "4"  with  mpa_vOct22_CHOCOPhlAnSGB_202403
#   "3"  with  mpa_vJun23_CHOCOPhlAnSGB_202307   (HUMAnN 3.9)

mkdir -p logs

nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method humann \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --humann.humann_version "4" \
  --humann.metaphlan_index mpa_vOct22_CHOCOPhlAnSGB_202403 \
  --humann.count_normalization "Adjusted CPMs" \
  --humann.memory_use maximum \
  --humann.merge_metaphlan_profiles true \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
