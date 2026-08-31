#!/bin/bash
#SBATCH --job-name=PROJECT_metaphlan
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
#SBATCH --output=logs/PROJECT_metaphlan_%j.out
#SBATCH --error=logs/PROJECT_metaphlan_%j.err

# Change PROJECT, YOUR_EMAIL, YOUR_USERNAME, and PROJECT in the paths below.
# Host filter (human default):
#   mouse  GRCm39-phix-filter.sh
#   PhiX   phix-filter.sh
#
# metaphlan_version  "4.1" (mpa env) or "4.2" (mpa42 env, needed for vJan25)
# index              "latest", or e.g. mpa_vJan25_CHOCOPhlAnSGB_202503
# keep_alignments    true if you plan to run StrainPhlAn later

mkdir -p logs

nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method metaphlan \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --metaphlan.metaphlan_version "4.1" \
  --metaphlan.index latest \
  --metaphlan.keep_alignments false \
  --metaphlan.unclassified_estimation true \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
