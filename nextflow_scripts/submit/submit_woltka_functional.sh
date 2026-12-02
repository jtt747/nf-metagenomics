#!/bin/bash
#SBATCH --job-name=PROJECT_woltka_functional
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
#SBATCH --output=logs/PROJECT_woltka_functional_%j.out
#SBATCH --error=logs/PROJECT_woltka_functional_%j.err

# Change PROJECT, YOUR_EMAIL, YOUR_USERNAME, and PROJECT in the paths below.
# Host filter (human default):
#   mouse  GRCm39-phix-filter.sh
#   cow    cow-taurus-indicus-filter.sh
#   PhiX   phix-filter.sh
#
# stratification_enabled  true = also report which taxa contribute each function
# stratification_rank     free (recommended) | none | species | genus | family

mkdir -p logs

nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka_functional \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --coverage_thresholds "0,1,5,10,15,20" \
  --woltka.functional.stratification_enabled false \
  --woltka.functional.stratification_rank free \
  --max_concurrent_samples 4 --keep_filtered_fastq true \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
