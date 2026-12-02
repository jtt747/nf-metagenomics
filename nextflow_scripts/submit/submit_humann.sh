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
#   cow    cow-taurus-indicus-filter.sh
#   PhiX   phix-filter.sh
#
# humann_version + metaphlan_index + ChocoPhlAn tree must match:
#   "4"  with  mpa_vOct22_CHOCOPhlAnSGB_202403
#        (nucleotide/protein DBs default to ${databases_dir}/dbhumann4_nextflow/)
#   "3"  with  mpa_vJun23_CHOCOPhlAnSGB_202307 or mpa_vJun23_CHOCOPhlAnSGB_202403
#        AND explicit HUMAnN 3.9 DB paths — version alone does not switch ChocoPhlAn:
#          --humann.nucleotide_db /tscc/projects/ps-gilbertlab/databases/humann3.9/chocophlan
#          --humann.protein_db /tscc/projects/ps-gilbertlab/databases/humann3.9/uniref
#          --humann.utility_mapping_db /tscc/projects/ps-gilbertlab/databases/humann3.9/utility_mapping
# --metaphlan.stat_q controls the MetaPhlAn step inside HUMAnN (robust-average quantile, default 0.2, range 0 to 1)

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
  --metaphlan.stat_q 0.2 \
  --max_concurrent_samples 4 --keep_filtered_fastq false \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
