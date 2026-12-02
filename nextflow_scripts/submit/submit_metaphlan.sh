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
#   cow    cow-taurus-indicus-filter.sh
#   PhiX   phix-filter.sh
#
# metaphlan_version  "4.1" (mpa env), "4.2" (mpa42 env, needed for vJan25) or "4.2.6" (mpa426 env, vJan26)
# index              "latest", or e.g. mpa_vJun23_CHOCOPhlAnSGB_202403 (4.1), mpa_vJan25_CHOCOPhlAnSGB_202503 (4.2)
#                    or mpa_vJan26_CHOCOPhlAnSGB_202605 (4.2.6)
#                    for 4.2 also add: --metaphlan.database_dir /tscc/projects/ps-gilbertlab/databases/metaphlan_4.2.4
#                    for 4.2.6:        --metaphlan.database_dir /tscc/projects/ps-gilbertlab/databases/metaphlan_4.2.6
# keep_alignments    true to publish the SAM/bowtie2 files. For strain-level analysis use
#                    submit_strainphlan.sh instead (MetaPhlAn 4.2.6 + StrainPhlAn in one run)
# stat_q             robust-average quantile (default 0.2, range 0 to 1)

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
  --metaphlan.stat_q 0.2 \
  --max_concurrent_samples 4 --keep_filtered_fastq true \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
