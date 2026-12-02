#!/bin/bash
#SBATCH --job-name=PROJECT_strainphlan
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=72:00:00
#SBATCH --array=1
#SBATCH --mem=8G
#SBATCH -p condo
#SBATCH -q condo
#SBATCH -A csd775
#SBATCH --mail-type=BEGIN,END
#SBATCH --mail-user=YOUR_EMAIL@ucsd.edu
#SBATCH --output=logs/PROJECT_strainphlan_%j.out
#SBATCH --error=logs/PROJECT_strainphlan_%j.err

# Change PROJECT, YOUR_EMAIL, YOUR_USERNAME, and PROJECT in the paths below.
# This job only runs the Nextflow driver; every step is its own SLURM job (conf/tscc.config).
# Host filter (human default):
#   mouse  GRCm39-phix-filter.sh
#   cow    cow-taurus-indicus-filter.sh
#   PhiX   phix-filter.sh
#
# Runs MetaPhlAn 4.2.6 (mpa426 env) on the vJan26 database, then StrainPhlAn. Install the
# database once with nextflow_scripts/submit/download_metaphlan_db.sh (docs/INSTALL.md).
#
# strainphlan.clades           auto = a tree for every SGB StrainPhlAn can reconstruct in >= 4 samples
#                              (can be hundreds in gut data; cap with --strainphlan.max_clades N),
#                              or SGB IDs from the profile: "t__SGB4933,t__SGB1877"
#                              (or --strainphlan.clade_list clades.txt, one per line)
# strainphlan.reference_sheet  optional TSV clade<TAB>genome[<TAB>name]: isolates or your own MAGs
#                              to place in the trees, e.g.  t__SGB4933  /path/MAG_0012.fa.gz  MAG_0012
#
# Tree settings default to the published StrainPhlAn 4 strain-sharing configuration
# (--sample_with_n_markers 10 --phylophlan_mode accurate --mutation_rates; Valles-Colomer et al.
# 2023 Nature; Lu et al. 2026 Nat Commun) and the SAMs are published under metaphlan/metaphlan/.
# For StrainPhlAn's own defaults instead: --strainphlan.phylophlan_mode fast
#   --strainphlan.sample_with_n_markers 20 --strainphlan.mutation_rates false
# To skip publishing the SAMs (they stay in work/): --strainphlan.keep_alignments false
# Every --strainphlan.* key you leave out keeps its default (docs/PARAMETERS.md).

mkdir -p logs

nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method strainphlan \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --strainphlan.database_dir /tscc/projects/ps-gilbertlab/databases/metaphlan_4.2.6 \
  --strainphlan.index mpa_vJan26_CHOCOPhlAnSGB_202605 \
  --strainphlan.clades auto \
  --strainphlan.phylophlan_mode accurate \
  --strainphlan.sample_with_n_markers 10 \
  --strainphlan.mutation_rates true \
  --strainphlan.keep_alignments true \
  --metaphlan.stat_q 0.2 \
  --max_concurrent_samples 4 --keep_filtered_fastq true \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
