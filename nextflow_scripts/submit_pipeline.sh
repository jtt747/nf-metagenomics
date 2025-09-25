#!/bin/bash
#SBATCH --job-name=nextflow_pipeline       # Job name
#SBATCH --nodes=1                          # Number of nodes
#SBATCH --ntasks=1                         # Number of tasks
#SBATCH --cpus-per-task=4                  # CPUs per task
#SBATCH --time=24:00:00                    # Time limit (24 hours)
#SBATCH --array=1                          # Job array (single task in this case)
#SBATCH --mem=8G                           # Memory allocation
#SBATCH -p condo                           # Partition name
#SBATCH -q condo                           # Queue name
#SBATCH -A csd775                          # Account name
#SBATCH --mail-type=BEGIN,END              # Send email at BEGIN and END
#SBATCH --mail-user=AD_USERNAME@ucsd.edu        # Email for notifications
#SBATCH --output=logs/metagenomics_pipeline_%j.out  # Standard output
#SBATCH --error=logs/metagenomics_pipeline_%j.err   # Standard error log

# NOTE: SBATCH resources here apply ONLY to the Nextflow driver (this job),
#       not to individual pipeline tasks. Task CPU/mem come from `tscc.config`
#       and the pipeline's process settings.

# Run the pipeline
# Examples (by method)

# Woltka (taxonomic)
mkdir -p logs
nextflow -log logs/nextflow.log run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --coverage_thresholds "0,1,5,10,15,20" \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume

# Resume the pipeline
# nextflow run metagenomics_pipeline.nf -resume