#!/usr/bin/env bash
set -euo pipefail
# MetaPhlan Profiling Script
# This script runs MetaPhlan on paired-end filtered reads to generate taxonomic profiles
# It concatenates the reads and runs MetaPhlan

sample_id=$1 # Sample ID
r1_file=$2 # Filtered R1 fastq file
r2_file=$3 # Filtered R2 fastq file
output_dir=$4 # Output directory
num_cpus=${5:-32}  # Use the provided number of CPUs, or default to 32 if not provided

# Initialize conda environment efficiently
eval "$(conda shell.bash hook)" 2>/dev/null || source ~/.bashrc
conda activate mpa

# Check if input files exist and are not empty
if [ ! -s "$r1_file" ] || [ ! -s "$r2_file" ]; then
    echo "Error: Input files do not exist or are empty."
    exit 1
fi

# Create necessary directories
mkdir -p "${output_dir}/metaphlan"
mkdir -p "${output_dir}/${sample_id}"

# Check for available memory - MetaPhlan 4 requires at least 15GB
AVAILABLE_MEMORY=$(free -g | awk '/^Mem:/{print $7}')
if [ "${AVAILABLE_MEMORY}" -lt 15 ]; then
    echo "Warning: MetaPhlan 4 recommends at least 15GB of available memory. Current available: ${AVAILABLE_MEMORY}GB"
fi

# Get MetaPhlan database settings from environment variables if set
# Otherwise, use defaults
METAPHLAN_DB_DIR="${METAPHLAN_DATABASE_DIR:-${DATABASES_DIR}/metaphlan_database_nextflow}"
METAPHLAN_INDEX="${METAPHLAN_INDEX:-mpa_vJun23_CHOCOPhlAnSGB_202403}"
ADD_VIRUSES_FLAG="--add_viruses"
UNCLASSIFIED_FLAG="--unclassified_estimation"

# Check if add_viruses flag should be disabled
if [ "${METAPHLAN_ADD_VIRUSES}" = "false" ]; then
    ADD_VIRUSES_FLAG=""
fi

# Check if unclassified estimation flag should be disabled
if [ "${METAPHLAN_UNCLASSIFIED}" = "false" ]; then
    UNCLASSIFIED_FLAG=""
fi

# Check if database is installed
if [ ! -d "${METAPHLAN_DB_DIR}" ] || [ ! -f "${METAPHLAN_DB_DIR}/${METAPHLAN_INDEX}.pkl" ]; then
    # Try standard TSCC location for metaphlan database
    TSCC_DB_DIR="/tscc/projects/ps-gilbertlab/databases/metaphlan_database_nextflow"
    if [ -d "${TSCC_DB_DIR}" ] && [ -f "${TSCC_DB_DIR}/${METAPHLAN_INDEX}.pkl" ]; then
        METAPHLAN_DB_DIR="${TSCC_DB_DIR}"
        BOWTIE2DB_ARG="--bowtie2db ${METAPHLAN_DB_DIR}"
    else
        BOWTIE2DB_ARG=""
    fi
else
    BOWTIE2DB_ARG="--bowtie2db ${METAPHLAN_DB_DIR}"
fi

# Get the number of reads in the input fastq files for unclassified estimation
TOTAL_READS=$(( $(zcat "$r1_file" | wc -l) / 4 ))

# Concatenate paired-end reads for MetaPhlan
COMBINED_FASTQ="${output_dir}/metaphlan/${sample_id}_combined.fastq.gz"
zcat "$r1_file" "$r2_file" | gzip > "${COMBINED_FASTQ}"

# Define bowtie2 output file path for later cleanup
BOWTIE2_OUT="${output_dir}/metaphlan/${sample_id}_bowtie2.bz2"

# Determine whether to keep alignment artifacts (SAM + bowtie2)
KEEP_ALIGNMENTS="${KEEP_ALIGNMENTS:-false}"
SAM_OUT="${output_dir}/metaphlan/${sample_id}.sam.bz2"
SAM_ARG=""

if [ "${KEEP_ALIGNMENTS}" = "true" ]; then
    SAM_ARG="-s ${SAM_OUT}"
fi

# Run MetaPhlan on concatenated reads
set -o pipefail

metaphlan "${COMBINED_FASTQ}" \
    --input_type fastq \
    --bowtie2out "${BOWTIE2_OUT}" \
    ${SAM_ARG} \
    ${BOWTIE2DB_ARG} \
    --nproc ${num_cpus} \
    --sample_id "${sample_id}" \
    --index ${METAPHLAN_INDEX} \
    ${ADD_VIRUSES_FLAG} \
    --unclassified_estimation \
    ${UNCLASSIFIED_FLAG} \
    --nreads ${TOTAL_READS} \
    -o "${output_dir}/metaphlan/${sample_id}_profile.txt" 2>&1 | tee ${output_dir}/metaphlan/${sample_id}_metaphlan.log

# Check metaphlan exit status
if [ $? -ne 0 ]; then
    echo "Error: metaphlan failed"
    exit 1
fi

# Check if metaphlan output file exists
if [ ! -f "${output_dir}/metaphlan/${sample_id}_profile.txt" ]; then
    echo "Error: metaphlan output file does not exist."
    exit 1
fi

# Clean up intermediate files
rm -f "${COMBINED_FASTQ}"

if [ "${KEEP_ALIGNMENTS}" != "true" ]; then
    rm -f "${BOWTIE2_OUT}"
    rm -f "${SAM_OUT}"
fi

find "${output_dir}/metaphlan" -name "${sample_id}*.tmp.*" -type f -delete 2>/dev/null || true

# Create marker for completion
touch ${output_dir}/metaphlan/${sample_id}_metaphlan_completed

# Deactivate conda environment
conda deactivate 