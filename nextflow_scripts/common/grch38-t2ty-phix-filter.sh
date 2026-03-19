#!/usr/bin/env bash
set -euo pipefail
sample_id=$1 # Sample ID
forward=$2
reverse=$3
output_dir=$4
threads=${5:-32}

# Initialize conda environment efficiently
eval "$(conda shell.bash hook)" 2>/dev/null || source ~/.bashrc
conda activate nf-woltka

# Create the necessary directories
mkdir -p "${output_dir}"
mkdir -p "${output_dir%/*}/logs"

# First filtering: GRCh38
fastp -i "$forward" \
 -I "$reverse" \
 --detect_adapter_for_pe \
 -l 100 \
 -w ${threads} \
 -j "${output_dir%/*}/logs/${sample_id}.fastp.json" \
 -h "${output_dir%/*}/logs/${sample_id}.fastp.html" \
 --stdout \
 | minimap2 -t ${threads} -ax sr ${DATABASES_DIR}/human/grch38_v2.mmi - -a \
 | tee >(samtools flagstat -@ ${threads} - > "${output_dir%/*}/logs/${sample_id}_grch38.flagstat.txt") \
 | samtools fastq \
 -@ ${threads} \
 -f 12 \
 -F 256 \
 -1 "${output_dir}/${sample_id}_R1.intermediate.fastq.gz" \
 -2 "${output_dir}/${sample_id}_R2.intermediate.fastq.gz"

# Check if first filtering output files were created
if [ ! -f "${output_dir}/${sample_id}_R1.intermediate.fastq.gz" ] || [ ! -f "${output_dir}/${sample_id}_R2.intermediate.fastq.gz" ]; then
    echo "Error: First filtering output files were not created."
    exit 1
fi

# Second filtering: t2ty-phix
minimap2 -t ${threads} -ax sr ${DATABASES_DIR}/human/t2ty-phix-db-may2024.mmi "${output_dir}/${sample_id}_R1.intermediate.fastq.gz" "${output_dir}/${sample_id}_R2.intermediate.fastq.gz" -a \
 | tee >(samtools flagstat -@ ${threads} - > "${output_dir%/*}/logs/${sample_id}_t2ty-phix.flagstat.txt") \
 | samtools fastq \
 -@ ${threads} \
 -f 12 \
 -F 256 \
 -1 "${output_dir}/${sample_id}_R1.trimmed.fastq.gz" \
 -2 "${output_dir}/${sample_id}_R2.trimmed.fastq.gz"

# Remove intermediate files
rm -f "${output_dir}/${sample_id}_R1.intermediate.fastq.gz" "${output_dir}/${sample_id}_R2.intermediate.fastq.gz"

# Check if final output files were created
if [ ! -f "${output_dir}/${sample_id}_R1.trimmed.fastq.gz" ] || [ ! -f "${output_dir}/${sample_id}_R2.trimmed.fastq.gz" ]; then
    echo "Error: Final output files were not created."
    exit 1
fi

# Deactivate the conda environment
conda deactivate