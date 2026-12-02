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

# First filtering: Bos taurus
fastp -i "$forward" \
 -I "$reverse" \
 --detect_adapter_for_pe \
 -l 100 \
 -w ${threads} \
 -j "${output_dir%/*}/logs/${sample_id}.fastp.json" \
 -h "${output_dir%/*}/logs/${sample_id}.fastp.html" \
 --stdout \
 | minimap2 -t ${threads} -ax sr ${DATABASES_DIR}/cow/taurus-db.mmi - -a \
 | tee >(samtools flagstat -@ 2 - > "${output_dir%/*}/logs/${sample_id}_taurus.flagstat.txt") \
 | samtools fastq \
 -@ ${threads} \
 -f 12 \
 -F 256 \
 -1 "${output_dir}/${sample_id}_R1.taurus.intermediate.fastq.gz" \
 -2 "${output_dir}/${sample_id}_R2.taurus.intermediate.fastq.gz"

# Check if first filtering output files were created
if [ ! -f "${output_dir}/${sample_id}_R1.taurus.intermediate.fastq.gz" ] || [ ! -f "${output_dir}/${sample_id}_R2.taurus.intermediate.fastq.gz" ]; then
    echo "Error: First filtering output files were not created."
    exit 1
fi

# Second filtering: Bos indicus
minimap2 -t ${threads} -ax sr ${DATABASES_DIR}/cow/indicus-db.mmi "${output_dir}/${sample_id}_R1.taurus.intermediate.fastq.gz" "${output_dir}/${sample_id}_R2.taurus.intermediate.fastq.gz" -a \
 | tee >(samtools flagstat -@ 2 - > "${output_dir%/*}/logs/${sample_id}_indicus.flagstat.txt") \
 | samtools fastq \
 -@ ${threads} \
 -f 12 \
 -F 256 \
 -1 "${output_dir}/${sample_id}_R1.intermediate.fastq.gz" \
 -2 "${output_dir}/${sample_id}_R2.intermediate.fastq.gz"

# Remove first-pass intermediate files
rm -f "${output_dir}/${sample_id}_R1.taurus.intermediate.fastq.gz" "${output_dir}/${sample_id}_R2.taurus.intermediate.fastq.gz"

# Check if second filtering output files were created
if [ ! -f "${output_dir}/${sample_id}_R1.intermediate.fastq.gz" ] || [ ! -f "${output_dir}/${sample_id}_R2.intermediate.fastq.gz" ]; then
    echo "Error: Second filtering output files were not created."
    exit 1
fi

# Third filtering: T2T-Y + PhiX
minimap2 -t ${threads} -ax sr ${DATABASES_DIR}/human/t2ty-phix-db-may2024.mmi "${output_dir}/${sample_id}_R1.intermediate.fastq.gz" "${output_dir}/${sample_id}_R2.intermediate.fastq.gz" -a \
 | tee >(samtools flagstat -@ 2 - > "${output_dir%/*}/logs/${sample_id}_t2ty-phix.flagstat.txt") \
 | samtools fastq \
 -@ ${threads} \
 -f 12 \
 -F 256 \
 -1 "${output_dir}/${sample_id}_R1.trimmed.fastq.gz" \
 -2 "${output_dir}/${sample_id}_R2.trimmed.fastq.gz"

# Remove second-pass intermediate files
rm -f "${output_dir}/${sample_id}_R1.intermediate.fastq.gz" "${output_dir}/${sample_id}_R2.intermediate.fastq.gz"

# Check if final output files were created
if [ ! -f "${output_dir}/${sample_id}_R1.trimmed.fastq.gz" ] || [ ! -f "${output_dir}/${sample_id}_R2.trimmed.fastq.gz" ]; then
    echo "Error: Final output files were not created."
    exit 1
fi

# Deactivate the conda environment
conda deactivate
