#!/usr/bin/env bash
set -eo pipefail
sample_id=$1
forward=$2 
reverse=$3
output_dir=$4

# Initialize conda robustly (works in non-interactive shells)
# Temporarily allow unset vars to avoid failures in sourced bashrc scripts
set +u
eval "$(conda shell.bash hook)" 2>/dev/null || {
    [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ] && source "$HOME/miniconda3/etc/profile.d/conda.sh" || true
}
set -u

# activate conda environment
conda activate nf-woltka

echo "The sample name is $sample_id"
echo "The R1 file is $forward"
echo "The R2 file is $reverse"
echo "The output directory is $output_dir"

# Create the necessary directories
mkdir -p "${output_dir}"
mkdir -p "${output_dir%/*}/logs"

# Run fastp, minimap2, and samtools pipeline
fastp -i "$forward" \
-I "$reverse" \
--detect_adapter_for_pe \
-l 100 \
-w 32 \
-j "${output_dir%/*}/logs/${sample_id}.fastp.json" \
-h "${output_dir%/*}/logs/${sample_id}.fastp.html" \
--stdout \
| minimap2 -t 32 -ax sr ${DATABASES_DIR}/phix/phix-db.mmi - -a \
| tee >(samtools flagstat -@ 32 - > "${output_dir%/*}/logs/${sample_id}_phix.flagstat.txt") \
| samtools fastq \
-@ 32 \
-f 12 \
-F 256 \
-1 "${output_dir}/${sample_id}_R1.trimmed.fastq.gz" \
-2 "${output_dir}/${sample_id}_R2.trimmed.fastq.gz"

# Check if output files were created
if [ ! -f "${output_dir}/${sample_id}_R1.trimmed.fastq.gz" ] || [ ! -f "${output_dir}/${sample_id}_R2.trimmed.fastq.gz" ]; then
    echo "Error: Output files were not created."
    exit 1
fi

# Deactivate the conda environment
conda deactivate