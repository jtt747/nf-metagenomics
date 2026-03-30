#!/usr/bin/env bash
set -euo pipefail
# Host-depletion only filter: GRCm39 + PhiX (mouse)
# Runs minimap2 on raw reads WITHOUT fastp quality trimming.
# Intended for producing SRA-ready host-depleted reads.
#
# Output: ${output_dir}/${sample_id}_R1.hostdepleted.fastq.gz
#         ${output_dir}/${sample_id}_R2.hostdepleted.fastq.gz

sample_id=$1
forward=$2
reverse=$3
output_dir=$4
threads=${5:-32}

eval "$(conda shell.bash hook)" 2>/dev/null || {
    [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ] && source "$HOME/miniconda3/etc/profile.d/conda.sh"
}
conda activate nf-woltka

mkdir -p "${output_dir}"
mkdir -p "${output_dir%/*}/logs"

minimap2 -t ${threads} -ax sr ${DATABASES_DIR}/mouse/GRCm39/mouse_balbcj_phix.mmi \
    "$forward" "$reverse" -a \
    | tee >(samtools flagstat -@ 2 - > "${output_dir%/*}/logs/${sample_id}_GRCm39-phix.flagstat.txt") \
    | samtools fastq \
        -@ ${threads} \
        -f 12 \
        -F 256 \
        -1 "${output_dir}/${sample_id}_R1.hostdepleted.fastq.gz" \
        -2 "${output_dir}/${sample_id}_R2.hostdepleted.fastq.gz"

if [ ! -f "${output_dir}/${sample_id}_R1.hostdepleted.fastq.gz" ] || \
   [ ! -f "${output_dir}/${sample_id}_R2.hostdepleted.fastq.gz" ]; then
    echo "Error: Host-depleted output files were not created." >&2
    exit 1
fi

conda deactivate
