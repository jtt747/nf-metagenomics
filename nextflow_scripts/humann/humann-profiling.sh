#!/usr/bin/env bash
set -euo pipefail
# HUMAnN Profiling Script
# Runs HUMAnN4 on paired-end filtered reads to generate functional profiles

sample_id=$1 # Sample ID
r1_file=$2 # Filtered R1 fastq file
r2_file=$3 # Filtered R2 fastq file
output_dir=$4 # Output directory
num_cpus=${5:-32}  # Use provided CPUs or default to 32

# Initialize conda environment efficiently
eval "$(conda shell.bash hook)" 2>/dev/null || {
    [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ] && source "$HOME/miniconda3/etc/profile.d/conda.sh"
}
conda activate humann

# Create output directories
mkdir -p "${output_dir}/metaphlan_output"
mkdir -p "${output_dir}/humann_output"

# Determine whether MetaPhlAn alignments should be retained
KEEP_ALIGNMENTS="${KEEP_ALIGNMENTS:-false}"
ALIGN_PREFIX="${output_dir}/metaphlan_output/${sample_id}"
BOWTIE2_OUT="${ALIGN_PREFIX}_bowtie2.bz2"
SAM_OUT="${ALIGN_PREFIX}.sam.bz2"

# Build MetaPhlAn option string (shared with HUMAnN)
METAPHLAN_OPTIONS="--bowtie2db ${METAPHLAN_DATABASE_LOCATION} --index ${METAPHLAN_INDEX} -t rel_ab_w_read_stats --offline --nproc ${num_cpus}"

if [ "${METAPHLAN_ADD_VIRUSES}" = "true" ]; then
    METAPHLAN_OPTIONS="${METAPHLAN_OPTIONS} --add_viruses"
fi

if [ "${METAPHLAN_UNCLASSIFIED}" = "true" ]; then
    METAPHLAN_OPTIONS="${METAPHLAN_OPTIONS} --unclassified_estimation"
fi

if [ "${KEEP_ALIGNMENTS}" = "true" ]; then
    METAPHLAN_OPTIONS="${METAPHLAN_OPTIONS} --bowtie2out ${BOWTIE2_OUT} -s ${SAM_OUT}"
fi

# Verify required tools are available
command -v metaphlan >/dev/null 2>&1 || { echo "ERROR: metaphlan not found!"; exit 1; }
command -v humann >/dev/null 2>&1 || { echo "ERROR: humann not found!"; exit 1; }

# Validate HUMAnN options passed via environment variables
# Normalization must be one of HUMAnN's accepted strings
HUMANN_COUNT_NORMALIZATION="${HUMANN_COUNT_NORMALIZATION:-Adjusted CPMs}"
case "$HUMANN_COUNT_NORMALIZATION" in
    "Adjusted CPMs"|"Adjusted RPKs"|"RPKs"|"Counts") ;;
    *)
        echo "ERROR: HUMANN_COUNT_NORMALIZATION must be one of: 'Adjusted CPMs', 'Adjusted RPKs', 'RPKs', 'Counts'. Got: '$HUMANN_COUNT_NORMALIZATION'" >&2
        exit 2 ;;
esac

# Memory use must be 'minimum' or 'maximum' per HUMAnN CLI
HUMANN_MEMORY_USE="${HUMANN_MEMORY_USE:-maximum}"
case "$HUMANN_MEMORY_USE" in
    minimum|maximum) ;;
    *)
        echo "ERROR: HUMANN_MEMORY_USE must be 'minimum' or 'maximum'. Got: '$HUMANN_MEMORY_USE'" >&2
        exit 2 ;;
esac

# Concatenate paired-end reads
cat "$r1_file" "$r2_file" > "${sample_id}_combined.fastq.gz"

# Run HUMAnN with the combined reads
humann --input "${sample_id}_combined.fastq.gz" \
       --output "${output_dir}/humann_output" \
       --threads ${num_cpus} \
       --output-basename "${sample_id}" \
       --nucleotide-database ${HUMANN_NUCLEOTIDE_DB} \
       --protein-database ${HUMANN_PROTEIN_DB} \
       --utility-database ${HUMANN_UTILITY_DB} \
       --o-log "${sample_id}_0.log" \
       --memory-use "${HUMANN_MEMORY_USE}" \
       --count-normalization "${HUMANN_COUNT_NORMALIZATION}" \
       --metaphlan-options "${METAPHLAN_OPTIONS}"

# Define output directory for HUMAnN results
humann_output_dir="${output_dir}/humann_output"
humann_temp_dir="${humann_output_dir}/${sample_id}_humann_temp"

# Copy HUMAnN output files - using exact paths with the numeric prefixes that HUMAnN 4 creates
# If any of these files are missing, the script will fail, which is the desired behavior

# 1. MetaPhlAn profile
cp "${humann_output_dir}/${sample_id}_1_metaphlan_profile.tsv" "${output_dir}/${sample_id}_1_metaphlan_profile.tsv"
cp "${humann_output_dir}/${sample_id}_1_metaphlan_profile.tsv" "${output_dir}/metaphlan_output/${sample_id}_profile.tsv"

# Ensure bowtie2 archive is preserved when alignments are requested
if [ "${KEEP_ALIGNMENTS}" = "true" ]; then
    ALIGN_BZ2="${ALIGN_PREFIX}_bowtie2.bz2"
    ALIGN_TXT_TEMP="${humann_temp_dir}/${sample_id}_metaphlan_bowtie2.txt"
    if [ -f "${ALIGN_BZ2}" ]; then
        :
    elif [ -f "${ALIGN_TXT_TEMP}" ]; then
        TEMP_COPY="${ALIGN_PREFIX}_bowtie2.txt"
        cp "${ALIGN_TXT_TEMP}" "${TEMP_COPY}"
        bzip2 -f "${TEMP_COPY}"
        mv -f "${TEMP_COPY}.bz2" "${ALIGN_BZ2}"
    else
        echo "WARNING: MetaPhlAn bowtie2 output not found for ${sample_id}" >&2
    fi
fi

# 2. Gene families
cp "${humann_output_dir}/${sample_id}_2_genefamilies.tsv" "${output_dir}/${sample_id}_2_genefamilies.tsv"

# 3. Reactions (pathcoverage)
cp "${humann_output_dir}/${sample_id}_3_reactions.tsv" "${output_dir}/${sample_id}_3_reactions.tsv"

# 4. Pathway abundance
cp "${humann_output_dir}/${sample_id}_4_pathabundance.tsv" "${output_dir}/${sample_id}_4_pathabundance.tsv"

# 5. Log file (avoid copying to the same path when output_dir is ".")
if [ "${output_dir}" != "." ]; then
    cp "${sample_id}_0.log" "${output_dir}/${sample_id}_0.log"
fi

# Clean up intermediate files efficiently
if [ -d "${humann_temp_dir}" ]; then
    find "${humann_temp_dir}" \( -name "*.sam" -o -name "*_aligned.tsv" -o -name "*_unaligned.fa" -o -name "*_database.ffn" -o -name "*_metaphlan_bowtie2.txt" \) -type f -delete
fi

# Clean up temporary files
rm -f "${sample_id}_combined.fastq.gz"

# Mark completion
touch ${output_dir}/humann_output/${sample_id}_humann_completed 