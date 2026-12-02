#!/usr/bin/env bash
set -euo pipefail
# MetaPhlan Profiling Script
# This script runs MetaPhlan on paired-end filtered reads to generate taxonomic profiles
# It concatenates the reads and runs MetaPhlan
#
# Supports MetaPhlAn 4.1.x (mpa conda env), 4.2.x (mpa42 conda env) and 4.2.6
# (mpa426 conda env, vJan26 database; also used by --analysis_method strainphlan).
# Version is controlled by the METAPHLAN_VERSION environment variable (default: "4.1").
# METAPHLAN_STAT_Q maps to --stat_q (default 0.2) on both 4.1 and 4.2.
#
# Breaking changes in 4.2 handled here:
#   --bowtie2db  -> --db_dir
#   --bowtie2out -> --mapout  (output filename kept identical for pipeline compatibility)
#   --add_viruses removed (was mpa3 backward-compat only)
#   --unclassified_estimation is now the default; disable with --skip_unclassified_estimation

sample_id=$1   # Sample ID
r1_file=$2     # Filtered R1 fastq file
r2_file=$3     # Filtered R2 fastq file
output_dir=$4  # Output directory
num_cpus=${5:-32}

# -----------------------------------------------------------------------
# Determine MetaPhlAn version and activate the correct conda environment
# -----------------------------------------------------------------------
METAPHLAN_VERSION="${METAPHLAN_VERSION:-4.1}"

eval "$(conda shell.bash hook)" 2>/dev/null || source ~/.bashrc

if [[ "${METAPHLAN_VERSION}" == "4.2.6" ]]; then
    conda activate mpa426
elif [[ "${METAPHLAN_VERSION}" == 4.2* ]]; then
    conda activate mpa42
else
    conda activate mpa
fi

# -----------------------------------------------------------------------
# Validate inputs
# -----------------------------------------------------------------------
if [ ! -s "$r1_file" ] || [ ! -s "$r2_file" ]; then
    echo "Error: Input files do not exist or are empty."
    exit 1
fi

# Create necessary directories
mkdir -p "${output_dir}/metaphlan"
mkdir -p "${output_dir}/${sample_id}"

# Check for available memory - MetaPhlAn 4 requires at least 15GB
AVAILABLE_MEMORY=$(free -g | awk '/^Mem:/{print $7}')
if [ "${AVAILABLE_MEMORY}" -lt 15 ]; then
    echo "Warning: MetaPhlAn 4 recommends at least 15GB of available memory. Current available: ${AVAILABLE_MEMORY}GB"
fi

# -----------------------------------------------------------------------
# Resolve database settings
# -----------------------------------------------------------------------
METAPHLAN_DB_DIR="${METAPHLAN_DATABASE_DIR:-${DATABASES_DIR}/metaphlan_database_nextflow}"
METAPHLAN_INDEX="${METAPHLAN_INDEX:-mpa_vJun23_CHOCOPhlAnSGB_202403}"

if [ ! -d "${METAPHLAN_DB_DIR}" ] || [ ! -f "${METAPHLAN_DB_DIR}/${METAPHLAN_INDEX}.pkl" ]; then
    TSCC_DB_DIR="/tscc/projects/ps-gilbertlab/databases/metaphlan_database_nextflow"
    if [ -d "${TSCC_DB_DIR}" ] && [ -f "${TSCC_DB_DIR}/${METAPHLAN_INDEX}.pkl" ]; then
        METAPHLAN_DB_DIR="${TSCC_DB_DIR}"
    fi
fi

# -----------------------------------------------------------------------
# Build version-specific CLI flags
# -----------------------------------------------------------------------

# Database directory flag: --bowtie2db (4.1) vs --db_dir (4.2)
if [[ "${METAPHLAN_VERSION}" == 4.2* ]]; then
    DB_ARG="--db_dir ${METAPHLAN_DB_DIR}"
else
    DB_ARG="--bowtie2db ${METAPHLAN_DB_DIR}"
fi

# Intermediate mapping output: --bowtie2out (4.1) vs --mapout (4.2)
# The output filename is kept as *_bowtie2.bz2 in both cases so that
# downstream Nextflow output declarations don't need version branching.
BOWTIE2_OUT="${output_dir}/metaphlan/${sample_id}_bowtie2.bz2"
if [[ "${METAPHLAN_VERSION}" == 4.2* ]]; then
    MAPOUT_ARG="--mapout ${BOWTIE2_OUT}"
else
    MAPOUT_ARG="--bowtie2out ${BOWTIE2_OUT}"
fi

# SAM output (flag unchanged across versions)
KEEP_ALIGNMENTS="${KEEP_ALIGNMENTS:-false}"
SAM_OUT="${output_dir}/metaphlan/${sample_id}.sam.bz2"
SAM_ARG=""
if [ "${KEEP_ALIGNMENTS}" = "true" ]; then
    SAM_ARG="-s ${SAM_OUT}"
fi

# --add_viruses: supported in 4.1, removed in 4.2
ADD_VIRUSES_ARG=""
if [[ "${METAPHLAN_VERSION}" != 4.2* ]] && [ "${METAPHLAN_ADD_VIRUSES:-false}" = "true" ]; then
    ADD_VIRUSES_ARG="--add_viruses"
fi

# Unclassified estimation:
#   4.1: opt-in with --unclassified_estimation
#   4.2: on by default; opt-out with --skip_unclassified_estimation
if [[ "${METAPHLAN_VERSION}" == 4.2* ]]; then
    if [ "${METAPHLAN_UNCLASSIFIED:-true}" = "false" ]; then
        UNCLASSIFIED_ARG="--skip_unclassified_estimation"
    else
        UNCLASSIFIED_ARG=""
    fi
else
    if [ "${METAPHLAN_UNCLASSIFIED:-true}" = "true" ]; then
        UNCLASSIFIED_ARG="--unclassified_estimation"
    else
        UNCLASSIFIED_ARG=""
    fi
fi

# --stat_q (METAPHLAN_STAT_Q) is passed on both 4.1 and 4.2.
METAPHLAN_STAT_Q="${METAPHLAN_STAT_Q:-0.2}"
if ! [[ "${METAPHLAN_STAT_Q}" =~ ^[0-9]*\.?[0-9]+$ ]]; then
    echo "ERROR: METAPHLAN_STAT_Q must be a plain non-negative decimal (for example 0, 1, 0.2, .2). Got: '${METAPHLAN_STAT_Q}'" >&2
    exit 2
fi
if ! awk -v q="${METAPHLAN_STAT_Q}" 'BEGIN { exit ((q + 0) >= 0 && (q + 0) <= 1) ? 0 : 1 }'; then
    echo "ERROR: METAPHLAN_STAT_Q must be between 0 and 1 inclusive. Got: '${METAPHLAN_STAT_Q}'" >&2
    exit 2
fi

# -----------------------------------------------------------------------
# Count reads for --nreads (used by unclassified estimation)
# -----------------------------------------------------------------------
TOTAL_READS=$(( $(zcat "$r1_file" | wc -l) / 4 ))

# -----------------------------------------------------------------------
# Concatenate paired-end reads
# -----------------------------------------------------------------------
COMBINED_FASTQ="${output_dir}/metaphlan/${sample_id}_combined.fastq.gz"
zcat "$r1_file" "$r2_file" | gzip > "${COMBINED_FASTQ}"

# -----------------------------------------------------------------------
# Run MetaPhlAn
# -----------------------------------------------------------------------
set -o pipefail

metaphlan "${COMBINED_FASTQ}" \
    --input_type fastq \
    ${MAPOUT_ARG} \
    ${SAM_ARG} \
    ${DB_ARG} \
    --nproc ${num_cpus} \
    --sample_id "${sample_id}" \
    --index ${METAPHLAN_INDEX} \
    ${ADD_VIRUSES_ARG} \
    ${UNCLASSIFIED_ARG} \
    --stat_q "${METAPHLAN_STAT_Q}" \
    --nreads ${TOTAL_READS} \
    -o "${output_dir}/metaphlan/${sample_id}_profile.txt" \
    2>&1 | tee "${output_dir}/metaphlan/${sample_id}_metaphlan.log"

if [ $? -ne 0 ]; then
    echo "Error: metaphlan failed"
    exit 1
fi

if [ ! -f "${output_dir}/metaphlan/${sample_id}_profile.txt" ]; then
    echo "Error: metaphlan output file does not exist."
    exit 1
fi

# -----------------------------------------------------------------------
# Clean up intermediate files
# -----------------------------------------------------------------------
rm -f "${COMBINED_FASTQ}"

if [ "${KEEP_ALIGNMENTS}" != "true" ]; then
    rm -f "${BOWTIE2_OUT}"
    rm -f "${SAM_OUT}"
fi

find "${output_dir}/metaphlan" -name "${sample_id}*.tmp.*" -type f -delete 2>/dev/null || true

# Create completion marker
touch "${output_dir}/metaphlan/${sample_id}_metaphlan_completed"

conda deactivate
