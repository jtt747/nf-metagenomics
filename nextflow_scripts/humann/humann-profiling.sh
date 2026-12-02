#!/usr/bin/env bash
set -euo pipefail
# HUMAnN Profiling Script
# Runs HUMAnN on paired-end filtered reads to generate functional profiles.
#
# Supports HUMAnN 3.9 (humann3 conda env) and HUMAnN 4 (humann conda env).
# Version is controlled by the HUMANN_VERSION environment variable (default: "4").
#
# Key differences handled here:
#   Output file naming:
#     HUMAnN 3: *_genefamilies.tsv, *_pathcoverage.tsv, *_pathabundance.tsv (no numeric infixes)
#     HUMAnN 4: *_1_metaphlan_profile.tsv, *_2_genefamilies.tsv, *_3_reactions.tsv, *_4_pathabundance.tsv
#   --count-normalization: HUMAnN 4 only — HUMAnN 3 uses humann_renorm_table post-hoc
#   --utility-database:    HUMAnN 4 only — not a main-command flag in HUMAnN 3
#   MetaPhlAn profile:     HUMAnN 4 emits it as _1_metaphlan_profile.tsv;
#                          HUMAnN 3 writes it to the temp dir as *_metaphlan_bugs_list.tsv
#
# Regardless of version, this script always produces output files using the
# HUMAnN 4 naming scheme so that downstream Nextflow processes are unchanged.

sample_id=$1   # Sample ID
r1_file=$2     # Filtered R1 fastq file
r2_file=$3     # Filtered R2 fastq file
output_dir=$4  # Output directory
num_cpus=${5:-32}

# -----------------------------------------------------------------------
# Determine HUMAnN version and activate the correct conda environment
# -----------------------------------------------------------------------
HUMANN_VERSION="${HUMANN_VERSION:-4}"

eval "$(conda shell.bash hook)" 2>/dev/null || {
    [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ] && source "$HOME/miniconda3/etc/profile.d/conda.sh"
}

if [[ "${HUMANN_VERSION}" == 3* ]]; then
    conda activate humann3
else
    conda activate humann
fi

# -----------------------------------------------------------------------
# Create output directories
# -----------------------------------------------------------------------
mkdir -p "${output_dir}/metaphlan_output"
mkdir -p "${output_dir}/humann_output"

# -----------------------------------------------------------------------
# Resolve MetaPhlAn options (shared between both HUMAnN versions)
# -----------------------------------------------------------------------
KEEP_ALIGNMENTS="${KEEP_ALIGNMENTS:-false}"
ALIGN_PREFIX="${output_dir}/metaphlan_output/${sample_id}"
BOWTIE2_OUT="${ALIGN_PREFIX}_bowtie2.bz2"
SAM_OUT="${ALIGN_PREFIX}.sam.bz2"

METAPHLAN_OPTIONS="--bowtie2db ${METAPHLAN_DATABASE_LOCATION} --index ${METAPHLAN_INDEX} -t rel_ab_w_read_stats --offline --nproc ${num_cpus}"

if [ "${METAPHLAN_ADD_VIRUSES:-false}" = "true" ]; then
    METAPHLAN_OPTIONS="${METAPHLAN_OPTIONS} --add_viruses"
fi

if [ "${METAPHLAN_UNCLASSIFIED:-true}" = "true" ]; then
    METAPHLAN_OPTIONS="${METAPHLAN_OPTIONS} --unclassified_estimation"
fi

if [ "${KEEP_ALIGNMENTS}" = "true" ]; then
    METAPHLAN_OPTIONS="${METAPHLAN_OPTIONS} --bowtie2out ${BOWTIE2_OUT} -s ${SAM_OUT}"
fi

# --stat_q (METAPHLAN_STAT_Q) is passed to MetaPhlAn through both HUMAnN versions.
METAPHLAN_STAT_Q="${METAPHLAN_STAT_Q:-0.2}"
if ! [[ "${METAPHLAN_STAT_Q}" =~ ^[0-9]*\.?[0-9]+$ ]]; then
    echo "ERROR: METAPHLAN_STAT_Q must be a plain non-negative decimal (for example 0, 1, 0.2, .2). Got: '${METAPHLAN_STAT_Q}'" >&2
    exit 2
fi
if ! awk -v q="${METAPHLAN_STAT_Q}" 'BEGIN { exit ((q + 0) >= 0 && (q + 0) <= 1) ? 0 : 1 }'; then
    echo "ERROR: METAPHLAN_STAT_Q must be between 0 and 1 inclusive. Got: '${METAPHLAN_STAT_Q}'" >&2
    exit 2
fi
METAPHLAN_OPTIONS="${METAPHLAN_OPTIONS} --stat_q ${METAPHLAN_STAT_Q}"

# -----------------------------------------------------------------------
# Validate tools
# -----------------------------------------------------------------------
command -v metaphlan >/dev/null 2>&1 || { echo "ERROR: metaphlan not found!"; exit 1; }
command -v humann    >/dev/null 2>&1 || { echo "ERROR: humann not found!"; exit 1; }

# -----------------------------------------------------------------------
# Validate common HUMAnN options
# -----------------------------------------------------------------------
HUMANN_COUNT_NORMALIZATION="${HUMANN_COUNT_NORMALIZATION:-Adjusted CPMs}"
HUMANN_MEMORY_USE="${HUMANN_MEMORY_USE:-maximum}"

case "$HUMANN_MEMORY_USE" in
    minimum|maximum) ;;
    *)
        echo "ERROR: HUMANN_MEMORY_USE must be 'minimum' or 'maximum'. Got: '$HUMANN_MEMORY_USE'" >&2
        exit 2 ;;
esac

# -----------------------------------------------------------------------
# Concatenate paired-end reads
# -----------------------------------------------------------------------
cat "$r1_file" "$r2_file" > "${sample_id}_combined.fastq.gz"

# -----------------------------------------------------------------------
# Define shared path variables
# -----------------------------------------------------------------------
humann_output_dir="${output_dir}/humann_output"
humann_temp_dir="${humann_output_dir}/${sample_id}_humann_temp"

# -----------------------------------------------------------------------
# Run HUMAnN (version-specific invocation)
# -----------------------------------------------------------------------
if [[ "${HUMANN_VERSION}" == 3* ]]; then
    # HUMAnN 3.9: no --count-normalization, no --utility-database
    humann --input "${sample_id}_combined.fastq.gz" \
           --output "${humann_output_dir}" \
           --threads ${num_cpus} \
           --output-basename "${sample_id}" \
           --nucleotide-database ${HUMANN_NUCLEOTIDE_DB} \
           --protein-database ${HUMANN_PROTEIN_DB} \
           --o-log "${sample_id}_0.log" \
           --memory-use "${HUMANN_MEMORY_USE}" \
           --metaphlan-options "${METAPHLAN_OPTIONS}"
else
    # HUMAnN 4: validate normalization flag
    case "$HUMANN_COUNT_NORMALIZATION" in
        "Adjusted CPMs"|"Adjusted RPKs"|"RPKs"|"Counts") ;;
        *)
            echo "ERROR: HUMANN_COUNT_NORMALIZATION must be one of: 'Adjusted CPMs', 'Adjusted RPKs', 'RPKs', 'Counts'. Got: '$HUMANN_COUNT_NORMALIZATION'" >&2
            exit 2 ;;
    esac

    humann --input "${sample_id}_combined.fastq.gz" \
           --output "${humann_output_dir}" \
           --threads ${num_cpus} \
           --output-basename "${sample_id}" \
           --nucleotide-database ${HUMANN_NUCLEOTIDE_DB} \
           --protein-database ${HUMANN_PROTEIN_DB} \
           --utility-database ${HUMANN_UTILITY_DB} \
           --o-log "${sample_id}_0.log" \
           --memory-use "${HUMANN_MEMORY_USE}" \
           --count-normalization "${HUMANN_COUNT_NORMALIZATION}" \
           --metaphlan-options "${METAPHLAN_OPTIONS}"
fi

# -----------------------------------------------------------------------
# Normalise output to HUMAnN 4 naming scheme (version-specific section)
# -----------------------------------------------------------------------
if [[ "${HUMANN_VERSION}" == 3* ]]; then
    # -------------------------------------------------------------------
    # HUMAnN 3.9: rename files to HUMAnN 4 numeric-infix convention so
    # all downstream Nextflow declarations are unchanged.
    #
    # HUMAnN 3 file       ->  output file
    # _genefamilies.tsv   ->  _2_genefamilies.tsv
    # _pathcoverage.tsv   ->  _3_pathcoverage.tsv
    # _pathabundance.tsv  ->  _4_pathabundance.tsv
    # -------------------------------------------------------------------
    cp "${humann_output_dir}/${sample_id}_genefamilies.tsv"  "${output_dir}/${sample_id}_2_genefamilies.tsv"
    cp "${humann_output_dir}/${sample_id}_pathcoverage.tsv"  "${output_dir}/${sample_id}_3_pathcoverage.tsv"
    cp "${humann_output_dir}/${sample_id}_pathabundance.tsv" "${output_dir}/${sample_id}_4_pathabundance.tsv"

    # Post-hoc normalisation with humann_renorm_table (HUMAnN 3 replacement for --count-normalization).
    # HUMAnN 3 always outputs RPKs natively; true raw counts are not available.
    # "RPKs"   → skip renorm; leave files in native RPK units.
    # "Counts" → skip renorm; treated as RPKs because HUMAnN 3 cannot produce true raw counts.
    # Anything else (e.g. "Adjusted CPMs") → renormalise to CPM via humann_renorm_table.
    if [ "${HUMANN_COUNT_NORMALIZATION}" != "Counts" ] && [ "${HUMANN_COUNT_NORMALIZATION}" != "RPKs" ]; then
        for f in "${output_dir}/${sample_id}_2_genefamilies.tsv" \
                  "${output_dir}/${sample_id}_3_pathcoverage.tsv" \
                  "${output_dir}/${sample_id}_4_pathabundance.tsv"; do
            tmp="${f%.tsv}_renorm_tmp.tsv"
            humann_renorm_table --input "${f}" --output "${tmp}" --units cpm
            mv "${tmp}" "${f}"
        done
    fi

    # Extract the MetaPhlAn profile from the HUMAnN 3 temp directory.
    # HUMAnN 3 writes it as *_metaphlan_bugs_list.tsv inside the temp dir.
    TEMP_MPA=$(find "${humann_temp_dir}" -name "*_metaphlan_bugs_list.tsv" 2>/dev/null | head -1 || true)
    if [ -n "${TEMP_MPA}" ]; then
        cp "${TEMP_MPA}" "${output_dir}/${sample_id}_1_metaphlan_profile.tsv"
        cp "${TEMP_MPA}" "${output_dir}/metaphlan_output/${sample_id}_profile.tsv"
    else
        echo "WARNING: MetaPhlAn bugs list not found in HUMAnN 3 temp dir for ${sample_id}" >&2
        # Create a minimal placeholder so Nextflow output declarations don't fail
        echo -e "#mpa_v\nUNCLASSIFIED\t100.0" > "${output_dir}/${sample_id}_1_metaphlan_profile.tsv"
        cp "${output_dir}/${sample_id}_1_metaphlan_profile.tsv" \
           "${output_dir}/metaphlan_output/${sample_id}_profile.tsv"
    fi

    # Copy the log file
    if [ "${output_dir}" != "." ]; then
        cp "${sample_id}_0.log" "${output_dir}/${sample_id}_0.log"
    fi

else
    # -------------------------------------------------------------------
    # HUMAnN 4: copy numbered output files to the working directory root
    # -------------------------------------------------------------------
    cp "${humann_output_dir}/${sample_id}_1_metaphlan_profile.tsv" "${output_dir}/${sample_id}_1_metaphlan_profile.tsv"
    cp "${humann_output_dir}/${sample_id}_1_metaphlan_profile.tsv" "${output_dir}/metaphlan_output/${sample_id}_profile.tsv"
    cp "${humann_output_dir}/${sample_id}_2_genefamilies.tsv"      "${output_dir}/${sample_id}_2_genefamilies.tsv"
    cp "${humann_output_dir}/${sample_id}_3_reactions.tsv"         "${output_dir}/${sample_id}_3_reactions.tsv"
    cp "${humann_output_dir}/${sample_id}_4_pathabundance.tsv"     "${output_dir}/${sample_id}_4_pathabundance.tsv"

    if [ "${output_dir}" != "." ]; then
        cp "${sample_id}_0.log" "${output_dir}/${sample_id}_0.log"
    fi
fi

# -----------------------------------------------------------------------
# Preserve bowtie2 alignment archive if requested (both versions)
# -----------------------------------------------------------------------
if [ "${KEEP_ALIGNMENTS}" = "true" ]; then
    ALIGN_BZ2="${ALIGN_PREFIX}_bowtie2.bz2"
    ALIGN_TXT_TEMP="${humann_temp_dir}/${sample_id}_metaphlan_bowtie2.txt"
    if [ ! -f "${ALIGN_BZ2}" ] && [ -f "${ALIGN_TXT_TEMP}" ]; then
        TEMP_COPY="${ALIGN_PREFIX}_bowtie2.txt"
        cp "${ALIGN_TXT_TEMP}" "${TEMP_COPY}"
        bzip2 -f "${TEMP_COPY}"
        mv -f "${TEMP_COPY}.bz2" "${ALIGN_BZ2}"
    elif [ ! -f "${ALIGN_BZ2}" ]; then
        echo "WARNING: MetaPhlAn bowtie2 output not found for ${sample_id}" >&2
    fi
fi

# -----------------------------------------------------------------------
# Clean up intermediate files
# -----------------------------------------------------------------------
if [ -d "${humann_temp_dir}" ]; then
    find "${humann_temp_dir}" \( \
        -name "*.sam" \
        -o -name "*_aligned.tsv" \
        -o -name "*_unaligned.fa" \
        -o -name "*_database.ffn" \
        -o -name "*_metaphlan_bowtie2.txt" \
    \) -type f -delete
fi

rm -f "${sample_id}_combined.fastq.gz"

# Mark completion
touch "${humann_output_dir}/${sample_id}_humann_completed"
