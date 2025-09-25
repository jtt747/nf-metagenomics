#!/usr/bin/env bash
set -euo pipefail
sample_id=$1 # Sample ID
r1_file=$2 # Filtered R1 fastq file
r2_file=$3 # Filtered R2 fastq file
output_dir=$4 # Output directory
num_cpus=${5:-32}  # Use the provided number of CPUs, or default to 32 if not provided

# Initialize conda environment efficiently
eval "$(conda shell.bash hook)" 2>/dev/null || source ~/miniconda3/etc/profile.d/conda.sh
conda activate nf-woltka

# Load bowtie2 if available on system (optional)
if command -v module >/dev/null 2>&1; then
  module load shared || true
  module load bowtie2/2.4.2-amohskr || true
fi

# Check if input files exist and are not empty
if [ ! -s "$r1_file" ] || [ ! -s "$r2_file" ]; then
    echo "Error: Input files do not exist or are empty."
    exit 1
fi

# Create necessary directories
mkdir -p "${output_dir}/bowtie2"
mkdir -p "${output_dir}/taxonomy/${sample_id}"
mkdir -p "${output_dir}/taxonomy/${sample_id}_coverages"

# Run bowtie2
set -o pipefail
bowtie2 --mm -p ${num_cpus} -x ${DATABASES_DIR}/wol2/bowtie2/WoLr2 \
-1 "$r1_file" -2 "$r2_file" \
   -S ${output_dir}/bowtie2/${sample_id}_filtered.sam \
   --seed 42 \
   --very-sensitive -k 16 --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" \
   --score-min "L,0,-0.05" --no-head --no-unal 2>&1 | tee ${output_dir}/bowtie2/${sample_id}_bowtie2.log

# Check bowtie2 exit status
if [ $? -ne 0 ]; then
    echo "Error: bowtie2 failed"
    exit 1
fi

# Run woltka
if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
    echo "Running Woltka with stratification mapping generation..."
    
    # First: Generate full taxonomic profiles for all ranks
    conda run -n nf-woltka woltka classify \
      -i ${output_dir}/bowtie2/${sample_id}_filtered.sam \
      -o ${output_dir}/taxonomy/${sample_id} \
      --no-demux \
      --lineage ${DATABASES_DIR}/wol2/taxonomy/lineages.txt \
      --rank phylum,class,order,family,genus,species,none,free \
      --outcov ${output_dir}/taxonomy/${sample_id}_coverages
    
    # Second: Generate stratification mappings for the specified rank (configurable for functional stratification)
    STRAT_RANK=${WOLTKA_STRATIFICATION_RANK:-free}
    echo "Generating stratification mappings for ${STRAT_RANK} level..."
    conda run -n nf-woltka woltka classify \
      -i ${output_dir}/bowtie2/${sample_id}_filtered.sam \
      --no-demux \
      --lineage ${DATABASES_DIR}/wol2/taxonomy/lineages.txt \
      --rank ${STRAT_RANK} \
      --name-as-id \
      --output ${output_dir}/taxonomy/${sample_id}_${STRAT_RANK}_stratification.biom \
      --outmap ${output_dir}/taxonomy/${sample_id}_mappings
else
    echo "Running Woltka without stratification..."
    conda run -n nf-woltka woltka classify \
      -i ${output_dir}/bowtie2/${sample_id}_filtered.sam \
      -o ${output_dir}/taxonomy/${sample_id} \
      --no-demux \
      --lineage ${DATABASES_DIR}/wol2/taxonomy/lineages.txt \
      --rank phylum,class,order,family,genus,species,none,free \
      --outcov ${output_dir}/taxonomy/${sample_id}_coverages
fi

# Check if woltka output files exist
if [ ! -d "${output_dir}/taxonomy/${sample_id}" ] || [ ! -d "${output_dir}/taxonomy/${sample_id}_coverages" ]; then
    echo "Error: woltka output directories do not exist."
    exit 1
fi

# Calculate percent coverage
conda run -n nf-woltka python /tscc/projects/ps-gilbertlab/scripts/calculate-coverage.py ${DATABASES_DIR}/wol2/genomes/length.map \
${output_dir}/taxonomy/${sample_id}_coverages/${sample_id}_filtered.cov ${output_dir}/taxonomy/${sample_id}_processed.cov

# Check if coverage file was created
if [ ! -f "${output_dir}/taxonomy/${sample_id}_processed.cov" ]; then
    echo "Error: coverage file was not created."
    exit 1
fi

# Conditionally clean up SAM files based on functional profiling setting
if [ "${WOLTKA_FUNCTIONAL_ENABLED}" = "true" ]; then
    echo "Preserving SAM file for functional profiling: ${output_dir}/bowtie2/${sample_id}_filtered.sam"
    # Keep SAM file as-is for functional profiling - no BAM conversion needed
else
    # Clean up intermediate files as usual when functional profiling is not enabled
    rm -f ${output_dir}/bowtie2/${sample_id}_filtered.sam
    echo "Cleaned up SAM file (functional profiling not enabled)"
fi

touch ${output_dir}/bowtie2/${sample_id}_bowtie2_completed

# Deactivate conda environment
conda deactivate