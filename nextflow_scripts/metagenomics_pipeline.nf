#!/usr/bin/env nextflow

// =====================================================================
//  METAGENOMICS PROCESSING PIPELINE
// =====================================================================
//
//  This pipeline processes metagenomic data, including quality filtering,
//  host removal, read mapping, and taxonomic classification
//  on the TSCC Condo cluster.
//
//  QUICK START GUIDE FOR FIRST-TIME USERS:
//  1. Copy the script for your method from nextflow_scripts/submit/ into your
//     project folder (submit_woltka.sh, submit_metaphlan.sh, submit_humann.sh, …)
//  2. Replace PROJECT, YOUR_EMAIL, and YOUR_USERNAME in that script
//  3. Run: sbatch submit_woltka.sh
//  4. Results will be in your project's results/ directory
//
//  See docs/USAGE.md. For questions, contact your system administrator.
// =====================================================================

nextflow.enable.dsl=2

// =====================================================================
// General parameters and resource defaults
// =====================================================================
// Output directory (alias for backwards compatibility) with guard to avoid warnings
if( !params.containsKey('outdir') && !params.containsKey('output_dir') )
    params.outdir = "${workflow.launchDir}/results"
if( !params.containsKey('output_dir') )
    params.output_dir = params.outdir

// Bowtie2 CPU parameters
params.TOTAL_CPUS = params.TOTAL_CPUS ?: 256
params.CPUS_PER_TASK = params.CPUS_PER_TASK ?: 32
params.MAX_FORKS = Math.max(1, params.TOTAL_CPUS.intdiv(params.CPUS_PER_TASK))

// UX flags (defaults also set in nextflow.config; keep here for safety)
if( !params.containsKey('help') ) params.help = false
if( !params.containsKey('validate_params') ) params.validate_params = false

log.info "====================================================================="
log.info "METAGENOMICS PROCESSING PIPELINE VERSION v1.3.4"
log.info "====================================================================="
def labelCpuMap = (params.containsKey('label_cpus') && params.label_cpus instanceof Map) ? params.label_cpus : [:]
def labelCpuSummary = labelCpuMap ? labelCpuMap.collect { k,v -> "${k}=${v}" }.join(', ') : 'profile defaults'
def labelMaxForksMap = labelCpuMap.collectEntries { k,v -> [(k): Math.max(1, (params.TOTAL_CPUS as int).intdiv(v as int))] }
def labelMaxForksSummary = labelMaxForksMap ? labelMaxForksMap.collect { k,v -> "${k}=${v}" }.join(', ') : 'n/a'
log.info "Concurrency cap: max ${params.MAX_FORKS} concurrent tasks (TOTAL_CPUS=${params.TOTAL_CPUS}, CPUS_PER_TASK=${params.CPUS_PER_TASK})"
log.info "Label CPUs: ${labelCpuSummary}"
log.info "Label maxForks: ${labelMaxForksSummary}"
log.info "====================================================================="

// =====================================================================
// USER-SPECIFIC PARAMETERS
// These parameters require modification for individual projects
// =====================================================================

// Path to the directory containing pipeline scripts (auto-detected)
// If not provided via --scripts_dir, choose between projectDir/nextflow_scripts and projectDir
def candidateScriptsDirA = "${workflow.projectDir}/nextflow_scripts"
def candidateScriptsDirB = "${workflow.projectDir}"
if( !params.containsKey('scripts_dir') ) {
    params.scripts_dir = ( file(candidateScriptsDirA).exists() && file("${candidateScriptsDirA}/common").exists() ) ? candidateScriptsDirA : candidateScriptsDirB
}

// Path to reference databases (override as needed)
params.databases_dir = params.databases_dir ?: "/tscc/projects/ps-gilbertlab/databases"

// FASTQ Input Directory
// Directory containing raw FASTQ files for analysis
// Files must be named as SampleName_R1.fastq.gz and SampleName_R2.fastq.gz
params.fastq_dir = params.fastq_dir ?: "/path/to/FASTQ"

// Output Directory
// Directory where all results will be saved (alias handled above)

// Analysis Method Selection
// Choose between "woltka", "woltka_functional", "metaphlan", or "humann" for analysis method
// Woltka: Uses WoL2 reference database, provides strain-level classification with coverage statistics
// Woltka + Functional: Taxonomic + MetaCyc functional profiling with optional stratification (Method I)
// MetaPhlan: Uses marker genes, provides taxonomic classification and supports GTDB taxonomy
// HUMAnN: Performs functional profiling with HUMAnN (which includes MetaPhlAn taxonomy)
// IMPORTANT: You must specify --analysis_method when running the pipeline
// 
// For woltka_functional with stratification, you can override the stratification rank:
// Examples:
//   nextflow run pipeline.nf --analysis_method woltka_functional --woltka.functional.stratification_rank none
//   nextflow run pipeline.nf --analysis_method woltka_functional --woltka.functional.stratification_rank species
params.analysis_method = params.analysis_method ?: "null"

// =====================================================================
// MetaPhlan-specific parameters
// Only used when analysis_method = "metaphlan" or "humann"
// =====================================================================
params.metaphlan = [
    // Path to MetaPhlan database
    // Default: Uses MetaPhlan's default location or DATABASES_DIR/metaphlan
    // To specify a custom location:
    // database_dir: "/path/to/metaphlan/db",
    database_dir: "${params.databases_dir}/dbmetaphlan_nextflow",
    
    // MetaPhlan index version to use
    // Default: "latest" - Uses the latest available database
    // To specify a specific version (e.g., "mpa_vJan25_CHOCOPhlAnSGB_202503")
    index: "latest",

    // MetaPhlAn tool version series: "4.1" (default) or "4.2"
    // "4.1" activates the 'mpa' conda env (MetaPhlAn 4.1.x, compatible with HUMAnN)
    // "4.2" activates the 'mpa42' conda env (MetaPhlAn 4.2.x, required for vJan25 database)
    // NOTE: Do NOT set to "4.2" when analysis_method = "humann" — HUMAnN is not yet
    //       compatible with the vJan25 database or the MetaPhlAn 4.2 API changes.
    metaphlan_version: "4.1",
    
    // Include viral organisms in the profiling
    // NOTE: --add_viruses was removed in MetaPhlAn 4.2 (was mpa3 backward-compat only).
    //       This flag is silently ignored when metaphlan_version = "4.2".
    add_viruses: false,
    
    // Estimate the unclassified fraction of the metagenome
    // In MetaPhlAn 4.1: opt-in (this enables --unclassified_estimation)
    // In MetaPhlAn 4.2: on by default; setting false adds --skip_unclassified_estimation
    unclassified_estimation: true,
    
    // Convert SGB profiles to GTDB taxonomy in merged results
    use_gtdb_taxonomy: false,

    // When true, retain MetaPhlAn alignment artifacts (SAM + bowtie2) for downstream tools
    // Files are saved under results/metaphlan/ and can be used with sample2markers/StrainPhlAn
    keep_alignments: false
]

// =====================================================================
// HUMAnN-specific parameters
// Only used when analysis_method = "humann"
// =====================================================================
params.humann = [
    // HUMAnN tool version series: "4" (default) or "3"
    // "4" activates the 'humann' conda env  (HUMAnN 4.0.0a1 + MetaPhlAn 4.1.1)
    // "3" activates the 'humann3' conda env (HUMAnN 3.9    + MetaPhlAn 4.1.1)
    //
    // Behavioural differences at runtime:
    //   HUMAnN 3: no --count-normalization (post-hoc humann_renorm_table used instead)
    //             no --utility-database flag
    //             outputs *_pathcoverage.tsv instead of *_reactions.tsv
    //             MetaPhlAn profile extracted from temp dir
    //   All version differences are handled inside humann-profiling.sh; downstream
    //   Nextflow declarations and the merge script are unaffected.
    humann_version: "4",

    // Path to HUMAnN databases
    nucleotide_db: "${params.databases_dir}/dbhumann4_nextflow/chocophlan",
    protein_db: "${params.databases_dir}/dbhumann4_nextflow/uniref",
    utility_mapping_db: "${params.databases_dir}/dbhumann4_nextflow/utility_mapping",
    
    // MetaPhlAn index used inside HUMAnN — must match the paired ChocoPhlAn database:
    //   HUMAnN 4  → vOct22  (mpa_vOct22_CHOCOPhlAnSGB_202403)  override with --humann.metaphlan_index
    //   HUMAnN 3.9 → vJun23 (mpa_vJun23_CHOCOPhlAnSGB_202307)  override with --humann.metaphlan_index
    // Do not change either to vJan25 until HUMAnN ships an official vJan25 chocophlan DB.
    metaphlan_index: "mpa_vOct22_CHOCOPhlAnSGB_202403",
    
    // Normalization
    // Controls how gene family / pathway abundance values are scaled after alignment.
    //
    // HUMAnN 4 — value is passed directly to --count-normalization:
    //   "Adjusted CPMs"  → copies per million, length- and depth-normalised   (recommended)
    //   "Adjusted RPKs"  → reads per kilobase, with genome-coverage adjustment
    //   "RPKs"           → reads per kilobase (length-normalised; NOT depth-normalised)
    //   "Counts"         → raw read counts (no normalisation of any kind)
    //
    // HUMAnN 3 — does not support --count-normalization; post-hoc renorm is applied instead:
    //   HUMAnN 3 always outputs RPKs natively. This parameter controls what happens next:
    //   "Adjusted CPMs"  → humann_renorm_table --units cpm  (recommended; matches HUMAnN 4 default)
    //   "RPKs"           → no renorm; files are left in native RPK units
    //   "Counts"         → no renorm; files are left in native RPK units
    //                      NOTE: HUMAnN 3 cannot produce true raw counts; "Counts" here is
    //                      equivalent to "RPKs" and is accepted only for parameter compatibility
    //                      with HUMAnN 4 runs.
    count_normalization: "Adjusted CPMs",
    
    // Memory use: "minimum" or "maximum"
    memory_use: "maximum",
    
    // Flag to merge MetaPhlAn profiles when running HUMAnN
    merge_metaphlan_profiles: true
]

// =====================================================================
// Woltka-specific parameters
// Only used when analysis_method = "woltka" or "woltka_functional"
// =====================================================================
params.woltka = [
    // Path to Woltka database
    database_dir: "${params.databases_dir}/dbwoltka_nextflow",
    
    // Functional profiling parameters
    // Only used when analysis_method = "woltka_functional"
    functional: [
        enabled: false,
        coords_file: "${params.databases_dir}/wol2_functional/ftp.microbio.me/pub/wol2/proteins/coords.txt.xz",
        ranks: ["metacyc"],  // Complete MetaCyc hierarchy (18 functional levels: proteins, enzymes, reactions, pathways, compounds, regulation, etc.)
        database_base: "${params.databases_dir}/wol2_functional/ftp.microbio.me/pub/wol2/function",
        stratification_enabled: false,  // Enable Method I stratification for combined taxonomic/functional analysis
        // Taxonomic rank for stratification - choose based on your research needs:
        //   "none"    : Genome-level stratification (maximum resolution, most detailed)
        //   "free"    : LCA-based stratification (biologically informed, handles homology well) - RECOMMENDED 
        //   "species" : Species-level stratification (good balance of resolution and interpretability)
        //   "genus"   : Genus-level stratification (broader functional categories)
        //   "family"  : Family-level stratification (even broader)
        stratification_rank: "free"
    ]
]

// Coverage thresholds for taxonomic classification (only used for Woltka)
// These values determine the minimum read coverage required to include a taxon
// Default values (0,1,5,10,15,20) work well for most projects
// Use these default values for taxonomic level 'none'
params.coverage_thresholds = params.coverage_thresholds ?: '0,1,5,10,15,20'   

// Parameter to control cleanup of intermediate files
// Set to true to remove intermediate files as soon as they are no longer needed (recommended to reduce storage)
// Set to false to keep all intermediate files (default)
params.cleanup_intermediate = true

// =====================================================================
// IMPORTANT: Host Genome Filtering Script Selection
// YOU MUST CHANGE THIS based on your sample type
// =====================================================================

// MODIFY THIS: Choose the appropriate host filtering script
// For human samples: Use "grch38-t2ty-phix-filter.sh"
// For mouse samples: Use "GRCm39-phix-filter.sh"
// For phix-filter.sh: Use "phix-filter.sh"
// Replace SCRIPT_NAME with the appropriate script name from above
params.filter_script = params.filter_script ?: "${params.scripts_dir}/common/specify_filter_script.sh"    

// Script paths based on analysis method
params.bowtie_script = "${params.scripts_dir}/woltka/bowtie2-woltka-coverage.sh"
params.woltka_functional_script = "${params.scripts_dir}/woltka/woltka-functional-profiling.sh"
params.metaphlan_script = "${params.scripts_dir}/metaphlan/metaphlan-profiling.sh"
params.concat_script = "${params.scripts_dir}/woltka/concat.py"
params.concat_functional_script = "${params.scripts_dir}/woltka/concat_functional.py"
params.metaphlan_merge_script = "${params.scripts_dir}/metaphlan/metaphlan_merge.py"
params.generate_sample_list_script = "${params.scripts_dir}/common/generate_sample_list.py"
params.processing_summary_script = "${params.scripts_dir}/common/processing_summary.py"
params.humann_script = "${params.scripts_dir}/humann/humann-profiling.sh"
params.humann_merge_script = "${params.scripts_dir}/humann/humann_merge.py"

// =====================================================================
// PROCESS DEFINITIONS - DO NOT MODIFY
// =====================================================================

// Process 0: Generate sample list
// This process automatically finds all FASTQ files in your input directory
// and creates a sample list for processing
process GENERATE_SAMPLE_LIST {
    label 'host_filter'
    publishDir "${params.output_dir}", mode: 'copy'

    output:
    path "sample_list.tsv"

    script:
    """
    python ${params.generate_sample_list_script} ${params.fastq_dir} sample_list.tsv
    """

    stub:
    """
    echo -e "sampleA\t${params.fastq_dir}/sampleA_R1.fastq.gz\t${params.fastq_dir}/sampleA_R2.fastq.gz" > sample_list.tsv
    """
}

// Process 1: Quality filtering and host removal
// This process removes low-quality reads and host DNA contamination
// It produces filtered FASTQ files for downstream analysis
process QUALITY_FILTERING_AND_HOST_REMOVAL {
    label 'host_filter'
    tag "$sample_id"
    publishDir "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq", mode: 'copy'

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}_R1.trimmed.fastq.gz"), path("${sample_id}_R2.trimmed.fastq.gz")

    script:
    def script_name = params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')
    """
    export DATABASES_DIR="${params.databases_dir}"
    export OMP_NUM_THREADS=${task.cpus}
    bash --noprofile --norc ${params.filter_script} "$sample_id" "$r1" "$r2" "${params.output_dir}/${script_name}-filtered-fastq" ${task.cpus}

    # Count reads before filtering
    total_reads_before=\$(zcat "$r1" "$r2" | wc -l)
    total_reads_before=\$((total_reads_before / 4))

    # Count reads after filtering
    total_reads_after=\$(zcat "${params.output_dir}/${script_name}-filtered-fastq/${sample_id}_R1.trimmed.fastq.gz" "${params.output_dir}/${script_name}-filtered-fastq/${sample_id}_R2.trimmed.fastq.gz" | wc -l)
    total_reads_after=\$((total_reads_after / 4))

    # Create reports directory
    mkdir -p "${params.output_dir}/reports/QUALITY_FILTERING_AND_HOST_REMOVAL"

    # Write log file
    echo -e "Sample ID: $sample_id\nTotal reads before filtering: \$total_reads_before\nTotal reads after filtering: \$total_reads_after" > "${params.output_dir}/reports/QUALITY_FILTERING_AND_HOST_REMOVAL/${sample_id}_filtering_log.txt"

    # Copy filtered files to the current directory
    cp "${params.output_dir}/${script_name}-filtered-fastq/${sample_id}_R1.trimmed.fastq.gz" .
    cp "${params.output_dir}/${script_name}-filtered-fastq/${sample_id}_R2.trimmed.fastq.gz" .
    
    # Clean up intermediate files if enabled
    if [ "${params.cleanup_intermediate}" = "true" ]; then
        PROCESS_WORK_DIR=\$(realpath \$PWD/..)
        find \$PROCESS_WORK_DIR -name "*.sam" -type f -delete
        find \$PROCESS_WORK_DIR -name "*.temp.fastq" -type f -delete
        find \$PROCESS_WORK_DIR -name "*.temp.fastq.gz" -type f -delete
        find \$PROCESS_WORK_DIR -name "*.html" -type f -delete
        find \$PROCESS_WORK_DIR -name "*.json" -type f -delete
        
        mkdir -p "${params.output_dir}/reports/CLEANUP"
        TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
        echo "[\$TIMESTAMP] Cleaned up ${sample_id} filtering files" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    fi
    """

    stub:
    """
    printf "" | gzip > ${sample_id}_R1.trimmed.fastq.gz
    printf "" | gzip > ${sample_id}_R2.trimmed.fastq.gz
    """
}

// Process 1B: Host Depletion Only
// Removes host reads from raw FASTQ files WITHOUT quality trimming (fastp).
// Produces SRA-ready host-depleted reads for public deposition.
// Use --analysis_method host_depletion with a *-hostonly.sh filter script.
process HOST_DEPLETION_ONLY {
    label 'host_filter'
    tag "$sample_id"
    publishDir "${params.output_dir}/host-depleted-fastq", mode: 'copy'

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}_R1.hostdepleted.fastq.gz"), path("${sample_id}_R2.hostdepleted.fastq.gz")

    when:
    params.analysis_method == "host_depletion"

    script:
    """
    export DATABASES_DIR="${params.databases_dir}"
    export OMP_NUM_THREADS=${task.cpus}
    bash --noprofile --norc ${params.filter_script} "$sample_id" "$r1" "$r2" "${params.output_dir}/host-depleted-fastq" ${task.cpus}

    # Count reads before and after host removal
    total_reads_before=\$(zcat "$r1" "$r2" | wc -l)
    total_reads_before=\$((total_reads_before / 4))

    total_reads_after=\$(zcat "${params.output_dir}/host-depleted-fastq/${sample_id}_R1.hostdepleted.fastq.gz" \
                              "${params.output_dir}/host-depleted-fastq/${sample_id}_R2.hostdepleted.fastq.gz" | wc -l)
    total_reads_after=\$((total_reads_after / 4))

    # Write filtering log to same dir as QC step so processing_summary.py can find it
    mkdir -p "${params.output_dir}/reports/QUALITY_FILTERING_AND_HOST_REMOVAL"
    echo -e "Sample ID: $sample_id\nTotal reads before filtering: \$total_reads_before\nTotal reads after filtering: \$total_reads_after" \
        > "${params.output_dir}/reports/QUALITY_FILTERING_AND_HOST_REMOVAL/${sample_id}_filtering_log.txt"

    cp "${params.output_dir}/host-depleted-fastq/${sample_id}_R1.hostdepleted.fastq.gz" .
    cp "${params.output_dir}/host-depleted-fastq/${sample_id}_R2.hostdepleted.fastq.gz" .
    """

    stub:
    """
    printf "" | gzip > ${sample_id}_R1.hostdepleted.fastq.gz
    printf "" | gzip > ${sample_id}_R2.hostdepleted.fastq.gz
    """
}

// Process 2A: Woltka Read Mapping and Classification
// This process maps filtered reads to reference databases using Woltka
// and performs taxonomic classification
process WOLTKA_READ_MAPPING_AND_CLASSIFICATION {
    label 'woltka'
    cache = 'lenient'  // Ensures process re-executes if script changes

    tag "$sample_id"
    maxForks (labelMaxForksMap?.get('woltka') ?: params.MAX_FORKS)

    publishDir "${params.output_dir}/woltka", mode: 'copy'

    input:
    tuple val(sample_id), path(r1_filtered), path(r2_filtered)

    output:
    tuple val(sample_id), path("taxonomy/${sample_id}"), path("taxonomy/${sample_id}_processed.cov"), path("bowtie2/${sample_id}_bowtie2_completed"), emit: taxonomy_output
    tuple val(sample_id), path("bowtie2/${sample_id}_filtered.sam"), emit: alignment_output, optional: true

    script:
    def enable_functional = params.analysis_method == "woltka_functional" ? "true" : "false"
    def enable_stratification = (params.analysis_method == "woltka_functional" && params.woltka.functional.stratification_enabled) ? "true" : "false"
    def stratification_rank = params.woltka.functional.stratification_rank ?: "free"
    """
    export DATABASES_DIR="${params.databases_dir}"
    export OMP_NUM_THREADS=${task.cpus}
    export WOLTKA_FUNCTIONAL_ENABLED="${enable_functional}"
    export WOLTKA_STRATIFICATION_ENABLED="${enable_stratification}"
    export WOLTKA_STRATIFICATION_RANK="${stratification_rank}"
    
    # Create output directory structure
    mkdir -p taxonomy
    
    bash ${params.bowtie_script} "$sample_id" "$r1_filtered" "$r2_filtered" . ${task.cpus}

    # Extract alignment rate from bowtie2 log
    alignment_rate=\$(grep -oP '[0-9]+\\.[0-9]+(?=% overall alignment rate)' "bowtie2/${sample_id}_bowtie2.log")

    # Create reports directory
    mkdir -p "${params.output_dir}/reports/WOLTKA_READ_MAPPING_AND_CLASSIFICATION"

    # Write log file
    echo -e "Sample ID: $sample_id\nAlignment rate: \$alignment_rate%" > "${params.output_dir}/reports/WOLTKA_READ_MAPPING_AND_CLASSIFICATION/${sample_id}_alignment_log.txt"
    
    # Clean up intermediate files if enabled
    if [ "${params.cleanup_intermediate}" = "true" ]; then
        PROCESS_WORK_DIR=\$(realpath \$PWD/..)
        find \$PROCESS_WORK_DIR -name "temp_*.sam" -type f -delete
        find \$PROCESS_WORK_DIR -name "*.bt2" -type f -delete
        
        mkdir -p "${params.output_dir}/reports/CLEANUP"
        TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
        echo "[\$TIMESTAMP] Cleaned up ${sample_id} mapping files" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    fi
    """

    stub:
    """
    mkdir -p taxonomy bowtie2
    mkdir -p taxonomy/${sample_id}
    touch taxonomy/${sample_id}_processed.cov
    touch bowtie2/${sample_id}_bowtie2_completed
    # provide alignment file for functional step
    touch bowtie2/${sample_id}_filtered.sam
    """
}

// Process 2B: MetaPhlan Read Mapping and Classification
// This process maps filtered reads to reference databases using MetaPhlan
// and performs taxonomic classification
process METAPHLAN_READ_MAPPING_AND_CLASSIFICATION {
    label 'metaphlan'
    cache = 'lenient'  // Ensures process re-executes if script changes

    tag "$sample_id"
    maxForks (labelMaxForksMap?.get('metaphlan') ?: params.MAX_FORKS)

    // Modified publishDir directive to publish only specific files
    publishDir "${params.output_dir}/metaphlan", mode: 'copy', saveAs: { filename ->
        // Always publish MetaPhlAn profiles
        if (filename.endsWith("_profile.txt")) return filename

        // Optionally keep SAM/bowtie2 outputs for downstream workflows (e.g., StrainPhlAn)
        if (params.metaphlan.keep_alignments &&
            (filename.endsWith("_bowtie2.bz2") || filename.endsWith(".sam.bz2"))) {
            return filename
        }

        // Don't publish anything else
        return null
    }

    input:
    tuple val(sample_id), path(r1_filtered), path(r2_filtered)

    output:
    tuple val(sample_id), path("${sample_id}"), path("metaphlan/${sample_id}_metaphlan_completed"), emit: sample_output, optional: true
    path "metaphlan/${sample_id}_profile.txt", emit: profile_output
    path "metaphlan/${sample_id}_bowtie2.bz2", emit: bowtie2_output, optional: true
    path "metaphlan/${sample_id}.sam.bz2", emit: sam_output, optional: true

    script:
    // Use HUMAnN's MetaPhlAn index when running HUMAnN, otherwise use regular MetaPhlAn index
    def metaphlan_index = params.analysis_method == "humann" ? params.humann.metaphlan_index : params.metaphlan.index
    // metaphlan_version controls which conda env and CLI flags are used inside the shell script
    def metaphlan_version = params.metaphlan.metaphlan_version ?: "4.1"
    
    """
    export DATABASES_DIR="${params.databases_dir}"
    export OMP_NUM_THREADS=${task.cpus}
    
    # Create script execution environment variables
    export METAPHLAN_DATABASE_DIR="${params.metaphlan.database_dir ?: "${params.databases_dir}/metaphlan"}"
    export METAPHLAN_INDEX="${metaphlan_index}"
    export METAPHLAN_ADD_VIRUSES=${params.metaphlan.add_viruses}
    export METAPHLAN_UNCLASSIFIED=${params.metaphlan.unclassified_estimation}
    export KEEP_ALIGNMENTS=${params.metaphlan.keep_alignments}
    export METAPHLAN_VERSION="${metaphlan_version}"
    
    # Run the MetaPhlan processing script
    bash ${params.metaphlan_script} "$sample_id" "$r1_filtered" "$r2_filtered" . ${task.cpus}

    # Create reports directory for this process if it doesn't exist
    mkdir -p "${params.output_dir}/reports/METAPHLAN_PROFILING"

    # Extract MetaPhlan stats from log file if available
    if [ -f "metaphlan/${sample_id}_metaphlan.log" ]; then
        echo -e "Sample ID: $sample_id\nMetaPhlan processing completed" > "${params.output_dir}/reports/METAPHLAN_PROFILING/${sample_id}_metaphlan_log.txt"
        # Extract and append additional stats
        grep -i "total reads processed" "metaphlan/${sample_id}_metaphlan.log" >> "${params.output_dir}/reports/METAPHLAN_PROFILING/${sample_id}_metaphlan_log.txt" 2>/dev/null || true
        grep -i "unclassified" "metaphlan/${sample_id}_profile.txt" >> "${params.output_dir}/reports/METAPHLAN_PROFILING/${sample_id}_metaphlan_log.txt" 2>/dev/null || true
    fi
    
    # Copy the profile to the reports directory
    if [ -f "metaphlan/${sample_id}_profile.txt" ]; then
        cp "metaphlan/${sample_id}_profile.txt" "${params.output_dir}/reports/METAPHLAN_PROFILING/${sample_id}_profile.txt"
    fi
    
    # Clean up intermediate files if enabled
    if [ "${params.cleanup_intermediate}" = "true" ]; then
        # Find and remove intermediate files from this process
        echo "Cleaning up intermediate files for ${sample_id} MetaPhlan processing..."
        
        # Find current process work directory (1 level up from task work dir)
        PROCESS_WORK_DIR=\$(realpath \$PWD/..)
        
        # Look for and remove intermediate files
        find \$PROCESS_WORK_DIR -name "*.temp.*" -type f -delete
        find \$PROCESS_WORK_DIR -name "*.bt2" -type f -delete
        
        # Create cleanup log directory if it doesn't exist
        mkdir -p "${params.output_dir}/reports/CLEANUP"
        TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
        echo "[\$TIMESTAMP] Cleaned up intermediate files for ${sample_id} MetaPhlan processing" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    fi
    """

    stub:
    """
    mkdir -p metaphlan
    echo -e "# sample\trel_abundance" > metaphlan/${sample_id}_profile.txt
    touch metaphlan/${sample_id}_metaphlan_completed
    # create dummy file named as sample_id to satisfy tuple path
    touch ${sample_id}
    """
}

// Process 3A: Prepare Woltka BIOM tables
// This process combines Woltka taxonomic classification results into BIOM tables
process PREPARE_WOLTKA_BIOM_TABLES {
    label 'merge'
    publishDir "${params.output_dir}/woltka/taxonomy", mode: 'copy'

    input:
    path sample_dirs
    path coverage_files
    val coverage_thresholds

    output:
    path "combined-*.biom", emit: biom_files, optional: true
    val true, emit: analysis_completed

    script:
    """
    # Initialize conda environment efficiently
    eval "\$(conda shell.bash hook)" 2>/dev/null || {
        CONDA_PATHS=("/tscc/nfs/home/\$USER/miniconda3" "\$HOME/miniconda3" "/opt/conda")
        for path in "\${CONDA_PATHS[@]}"; do
                    [ -f "\$path/etc/profile.d/conda.sh" ] && source "\$path/etc/profile.d/conda.sh" && break
    done
}
conda activate nf-woltka

# Run the concat.py script with the activated environment
python ${params.concat_script} . ${coverage_thresholds}
    
    # Copy log to reports directory
    mkdir -p "${params.output_dir}/reports/PREPARE_BIOM_TABLES"
    cp .command.log "${params.output_dir}/reports/PREPARE_BIOM_TABLES/woltka_concat_log.txt" || echo "Could not copy log file"
    
    # Clean up intermediate files if enabled
    if [ "${params.cleanup_intermediate}" = "true" ]; then
        PROCESS_WORK_DIR=\$(realpath \$PWD/..)
        find \$PROCESS_WORK_DIR -name "*.tmp" -type f -delete
        
        mkdir -p "${params.output_dir}/reports/CLEANUP"
        TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
        echo "[\$TIMESTAMP] Cleaned up BIOM table preparation files" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    fi
    """

    stub:
    """
    echo "BIOM" > combined-coverage-0.biom
    """
}

// Process 3B: Prepare Functional BIOM Tables  
// This process combines functional BIOM tables across all samples for each functional type
process PREPARE_FUNCTIONAL_BIOM_TABLES {
    label 'merge'
    publishDir "${params.output_dir}/woltka", mode: 'copy'

    input:
    path functional_dirs
    val functional_completed

    output:
    path "functional_merged/"
    val true, emit: functional_analysis_completed

    when:
    params.analysis_method == "woltka_functional"

    script:
    """
    # Initialize conda environment efficiently
    eval "\$(conda shell.bash hook)" 2>/dev/null || {
        CONDA_PATHS=("/tscc/nfs/home/\$USER/miniconda3" "\$HOME/miniconda3" "/opt/conda")
        for path in "\${CONDA_PATHS[@]}"; do
            [ -f "\$path/etc/profile.d/conda.sh" ] && source "\$path/etc/profile.d/conda.sh" && break
        done
    }
    conda activate nf-woltka

    # Create temporary directory with all functional results
    mkdir -p temp_functional
    
    # Debug: List what functional_dirs contains
    echo "=== DEBUG: Functional directories received ==="
    ls -la . | grep "^d"
    echo "=== Copying functional directories ==="
    
    # Copy all functional sample directories
    for dir in ${functional_dirs}; do
        if [ -d "\$dir" ]; then
            echo "Copying: \$dir"
            cp -r "\$dir" temp_functional/
        else
            echo "Warning: \$dir is not a directory"
        fi
    done
    
    # Verify what was copied
    echo "=== Contents of temp_functional ==="
    ls -la temp_functional/
    
    # Run functional BIOM concatenation
    python ${params.concat_functional_script} temp_functional functional_merged

    # Create reports directory and copy log
    mkdir -p "${params.output_dir}/reports/PREPARE_FUNCTIONAL_BIOM_TABLES"
    cp .command.log "${params.output_dir}/reports/PREPARE_FUNCTIONAL_BIOM_TABLES/functional_concat_log.txt"

    # Clean up temporary directory
    rm -rf temp_functional
    """

    stub:
    """
    mkdir -p functional_merged
    echo "functional" > functional_merged/dummy.txt
    """
}

// Process 3C: Woltka Functional Profiling
// This process performs functional classification using Woltka with pre-generated alignment files
process WOLTKA_FUNCTIONAL_PROFILING {
    label 'woltka'
    tag "$sample_id"
    maxForks (labelMaxForksMap?.get('woltka') ?: params.MAX_FORKS)

    publishDir "${params.output_dir}/woltka", mode: 'copy', saveAs: { filename ->
        if (filename.startsWith("functional/")) {
            // Preserve the functional directory structure with sample-specific paths
            return filename
        }
        return null
    }

    input:
    tuple val(sample_id), path(alignment_file), path(taxonomy_mappings_dir)

    output:
    tuple val(sample_id), path("functional/${sample_id}"), path("functional/${sample_id}/${sample_id}_functional_completed")

    when:
    params.analysis_method == "woltka_functional"

    script:
    // Make functional params robust to CLI overrides that may replace map entries
    def functionalConfig = (params.woltka instanceof Map && params.woltka.functional instanceof Map) ? params.woltka.functional : [:]

    // Allow ranks to be missing, a single string, or a list; default to 'metacyc'
    def functionalRanksParam = functionalConfig.containsKey('ranks') ? functionalConfig.ranks : null
    def functional_ranks = (
        functionalRanksParam instanceof List ? functionalRanksParam :
        functionalRanksParam ? [ functionalRanksParam ] :
        ['metacyc']
    ).join(',')

    // Booleans may be absent; treat missing as false
    def enable_stratification = functionalConfig.stratification_enabled ? "true" : "false"

    // Provide safe fallbacks for coordinate and database paths when missing
    def coords_file = (functionalConfig.containsKey('coords_file') && functionalConfig.coords_file) ? functionalConfig.coords_file : "${params.databases_dir}/wol2_functional/ftp.microbio.me/pub/wol2/proteins/coords.txt.xz"
    def database_base = (functionalConfig.containsKey('database_base') && functionalConfig.database_base) ? functionalConfig.database_base : "${params.databases_dir}/wol2_functional/ftp.microbio.me/pub/wol2/function"

    def taxonomy_path = enable_stratification == "true" ? taxonomy_mappings_dir.name : ""
    """
    # Set environment variables for functional profiling
    export WOLTKA_FUNCTIONAL_COORDS="${coords_file}"
    export WOLTKA_FUNCTIONAL_DB_BASE="${database_base}"
    export WOLTKA_STRATIFICATION_ENABLED="${enable_stratification}"
    export WOLTKA_TAXONOMY_MAPPINGS_PATH="\$([ -n '${taxonomy_path}' ] && realpath ${taxonomy_path} || echo '')"
    export DATABASES_DIR="${params.databases_dir}"
    export OMP_NUM_THREADS=${task.cpus}
    
    # Run functional profiling script
    bash ${params.woltka_functional_script} "$sample_id" "$alignment_file" . "${functional_ranks}" ${task.cpus}

    # Create reports directory
    mkdir -p "${params.output_dir}/reports/WOLTKA_FUNCTIONAL_PROFILING"

    # Copy functional profiling logs to reports directory
    if [ -d "functional/${sample_id}" ]; then
        find functional/${sample_id} -name "*_woltka.log" -exec cp {} "${params.output_dir}/reports/WOLTKA_FUNCTIONAL_PROFILING/" \\;
        
        # Create summary log
        echo "Sample ID: $sample_id" > "${params.output_dir}/reports/WOLTKA_FUNCTIONAL_PROFILING/${sample_id}_functional_summary.txt"
        echo "Functional ranks processed: ${functional_ranks}" >> "${params.output_dir}/reports/WOLTKA_FUNCTIONAL_PROFILING/${sample_id}_functional_summary.txt"
        echo "Output directory: functional/${sample_id}/" >> "${params.output_dir}/reports/WOLTKA_FUNCTIONAL_PROFILING/${sample_id}_functional_summary.txt"
        
        # List generated BIOM files
        echo "Generated BIOM files:" >> "${params.output_dir}/reports/WOLTKA_FUNCTIONAL_PROFILING/${sample_id}_functional_summary.txt"
        find functional/${sample_id} -name "*.biom" | sed 's/^/  /' >> "${params.output_dir}/reports/WOLTKA_FUNCTIONAL_PROFILING/${sample_id}_functional_summary.txt"
    fi
    
    # Clean up intermediate files if enabled
    if [ "${params.cleanup_intermediate}" = "true" ]; then
        PROCESS_WORK_DIR=\$(realpath \$PWD/..)
        find \$PROCESS_WORK_DIR -name "temp_*.sam" -type f -delete
        find \$PROCESS_WORK_DIR -name "temp_*.txt" -type f -delete
        
        mkdir -p "${params.output_dir}/reports/CLEANUP"
        TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
        echo "[\$TIMESTAMP] Cleaned up ${sample_id} functional profiling files" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    fi
    """

    stub:
    """
    mkdir -p functional/${sample_id}
    touch functional/${sample_id}/${sample_id}_functional_completed
    """
}

// Process 3C: Merge MetaPhlAn Profiles
// This process merges the taxonomic profiles from all samples
process MERGE_METAPHLAN_PROFILES {
    label 'merge'
    publishDir "${params.output_dir}/metaphlan", mode: 'copy'

    input:
    path profile_files
    
    output:
    path "combined-merged*.txt"
    val true, emit: analysis_completed
    
    when:
    params.analysis_method == "metaphlan" || (params.analysis_method == "humann" && params.humann.merge_metaphlan_profiles)
    
    script:
    def db_dir = params.metaphlan.database_dir ? params.metaphlan.database_dir : "${params.databases_dir}/metaphlan"
    // Use HUMAnN's MetaPhlAn index when running HUMAnN, otherwise use regular MetaPhlAn index
    def metaphlan_index = params.analysis_method == "humann" ? params.humann.metaphlan_index : params.metaphlan.index
    """
    # Initialize conda environment efficiently
    eval "\$(conda shell.bash hook)" 2>/dev/null || {
        CONDA_PATHS=("/tscc/nfs/home/\$USER/miniconda3" "\$HOME/miniconda3" "/opt/conda")
        for path in "\${CONDA_PATHS[@]}"; do
            [ -f "\$path/etc/profile.d/conda.sh" ] && source "\$path/etc/profile.d/conda.sh" && break
        done
    }
    conda activate humann
    
    # Create directory for profiles
    mkdir -p profiles
    
    # Copy all input files to the profiles directory
    for file in ${profile_files}; do
        cp \$file profiles/
    done
    
    # Find all profile files (they might have different extensions)
    echo "Looking for MetaPhlAn profile files..."
    find profiles -type f | grep -v "combined" > profile_list.txt
    
    # Count profile files
    PROFILE_COUNT=\$(cat profile_list.txt | wc -l)
    echo "Found \$PROFILE_COUNT MetaPhlAn profile files"
    
    if [ \$PROFILE_COUNT -eq 0 ]; then
        echo "Error: No MetaPhlAn profile files found!"
        exit 1
    fi
    
    # Print the list of profile files
    echo "Profile files to merge:"
    cat profile_list.txt | sed 's/^/  - /'
    
    # Run merge_metaphlan_tables.py
    echo "Merging MetaPhlAn tables..."
    merge_metaphlan_tables.py \$(cat profile_list.txt) > combined-merged.txt
    
    # Check if the merged file was created successfully
    if [ ! -s "combined-merged.txt" ]; then
        echo "Error: Failed to create merged MetaPhlAn profile!"
        exit 1
    fi
    
    # Convert to GTDB taxonomy if requested
    if [ "${params.metaphlan.use_gtdb_taxonomy}" = "true" ]; then
        echo "Converting to GTDB taxonomy..."
        
        # Export database location for MetaPhlAn
        export METAPHLAN_BOWTIE2DB="${db_dir}"
        export METAPHLAN_DATABASE_LOCATION="${db_dir}"
        export METAPHLAN_INDEX="${metaphlan_index}"
        
        # Run the GTDB conversion
        sgb_to_gtdb_profile.py -i combined-merged.txt -o combined-merged-gtdb.txt || {
            echo "Warning: Failed to convert to GTDB taxonomy. Using original profile."
        }
    fi
    
    # Copy the .command.log to the reports directory
    mkdir -p "${params.output_dir}/reports/METAPHLAN_MERGE"
    cp .command.log "${params.output_dir}/reports/METAPHLAN_MERGE/metaphlan_merge_log.txt"
    
    # Clean up intermediate files if enabled
    if [ "${params.cleanup_intermediate}" = "true" ]; then
        # Find and remove intermediate files from this process
        echo "Cleaning up intermediate files from MetaPhlan profile merging..."
        
        # Find current process work directory (1 level up from task work dir)
        PROCESS_WORK_DIR=\$(realpath \$PWD/..)
        
        # Find and remove temporary files
        find \$PROCESS_WORK_DIR -name "*.tmp" -type f -delete
        find \$PROCESS_WORK_DIR -name "tmp_*" -type d -exec rm -rf {} \\; 2>/dev/null || true
        
        # Create cleanup log directory if it doesn't exist
        mkdir -p "${params.output_dir}/reports/CLEANUP"
        TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
        echo "[\$TIMESTAMP] Cleaned up intermediate files from MetaPhlan profile merging" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    fi
    """

    stub:
    """
    echo -e "# merged profile" > combined-merged.txt
    """
}

// Process 3C: HUMAnN Functional Profiling
// This process uses HUMAnN to perform functional profiling
// It generates gene family, reaction, and pathway abundance tables
process HUMANN_FUNCTIONAL_PROFILING {
    label 'humann'
    tag "$sample_id"
    
    publishDir "${params.output_dir}/humann", mode: 'copy', pattern: "${sample_id}_*.{tsv,log}"
    publishDir "${params.output_dir}/metaphlan", mode: 'copy', saveAs: { filename ->
        def fname = filename.toString()
        if( !fname.startsWith("metaphlan_output/") ) return null
        def basename = fname - "metaphlan_output/"
        if( basename == "${sample_id}_profile.tsv" ) return basename
        if( params.metaphlan.keep_alignments &&
            (basename.endsWith("_bowtie2.bz2") || basename.endsWith(".sam.bz2")) ) {
            return basename
        }
        return null
    }
    
    input:
    tuple val(sample_id), path(r1_filtered), path(r2_filtered)
    
    output:
    // The middle-file slot (_3_*) is version-dependent so it is emitted separately
    // below rather than embedded in this tuple, keeping tuple indices stable.
    tuple val(sample_id), 
          path("${sample_id}_0.log"), 
          path("${sample_id}_1_metaphlan_profile.tsv"), 
          path("${sample_id}_2_genefamilies.tsv"), 
          path("${sample_id}_4_pathabundance.tsv"), 
          emit: humann_results
    // HUMAnN 4 produces reaction abundances (CPM); HUMAnN 3 produces pathway coverage (0-1 fraction).
    // Exactly one of these two will be present per sample depending on humann_version.
    path "${sample_id}_3_reactions.tsv",   emit: reactions_output,   optional: true
    path "${sample_id}_3_pathcoverage.tsv", emit: pathcoverage_output, optional: true
    path "metaphlan_output/${sample_id}_profile.tsv", emit: profile_output
    path "metaphlan_output/${sample_id}_bowtie2.bz2", emit: humann_bowtie2_output, optional: true
    path "metaphlan_output/${sample_id}.sam.bz2", emit: humann_sam_output, optional: true
    
    when:
    params.analysis_method == "humann"
    
    script:
    def db_dir = params.metaphlan.database_dir ? params.metaphlan.database_dir : "${params.databases_dir}/metaphlan"
    def humann_version = params.humann.humann_version ?: "4"
    """
    # Set essential environment variables for database paths
    export DATABASES_DIR="${params.databases_dir}"
    export OMP_NUM_THREADS=${task.cpus}
    export METAPHLAN_DATABASE_DIR="${params.metaphlan.database_dir ?: "${params.databases_dir}/metaphlan"}"
    export METAPHLAN_DATABASE_LOCATION="${db_dir}"
    export METAPHLAN_INDEX="${params.humann.metaphlan_index}"
    export METAPHLAN_ADD_VIRUSES=${params.metaphlan.add_viruses}
    export METAPHLAN_UNCLASSIFIED=${params.metaphlan.unclassified_estimation}
    export KEEP_ALIGNMENTS=${params.metaphlan.keep_alignments}
    export HUMANN_NUCLEOTIDE_DB="${params.humann.nucleotide_db}"
    export HUMANN_PROTEIN_DB="${params.humann.protein_db}"
    export HUMANN_UTILITY_DB="${params.humann.utility_mapping_db}"
    export HUMANN_MEMORY_USE="${params.humann.memory_use ?: "maximum"}"
    export HUMANN_COUNT_NORMALIZATION="${params.humann.count_normalization ?: "Adjusted CPMs"}"
    export HUMANN_VERSION="${humann_version}"
    
    # Run the HUMAnN profiling script
    bash ${params.humann_script} "${sample_id}" "${r1_filtered}" "${r2_filtered}" "." "${task.cpus}"
    
    # Create reports directory for this process
    mkdir -p "${params.output_dir}/reports/HUMANN_PROFILING"
    
    # Copy log files to reports directory
    cp "${sample_id}_0.log" "${params.output_dir}/reports/HUMANN_PROFILING/${sample_id}_humann_log.txt"
    
    # Enhanced cleanup strategy for intermediate files
    TEMP_DIR="${sample_id}_humann_temp"
    if [ -d "\${TEMP_DIR}" ]; then
        echo "Performing targeted cleanup of temporary files..."
        # Remove SAM files
        find "\${TEMP_DIR}" -name "*.sam" -type f -delete
        # Remove other intermediate files
        find "\${TEMP_DIR}" -name "*_aligned.tsv" -type f -delete
        find "\${TEMP_DIR}" -name "*_unaligned.fa" -type f -delete 
        find "\${TEMP_DIR}" -name "*_database.ffn" -type f -delete
        find "\${TEMP_DIR}" -name "*_metaphlan_bowtie2.txt" -type f -delete
        
        # Log cleanup action
        mkdir -p "${params.output_dir}/reports/CLEANUP"
        TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
        echo "[\$TIMESTAMP] Removed temporary files for ${sample_id} HUMAnN processing" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    fi
    
    # Perform full cleanup if enabled
    if [ "${params.cleanup_intermediate}" = "true" ]; then
        # Remove the entire temp directory
        rm -rf "${sample_id}_humann_temp"
        # Clean up any other temporary files in the process work directory
        PROCESS_WORK_DIR=\$(realpath \$PWD/..)
        find \$PROCESS_WORK_DIR -name "*.temp.*" -type f -delete
        find \$PROCESS_WORK_DIR -name "*.bt2" -type f -delete
        
        mkdir -p "${params.output_dir}/reports/CLEANUP"
        TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
        echo "[\$TIMESTAMP] Cleaned up ${sample_id} HUMAnN processing files" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    fi
    """

    stub:
    """
    mkdir -p metaphlan_output
    echo -e "# log" > ${sample_id}_0.log
    echo -e "feature\t${sample_id}" > ${sample_id}_1_metaphlan_profile.tsv
    echo -e "gene\t${sample_id}" > ${sample_id}_2_genefamilies.tsv
    echo -e "reaction\t${sample_id}" > ${sample_id}_3_reactions.tsv
    echo -e "pathway\t${sample_id}" > ${sample_id}_4_pathabundance.tsv
    cp ${sample_id}_1_metaphlan_profile.tsv metaphlan_output/${sample_id}_profile.tsv
    """
    // Note: stub always creates _3_reactions.tsv so the reactions_output emit is satisfied.
    // When humann_version = "3", the real run produces _3_pathcoverage.tsv instead.
}

// Process 3D: Merge HUMAnN Results
// This process merges the HUMAnN results from all samples
process MERGE_HUMANN_RESULTS {
    label 'merge'
    publishDir "${params.output_dir}/humann/merged", mode: 'copy'
    
    input:
    path gene_family_files
    path reaction_files
    path pathway_abundance_files
    
    output:
    path "merged_*.tsv"
    val true, emit: analysis_completed
    
    script:
    """
    # Create a temporary directory to store HUMAnN output files
    mkdir -p humann_outputs
    cp ${gene_family_files} humann_outputs/
    cp ${reaction_files} humann_outputs/
    cp ${pathway_abundance_files} humann_outputs/
    
    # Initialize conda environment efficiently
    eval "\$(conda shell.bash hook)" 2>/dev/null || {
        CONDA_PATHS=("/tscc/nfs/home/\$USER/miniconda3" "\$HOME/miniconda3" "/opt/conda")
        for path in "\${CONDA_PATHS[@]}"; do
            [ -f "\$path/etc/profile.d/conda.sh" ] && source "\$path/etc/profile.d/conda.sh" && break
        done
    }
    conda activate humann
    
    # Run HUMAnN merge script
    python ${params.humann_merge_script} humann_outputs --output_dir .
    
    # Create reports directory and copy log
    mkdir -p "${params.output_dir}/reports/HUMANN_MERGE"
    cp .command.log "${params.output_dir}/reports/HUMANN_MERGE/humann_merge_log.txt"
    
    # Remove the temporary directory after merging
    echo "Cleaning up temporary directory..."
    rm -rf humann_outputs
    
    # Log the cleanup action
    mkdir -p "${params.output_dir}/reports/CLEANUP"
    TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
    echo "[\$TIMESTAMP] Cleaned up temporary directory from HUMAnN results merging" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    
    # Additional cleanup if enabled
    if [ "${params.cleanup_intermediate}" = "true" ]; then
        echo "Performing additional cleanup of intermediate files..."
        # Find and remove temporary files in the process work directory
        PROCESS_WORK_DIR=\$(realpath \$PWD/..)
        find \$PROCESS_WORK_DIR -name "*.tmp" -type f -delete
        find \$PROCESS_WORK_DIR -name "tmp_*" -type d -exec rm -rf {} \\; 2>/dev/null || true
        
        TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
        echo "[\$TIMESTAMP] Completed cleanup of intermediate files" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    fi
    """

    stub:
    """
    echo -e "gene\tsampleA" > merged_genefamilies.tsv
    echo -e "reaction\tsampleA" > merged_reactions.tsv
    echo -e "pathway\tsampleA" > merged_pathabundance.tsv
    """
}

// Process 4: Generate processing summary
// This process creates a summary report of the processing results
// including read counts, filtering statistics, and alignment rates
process GENERATE_PROCESSING_SUMMARY {
    label 'summary'
    publishDir "${params.output_dir}", mode: 'copy'

    input:
    val trigger
    val analysis_completed

    output:
    path "processing_summary.csv"
    val true, emit: summary_completed

    script:
    def reports_dir
    def alignment_dir
    def humann_dir_option = ""
    
    if (params.analysis_method == "humann") {
        reports_dir = "${params.output_dir}/reports/HUMANN_PROFILING"
        alignment_dir = "${params.output_dir}/reports/HUMANN_PROFILING"
        humann_dir_option = "${params.output_dir}/humann"
    } else if (params.analysis_method == "metaphlan") {
        reports_dir = "${params.output_dir}/reports/METAPHLAN_PROFILING"
        alignment_dir = "${params.output_dir}/reports/METAPHLAN_PROFILING"
    } else if (params.analysis_method == "woltka_functional") {
        reports_dir = "${params.output_dir}/reports/WOLTKA_FUNCTIONAL_PROFILING"
        alignment_dir = "${params.output_dir}/reports/WOLTKA_READ_MAPPING_AND_CLASSIFICATION"
    } else if (params.analysis_method == "host_depletion") {
        reports_dir = "${params.output_dir}/reports/QUALITY_FILTERING_AND_HOST_REMOVAL"
        alignment_dir = "${params.output_dir}/reports/QUALITY_FILTERING_AND_HOST_REMOVAL"
    } else {
        // Default woltka case
        reports_dir = "${params.output_dir}/reports/WOLTKA_READ_MAPPING_AND_CLASSIFICATION"
        alignment_dir = "${params.output_dir}/reports/WOLTKA_READ_MAPPING_AND_CLASSIFICATION"
    }
    
    """
    # Initialize conda environment efficiently
    eval "\$(conda shell.bash hook)" 2>/dev/null || {
        CONDA_PATHS=("/tscc/nfs/home/\$USER/miniconda3" "\$HOME/miniconda3" "/opt/conda")
        for path in "\${CONDA_PATHS[@]}"; do
            [ -f "\$path/etc/profile.d/conda.sh" ] && source "\$path/etc/profile.d/conda.sh" && break
        done
    }
    
    # Activate appropriate conda environment based on analysis method
    if [ "${params.analysis_method}" = "humann" ] || [ "${params.analysis_method}" = "metaphlan" ]; then
    conda activate humann
else
    conda activate nf-woltka
fi
    # host_depletion uses nf-woltka (already activated above via the else branch)
    
    # Create alignment directory if it doesn't exist (prevent script failure)
    mkdir -p "${reports_dir}"
    mkdir -p "${alignment_dir}"
    
    # Run the processing summary script with correct alignment directory
    python ${params.processing_summary_script} "${params.output_dir}/reports/QUALITY_FILTERING_AND_HOST_REMOVAL" "${alignment_dir}" processing_summary.csv ${humann_dir_option ? humann_dir_option : ""}
    
    # Final round of cleanup after all processes are complete
    if [ "${params.cleanup_intermediate}" = "true" ]; then
        echo "Performing final cleanup of any remaining intermediate files..."
        
        # Get Nextflow work directory
        NF_WORK_DIR=\$(realpath \$PWD/../../..)
        
        # Find and clean up any remaining intermediate files
        find \$NF_WORK_DIR -name "*.tmp" -type f -delete
        
        # Record disk usage after final cleanup
        mkdir -p "${params.output_dir}/reports/CLEANUP"
        TIMESTAMP=\$(date "+%Y-%m-%d %H:%M:%S")
        echo "[\$TIMESTAMP] Final cleanup completed" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
        echo "Disk usage after all processing:" >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
        du -sh \$NF_WORK_DIR >> "${params.output_dir}/reports/CLEANUP/progressive_cleanup.log"
    fi
    """

    stub:
    """
    echo "sample,total_reads_before,total_reads_after,alignment_rate" > processing_summary.csv
    echo "sampleA,0,0,0.0" >> processing_summary.csv
    """
}

// =====================================================================
// MAIN WORKFLOW - DO NOT MODIFY
// =====================================================================
workflow {
    // Help/usage
    if (params.help as boolean) {
        def usage = """
        Copy a script from nextflow_scripts/submit/ into your project folder,
        replace PROJECT / YOUR_EMAIL / YOUR_USERNAME, then: sbatch submit_woltka.sh
        See docs/USAGE.md. To invoke the pipeline directly:

        Usage: nextflow run nextflow_scripts/metagenomics_pipeline.nf --analysis_method <woltka|woltka_functional|metaphlan|humann|host_depletion> --fastq_dir <path> --outdir <path>

        Required:
          --analysis_method        woltka | woltka_functional | metaphlan | humann | host_depletion
          --fastq_dir <path>       Directory of Sample_R1.fastq.gz / Sample_R2.fastq.gz pairs
          --outdir <path>          Writable output directory (use scratch)
          --filter_script <path>   Host filtering script from nextflow_scripts/common/
                                   host_depletion requires a *-hostonly.sh variant

        Optional:
          --databases_dir <path>   Path to reference databases
          --coverage_thresholds    Comma-separated coverage thresholds (woltka)
          --cleanup_intermediate   true|false (default: true)
          --CPUS_PER_TASK          CPUs per task (default: 32)
          --TOTAL_CPUS             Total CPU budget (default: 256)
          --validate_params        Print all resolved parameters and exit

        Method-specific options (--woltka.*, --metaphlan.*, --humann.*) are listed in
        docs/PARAMETERS.md.

        Configuration (pass with -c, combine as needed):
          -c conf/conda.config     Activate the named conda environments
          -c conf/tscc.config      SLURM settings for TSCC
          -c conf/local.config     Run on the local machine
        """
        log.info usage
        exit 0
    }

    if (params.validate_params as boolean) {
        log.info "Parameters:\n" + params.toString()
        exit 0
    }
    // Check if analysis_method is specified
    if (params.analysis_method == "null") {
        error """
        ERROR: Analysis method not specified!
        
        You must specify which analysis method to use with --analysis_method
        Valid options are:
          --analysis_method woltka            : Use Woltka for taxonomic classification
          --analysis_method woltka_functional : Use Woltka for taxonomic + functional classification
          --analysis_method metaphlan         : Use MetaPhlan for taxonomic classification
          --analysis_method humann            : Use HUMAnN for functional profiling (includes MetaPhlAn)
          --analysis_method host_depletion    : Host removal only (no quality trimming) for SRA deposition
        
        Example: nextflow run metagenomics_pipeline.nf --analysis_method woltka
        """
    }

    // Check if analysis method is valid
    if (!["woltka", "woltka_functional", "metaphlan", "humann", "host_depletion"].contains(params.analysis_method)) {
        error """
        ERROR: Invalid analysis method specified: ${params.analysis_method}
        
        Valid options are:
          --analysis_method woltka            : Use Woltka for taxonomic classification
          --analysis_method woltka_functional : Use Woltka for taxonomic + functional classification
          --analysis_method metaphlan         : Use MetaPhlan for taxonomic classification 
          --analysis_method humann            : Use HUMAnN for functional profiling (includes MetaPhlAn)
          --analysis_method host_depletion    : Host removal only (no quality trimming) for SRA deposition
        
        Example: nextflow run metagenomics_pipeline.nf --analysis_method woltka
        """
    }

    // Print selected analysis method
    log.info "====================================================================="
    log.info "Selected analysis method: ${params.analysis_method}"
    if (params.analysis_method == "humann" && params.humann.merge_metaphlan_profiles) {
        log.info "Will also merge MetaPhlAn profiles from HUMAnN analysis"
    }
    if (params.analysis_method == "host_depletion") {
        log.info "Mode: host removal only (no fastp) -- output suitable for SRA deposition"
        log.info "Use a *-hostonly.sh filter script (e.g. grch38-t2ty-phix-hostonly.sh)"
    }
    log.info "====================================================================="

    // Generate sample list
    sample_list_ch = GENERATE_SAMPLE_LIST()

    // Create channel from generated sample list
    samples_ch = sample_list_ch
        .splitCsv(header:false, sep:'\t')
        .map { row -> tuple(row[0], file(row[1], checkIfExists: false), file(row[2], checkIfExists: false)) }

    // host_depletion: run host-only filter and stop -- no downstream analysis
    if (params.analysis_method == "host_depletion") {
        depleted = HOST_DEPLETION_ONLY(samples_ch)
        summary_trigger = depleted.map { it[0] }.collect()
        GENERATE_PROCESSING_SUMMARY(summary_trigger, Channel.value(true))
    } else {

    // Run quality filtering (fastp + host removal) for all analysis methods
    filtered_reads = QUALITY_FILTERING_AND_HOST_REMOVAL(samples_ch)

    // Branch into the selected analysis method
    if (params.analysis_method == "humann") {
        // Run HUMAnN directly (which will run MetaPhlAn internally)
        humann_results = HUMANN_FUNCTIONAL_PROFILING(filtered_reads)
        
        // Extract files for merging from the humann_results channel.
        // Tuple layout: (sample_id[0], log[1], mpa_profile[2], genefamilies[3], pathabundance[4])
        genefamily_files    = humann_results.humann_results.map { it[3] }.collect()
        pathabundance_files = humann_results.humann_results.map { it[4] }.collect()

        // The middle file is version-dependent:
        //   HUMAnN 4 → reactions_output  (*_3_reactions.tsv)    — CPM reaction abundances
        //   HUMAnN 3 → pathcoverage_output (*_3_pathcoverage.tsv) — pathway coverage fractions
        // Mixing both channels means whichever one is non-empty feeds into MERGE_HUMANN_RESULTS,
        // and humann_merge.py already globs for *_reactions.tsv and *_pathcoverage.tsv separately,
        // producing the correctly named merged output (merged_reactions.tsv or merged_pathcoverage.tsv).
        middle_files = humann_results.reactions_output
            .mix(humann_results.pathcoverage_output)
            .collect()
        
        // Collect MetaPhlAn profiles for potential merging
        metaphlan_profiles = humann_results.profile_output.collect()
        
        // Merge MetaPhlAn profiles if needed
        if (params.humann.merge_metaphlan_profiles) {
            merged_metaphlan = MERGE_METAPHLAN_PROFILES(metaphlan_profiles)
        }
        
        // Merge HUMAnN outputs
        humann_merged = MERGE_HUMANN_RESULTS(genefamily_files, middle_files, pathabundance_files)
        
        // Generate processing summary after previous processes complete
        summary_trigger = humann_results.humann_results.map { it[0] }.collect()
        GENERATE_PROCESSING_SUMMARY(summary_trigger, humann_merged.analysis_completed)
    }
    // Branch workflow based on selected analysis method
    else if (params.analysis_method == "woltka") {
        // Woltka taxonomic workflow
        woltka_output = WOLTKA_READ_MAPPING_AND_CLASSIFICATION(filtered_reads)

        // Collect all sample directories containing BIOM files and coverage files
        sample_dirs = woltka_output.taxonomy_output.map { it[1] }.collect()
        coverage_files = woltka_output.taxonomy_output.map { it[2] }.collect()

        final_biom = PREPARE_WOLTKA_BIOM_TABLES(sample_dirs, coverage_files, params.coverage_thresholds)

        // Generate processing summary after previous processes complete
        summary_trigger = woltka_output.taxonomy_output.map { it[0] }.collect()
        GENERATE_PROCESSING_SUMMARY(summary_trigger, final_biom.analysis_completed)
    } else if (params.analysis_method == "woltka_functional") {
        // Woltka taxonomic + functional workflow
        woltka_output = WOLTKA_READ_MAPPING_AND_CLASSIFICATION(filtered_reads)

        // Run functional profiling using alignment files and taxonomy mappings
        alignment_and_taxonomy = woltka_output.alignment_output.join(
            woltka_output.taxonomy_output.map { sample_id, sample_dir, coverage_file, completion_marker -> 
                tuple(sample_id, file("${sample_dir}_mappings"))
        }
        )
        functional_output = WOLTKA_FUNCTIONAL_PROFILING(alignment_and_taxonomy)

        // Collect taxonomic results for BIOM table preparation
        sample_dirs = woltka_output.taxonomy_output.map { it[1] }.collect()
        coverage_files = woltka_output.taxonomy_output.map { it[2] }.collect()

        final_biom = PREPARE_WOLTKA_BIOM_TABLES(sample_dirs, coverage_files, params.coverage_thresholds)

        // Collect functional results for functional BIOM table preparation
        functional_dirs = functional_output.map { it[1] }.collect()
        functional_completed = functional_output.map { it[0] }.collect()

        functional_merged = PREPARE_FUNCTIONAL_BIOM_TABLES(functional_dirs, functional_completed)

        // Generate processing summary after all processes complete
        summary_trigger = functional_output.map { it[0] }.collect()
        GENERATE_PROCESSING_SUMMARY(summary_trigger, functional_merged.functional_analysis_completed)
    } else if (params.analysis_method == "metaphlan") {
        // MetaPhlan workflow
        metaphlan_output = METAPHLAN_READ_MAPPING_AND_CLASSIFICATION(filtered_reads)

        // Collect all profile files from all samples for merging
        all_profiles = metaphlan_output.profile_output.collect()

        // Run the merge process with all collected profiles
        final_profiles = MERGE_METAPHLAN_PROFILES(all_profiles)

        // Generate processing summary after previous processes complete
        summary_trigger = metaphlan_output.sample_output.map { it[0] }.collect()
        GENERATE_PROCESSING_SUMMARY(summary_trigger, final_profiles.analysis_completed)
    }

    } // end else (non-host_depletion methods)
}

// Add workflow completion handler to display final messages
workflow.onComplete {
    log.info ""
    log.info "====================================================================="
    log.info "PIPELINE EXECUTION COMPLETED"
    log.info "====================================================================="
    
    if (workflow.success) {
        if (params.analysis_method == "humann") {
            log.info "HUMAnN functional profiling completed successfully!"
            log.info "Output files available at:"
            log.info "  - Sample-specific files: ${params.output_dir}/humann/"
            log.info "  - Merged tables: ${params.output_dir}/humann/merged/"
            if (params.humann.merge_metaphlan_profiles) {
                log.info "  - Merged MetaPhlAn profiles: ${params.output_dir}/metaphlan/"
            }
        } else if (params.analysis_method == "woltka") {
            log.info "Woltka taxonomic classification completed successfully!"
            log.info "Output files available at:"
            log.info "  - BIOM tables: ${params.output_dir}/woltka/"
        } else if (params.analysis_method == "metaphlan") {
            log.info "MetaPhlAn taxonomic classification completed successfully!"
            log.info "Output files available at:"
            log.info "  - Merged profiles: ${params.output_dir}/metaphlan/"
        } else if (params.analysis_method == "host_depletion") {
            log.info "Host depletion completed successfully!"
            log.info "SRA-ready host-depleted reads available at:"
            log.info "  - ${params.output_dir}/host-depleted-fastq/"
            log.info "  Files: {sample}_R1.hostdepleted.fastq.gz / {sample}_R2.hostdepleted.fastq.gz"
        }
        log.info "Processing summary: ${params.output_dir}/processing_summary.csv"
    } else {
        log.error "Pipeline execution failed. Please check error messages for details."
    }
    
    log.info "====================================================================="
}

// =====================================================================
// EXPECTED OUTPUT FILES AND DIRECTORIES
// =====================================================================
// After running the pipeline, you should expect the following outputs:
//
// 1. ${params.output_dir}/sample_list.tsv
//    - List of all samples processed
//
// 2. ${params.output_dir}/*-filtered-fastq/
//    - Directory containing quality-filtered and host-removed FASTQ files
//    - Files named: SampleName_R1.trimmed.fastq.gz, SampleName_R2.trimmed.fastq.gz
//
// 3a. ${params.output_dir}/woltka/ (if using Woltka)
//    - Directory containing Woltka taxonomic classification results
//    - Contains BIOM tables (combined-*.biom) for downstream analysis
//
// 3b. ${params.output_dir}/metaphlan/ (if using MetaPhlan)
//    - Directory containing MetaPhlan taxonomic classification results
//    - Contains merged profile files (*-merged.txt) for downstream analysis
//
// 4. ${params.output_dir}/reports/
//    - Directory containing detailed reports for each processing step
//    - Includes read counts, filtering statistics, and alignment rates
//
// 5. ${params.output_dir}/processing_summary.csv
//    - Summary file with statistics for all samples
//
// =====================================================================
// TROUBLESHOOTING TIPS
// =====================================================================
// 1. Check that your FASTQ files follow the expected naming convention
//    (SampleName_R1.fastq.gz and SampleName_R2.fastq.gz)
//
// 2. Ensure you've selected the correct host filtering script
//    (human: "grch38-t2ty-phix-filter.sh", mouse: "GRCm39-phix-filter.sh")
//
// 3. Make sure you've selected the appropriate analysis method
//    (woltka: Default WoL2-based taxonomic classification
//     metaphlan: MetaPhlan taxonomic classification)
//
// 4. If the pipeline fails, check the .nextflow.log file and process-specific
//    log files in the work directory for error messages
//
// 5. For low alignment rates, consider if you've selected the correct
//    host filtering script for your samples
//
// 6. If you encounter memory errors, you may need to adjust the
//    CPUS_PER_TASK parameter to allocate more resources
//
// 7. If you're running low on disk space, enable intermediate file cleanup
//    by setting params.cleanup_intermediate = true. This will progressively
//    clean up temporary files as the pipeline runs.
// =====================================================================