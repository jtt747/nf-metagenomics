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
if( !params.containsKey('TOTAL_CPUS') ) params.TOTAL_CPUS = 256
if( !params.containsKey('CPUS_PER_TASK') ) params.CPUS_PER_TASK = 32
params.MAX_FORKS = Math.max(1, params.TOTAL_CPUS.intdiv(params.CPUS_PER_TASK))
if( !params.containsKey('max_concurrent_samples') ) params.max_concurrent_samples = 4
if( (params.max_concurrent_samples as int) < 1 )
    error "max_concurrent_samples must be at least 1"
params.keep_filtered_fastq = params.containsKey('keep_filtered_fastq') ? params.keep_filtered_fastq : true
def sampleConcurrency = params.max_concurrent_samples as int
// qc_host_filter exists to produce filtered FASTQs, so they are always kept in that mode
def keepFilteredFastq = (params.keep_filtered_fastq as boolean) || params.analysis_method == "qc_host_filter"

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
log.info "Sample concurrency cap: ${sampleConcurrency} per-sample tasks per process stage"
log.info "CPU concurrency cap: ${params.MAX_FORKS} tasks (TOTAL_CPUS=${params.TOTAL_CPUS}, CPUS_PER_TASK=${params.CPUS_PER_TASK})"
log.info "Keep filtered FASTQs: ${keepFilteredFastq}"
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
if( !params.containsKey('databases_dir') )
    params.databases_dir = "/tscc/projects/ps-gilbertlab/databases"

// FASTQ Input Directory
// Directory containing raw FASTQ files for analysis
// Files must be named as SampleName_R1.fastq.gz and SampleName_R2.fastq.gz
params.fastq_dir = params.fastq_dir ?: "/path/to/FASTQ"

// Output Directory
// Directory where all results will be saved (alias handled above)

// Analysis Method Selection
// Choose between "woltka", "woltka_functional", "metaphlan", "humann", "strainphlan", "qc_host_filter", or "host_depletion"
// Woltka: Uses WoL2 reference database, provides strain-level classification with coverage statistics
// Woltka + Functional: Taxonomic + MetaCyc functional profiling with optional stratification (Method I)
// MetaPhlan: Uses marker genes, provides taxonomic classification and supports GTDB taxonomy
// HUMAnN: Performs functional profiling with HUMAnN (which includes MetaPhlAn taxonomy)
// StrainPhlAn: MetaPhlAn 4.2.6 (vJan26) profiling plus strain-level phylogenies with StrainPhlAn
// QC + host filter: fastp quality trimming and host removal only; keeps the filtered FASTQs for other tools
// Host depletion: host removal only, no quality trimming (SRA deposition)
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
    // "4.2.6" activates the 'mpa426' conda env (MetaPhlAn 4.2.6, for the vJan26 database;
    //         set index mpa_vJan26_CHOCOPhlAnSGB_202605 and database_dir .../metaphlan_4.2.6)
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

    // Quantile used for the robust average of marker abundances.
    // Maps to MetaPhlAn --stat_q. Default 0.2 matches MetaPhlAn.
    // Applies when analysis_method is metaphlan and to the MetaPhlAn step inside humann.
    // woltka, woltka_functional, qc_host_filter, and host_depletion do not call MetaPhlAn,
    // so the value is ignored there (same pattern as the other metaphlan params).
    stat_q: 0.2,
    
    // Convert SGB profiles to GTDB taxonomy in merged results
    use_gtdb_taxonomy: false,

    // When true, publish MetaPhlAn alignment artifacts (SAM + bowtie2) under results/metaphlan/.
    // --analysis_method strainphlan always keeps them for its own use; this flag only decides
    // whether they are also published.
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
    //   HUMAnN 3.9 → vJun23 (mpa_vJun23_CHOCOPhlAnSGB_202307 or mpa_vJun23_CHOCOPhlAnSGB_202403)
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
// StrainPhlAn-specific parameters
// Only used when analysis_method = "strainphlan"
// MetaPhlAn 4.2.6 (mpa426 env) profiles every sample against the vJan26 database and keeps
// its SAM; StrainPhlAn (bundled with MetaPhlAn 4.2.6) then builds one strain tree per SGB.
// --metaphlan.stat_q and --metaphlan.unclassified_estimation apply to that MetaPhlAn step.
// Defaults follow the published StrainPhlAn 4 strain-sharing configuration
//   --sample_with_n_markers 10 --phylophlan_mode accurate --mutation_rates
// (Valles-Colomer et al. 2023 Nature 614:125, StrainPhlAn 4.0; Lu et al. 2026 Nat Commun 17:3255,
// StrainPhlAn 4.1.4, which has the same filter code as 4.2.6). Other filters are StrainPhlAn 4.2.6's own.
// =====================================================================
def strainphlanDefaults = [
    // MetaPhlAn database. Pinned: "latest" is refused so profile, SAM and trees share one index.
    database_dir: "${params.databases_dir}/metaphlan_4.2.6",
    index: "mpa_vJan26_CHOCOPhlAnSGB_202605",
    // Conda package version required in the mpa426 env (4.2.6 prints "4.2.5" from --version).
    // Set to "" to skip the check.
    expected_metaphlan_version: "4.2.6",

    // Which SGBs get a tree: "auto" = every SGB that --print_clades_only reports in >= 4 samples,
    // or comma-separated t__ IDs ("t__SGB4933,t__SGB1877"). clade_list: file, one t__ ID per line.
    clades: "auto",
    clade_list: "",
    min_clade_samples: 4,      // StrainPhlAn needs 4 samples + references
    max_clades: 0,             // 0 = no cap; otherwise the N SGBs found in the most samples

    // Optional TSV (clade, genome[, name]): isolates or your own MAGs placed in the trees
    reference_sheet: "",

    // Publish each sample's MetaPhlAn SAM (metaphlan/metaphlan/<sample>.sam.bz2). They are the
    // input to sample2markers.py; without them, redoing the marker step means re-mapping every sample.
    // The MetaPhlAn/StrainPhlAn strain-sharing tutorials keep these files for the later steps.
    keep_alignments: true,

    // sample2markers.py (consensus markers); "" = StrainPhlAn default (8 reads, MAPQ 10 for Bowtie2)
    s2m_breadth_threshold: 80,
    s2m_min_reads_aligning: "",
    s2m_min_mapping_quality: "",
    s2m_min_base_quality: 30,
    s2m_extra_args: "",

    // strainphlan filters, shared by --print_clades_only and the per-clade trees
    breadth_thres: 80,
    sample_with_n_markers: 10,  // StrainPhlAn default 20; 10 as in the published configuration above
    sample_with_n_markers_perc: 25,
    marker_in_n_samples_perc: 50,
    sample_with_n_markers_after_filt: 20,
    sample_with_n_markers_after_filt_perc: 25,
    polymorphism_perc: "",     // "" = no limit
    trim_sequences: 50,
    // accurate (published configuration) keeps alignment columns that >= 80% of the tree's samples
    // do not cover; fast drops them. Both drop only fully invariant columns and both use RAxML.
    phylophlan_mode: "accurate",   // accurate | fast (StrainPhlAn's own default)
    mutation_rates: true,      // pairwise SNV rates per marker: <clade>.mutation, <clade>_mutation_rates/
    // TreeShrink outlier calls in <clade>/treeshrink/. Off: no published StrainPhlAn study found using it.
    // When on, it runs after the tree is written, so a TreeShrink failure never discards the tree.
    treeshrink: false,
    extra_args: "",

    // Optional strain-sharing calls with strain_transmission.py
    transmission_metadata: "", // TSV: sampleID, subjectID, relation, timepoint (header line)
    transmission_threshold: 0.03
]
params.strainphlan = strainphlanDefaults
// Any --strainphlan.<key> on the command line replaces the whole params.strainphlan map
// (Nextflow behaviour), so the pipeline reads these merged settings instead: the defaults
// above, overridden by whichever keys you set. They live in params so that -resume reruns
// exactly the steps whose settings changed.
params.strainphlan_settings = strainphlanDefaults + (params.strainphlan instanceof Map ? params.strainphlan : [:])
def SP = params.strainphlan_settings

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
// For cow samples: Use "cow-taurus-indicus-filter.sh"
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
params.strainphlan_scripts = "${params.scripts_dir}/strainphlan"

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
    echo -e "sampleB\t${params.fastq_dir}/sampleB_R1.fastq.gz\t${params.fastq_dir}/sampleB_R2.fastq.gz" >> sample_list.tsv
    echo -e "sampleC\t${params.fastq_dir}/sampleC_R1.fastq.gz\t${params.fastq_dir}/sampleC_R2.fastq.gz" >> sample_list.tsv
    """
}

// Process 1: Quality filtering and host removal
// This process removes low-quality reads and host DNA contamination
// It produces filtered FASTQ files for downstream analysis
process QUALITY_FILTERING_AND_HOST_REMOVAL {
    label 'host_filter'
    tag "$sample_id"
    maxForks sampleConcurrency
    publishDir "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq",
        mode: 'copy',
        saveAs: { filename -> keepFilteredFastq ? filename : null }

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
    mkdir -p "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq"
    printf "" | gzip > ${sample_id}_R1.trimmed.fastq.gz
    printf "" | gzip > ${sample_id}_R2.trimmed.fastq.gz
    cp ${sample_id}_R1.trimmed.fastq.gz "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq/"
    cp ${sample_id}_R2.trimmed.fastq.gz "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq/"
    """
}

// Process 1B: Host Depletion Only
// Removes host reads from raw FASTQ files WITHOUT quality trimming (fastp).
// Produces SRA-ready host-depleted reads for public deposition.
// Use --analysis_method host_depletion with a *-hostonly.sh filter script.
process HOST_DEPLETION_ONLY {
    label 'host_filter'
    tag "$sample_id"
    maxForks sampleConcurrency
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
    maxForks Math.min(sampleConcurrency, (labelMaxForksMap?.get('woltka') ?: params.MAX_FORKS) as int)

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
    def filtered_dir = "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq"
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

    if [ "${keepFilteredFastq}" = "false" ]; then
        rm -f "${filtered_dir}/${sample_id}_R1.trimmed.fastq.gz" \
              "${filtered_dir}/${sample_id}_R2.trimmed.fastq.gz"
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
    if [ "${keepFilteredFastq}" = "false" ]; then
        rm -f "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq/${sample_id}_R1.trimmed.fastq.gz" \
              "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq/${sample_id}_R2.trimmed.fastq.gz"
    fi
    """
}

// Process 2B: MetaPhlan Read Mapping and Classification
// This process maps filtered reads to reference databases using MetaPhlan
// and performs taxonomic classification
process METAPHLAN_READ_MAPPING_AND_CLASSIFICATION {
    label 'metaphlan'
    cache = 'lenient'  // Ensures process re-executes if script changes

    tag "$sample_id"
    maxForks Math.min(sampleConcurrency, (labelMaxForksMap?.get('metaphlan') ?: params.MAX_FORKS) as int)

    // Modified publishDir directive to publish only specific files
    publishDir "${params.output_dir}/metaphlan", mode: 'copy', saveAs: { filename ->
        // Always publish MetaPhlAn profiles
        if (filename.endsWith("_profile.txt")) return filename

        // Optionally keep SAM/bowtie2 outputs for downstream workflows (e.g., StrainPhlAn).
        // strainphlan decides with --strainphlan.keep_alignments (default true).
        def keepAln = params.analysis_method == "strainphlan" ?
            params.strainphlan_settings.keep_alignments.toString() == "true" : params.metaphlan.keep_alignments
        if (keepAln &&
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
    tuple val(sample_id), path("metaphlan/${sample_id}.sam.bz2"), emit: sam_tuple, optional: true

    script:
    // strainphlan runs MetaPhlAn 4.2.6 against its own pinned index and always keeps the SAM
    def is_strainphlan = params.analysis_method == "strainphlan"
    // Use HUMAnN's MetaPhlAn index when running HUMAnN, otherwise use regular MetaPhlAn index
    def metaphlan_index = params.analysis_method == "humann" ? params.humann.metaphlan_index :
                          is_strainphlan ? params.strainphlan_settings.index : params.metaphlan.index
    // metaphlan_version controls which conda env and CLI flags are used inside the shell script
    def metaphlan_version = is_strainphlan ? "4.2.6" : (params.metaphlan.metaphlan_version ?: "4.1")
    def metaphlan_db = is_strainphlan ? params.strainphlan_settings.database_dir :
                       (params.metaphlan.database_dir ?: "${params.databases_dir}/metaphlan")
    def keep_alignments = is_strainphlan ? true : params.metaphlan.keep_alignments
    def filtered_dir = "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq"
    
    """
    export DATABASES_DIR="${params.databases_dir}"
    export OMP_NUM_THREADS=${task.cpus}
    
    # Create script execution environment variables
    export METAPHLAN_DATABASE_DIR="${metaphlan_db}"
    export METAPHLAN_INDEX="${metaphlan_index}"
    export METAPHLAN_ADD_VIRUSES=${params.metaphlan.add_viruses}
    export METAPHLAN_UNCLASSIFIED=${params.metaphlan.unclassified_estimation}
    export METAPHLAN_STAT_Q="${params.metaphlan.stat_q}"
    export KEEP_ALIGNMENTS=${keep_alignments}
    export METAPHLAN_VERSION="${metaphlan_version}"
    
    # Run the MetaPhlan processing script
    bash ${params.metaphlan_script} "$sample_id" "$r1_filtered" "$r2_filtered" . ${task.cpus}

    # StrainPhlAn reconstructs markers from this SAM; it must exist and name the pinned index
    if [ "${is_strainphlan}" = "true" ]; then
        [ -s "metaphlan/${sample_id}.sam.bz2" ] || { echo "MetaPhlAn wrote no SAM for ${sample_id}" >&2; exit 1; }
        bzip2 -dc "metaphlan/${sample_id}.sam.bz2" | head -n 5000 | grep -q "index:${metaphlan_index}" \\
            || { echo "SAM for ${sample_id} does not carry @CO index:${metaphlan_index}" >&2; exit 1; }
    fi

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

    if [ "${keepFilteredFastq}" = "false" ]; then
        rm -f "${filtered_dir}/${sample_id}_R1.trimmed.fastq.gz" \
              "${filtered_dir}/${sample_id}_R2.trimmed.fastq.gz"
    fi
    """

    stub:
    """
    mkdir -p metaphlan
    echo -e "# sample\trel_abundance" > metaphlan/${sample_id}_profile.txt
    if [ "${params.analysis_method}" = "strainphlan" ]; then
        printf '@CO\tindex:stub\n' | bzip2 > metaphlan/${sample_id}.sam.bz2
    fi
    touch metaphlan/${sample_id}_metaphlan_completed
    # create dummy file named as sample_id to satisfy tuple path
    touch ${sample_id}
    if [ "${keepFilteredFastq}" = "false" ]; then
        rm -f "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq/${sample_id}_R1.trimmed.fastq.gz" \
              "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq/${sample_id}_R2.trimmed.fastq.gz"
    fi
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
    maxForks Math.min(sampleConcurrency, (labelMaxForksMap?.get('woltka') ?: params.MAX_FORKS) as int)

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
    path "combined-merged.txt", emit: merged_table
    val true, emit: analysis_completed
    
    when:
    params.analysis_method in ["metaphlan", "strainphlan"] || (params.analysis_method == "humann" && params.humann.merge_metaphlan_profiles)
    
    script:
    def is_strainphlan = params.analysis_method == "strainphlan"
    def db_dir = is_strainphlan ? params.strainphlan_settings.database_dir :
                 (params.metaphlan.database_dir ? params.metaphlan.database_dir : "${params.databases_dir}/metaphlan")
    // Use HUMAnN's MetaPhlAn index when running HUMAnN, otherwise use regular MetaPhlAn index
    def metaphlan_index = params.analysis_method == "humann" ? params.humann.metaphlan_index :
                          is_strainphlan ? params.strainphlan_settings.index : params.metaphlan.index
    // strainphlan profiles come from MetaPhlAn 4.2.6, so merge (and GTDB-convert) them with its own
    // scripts; 4.2.6's sgb_to_gtdb_profile.py ships the vJan26 -> GTDB r226 table and needs
    // --merged_profiles for a merged table
    def merge_env = is_strainphlan ? "mpa426" : "humann"
    def gtdb_merged_flag = is_strainphlan ? "--merged_profiles" : ""
    """
    # Initialize conda environment efficiently
    eval "\$(conda shell.bash hook)" 2>/dev/null || {
        CONDA_PATHS=("/tscc/nfs/home/\$USER/miniconda3" "\$HOME/miniconda3" "/opt/conda")
        for path in "\${CONDA_PATHS[@]}"; do
            [ -f "\$path/etc/profile.d/conda.sh" ] && source "\$path/etc/profile.d/conda.sh" && break
        done
    }
    conda activate ${merge_env}
    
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
        sgb_to_gtdb_profile.py -i combined-merged.txt -o combined-merged-gtdb.txt ${gtdb_merged_flag} || {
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
    maxForks Math.min(sampleConcurrency, (labelMaxForksMap?.get('humann') ?: params.MAX_FORKS) as int)
    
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
    def filtered_dir = "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq"
    """
    # Set essential environment variables for database paths
    export DATABASES_DIR="${params.databases_dir}"
    export OMP_NUM_THREADS=${task.cpus}
    export METAPHLAN_DATABASE_DIR="${params.metaphlan.database_dir ?: "${params.databases_dir}/metaphlan"}"
    export METAPHLAN_DATABASE_LOCATION="${db_dir}"
    export METAPHLAN_INDEX="${params.humann.metaphlan_index}"
    export METAPHLAN_ADD_VIRUSES=${params.metaphlan.add_viruses}
    export METAPHLAN_UNCLASSIFIED=${params.metaphlan.unclassified_estimation}
    export METAPHLAN_STAT_Q="${params.metaphlan.stat_q}"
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

    if [ "${keepFilteredFastq}" = "false" ]; then
        rm -f "${filtered_dir}/${sample_id}_R1.trimmed.fastq.gz" \
              "${filtered_dir}/${sample_id}_R2.trimmed.fastq.gz"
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
    if [ "${keepFilteredFastq}" = "false" ]; then
        rm -f "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq/${sample_id}_R1.trimmed.fastq.gz" \
              "${params.output_dir}/${params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')}-filtered-fastq/${sample_id}_R2.trimmed.fastq.gz"
    fi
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

// =====================================================================
// StrainPhlAn processes -- analysis_method = "strainphlan"
// MetaPhlAn 4.2.6 runs through METAPHLAN_READ_MAPPING_AND_CLASSIFICATION with -s; these
// steps turn its SAMs into consensus markers and one strain tree per SGB. All run in the
// mpa426 env (MetaPhlAn 4.2.6 with StrainPhlAn, PhyloPhlAn, RAxML, MAFFT, BLAST+).
// =====================================================================

// Shell lines that activate a named conda env inside a task (same fallbacks as the other steps)
def condaActivate(String env) {
    return """
    set +u
    eval "\$(conda shell.bash hook)" 2>/dev/null || {
        for p in "/tscc/nfs/home/\$USER/miniconda3" "\$HOME/miniconda3" "/opt/conda"; do
            [ -f "\$p/etc/profile.d/conda.sh" ] && source "\$p/etc/profile.d/conda.sh" && break
        done
    }
    conda activate ${env}
    set -u
    """.stripIndent()
}

// StrainPhlAn sample/marker filters, shared by --print_clades_only and the per-clade trees,
// so every clade offered for selection is one a tree can be built for
def strainphlanFilterArgs(Map sp) {
    def a = [
        "--breadth_thres ${sp.breadth_thres}",
        "--sample_with_n_markers ${sp.sample_with_n_markers}",
        "--sample_with_n_markers_perc ${sp.sample_with_n_markers_perc}",
        "--marker_in_n_samples_perc ${sp.marker_in_n_samples_perc}",
        "--sample_with_n_markers_after_filt ${sp.sample_with_n_markers_after_filt}",
        "--sample_with_n_markers_after_filt_perc ${sp.sample_with_n_markers_after_filt_perc}",
    ]
    if (sp.polymorphism_perc != null && sp.polymorphism_perc.toString() != '')
        a << "--polymorphism_perc ${sp.polymorphism_perc}"
    return a.join(' ')
}

// Process 2C: StrainPhlAn pre-flight check
// Runs while reads are being filtered; MetaPhlAn waits for it, so a missing database, the wrong
// MetaPhlAn env, a mistyped SGB or a bad reference sheet stops the run before any mapping.
process STRAINPHLAN_CHECK_DATABASE {
    label 'strainphlan_db'
    publishDir "${params.output_dir}/strainphlan", mode: 'copy',
        pattern: '{database_check.tsv,references.validated.tsv,database_clades.tsv}'

    input:
    path sample_list
    val db_dir
    val index
    path clade_list, stageAs: 'clade_request/*'        // NO_FILE when not given
    path reference_sheet, stageAs: 'reference_sheet/*' // NO_FILE when not given

    output:
    val "${db_dir}/${index}", emit: ok
    path 'database_clades.tsv', emit: clades
    path 'requested_clades.txt', emit: requested
    path 'references.validated.tsv', emit: references
    path 'database_check.tsv', emit: check

    script:
    // a staged path's .name includes its stageAs folder, so compare the last path element
    def leaf = { f -> f.toString().tokenize('/')[-1] }
    def cl = leaf(clade_list) != 'NO_FILE' ? "--clade-list ${clade_list}" : ''
    def rs = leaf(reference_sheet) != 'NO_FILE' ? "--reference-sheet ${reference_sheet}" : ''
    """
    ${condaActivate('mpa426')}
    python ${params.strainphlan_scripts}/check_database.py --db-dir ${db_dir} --index ${index} \\
        --expected-version '${params.strainphlan_settings.expected_metaphlan_version ?: ''}' \\
        --clades '${params.strainphlan_settings.clades}' ${cl} ${rs} --sample-list ${sample_list}
    """

    stub:
    """
    printf 'clade\\tspecies\\tn_markers\\tlineage\\nt__SGB1\\ts__Stub_one\\t50\\tk__B|s__Stub_one|t__SGB1\\n' > database_clades.tsv
    echo auto > requested_clades.txt
    printf 'clade\\tgenome\\tname\\n' > references.validated.tsv
    printf 'key\\tvalue\\nindex\\t${index}\\n' > database_check.tsv
    """
}

// Process 2D: consensus markers per sample (sample2markers.py)
process STRAINPHLAN_SAMPLE2MARKERS {
    label 'strainphlan_s2m'
    tag "$sample_id"
    maxForks sampleConcurrency
    publishDir "${params.output_dir}/strainphlan/consensus_markers", mode: 'copy', pattern: '*.json.bz2'
    publishDir "${params.output_dir}/reports/STRAINPHLAN_SAMPLE2MARKERS", mode: 'copy', pattern: '*.s2m.log'

    input:
    tuple val(sample_id), path(sam)
    val db

    output:
    path "${sample_id}.json.bz2", emit: markers
    path "${sample_id}.s2m_stats.tsv", emit: stats
    path "${sample_id}.s2m.log", emit: log

    script:
    // Each setting is referenced by name, so -resume reruns this step only when one of them changes
    def opt = ["-b ${params.strainphlan_settings.s2m_breadth_threshold}", "--min_base_quality ${params.strainphlan_settings.s2m_min_base_quality}"]
    def min_reads = params.strainphlan_settings.s2m_min_reads_aligning
    def min_mapq = params.strainphlan_settings.s2m_min_mapping_quality
    if (min_reads != null && min_reads.toString() != '') opt << "--min_reads_aligning ${min_reads}"
    if (min_mapq != null && min_mapq.toString() != '') opt << "--min_mapping_quality ${min_mapq}"
    def s2m_extra = params.strainphlan_settings.s2m_extra_args ?: ''
    """
    ${condaActivate('mpa426')}
    mkdir -p consensus tmp
    sample2markers.py -i ${sam} -f bz2 -o consensus -d ${db}.pkl -n ${task.cpus} --tmp tmp \\
        ${opt.join(' ')} ${s2m_extra} > ${sample_id}.s2m.log 2>&1 \\
        || { tail -n 30 ${sample_id}.s2m.log >&2; exit 1; }
    mv consensus/${sample_id}.json.bz2 ${sample_id}.json.bz2
    rm -rf tmp consensus
    python ${params.strainphlan_scripts}/consensus_stats.py --sample ${sample_id} \\
        --markers ${sample_id}.json.bz2 --expected-db \$(basename ${db}) > ${sample_id}.s2m_stats.tsv
    """

    stub:
    """
    printf '{"database_name": "stub", "consensus_markers": []}' | bzip2 > ${sample_id}.json.bz2
    printf '${sample_id}\\t0\\tstub\\n' > ${sample_id}.s2m_stats.tsv
    touch ${sample_id}.s2m.log
    """
}

// Process 2E: every SGB reconstructable in >= 4 samples (strainphlan --print_clades_only)
process STRAINPHLAN_PRINT_CLADES {
    label 'strainphlan_db'
    publishDir "${params.output_dir}/strainphlan", mode: 'copy', pattern: 'print_clades_only.tsv'
    publishDir "${params.output_dir}/reports/STRAINPHLAN", mode: 'copy', pattern: 'print_clades.log'

    input:
    path consensus, stageAs: 'consensus/*'
    val db
    val filter_args

    output:
    path 'print_clades_only.tsv', emit: clades
    path 'print_clades.log', emit: log

    script:
    """
    ${condaActivate('mpa426')}
    find -L consensus -name '*.json.bz2' | sort > sample_list.txt
    strainphlan --sample_list sample_list.txt --print_clades_only -d ${db}.pkl -o . -n ${task.cpus} \\
        ${filter_args} > print_clades.log 2>&1 \\
        || { tail -n 30 print_clades.log >&2; exit 1; }
    [ -f print_clades_only.tsv ] || { echo 'strainphlan wrote no print_clades_only.tsv' >&2; exit 1; }
    """

    stub:
    """
    printf 'Clade\\tNumber_of_samples\\tSamples\\nt__SGB1\\t4\\ta,b,c,d\\n' > print_clades_only.tsv
    touch print_clades.log
    """
}

// Process 2F: choose the clades that get a tree ('auto' or --strainphlan.clades / clade_list)
process STRAINPHLAN_SELECT_CLADES {
    label 'strainphlan_light'
    publishDir "${params.output_dir}/strainphlan", mode: 'copy', pattern: 'clade_selection.tsv'

    input:
    path print_clades
    path database_clades
    path requested
    path references
    path merged_profile

    output:
    path 'clade_selection.tsv', emit: table
    path 'selected_clades.txt', emit: selected

    script:
    """
    ${condaActivate('mpa426')}
    python ${params.strainphlan_scripts}/select_clades.py --print-clades ${print_clades} \\
        --database-clades ${database_clades} --requested ${requested} --references ${references} \\
        --profile ${merged_profile} \\
        --min-samples ${params.strainphlan_settings.min_clade_samples} --max-clades ${params.strainphlan_settings.max_clades}
    """

    stub:
    """
    printf 'clade\\tspecies\\tn_db_markers\\tn_samples_reconstructable\\tn_reference_genomes\\tprofile_prevalence\\tprofile_mean_relab\\tselected\\treason\\n' > clade_selection.tsv
    printf 't__SGB1\\ts__Stub_one\\t50\\t4\\t0\\t\\t\\tyes\\tstub\\n' >> clade_selection.tsv
    echo t__SGB1 > selected_clades.txt
    """
}

// Process 2G: marker sequences for clades with reference genomes. bowtie2-inspect over the whole
// vJan26 index is the slow part, so it runs once (StrainPhlAn would otherwise repeat it per clade).
process STRAINPHLAN_EXTRACT_MARKERS {
    label 'strainphlan_db'
    publishDir "${params.output_dir}/strainphlan/clade_markers", mode: 'copy', pattern: 'markers/*.fna',
        saveAs: { fn -> file(fn).name }

    input:
    val clades
    val db

    output:
    path 'markers/*.fna', emit: markers

    script:
    """
    ${condaActivate('mpa426')}
    mkdir -p markers
    extract_markers.py -d ${db}.pkl -c ${clades.join(' ')} -o markers > extract_markers.log 2>&1 \\
        || { tail -n 30 extract_markers.log >&2; exit 1; }
    """

    stub:
    """
    mkdir -p markers
    for c in ${clades.join(' ')}; do printf '>m1\\nACGT\\n' > markers/\$c.fna; done
    """
}

// Process 2H: one strain tree per clade, plus normalised phylogenetic distances (nGD) and,
// with --strainphlan.transmission_metadata, strain-sharing calls. A clade whose tree cannot be
// built is recorded in its status file instead of stopping the run.
process STRAINPHLAN_CLADE {
    label 'strainphlan'
    tag "$clade"
    publishDir "${params.output_dir}/strainphlan/clades", mode: 'copy', pattern: "${clade}"

    input:
    tuple val(clade), path(refs, stageAs: 'refs_in/ref*/*'), val(ref_names), path(markers, stageAs: 'markers_in/*')
    path consensus, stageAs: 'consensus/*'
    path transmission_metadata, stageAs: 'transmission/*'
    val db
    val filter_args

    output:
    path "${clade}", emit: dir
    path "${clade}.status.tsv", emit: status
    path "${clade}.tips.tsv", emit: tips

    script:
    // Each setting is referenced by name, so -resume reruns trees only when one of them changes
    def trim = params.strainphlan_settings.trim_sequences
    def mode = params.strainphlan_settings.phylophlan_mode
    def extra = params.strainphlan_settings.extra_args ?: ''
    def t_threshold = params.strainphlan_settings.transmission_threshold
    def leaf = { f -> f.toString().tokenize('/')[-1] }
    def refList = (refs instanceof List ? refs : [refs]).findAll { leaf(it) != 'NO_FILE' }
    def refCmds = refList.withIndex().collect { f, i ->
        def n = ref_names[i]
        if (leaf(f) ==~ /(?i).*\.gz$/)
            "gzip -dc ${f} > refs/${n}.fna && echo refs/${n}.fna >> reference_list.txt"
        else if (leaf(f) ==~ /(?i).*\.bz2$/)
            "ln -s \"\$PWD/${f}\" refs/${n}.fna.bz2 && echo refs/${n}.fna.bz2 >> reference_list.txt"
        else
            "ln -s \"\$PWD/${f}\" refs/${n}.fna && echo refs/${n}.fna >> reference_list.txt"
    }.join('\n    ')
    def markerArg = (refList && leaf(markers) != 'NO_FILE') ? "-m ${markers}" : ''
    def flags = []
    if (params.strainphlan_settings.mutation_rates.toString() == 'true') flags << '--mutation_rates'
    // TreeShrink runs after the tree is written (treeshrink_step.py), not via strainphlan --treeshrink
    def treeshrink = params.strainphlan_settings.treeshrink.toString() == 'true'
    def tmeta = leaf(transmission_metadata) != 'NO_FILE' ? transmission_metadata.toString() : ''
    """
    ${condaActivate('mpa426')}
    mkdir -p ${clade} refs tmp
    find -L consensus -name '*.json.bz2' | sort > sample_list.txt
    : > reference_list.txt
    ${refCmds}
    printf '%s\\n' ${ref_names ? ref_names.join(' ') : "''"} | sed '/^\$/d' > reference_names.txt
    REF_ARGS=''
    if [ -s reference_list.txt ]; then REF_ARGS="--reference_list reference_list.txt ${markerArg}"; fi

    set +e
    strainphlan --sample_list sample_list.txt \$REF_ARGS -c ${clade} -o ${clade} -d ${db}.pkl \\
        -n ${task.cpus} --tmp tmp --trim_sequences ${trim} \\
        ${filter_args} --phylophlan_mode ${mode} ${flags.join(' ')} \\
        ${extra} > ${clade}/${clade}.strainphlan.log 2>&1
    rc=\$?
    set -e
    # A killed task (memory/time) is retried; any other failure is recorded for this clade.
    case \$rc in 137|140|143) tail -n 20 ${clade}/${clade}.strainphlan.log >&2; exit \$rc ;; esac
    rm -rf tmp

    tree=${clade}/RAxML_bestTree.${clade}.StrainPhlAn4.tre
    NOTE=''
    if [ \$rc -eq 0 ] && [ -s "\$tree" ]; then
        python ${params.strainphlan_scripts}/tree_distances.py --tree "\$tree" --clade ${clade} \\
            --reference-names reference_names.txt --out-long ${clade}/${clade}.ngd.tsv \\
            --out-matrix ${clade}/${clade}.ngd_matrix.tsv --out-tips ${clade}.tips.tsv
        if [ "${treeshrink}" = "true" ]; then
            NOTE=\$(python ${params.strainphlan_scripts}/treeshrink_step.py --tree "\$tree" --outdir ${clade} \\
                --tips ${clade}.tips.tsv --tmp ts_tmp 2> ${clade}/${clade}.treeshrink.log) \\
                || NOTE="TreeShrink step crashed; tree kept (see ${clade}.treeshrink.log)"
            rm -rf ts_tmp
        fi
        if [ -n "${tmeta}" ]; then
            strain_transmission.py -t "\$PWD/\$tree" -m ${tmeta} -o ${clade} \\
                --threshold ${t_threshold} > ${clade}/${clade}.transmission.log 2>&1 \\
                && mv ${clade}/transmission_events.info ${clade}/${clade}.transmission_events.info \\
                || echo "strain_transmission.py failed for ${clade}; see ${clade}.transmission.log" >&2
        fi
    else
        printf 'clade\\ttip\\ttype\\n' > ${clade}.tips.tsv
    fi
    python ${params.strainphlan_scripts}/clade_status.py --clade ${clade} --rc \$rc --dir ${clade} \\
        --tips ${clade}.tips.tsv --note "\$NOTE" > ${clade}.status.tsv
    cp ${clade}.status.tsv ${clade}.tips.tsv ${clade}/
    """

    stub:
    """
    mkdir -p ${clade}
    printf '(a:0.1,b:0.2,(c:0.1,d:0.1):0.05);\\n' > ${clade}/RAxML_bestTree.${clade}.StrainPhlAn4.tre
    printf 'clade\\ttip\\ttype\\n${clade}\\ta\\tsample\\n' > ${clade}.tips.tsv
    printf 'clade\\tstatus\\tn_samples_in_tree\\tn_references_in_tree\\tn_markers_used\\tmessage\\n${clade}\\tok\\t4\\t0\\t10\\t\\n' > ${clade}.status.tsv
    """
}

// Process 3D: StrainPhlAn run tables
process STRAINPHLAN_SUMMARY {
    label 'strainphlan_light'
    publishDir "${params.output_dir}/strainphlan", mode: 'copy',
        pattern: '{strainphlan_summary.tsv,sample_clade_matrix.tsv,sample_summary.tsv}'

    input:
    path selection
    path status, stageAs: 'status/*'
    path tips, stageAs: 'tips/*'
    path s2m_stats, stageAs: 's2m/*'

    output:
    path 'strainphlan_summary.tsv', emit: summary
    path 'sample_clade_matrix.tsv'
    path 'sample_summary.tsv'
    val true, emit: analysis_completed

    script:
    """
    ${condaActivate('mpa426')}
    mkdir -p status tips s2m
    python ${params.strainphlan_scripts}/strainphlan_summary.py --selection ${selection} \\
        --status-dir status --tips-dir tips --s2m-dir s2m
    """

    stub:
    """
    printf 'clade\\tstatus\\nt__SGB1\\tok\\n' > strainphlan_summary.tsv
    printf 'sample\\tt__SGB1\\n' > sample_clade_matrix.tsv
    printf 'sample\\tn_consensus_markers\\tn_trees\\n' > sample_summary.tsv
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
    } else if (params.analysis_method in ["metaphlan", "strainphlan"]) {
        reports_dir = "${params.output_dir}/reports/METAPHLAN_PROFILING"
        alignment_dir = "${params.output_dir}/reports/METAPHLAN_PROFILING"
    } else if (params.analysis_method == "woltka_functional") {
        reports_dir = "${params.output_dir}/reports/WOLTKA_FUNCTIONAL_PROFILING"
        alignment_dir = "${params.output_dir}/reports/WOLTKA_READ_MAPPING_AND_CLASSIFICATION"
    } else if (params.analysis_method in ["host_depletion", "qc_host_filter"]) {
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
elif [ "${params.analysis_method}" = "strainphlan" ]; then
    conda activate mpa426
else
    conda activate nf-woltka
fi
    # host_depletion and qc_host_filter use nf-woltka (already activated above via the else branch)
    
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

        Usage: nextflow run nextflow_scripts/metagenomics_pipeline.nf --analysis_method <woltka|woltka_functional|metaphlan|humann|strainphlan|qc_host_filter|host_depletion> --fastq_dir <path> --outdir <path>

        Required:
          --analysis_method        woltka | woltka_functional | metaphlan | humann | strainphlan | qc_host_filter | host_depletion
          --fastq_dir <path>       Directory of Sample_R1.fastq.gz / Sample_R2.fastq.gz pairs
          --outdir <path>          Writable output directory (use scratch)
          --filter_script <path>   Host filtering script from nextflow_scripts/common/
                                   qc_host_filter requires a *-filter.sh variant
                                   host_depletion requires a *-hostonly.sh variant

        Optional:
          --databases_dir <path>   Path to reference databases
          --coverage_thresholds    Comma-separated coverage thresholds (woltka)
          --max_concurrent_samples Maximum samples per process stage (default: 4)
          --keep_filtered_fastq    Keep filtered FASTQs after analysis (default: true)
          --cleanup_intermediate   true|false (default: true)
          --CPUS_PER_TASK          CPUs per task (default: 32)
          --TOTAL_CPUS             Total CPU budget (default: 256)
          --validate_params        Print all resolved parameters and exit

        Method-specific options (--woltka.*, --metaphlan.*, --humann.*, --strainphlan.*) are listed in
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
          --analysis_method strainphlan       : MetaPhlAn 4.2.6 (vJan26) + StrainPhlAn strain phylogenies
          --analysis_method qc_host_filter    : Quality trimming + host removal only; keeps filtered FASTQs
          --analysis_method host_depletion    : Host removal only (no quality trimming) for SRA deposition
        
        Example: nextflow run metagenomics_pipeline.nf --analysis_method woltka
        """
    }

    // Check if analysis method is valid
    if (!["woltka", "woltka_functional", "metaphlan", "humann", "strainphlan", "qc_host_filter", "host_depletion"].contains(params.analysis_method)) {
        error """
        ERROR: Invalid analysis method specified: ${params.analysis_method}
        
        Valid options are:
          --analysis_method woltka            : Use Woltka for taxonomic classification
          --analysis_method woltka_functional : Use Woltka for taxonomic + functional classification
          --analysis_method metaphlan         : Use MetaPhlan for taxonomic classification 
          --analysis_method humann            : Use HUMAnN for functional profiling (includes MetaPhlAn)
          --analysis_method strainphlan       : MetaPhlAn 4.2.6 (vJan26) + StrainPhlAn strain phylogenies
          --analysis_method qc_host_filter    : Quality trimming + host removal only; keeps filtered FASTQs
          --analysis_method host_depletion    : Host removal only (no quality trimming) for SRA deposition
        
        Example: nextflow run metagenomics_pipeline.nf --analysis_method woltka
        """
    }

    // MetaPhlAn --stat_q is the marker-abundance quantile. CLI values arrive as strings.
    if (params.analysis_method in ["metaphlan", "humann", "strainphlan"]) {
        def raw = params.metaphlan.stat_q
        def stat_q = null
        try {
            stat_q = new BigDecimal(raw.toString())
        } catch (Exception e) {
            stat_q = null
        }
        if (stat_q == null || stat_q < 0 || stat_q > 1) {
            error """
            ERROR: Invalid --metaphlan.stat_q: ${raw}

            --metaphlan.stat_q must be a number between 0 and 1 inclusive.
            """
        }
    }

    // StrainPhlAn settings that can be checked before anything runs. The database, the MetaPhlAn
    // 4.2.6 env and the SGB IDs are checked by STRAINPHLAN_CHECK_DATABASE before any mapping.
    if (params.analysis_method == "strainphlan") {
        def sp = SP
        def errs = []
        if (!sp.index || sp.index.toString() == "latest")
            errs << "--strainphlan.index must name a database (e.g. mpa_vJan26_CHOCOPhlAnSGB_202605); 'latest' is refused so profile, SAM and trees share one index"
        def cladesStr = sp.clades.toString().trim()
        if (cladesStr != "auto" && sp.clade_list)
            errs << "give --strainphlan.clades or --strainphlan.clade_list, not both"
        if (cladesStr != "auto") {
            def bad = cladesStr.tokenize(',')*.trim().findAll { it && !(it ==~ /^t__[A-Za-z0-9_.-]+$/) }
            if (bad) errs << "--strainphlan.clades takes 'auto' or t__ IDs such as t__SGB4933. Not valid: ${bad.join(', ')}. " +
                             "Species names (s__...) are refused: StrainPhlAn 4.2.6 cannot resolve them for vJan26 non-interactively"
        }
        if (sp.clade_list && !file(sp.clade_list.toString()).exists())
            errs << "--strainphlan.clade_list not found: ${sp.clade_list}"
        if (sp.reference_sheet && !file(sp.reference_sheet.toString()).exists())
            errs << "--strainphlan.reference_sheet not found: ${sp.reference_sheet}"
        if (sp.transmission_metadata && !file(sp.transmission_metadata.toString()).exists())
            errs << "--strainphlan.transmission_metadata not found: ${sp.transmission_metadata}"
        if ((sp.min_clade_samples as int) < 4)
            errs << "--strainphlan.min_clade_samples must be at least 4 (StrainPhlAn's own minimum)"
        if ((sp.max_clades as int) < 0)
            errs << "--strainphlan.max_clades must be 0 (no cap) or positive"
        if (!(sp.phylophlan_mode.toString() in ["fast", "accurate"]))
            errs << "--strainphlan.phylophlan_mode must be fast or accurate"
        ["mutation_rates", "treeshrink", "keep_alignments"].each { k ->
            if (!(sp[k].toString() in ["true", "false"]))
                errs << "--strainphlan.${k} must be true or false (got: ${sp[k]})"
        }
        def tt = sp.transmission_threshold.toString()
        if (!(tt ==~ /^[0-9]*\.?[0-9]+$/) || (tt as double) <= 0 || (tt as double) >= 1)
            errs << "--strainphlan.transmission_threshold is a percentile between 0 and 1 (StrainPhlAn default 0.03)"
        if (sp.extra_args.toString() =~ /(^|\s)(-s|--samples|--sample_list|-o|--output_dir|-d|--database|-c|--clade|-r|--references|--reference_list|-m|--clade_markers|--print_clades_only|--tmp)(\s|=|$)/)
            errs << "--strainphlan.extra_args must not set inputs, outputs, the database or the clade"
        if (params.filter_script.tokenize('/')[-1].contains("hostonly"))
            errs << "strainphlan needs a *-filter.sh script (fastp + host removal), not ${params.filter_script.tokenize('/')[-1]}"
        if (errs) error "ERROR: StrainPhlAn parameter error(s):\n  - " + errs.join("\n  - ")
    }

    // *-hostonly.sh scripts skip fastp and write *.hostdepleted.fastq.gz, which the QC step cannot consume
    if (params.analysis_method == "qc_host_filter" && params.filter_script.tokenize('/')[-1].contains("hostonly")) {
        error """
        ERROR: qc_host_filter needs a *-filter.sh script (fastp + host removal), but got:
          ${params.filter_script}

        Use e.g. ${params.scripts_dir}/common/grch38-t2ty-phix-filter.sh
        For host removal without quality trimming, use --analysis_method host_depletion instead.
        """
    }

    // Print selected analysis method
    log.info "====================================================================="
    log.info "Selected analysis method: ${params.analysis_method}"
    if (params.analysis_method in ["metaphlan", "humann", "strainphlan"]) {
        log.info "MetaPhlAn --stat_q: ${params.metaphlan.stat_q}"
    }
    if (params.analysis_method == "strainphlan") {
        log.info "StrainPhlAn: MetaPhlAn 4.2.6 (mpa426) on ${SP.database_dir}/${SP.index}"
        log.info "StrainPhlAn clades: ${SP.clade_list ?: SP.clades}" +
                 ((SP.max_clades as int) > 0 ? " (max ${SP.max_clades})" : "")
        log.info "StrainPhlAn reference genomes: ${SP.reference_sheet ?: 'none'}"
        log.info "StrainPhlAn trees: --phylophlan_mode ${SP.phylophlan_mode}, --sample_with_n_markers ${SP.sample_with_n_markers}, " +
                 "mutation_rates ${SP.mutation_rates}, treeshrink ${SP.treeshrink}, publish SAMs ${SP.keep_alignments}"
    }
    if (params.analysis_method == "humann" && params.humann.merge_metaphlan_profiles) {
        log.info "Will also merge MetaPhlAn profiles from HUMAnN analysis"
    }
    if (params.analysis_method == "host_depletion") {
        log.info "Mode: host removal only (no fastp) -- output suitable for SRA deposition"
        log.info "Use a *-hostonly.sh filter script (e.g. grch38-t2ty-phix-hostonly.sh)"
    }
    if (params.analysis_method == "qc_host_filter") {
        log.info "Mode: quality trimming + host removal only -- no profiling"
        if (!(params.keep_filtered_fastq as boolean)) {
            log.warn "--keep_filtered_fastq false is ignored for qc_host_filter; filtered FASTQs are always kept"
        }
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
    if (params.analysis_method == "qc_host_filter") {
        // Stop after filtering; the published *-filtered-fastq/ files are the deliverable
        summary_trigger = filtered_reads.map { it[0] }.collect()
        GENERATE_PROCESSING_SUMMARY(summary_trigger, Channel.value(true))
    }
    else if (params.analysis_method == "humann") {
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
    } else if (params.analysis_method == "strainphlan") {
        // StrainPhlAn workflow: MetaPhlAn 4.2.6 (vJan26) with -s -> consensus markers -> one tree per SGB
        def sp = SP
        def sp_none = file("${params.strainphlan_scripts}/NO_FILE", checkIfExists: true)
        def sp_db_dir = file(sp.database_dir.toString()).toAbsolutePath().toString()
        def sp_clade_list = sp.clade_list ? file(sp.clade_list.toString(), checkIfExists: true) : sp_none
        def sp_ref_sheet = sp.reference_sheet ? file(sp.reference_sheet.toString(), checkIfExists: true) : sp_none
        def sp_tmeta = sp.transmission_metadata ? file(sp.transmission_metadata.toString(), checkIfExists: true) : sp_none

        // Pre-flight check runs alongside filtering; MetaPhlAn waits for it (db_ok)
        sp_check = STRAINPHLAN_CHECK_DATABASE(sample_list_ch, sp_db_dir, sp.index, sp_clade_list, sp_ref_sheet)
        db_ok = sp_check.ok
        gated_reads = filtered_reads.combine(db_ok).map { sid, r1, r2, ok -> tuple(sid, r1, r2) }

        metaphlan_output = METAPHLAN_READ_MAPPING_AND_CLASSIFICATION(gated_reads)
        merged_profiles = MERGE_METAPHLAN_PROFILES(metaphlan_output.profile_output.collect())

        s2m = STRAINPHLAN_SAMPLE2MARKERS(metaphlan_output.sam_tuple, db_ok)
        consensus = s2m.markers.collect()
        def sp_filter_args = strainphlanFilterArgs(SP)
        clades_found = STRAINPHLAN_PRINT_CLADES(consensus, db_ok, sp_filter_args)
        selection = STRAINPHLAN_SELECT_CLADES(clades_found.clades, sp_check.clades, sp_check.requested,
                                              sp_check.references, merged_profiles.merged_table)
        selected = selection.selected.splitText().map { it.trim() }.filter { it }

        // reference genomes per clade (validated by the pre-flight check): clade -> [[files], [names]]
        refs_map = sp_check.references
            .splitCsv(sep: '\t', header: true)
            .toList()
            .map { rows ->
                def m = [:]
                rows.each { r ->
                    def e = m.get(r.clade, [[], []])
                    e[0] << file(r.genome); e[1] << r.name
                    m[r.clade] = e
                }
                m }
        // clade marker FASTAs are only needed (and only extracted) for clades with references
        ref_clades = selected.combine(refs_map).filter { c, m -> m.containsKey(c) }.map { c, m -> c }
        extracted = STRAINPHLAN_EXTRACT_MARKERS(ref_clades.collect(), db_ok)
        markers_map = extracted.markers.flatten()
            .toList()
            .map { fs -> fs.collectEntries { f -> [(f.name.replaceFirst(/\.fna$/, '')): f] } }

        clade_jobs = selected.combine(refs_map).combine(markers_map)
            .map { c, rm, mm ->
                def r = rm.get(c)
                tuple(c, r ? r[0] : [sp_none], r ? r[1] : [], mm.get(c) ?: sp_none) }
        trees = STRAINPHLAN_CLADE(clade_jobs, consensus, sp_tmeta, db_ok, sp_filter_args)

        sp_summary = STRAINPHLAN_SUMMARY(selection.table,
                                         trees.status.collect().ifEmpty([]),
                                         trees.tips.collect().ifEmpty([]),
                                         s2m.stats.collect())

        // Generate processing summary after previous processes complete
        summary_trigger = metaphlan_output.sample_output.map { it[0] }.collect()
        GENERATE_PROCESSING_SUMMARY(summary_trigger, sp_summary.analysis_completed)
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
        } else if (params.analysis_method == "strainphlan") {
            log.info "StrainPhlAn strain-level analysis completed successfully!"
            log.info "Output files available at:"
            log.info "  - Start here: ${params.output_dir}/strainphlan/strainphlan_summary.tsv"
            log.info "  - Trees and distances: ${params.output_dir}/strainphlan/clades/<SGB>/"
            log.info "  - MetaPhlAn 4.2.6 profiles: ${params.output_dir}/metaphlan/"
        } else if (params.analysis_method == "qc_host_filter") {
            def filterName = params.filter_script.tokenize('/')[-1].replaceFirst('\\.sh$', '')
            log.info "Quality filtering and host removal completed successfully!"
            log.info "Filtered reads available at:"
            log.info "  - ${params.output_dir}/${filterName}-filtered-fastq/"
            log.info "  Files: {sample}_R1.trimmed.fastq.gz / {sample}_R2.trimmed.fastq.gz"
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
// 3c. ${params.output_dir}/strainphlan/ (if using StrainPhlAn)
//    - strainphlan_summary.tsv: one row per candidate SGB (selected, tree status, counts)
//    - clades/<SGB>/: RAxML tree, marker alignment, nGD distance tables
//    - consensus_markers/: per-sample sample2markers output (reusable with strainphlan directly)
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