#!/bin/bash
#
# Woltka Functional Profiling Script
# ===============================================================
# 
# Performs coord-match functional profiling using Woltka and MetaCyc database.
# Generates complete MetaCyc functional hierarchy.
# Part of the Nextflow Metagenomics Pipeline
# Compatible with Woltka v0.1.6+ and MetaCyc database
# Based on official WolSOp (woltka-main/doc/wolsop.sh)


# Script parameters
sample_id=$1
alignment_file=$2
output_dir=$3
functional_ranks=$4
num_cpus=${5:-32}

# Initialize conda environment
eval "$(conda shell.bash hook)" 2>/dev/null || source ~/miniconda3/etc/profile.d/conda.sh
conda activate nf-woltka

# Input validation
if [ ! -s "$alignment_file" ]; then
    echo "Error: Alignment file not found or empty: $alignment_file"
    exit 1
fi

if [[ ! "$alignment_file" == *.sam ]]; then
    echo "Error: Expected SAM file format, got: $alignment_file"
    exit 1
fi

# Parse functional ranks
IFS=',' read -ra RANKS <<< "$functional_ranks"

# Setup directories
mkdir -p "${output_dir}/functional/${sample_id}"

# Database configuration
COORDS_FILE="${WOLTKA_FUNCTIONAL_COORDS}"
FUNCTIONAL_DB_BASE="${WOLTKA_FUNCTIONAL_DB_BASE}"

echo "Processing functional profile for sample: $sample_id"

# Step 1: Combined taxonomic/functional classification using Method I approach
# Following Woltka stratification documentation: Method I (Genome-based analysis)
# 
# STRATIFIED FUNCTIONAL PROFILING APPROACH:
# 1. Use the same genome alignment file as taxonomic classification
# 2. Use --coords to translate genome positions to gene positions  
# 3. Use --stratify with taxonomy mappings to create stratified ORF table
# 4. Use --field 2 in collapse operations to map functional part of stratified IDs
#    - Stratified ID format: "taxonomy|gene_id" (e.g., "Bacteroidetes|G000005825_4")
#    - Field 1: taxonomy part ("Bacteroidetes")
#    - Field 2: functional part ("G000005825_4") ← used for functional mapping
orf_biom="${output_dir}/functional/${sample_id}/${sample_id}_orf.biom"

if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
    # Method I: Stratified functional profiling
    # Use taxonomy mappings generated during taxonomic classification step
    if [ -n "${WOLTKA_TAXONOMY_MAPPINGS_PATH}" ]; then
        taxonomic_mappings_dir="${WOLTKA_TAXONOMY_MAPPINGS_PATH}"
    else
        taxonomic_mappings_dir="${output_dir}/taxonomy/${sample_id}_mappings"
    fi
    
    if [ -d "$taxonomic_mappings_dir" ]; then
        echo "  Running stratified functional profiling using Method I (genome-based analysis)"
        echo "  Using taxonomy mappings from: $taxonomic_mappings_dir"
        conda run -n nf-woltka woltka classify \
            --input "$alignment_file" \
            --coords "$COORDS_FILE" \
            --stratify "$taxonomic_mappings_dir" \
            --output "$orf_biom" \
            --no-demux 2>&1 | tee "${output_dir}/functional/${sample_id}/${sample_id}_orf_woltka.log"
    else
        echo "Error: Stratification enabled but mapping directory not found: $taxonomic_mappings_dir"
        exit 1
    fi
else
    # Non-stratified functional profiling
    echo "  Running non-stratified functional profiling"
    conda run -n nf-woltka woltka classify \
        --input "$alignment_file" \
        --coords "$COORDS_FILE" \
        --output "$orf_biom" \
        --no-demux 2>&1 | tee "${output_dir}/functional/${sample_id}/${sample_id}_orf_woltka.log"
fi

if [ $? -ne 0 ] || [ ! -f "$orf_biom" ]; then
    echo "Error: ORF-level profiling failed"
    exit 1
fi

# Check ORF table content
feature_count=$(python3 -c "
import biom
try:
    table = biom.load_table('$orf_biom')
    print(len(table.ids('observation')))
except:
    print('0')
")

if [ "$feature_count" -eq 0 ]; then
    echo "  Empty ORF table detected - creating placeholder outputs"
    
    # Create empty BIOM tables for negative controls
    for rank in "${RANKS[@]}"; do
        rank_output_dir="${output_dir}/functional/${sample_id}/${rank}"
        mkdir -p "$rank_output_dir"
        
        if [ "$rank" == "metacyc" ]; then
            # Create all individual functional type files for metacyc hierarchy
            # These match the functional_types list in concat_functional.py
            functional_types=(
                "protein" "enzrxn" "reaction" "pathway" "gene" "pathway_coverage"
                "super_pathway" "pathway_type" "go" "regulation" "regulator"
                "left_compound" "right_compound" "compound"
                "left_compound_type" "right_compound_type" "compound_type"
                "ec"
            )
            
            echo "    Creating empty BIOM tables for all MetaCyc functional types"
            for func_type in "${functional_types[@]}"; do
                python3 -c "
import biom
import numpy as np

empty_table = biom.Table(
    data=np.array([]).reshape(0, 1),
    observation_ids=[],
    sample_ids=['$sample_id']
)

output_file = '$rank_output_dir/${sample_id}_$func_type.biom'

with open(output_file, 'w') as f:
    empty_table.to_json('woltka', f)
print(f'Created empty table: {output_file}')
"
            done
            
            # Create main output symlink (expected by some downstream processes)
            cd "$rank_output_dir"
            ln -sf "${sample_id}_pathway.biom" "${sample_id}.biom"
            cd - > /dev/null
        else
            # For non-metacyc ranks, create single file
            python3 -c "
import biom
import numpy as np

empty_table = biom.Table(
    data=np.array([]).reshape(0, 1),
    observation_ids=[],
    sample_ids=['$sample_id']
)

output_file = '$rank_output_dir/${sample_id}_${rank}.biom'

with open(output_file, 'w') as f:
    empty_table.to_json('woltka', f)
"
        fi
    done
    
    echo "  Completed empty table processing"
else
    echo "  Detected $feature_count ORFs - processing MetaCyc functional hierarchy"
    
    # Process functional ranks
    process_functional_rank() {
        local rank=$1
        local rank_output_dir="${output_dir}/functional/${sample_id}/${rank}"
        mkdir -p "$rank_output_dir"
        
        case $rank in
            "metacyc")
                echo "Generating STANDARD MetaCyc functional hierarchy"
                
                # STEP 1: ORF → Protein (Standard WoltKa Entry Point)
                protein_biom="${rank_output_dir}/${sample_id}_protein.biom"
                
                # Handle stratified vs non-stratified collapse operations
                if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                    echo "    Collapsing stratified ORFs to proteins (field 2 = functional part)"
                    conda run -n nf-woltka woltka collapse \
                        --input "$orf_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/orf-to-protein.map.xz" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/protein_name.txt" \
                        --field 2 \
                        --output "$protein_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_protein_collapse.log"
                else
                    echo "    Collapsing non-stratified ORFs to proteins"
                    conda run -n nf-woltka woltka collapse \
                        --input "$orf_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/orf-to-protein.map.xz" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/protein_name.txt" \
                        --output "$protein_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_protein_collapse.log"
                fi
                
                if [ $? -ne 0 ] || [ ! -f "$protein_biom" ]; then
                    echo "Error: Protein collapse failed"
                    return 1
                fi
                
                # STEP 2: Protein → Enzymatic Reaction
                enzrxn_biom="${rank_output_dir}/${sample_id}_enzrxn.biom"
                if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                    conda run -n nf-woltka woltka collapse \
                        --input "$protein_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/protein-to-enzrxn.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/enzrxn_name.txt" \
                        --field 2 \
                        --output "$enzrxn_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_enzrxn_collapse.log"
                else
                    conda run -n nf-woltka woltka collapse \
                        --input "$protein_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/protein-to-enzrxn.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/enzrxn_name.txt" \
                        --output "$enzrxn_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_enzrxn_collapse.log"
                fi
                
                if [ $? -ne 0 ] || [ ! -f "$enzrxn_biom" ]; then
                    echo "Error: Enzymatic reaction collapse failed"
                    return 1
                fi
                
                # STEP 3: Enzymatic Reaction → Reaction
                reaction_biom="${rank_output_dir}/${sample_id}_reaction.biom"
                if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                    conda run -n nf-woltka woltka collapse \
                        --input "$enzrxn_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/enzrxn-to-reaction.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/reaction_name.txt" \
                        --field 2 \
                        --output "$reaction_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_reaction_collapse.log"
                else
                    conda run -n nf-woltka woltka collapse \
                        --input "$enzrxn_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/enzrxn-to-reaction.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/reaction_name.txt" \
                        --output "$reaction_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_reaction_collapse.log"
                fi
                
                if [ $? -ne 0 ] || [ ! -f "$reaction_biom" ]; then
                    echo "Error: Reaction collapse failed"
                    return 1
                fi
                
                # STEP 4: Reaction → Pathway
                pathway_biom="${rank_output_dir}/${sample_id}_pathway.biom"
                if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                    conda run -n nf-woltka woltka collapse \
                        --input "$reaction_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/reaction-to-pathway.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/pathway_name.txt" \
                        --field 2 \
                        --output "$pathway_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_pathway_collapse.log"
                else
                    conda run -n nf-woltka woltka collapse \
                        --input "$reaction_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/reaction-to-pathway.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/pathway_name.txt" \
                        --output "$pathway_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_pathway_collapse.log"
                fi
                
                if [ $? -ne 0 ] || [ ! -f "$pathway_biom" ]; then
                    echo "Error: Pathway collapse failed"
                    return 1
                fi
                
                # STEP 5: Pathway → Super Pathway
                super_pathway_biom="${rank_output_dir}/${sample_id}_super_pathway.biom"
                if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                    conda run -n woltka woltka collapse \
                        --input "$pathway_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/pathway-to-super_pathway.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/pathway_name.txt" \
                        --field 2 \
                        --output "$super_pathway_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_super_pathway_collapse.log"
                else
                    conda run -n woltka woltka collapse \
                        --input "$pathway_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/pathway-to-super_pathway.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/pathway_name.txt" \
                        --output "$super_pathway_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_super_pathway_collapse.log"
                fi
                
                if [ -f "$super_pathway_biom" ]; then
                    # STEP 6: Super Pathway → Pathway Type
                    pathway_type_biom="${rank_output_dir}/${sample_id}_pathway_type.biom"
                    if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                        conda run -n nf-woltka woltka collapse \
                            --input "$super_pathway_biom" \
                            --map "${FUNCTIONAL_DB_BASE}/metacyc/pathway_type.txt" \
                            --names "${FUNCTIONAL_DB_BASE}/metacyc/all_class_name.txt" \
                            --field 2 \
                            --output "$pathway_type_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_pathway_type_collapse.log"
                    else
                        conda run -n nf-woltka woltka collapse \
                            --input "$super_pathway_biom" \
                            --map "${FUNCTIONAL_DB_BASE}/metacyc/pathway_type.txt" \
                            --names "${FUNCTIONAL_DB_BASE}/metacyc/all_class_name.txt" \
                            --output "$pathway_type_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_pathway_type_collapse.log"
                    fi
                fi
                
                # PARALLEL BRANCHES FROM PROTEIN
                
                # Protein → Gene
                gene_biom="${rank_output_dir}/${sample_id}_gene.biom"
                if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                    conda run -n nf-woltka woltka collapse \
                        --input "$protein_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/protein-to-gene.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/gene_name.txt" \
                        --field 2 \
                        --output "$gene_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_gene_collapse.log"
                else
                    conda run -n nf-woltka woltka collapse \
                        --input "$protein_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/protein-to-gene.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/gene_name.txt" \
                        --output "$gene_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_gene_collapse.log"
                fi
                
                # Protein → GO
                go_biom="${rank_output_dir}/${sample_id}_go.biom"
                if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                    conda run -n nf-woltka woltka collapse \
                        --input "$protein_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/protein-to-go.map" \
                        --field 2 \
                        --output "$go_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_go_collapse.log"
                else
                    conda run -n nf-woltka woltka collapse \
                        --input "$protein_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/protein-to-go.map" \
                        --output "$go_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_go_collapse.log"
                fi
                
                # PARALLEL BRANCHES FROM ENZYMATIC REACTION
                
                # Enzymatic Reaction → Regulation
                regulation_biom="${rank_output_dir}/${sample_id}_regulation.biom"
                if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                    conda run -n nf-woltka woltka collapse \
                        --input "$enzrxn_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/enzrxn-to-regulation.map" \
                        --field 2 \
                        --output "$regulation_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_regulation_collapse.log"
                else
                    conda run -n woltka woltka collapse \
                        --input "$enzrxn_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/enzrxn-to-regulation.map" \
                        --output "$regulation_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_regulation_collapse.log"
                fi
                
                if [ -f "$regulation_biom" ]; then
                    # Regulation → Regulator
                    regulator_biom="${rank_output_dir}/${sample_id}_regulator.biom"
                    if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                        conda run -n nf-woltka woltka collapse \
                            --input "$regulation_biom" \
                            --map "${FUNCTIONAL_DB_BASE}/metacyc/regulation-to-regulator.map" \
                            --names "${FUNCTIONAL_DB_BASE}/metacyc/compound_name.txt" \
                            --field 2 \
                            --output "$regulator_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_regulator_collapse.log"
                    else
                        conda run -n nf-woltka woltka collapse \
                            --input "$regulation_biom" \
                            --map "${FUNCTIONAL_DB_BASE}/metacyc/regulation-to-regulator.map" \
                            --names "${FUNCTIONAL_DB_BASE}/metacyc/compound_name.txt" \
                            --output "$regulator_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_regulator_collapse.log"
                    fi
                fi
                
                # PARALLEL BRANCHES FROM REACTION
                
                # Reaction → Chemical Compounds
                left_compound_biom="${rank_output_dir}/${sample_id}_left_compound.biom"
                right_compound_biom="${rank_output_dir}/${sample_id}_right_compound.biom"
                compound_biom="${rank_output_dir}/${sample_id}_compound.biom"
                
                if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                    conda run -n nf-woltka woltka collapse \
                        --input "$reaction_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/reaction-to-left_compound.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/compound_name.txt" \
                        --field 2 \
                        --output "$left_compound_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_left_compound_collapse.log"
                    
                    conda run -n nf-woltka woltka collapse \
                        --input "$reaction_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/reaction-to-right_compound.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/compound_name.txt" \
                        --field 2 \
                        --output "$right_compound_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_right_compound_collapse.log"
                else
                    conda run -n nf-woltka woltka collapse \
                        --input "$reaction_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/reaction-to-left_compound.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/compound_name.txt" \
                        --output "$left_compound_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_left_compound_collapse.log"
                    
                    conda run -n nf-woltka woltka collapse \
                        --input "$reaction_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/reaction-to-right_compound.map" \
                        --names "${FUNCTIONAL_DB_BASE}/metacyc/compound_name.txt" \
                        --output "$right_compound_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_right_compound_collapse.log"
                fi
                
                # COMPOUND TYPE CLASSIFICATION
                # Left and right compound type classification
                left_compound_type_biom="${rank_output_dir}/${sample_id}_left_compound_type.biom"
                right_compound_type_biom="${rank_output_dir}/${sample_id}_right_compound_type.biom"
                
                if [ -f "$left_compound_biom" ]; then
                    if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                        conda run -n nf-woltka woltka collapse \
                            --input "$left_compound_biom" \
                            --map "${FUNCTIONAL_DB_BASE}/metacyc/compound_type.txt" \
                            --names "${FUNCTIONAL_DB_BASE}/metacyc/all_class_name.txt" \
                            --field 2 \
                            --output "$left_compound_type_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_left_compound_type_collapse.log"
                    else
                        conda run -n nf-woltka woltka collapse \
                            --input "$left_compound_biom" \
                            --map "${FUNCTIONAL_DB_BASE}/metacyc/compound_type.txt" \
                            --names "${FUNCTIONAL_DB_BASE}/metacyc/all_class_name.txt" \
                            --output "$left_compound_type_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_left_compound_type_collapse.log"
                    fi
                fi
                
                if [ -f "$right_compound_biom" ]; then
                    if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                        conda run -n woltka woltka collapse \
                            --input "$right_compound_biom" \
                            --map "${FUNCTIONAL_DB_BASE}/metacyc/compound_type.txt" \
                            --names "${FUNCTIONAL_DB_BASE}/metacyc/all_class_name.txt" \
                            --field 2 \
                            --output "$right_compound_type_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_right_compound_type_collapse.log"
                    else
                        conda run -n woltka woltka collapse \
                            --input "$right_compound_biom" \
                            --map "${FUNCTIONAL_DB_BASE}/metacyc/compound_type.txt" \
                            --names "${FUNCTIONAL_DB_BASE}/metacyc/all_class_name.txt" \
                            --output "$right_compound_type_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_right_compound_type_collapse.log"
                    fi
                fi
                
                if [ -f "$left_compound_biom" ] && [ -f "$right_compound_biom" ]; then
                    conda run -n nf-woltka woltka merge \
                        --input "$left_compound_biom" \
                        --input "$right_compound_biom" \
                        --output "$compound_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_compound_merge.log"
                fi
                
                # COMPOUND TYPE MERGE
                compound_type_biom="${rank_output_dir}/${sample_id}_compound_type.biom"
                if [ -f "$left_compound_type_biom" ] && [ -f "$right_compound_type_biom" ]; then
                    conda run -n nf-woltka woltka merge \
                        --input "$left_compound_type_biom" \
                        --input "$right_compound_type_biom" \
                        --output "$compound_type_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_compound_type_merge.log"
                fi
                
                # Reaction → EC Numbers
                ec_biom="${rank_output_dir}/${sample_id}_ec.biom"
                if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                    conda run -n nf-woltka woltka collapse \
                        --input "$reaction_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/reaction-to-ec.map" \
                        --field 2 \
                        --output "$ec_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_ec_collapse.log"
                else
                    conda run -n nf-woltka woltka collapse \
                        --input "$reaction_biom" \
                        --map "${FUNCTIONAL_DB_BASE}/metacyc/reaction-to-ec.map" \
                        --output "$ec_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_ec_collapse.log"
                fi
                
                # PATHWAY COVERAGE ANALYSIS
                # Note: Coverage command doesn't support stratified data, so we need to de-stratify first
                if [ -f "$gene_biom" ]; then
                    pathway_coverage_biom="${rank_output_dir}/${sample_id}_pathway_coverage.biom"
                    
                    if [ "${WOLTKA_STRATIFICATION_ENABLED}" = "true" ]; then
                        # De-stratify gene table for coverage analysis (extract field 2 - gene IDs)
                        gene_destratified_biom="${rank_output_dir}/${sample_id}_gene_destratified.biom"
                        
                        # Use woltka collapse to de-stratify (field 2 = gene IDs)
                        conda run -n nf-woltka woltka collapse \
                            --input "$gene_biom" \
                            --field 2 \
                            --output "$gene_destratified_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_collapse.log"
                        
                        # Run coverage on de-stratified table
                        conda run -n nf-woltka woltka coverage \
                            --input "$gene_destratified_biom" \
                            --map "${FUNCTIONAL_DB_BASE}/metacyc/pathway-to-gene_list.map" \
                            --names "${FUNCTIONAL_DB_BASE}/metacyc/pathway_name.txt" \
                            --output "$pathway_coverage_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_coverage.log"
                        
                        # Clean up temporary file
                        rm -f "$gene_destratified_biom"
                    else
                        # Non-stratified: use gene table directly
                        conda run -n nf-woltka woltka coverage \
                            --input "$gene_biom" \
                            --map "${FUNCTIONAL_DB_BASE}/metacyc/pathway-to-gene_list.map" \
                            --names "${FUNCTIONAL_DB_BASE}/metacyc/pathway_name.txt" \
                            --output "$pathway_coverage_biom" 2>&1 | tee "${rank_output_dir}/${sample_id}_coverage.log"
                    fi
                fi
                
                # Create main output symlink
                ln -sf "${sample_id}_pathway.biom" "${rank_output_dir}/${sample_id}.biom"
                ;;
                
            *)
                echo "Error: Unknown functional rank: $rank"
                return 1
                ;;
        esac
        
        return 0
    }

    # Process each functional rank
    failed_ranks=()
    successful_ranks=()

    for rank in "${RANKS[@]}"; do
        rank=$(echo "$rank" | tr -d ' ')
        
        if [ -n "$rank" ]; then
            if process_functional_rank "$rank"; then
                successful_ranks+=("$rank")
            else
                failed_ranks+=("$rank")
            fi
        fi
    done
fi

# Create completion marker and summary
if [ ${#successful_ranks[@]} -gt 0 ]; then
    touch "${output_dir}/functional/${sample_id}/${sample_id}_functional_completed"
fi

if [ ${#failed_ranks[@]} -gt 0 ]; then
    echo "Error: Failed to process functional ranks: ${failed_ranks[*]}"
    exit 1
fi

if [ "$feature_count" -eq 0 ]; then
    echo "Completed functional profiling for $sample_id (empty sample)"
else
    echo "Completed STANDARD MetaCyc functional profiling for $sample_id ($feature_count ORFs, ${#successful_ranks[@]} ranks)"
fi

conda deactivate 