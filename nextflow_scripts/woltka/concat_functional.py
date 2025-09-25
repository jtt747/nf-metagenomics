#!/usr/bin/env python3
"""
Woltka Functional Analysis BIOM Table Concatenation Script
============================================================================

Merges functional BIOM tables across samples to create cross-sample 
comparative datasets for the complete MetaCyc functional hierarchy.

Part of the Nextflow Metagenomics Processing Pipeline.
Compatible with Woltka coord-match functional profiling output.
"""

import os
import sys
import logging
import biom
import numpy as np

def create_empty_biom_table(sample_ids):
    """
    Create an empty BIOM table with specified sample IDs.
    
    Args:
        sample_ids (list): List of sample identifiers
        
    Returns:
        biom.Table: Empty BIOM table with all samples but no features
    """
    return biom.Table(
        data=np.array([]).reshape(0, len(sample_ids)),
        observation_ids=[],
        sample_ids=sample_ids
    )

def ensure_all_samples_present(table, all_sample_ids):
    """
    Ensure a BIOM table contains all specified sample IDs, adding missing samples with zeros.
    
    Args:
        table (biom.Table): Input BIOM table
        all_sample_ids (list): Complete list of sample IDs that should be present
        
    Returns:
        biom.Table: BIOM table with all samples present
    """
    current_sample_ids = set(table.ids(axis='sample'))
    missing_samples = [sid for sid in all_sample_ids if sid not in current_sample_ids]
    
    if not missing_samples:
        return table
    
    # Create empty table for missing samples
    if table.shape[0] > 0:  # Table has features
        missing_data = np.zeros((table.shape[0], len(missing_samples)))
        missing_table = biom.Table(
            data=missing_data,
            observation_ids=table.ids(axis='observation'),
            sample_ids=missing_samples
        )
        # Merge with original table
        return table.merge(missing_table)
    else:  # Empty table
        return create_empty_biom_table(all_sample_ids)

def concat_functional_tables(functional_root_folder, output_dir):
    """
    Concatenate functional BIOM tables across all samples.
    
    Args:
        functional_root_folder (str): Directory containing sample-specific functional directories
        output_dir (str): Output directory for merged functional tables
    """
    logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
    logging.info("Starting functional BIOM concatenation")
    logging.info(f"Input: {functional_root_folder}")
    logging.info(f"Output: {output_dir}")

    if not os.path.exists(functional_root_folder):
        logging.error(f"Input directory does not exist: {functional_root_folder}")
        return

    # Complete MetaCyc functional hierarchy (18 levels - WolSOp compliant)
    # Based on official WolSOp output file names (lines 132-190)
    functional_types = [
        # Core hierarchy (following WolSOp naming)
        'protein', 'enzrxn', 'reaction', 'pathway', 'gene', 'pathway_coverage',
        # Extended hierarchy  
        'super_pathway', 'pathway_type', 'go', 'regulation', 'regulator',
        'left_compound', 'right_compound', 'compound', 
        'left_compound_type', 'right_compound_type', 'compound_type', 
        'ec'
    ]

    os.makedirs(output_dir, exist_ok=True)

    # Find all sample directories containing MetaCyc results
    def find_sample_directories(root_path, max_depth=3):
        """Recursively locate sample directories with metacyc subdirectories."""
        samples = {}
        
        def _search(path, depth):
            if depth > max_depth:
                return
            try:
                for item in os.listdir(path):
                    item_path = os.path.join(path, item)
                    if os.path.isdir(item_path):
                        metacyc_path = os.path.join(item_path, 'metacyc')
                        if os.path.exists(metacyc_path):
                            samples[item] = metacyc_path
                        else:
                            _search(item_path, depth + 1)
            except (OSError, PermissionError):
                pass
        
        _search(root_path, 0)
        return samples
    
    sample_directories = find_sample_directories(functional_root_folder)
    
    if not sample_directories:
        logging.error("No sample directories with MetaCyc results found")
        return
    
    # Create master list of all sample IDs (normalize names)
    all_sample_ids = [sample_name.replace('_filtered', '') for sample_name in sample_directories.keys()]
    logging.info(f"Found {len(sample_directories)} samples: {', '.join(all_sample_ids)}")
    logging.info("All samples will be preserved in every functional table")

    # Process each functional type
    for func_type in functional_types:
        logging.info(f"Processing {func_type}")
        
        tables_to_merge = []
        samples_with_data = []
        
        for sample_name, metacyc_path in sample_directories.items():
            # Try standard naming pattern first, then fallbacks
            biom_candidates = [
                os.path.join(metacyc_path, f"{sample_name}_{func_type}.biom"),
                os.path.join(metacyc_path, f"{sample_name}.biom") if func_type == 'pathway' else None
            ]
            
            biom_file = next((f for f in biom_candidates if f and os.path.exists(f)), None)
            
            if biom_file:
                try:
                    table = biom.load_table(biom_file)
                    
                    # Normalize sample ID (remove common suffixes)
                    current_sample_ids = list(table.ids(axis='sample'))
                    if current_sample_ids:
                        clean_sample_id = sample_name.replace('_filtered', '')
                        table.update_ids({current_sample_ids[0]: clean_sample_id}, axis='sample')
                    
                    tables_to_merge.append(table)
                    samples_with_data.append(clean_sample_id)
                    logging.info(f"  Added {sample_name} (features: {table.shape[0]})")
                    
                except Exception as e:
                    logging.warning(f"  Failed to load {sample_name}: {e}")
            else:
                logging.warning(f"  No {func_type} table found for {sample_name}")
        
        # Merge tables with sample consistency preservation
        if tables_to_merge:
            try:
                # Don't filter out empty tables - preserve all samples
                logging.info(f"  Merging {len(tables_to_merge)} tables (preserving all samples)")
                
                # Start with first table
                merged_table = tables_to_merge[0]
                
                # Merge remaining tables one by one
                for table in tables_to_merge[1:]:
                    merged_table = merged_table.merge(table)
                
                # Ensure all samples are present, adding missing ones with zeros
                merged_table = ensure_all_samples_present(merged_table, all_sample_ids)
                
                output_file = os.path.join(output_dir, f"merged_{func_type}.biom")
                with biom.util.biom_open(output_file, 'w') as f:
                    merged_table.to_hdf5(f, "Woltka functional profile")
                
                # Report final table composition
                final_samples = len(merged_table.ids(axis='sample'))
                final_features = merged_table.shape[0]
                samples_with_features = len([s for s in samples_with_data if s in merged_table.ids(axis='sample')])
                samples_with_zeros = final_samples - samples_with_features
                
                logging.info(f"  Created {os.path.basename(output_file)}")
                logging.info(f"    Total samples: {final_samples} (expected: {len(all_sample_ids)})")
                logging.info(f"    Samples with features: {samples_with_features}")
                logging.info(f"    Samples with zero counts: {samples_with_zeros}")
                logging.info(f"    Total features: {final_features}")
                
            except Exception as e:
                logging.error(f"  Failed to merge {func_type}: {e}")
                # Create empty table with all samples as fallback
                try:
                    empty_table = create_empty_biom_table(all_sample_ids)
                    output_file = os.path.join(output_dir, f"merged_{func_type}.biom")
                    with biom.util.biom_open(output_file, 'w') as f:
                        empty_table.to_hdf5(f, "Woltka functional profile (empty)")
                    logging.info(f"  Created empty table {os.path.basename(output_file)} with all samples")
                except Exception as fallback_error:
                    logging.error(f"  Failed to create fallback table: {fallback_error}")
        else:
            # No tables available - create empty table with all samples
            try:
                empty_table = create_empty_biom_table(all_sample_ids)
                output_file = os.path.join(output_dir, f"merged_{func_type}.biom")
                with biom.util.biom_open(output_file, 'w') as f:
                    empty_table.to_hdf5(f, "Woltka functional profile (empty)")
                logging.info(f"  Created empty table {os.path.basename(output_file)} with all {len(all_sample_ids)} samples")
            except Exception as e:
                logging.error(f"  Failed to create empty table for {func_type}: {e}")

    logging.info("Functional BIOM concatenation completed")
    logging.info("All functional tables now contain consistent sample sets")

def main():
    """Command-line interface for functional BIOM concatenation."""
    if len(sys.argv) != 3:
        print("Usage: python concat_functional.py <functional_directory> <output_directory>")
        print("\nConcatenates Woltka functional BIOM tables across samples.")
        print("Creates merged tables for the complete MetaCyc hierarchy.")
        sys.exit(1)
    
    functional_root_folder = sys.argv[1]
    output_dir = sys.argv[2]
    
    if not os.path.exists(functional_root_folder):
        print(f"Error: Input directory not found: {functional_root_folder}")
        sys.exit(1)
    
    concat_functional_tables(functional_root_folder, output_dir)

if __name__ == "__main__":
    main() 