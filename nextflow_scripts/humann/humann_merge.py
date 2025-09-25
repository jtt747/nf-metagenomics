#!/usr/bin/env python3
# HUMAnN Merge Script
# This script merges the HUMAnN results from multiple samples

import os
import sys
import subprocess
import argparse
import glob
import shutil
import platform

def run_command(command):
    """Run a command and return its return code."""
    try:
        # For HUMAnN tools, we don't need to activate conda separately
        # The tools should be in the PATH already from the Nextflow environment
        return subprocess.call(command, shell=True)
    except Exception as e:
        print(f"Error running command: {e}")
        return 1

def main():
    # Set up argument parser
    parser = argparse.ArgumentParser(description='Merge HUMAnN outputs from multiple samples')
    parser.add_argument('input_dir', help='Directory containing HUMAnN output files')
    parser.add_argument('--output_dir', help='Output directory for merged results', default='merged')
    args = parser.parse_args()

    # Make sure the output directory exists
    os.makedirs(args.output_dir, exist_ok=True)

    # Find HUMAnN output files
    gene_family_files = glob.glob(os.path.join(args.input_dir, "*_genefamilies.tsv"))
    if not gene_family_files:
        print(f"Error: No gene family files found in {args.input_dir}")
        sys.exit(1)

    path_abundance_files = glob.glob(os.path.join(args.input_dir, "*_pathabundance.tsv"))
    if not path_abundance_files:
        print(f"Error: No pathway abundance files found in {args.input_dir}")
        sys.exit(1)

    # Check for reaction files (traditional format) or pathcoverage files
    reaction_files = glob.glob(os.path.join(args.input_dir, "*_reactions.tsv"))
    pathcoverage_files = glob.glob(os.path.join(args.input_dir, "*_pathcoverage.tsv"))
    
    # Verify files were found
    if not (gene_family_files and path_abundance_files):
        print("Error: Required HUMAnN output files not found")
        sys.exit(1)
    
    # Merge gene families
    command = f"humann_join_tables --input {args.input_dir} --output {os.path.join(args.output_dir, 'merged_gene_families.tsv')} --file_name genefamilies"
    if run_command(command) != 0:
        print("Error merging gene families")
        sys.exit(1)

    # Merge pathway abundance
    command = f"humann_join_tables --input {args.input_dir} --output {os.path.join(args.output_dir, 'merged_pathway_abundance.tsv')} --file_name pathabundance"
    if run_command(command) != 0:
        print("Error merging pathway abundance")
        sys.exit(1)

    # Merge reactions or pathcoverage based on what's available
    if reaction_files:
        command = f"humann_join_tables --input {args.input_dir} --output {os.path.join(args.output_dir, 'merged_reactions.tsv')} --file_name reactions"
        run_command(command)
    
    if pathcoverage_files:
        command = f"humann_join_tables --input {args.input_dir} --output {os.path.join(args.output_dir, 'merged_pathcoverage.tsv')} --file_name pathcoverage"
        run_command(command)
        
        # Create a symlink to match the expected reactions file name if needed
        if not reaction_files:
            reactions_file = os.path.join(args.output_dir, 'merged_reactions.tsv')
            pathcoverage_file = os.path.join(args.output_dir, 'merged_pathcoverage.tsv')
            if not os.path.exists(reactions_file) and os.path.exists(pathcoverage_file):
                try:
                    os.symlink(pathcoverage_file, reactions_file)
                except Exception:
                    # Try copy instead
                    try:
                        shutil.copy(pathcoverage_file, reactions_file)
                    except Exception as e:
                        print(f"Error linking/copying pathcoverage file: {e}")

    print("Merge completed successfully")
    return 0

if __name__ == "__main__":
    sys.exit(main()) 