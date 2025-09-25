#!/usr/bin/env python

import os
import sys
import glob
import subprocess
import argparse
import warnings
import shutil

def run_cmd(cmd, verbose=True):
    """Run a command and return the output"""
    if verbose:
        print(f"Running command: {cmd}")
    
    try:
        result = subprocess.run(cmd, shell=True, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        return result.stdout
    except subprocess.CalledProcessError as e:
        print(f"Error executing command: {cmd}")
        print(f"Error message: {e.stderr}")
        return None

def find_metaphlan_tool(tool_name):
    """Find a MetaPhlan tool in the system"""
    try:
        # Try to find the tool directly
        result = subprocess.run(
            f"which {tool_name}", 
            shell=True, 
            check=True, 
            stdout=subprocess.PIPE, 
            stderr=subprocess.PIPE, 
            text=True
        )
        return result.stdout.strip()
    except subprocess.CalledProcessError:
        # If not found in PATH, try to find it relative to metaphlan
        try:
            result = subprocess.run(
                "dirname $(which metaphlan)", 
                shell=True, 
                check=True, 
                stdout=subprocess.PIPE, 
                stderr=subprocess.PIPE, 
                text=True
            )
            metaphlan_dir = result.stdout.strip()
            tool_path = os.path.join(metaphlan_dir, "utils", tool_name)
            if os.path.exists(tool_path):
                return tool_path
            
            # Also check if the tool is directly in the metaphlan bin directory
            direct_tool_path = os.path.join(metaphlan_dir, tool_name)
            if os.path.exists(direct_tool_path):
                return direct_tool_path
        except subprocess.CalledProcessError:
            pass
    
    # If still not found, try known locations
    known_locations = [
        "/tscc/projects/ps-gilbertlab/anaconda3/envs/mpa/bin",
        "/tscc/projects/ps-gilbertlab/anaconda3/envs/mpa/lib/python3.*/site-packages/metaphlan/utils",
        "/tscc/projects/ps-gilbertlab/anaconda3/envs/metaphlan4_env/bin"
    ]
    
    for location in known_locations:
        # Handle wildcards in path
        if "*" in location:
            potential_dirs = glob.glob(location)
            for potential_dir in potential_dirs:
                full_path = os.path.join(potential_dir, tool_name)
                if os.path.exists(full_path):
                    return full_path
        else:
            full_path = os.path.join(location, tool_name)
            if os.path.exists(full_path):
                return full_path
    
    # If not found, return None
    return None

def main():
    parser = argparse.ArgumentParser(description='Merge MetaPhlan profiles using official MetaPhlan utilities')
    parser.add_argument('input_dir', help='Directory containing MetaPhlan profiles')
    parser.add_argument('output_prefix', help='Prefix for output files')
    parser.add_argument('--gtdb', action='store_true', help='Convert merged profiles to GTDB taxonomy')
    args = parser.parse_args()

    # Find all MetaPhlan profile files - check both directly in the input_dir and in metaphlan subdirectories
    profile_files = []
    
    # Search for MetaPhlan profile files
    
    # Search patterns for profile files
    search_patterns = [
        os.path.join(args.input_dir, "*_profile.txt"),                    # Direct in input dir
        os.path.join(args.input_dir, "*", "*_profile.txt"),               # One level down
        os.path.join(args.input_dir, "*", "metaphlan", "*_profile.txt"),  # In metaphlan subdir of each sample dir
        os.path.join(args.input_dir, "metaphlan", "*_profile.txt")        # In a metaphlan subdir of input dir
    ]
    
    for pattern in search_patterns:
        found_files = glob.glob(pattern)
        profile_files.extend(found_files)
    
    # Remove duplicates
    profile_files = list(set(profile_files))
    
    if not profile_files:
        print("No MetaPhlan profile files found in any of the expected locations.")
        print("Searched patterns:", search_patterns)
        sys.exit(1)
    
    print(f"Found {len(profile_files)} MetaPhlan profile files:")
    for profile in profile_files:
        print(f"  - {profile}")
    
    # Find the merge_metaphlan_tables.py script
    merge_script = find_metaphlan_tool("merge_metaphlan_tables.py")
    if not merge_script:
        print("Error: merge_metaphlan_tables.py not found in PATH or in MetaPhlan utils directory.")
        print("Please make sure MetaPhlan is properly installed.")
        sys.exit(1)
    
    print(f"Using merge script: {merge_script}")
    
    # Create the merged profile
    merged_output = f"{args.output_prefix}-merged.txt"
    merge_cmd = f"{merge_script} {' '.join(profile_files)} > {merged_output}"
    run_cmd(merge_cmd)
    
    if not os.path.exists(merged_output) or os.path.getsize(merged_output) == 0:
        print(f"Error: Failed to create merged profile: {merged_output}")
        sys.exit(1)
    
    print(f"Successfully created merged profile: {merged_output}")
    
    # Convert to GTDB taxonomy if requested
    if args.gtdb:
        gtdb_script = find_metaphlan_tool("sgb_to_gtdb_profile.py")
        if gtdb_script:
            print(f"Using GTDB conversion script: {gtdb_script}")
            gtdb_output = f"{args.output_prefix}-merged-gtdb.txt"
            gtdb_cmd = f"{gtdb_script} -i {merged_output} -o {gtdb_output}"
            run_cmd(gtdb_cmd)
            
            if os.path.exists(gtdb_output) and os.path.getsize(gtdb_output) > 0:
                print(f"Successfully converted to GTDB taxonomy: {gtdb_output}")
            else:
                print("Warning: Failed to convert to GTDB taxonomy. Using original profile.")
        else:
            print("Warning: sgb_to_gtdb_profile.py not found. Skipping GTDB conversion.")
    
    print("All tasks completed.")

if __name__ == "__main__":
    main() 