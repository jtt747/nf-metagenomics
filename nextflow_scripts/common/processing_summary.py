#!/usr/bin/env python

import os
import csv
from collections import defaultdict
import sys

def process_filtering_log(file_path):
    data = {}
    try:
        with open(file_path, 'r') as f:
            lines = f.readlines()
            data['Sample ID'] = lines[0].split(': ')[1].strip()
            data['Total reads before filtering'] = int(lines[1].split(': ')[1].strip())
            data['Total reads after filtering'] = int(lines[2].split(': ')[1].strip())
        return data
    except Exception as e:
        print(f"Warning: Error processing filtering log {file_path}: {e}")
        return None

def process_alignment_log(file_path):
    data = {}
    try:
        with open(file_path, 'r') as f:
            lines = f.readlines()
            data['Sample ID'] = lines[0].split(': ')[1].strip()
            alignment_rate_str = lines[1].split(': ')[1].strip()
            data['Alignment rate'] = float(alignment_rate_str.strip('%'))
        return data
    except Exception as e:
        print(f"Warning: Error processing alignment log {file_path}: {e}")
        return None

def main():
    # Check if we have at least the required 3 parameters
    if len(sys.argv) < 4:
        print("Usage: python processing_summary.py <filtering_dir> <alignment_dir> <output_csv> [humann_dir]")
        sys.exit(1)
    
    filtering_dir = sys.argv[1]
    alignment_dir = sys.argv[2]
    output_csv = sys.argv[3]
    
    # Optional humann directory parameter
    humann_dir = None
    if len(sys.argv) > 4:
        humann_dir = sys.argv[4]

    all_data = defaultdict(dict)

    # Process filtering logs
    if os.path.exists(filtering_dir):
        for filename in os.listdir(filtering_dir):
            if filename.endswith('_filtering_log.txt') and not filename.startswith('._'):
                file_path = os.path.join(filtering_dir, filename)
                data = process_filtering_log(file_path)
                if data:
                    all_data[data['Sample ID']].update(data)
    else:
        print(f"Warning: Filtering directory {filtering_dir} does not exist. Skipping filtering logs.")

    # Process alignment logs
    if os.path.exists(alignment_dir):
        for filename in os.listdir(alignment_dir):
            if filename.endswith('_alignment_log.txt') and not filename.startswith('._'):
                file_path = os.path.join(alignment_dir, filename)
                data = process_alignment_log(file_path)
                if data:
                    all_data[data['Sample ID']].update(data)
    else:
        print(f"Warning: Alignment directory {alignment_dir} does not exist. Skipping alignment logs.")
        # Add placeholder alignment rate for samples that don't have alignment data
        for sample_id in all_data:
            if 'Alignment rate' not in all_data[sample_id]:
                all_data[sample_id]['Alignment rate'] = float('nan')

    # If no data was found, create an empty summary file
    if not all_data:
        print("Warning: No data found in either filtering or alignment logs. Creating empty summary file.")
        with open(output_csv, 'w', newline='') as csvfile:
            fieldnames = ['Sample ID', 'Total reads before filtering', 'Total reads after filtering', 'Alignment rate']
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
            writer.writeheader()
        print(f"Empty summary file created: {output_csv}")
        return

    # Write to CSV
    with open(output_csv, 'w', newline='') as csvfile:
        fieldnames = ['Sample ID', 'Total reads before filtering', 'Total reads after filtering', 'Alignment rate']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for sample_id, data in all_data.items():
            # Fill in missing fields with NaN or placeholder values
            for field in fieldnames:
                if field not in data and field != 'Sample ID':
                    if field in ['Total reads before filtering', 'Total reads after filtering']:
                        data[field] = 0
                    elif field == 'Alignment rate':
                        data[field] = float('nan')
            
            # Write row if we at least have a sample ID
            if 'Sample ID' in data:
                writer.writerow(data)
            else:
                print(f"Warning: Missing Sample ID in data. Skipping.")

    print(f"Processing complete. Results written to {output_csv}")

if __name__ == "__main__":
    main()