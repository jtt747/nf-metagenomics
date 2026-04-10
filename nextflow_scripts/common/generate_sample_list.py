import os
import re
import sys

# Get directory paths from command-line arguments
raw_files_dir = sys.argv[1]
output_file = sys.argv[2]

# Function to extract sample name from filename
def get_sample_name(filename):
    # Strip _R1.fastq.gz or _R2.fastq.gz suffix only at the end of the filename,
    # avoiding false splits on sample names that contain '_R' (e.g. RECTAL)
    return re.sub(r'_R[12]\.fastq\.gz$', '', filename)

# Get list of files in the directory
files = os.listdir(raw_files_dir)

# Filter for .fastq.gz files and exclude hidden files
fastq_files = [f for f in files if f.endswith('.fastq.gz') and not f.startswith('._')]

# Group files by sample name
samples = {}
for file in fastq_files:
    sample_name = get_sample_name(file)
    if sample_name not in samples:
        samples[sample_name] = []
    samples[sample_name].append(file)

# Sort samples by name
sorted_samples = sorted(samples.items())

# Generate and save the table
with open(output_file, 'w') as f:
    for sample_name, files in sorted_samples:
        if len(files) == 2:
            r1_file = next(f for f in files if '_R1' in f)
            r2_file = next(f for f in files if '_R2' in f)
            f.write(f"{sample_name}\t{os.path.join(raw_files_dir, r1_file)}\t{os.path.join(raw_files_dir, r2_file)}\n")
        else:
            print(f"Warning: Sample {sample_name} does not have exactly two files.")

print(f"Sample list has been saved to {output_file}")