#!/bin/bash
#SBATCH --job-name=mpa_vJan26_download
#SBATCH --partition=condo
#SBATCH --qos=condo
#SBATCH --account=csd775
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=mpa_vJan26_download_%j.out
#
# Install the MetaPhlAn ChocoPhlAn-SGB vJan26 database once, for --analysis_method strainphlan
# (and for --analysis_method metaphlan with --metaphlan.metaphlan_version 4.2.6).
# Uses MetaPhlAn's own installer, which downloads the prebuilt Bowtie2 index
# (bowtie2_indexes/<index>_bt2.tar) and the marker/pickle archive (<index>.tar) from
# http://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases/, checks both MD5s and unpacks
# them. Budget ~50 GB of download and ~60 GB on disk (the Bowtie2 index alone is ~39 GB).
#
# Usage:  sbatch download_metaphlan_db.sh [dest_dir] [index]
#   dest_dir  default /tscc/projects/ps-gilbertlab/databases/metaphlan_4.2.6
#   index     default mpa_vJan26_CHOCOPhlAnSGB_202605
# If compute nodes have no internet access, run it with bash on a login/transfer node instead.
set -euo pipefail

DEST=${1:-/tscc/projects/ps-gilbertlab/databases/metaphlan_4.2.6}
INDEX=${2:-mpa_vJan26_CHOCOPhlAnSGB_202605}

set +u
eval "$(conda shell.bash hook)" 2>/dev/null || source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate mpa426
set -u

mkdir -p "$DEST"
metaphlan --install --index "$INDEX" --db_dir "$DEST" --nproc "${SLURM_CPUS_PER_TASK:-4}"

# What the strainphlan pre-flight check needs: the pickle and the six large-index files.
missing=0
for f in "$INDEX.pkl" "$INDEX.1.bt2l" "$INDEX.2.bt2l" "$INDEX.3.bt2l" "$INDEX.4.bt2l" "$INDEX.rev.1.bt2l" "$INDEX.rev.2.bt2l"; do
    [ -s "$DEST/$f" ] || { echo "MISSING: $DEST/$f"; missing=1; }
done
[ "$missing" -eq 0 ] || exit 1
# Record what was installed (the installer deletes its own .tar/.md5 after checking them).
( cd "$DEST" && md5sum "$INDEX.pkl" > "$INDEX.pkl.md5" && ls -l "$INDEX"* > "$INDEX.installed.txt" )
chmod -R g+rX "$DEST" 2>/dev/null || true
echo "Installed $INDEX in $DEST"
du -sh "$DEST"
