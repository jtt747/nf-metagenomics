#!/usr/bin/env bash
# Real-tool test of --analysis_method strainphlan on a synthetic database and reads (a few minutes).
#   tests/strainphlan/run_integration.sh [workdir]        (or: make test-strainphlan)
# Needs nextflow and conda on PATH, with the nf-woltka and mpa426 envs created from envs/.
# Runs the whole pipeline (fastp + PhiX removal, MetaPhlAn 4.2.6, StrainPhlAn) against a
# synthetic MetaPhlAn database with known strains, then checks the outputs against that truth.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
WORK=${1:-$REPO/.test_strainphlan}
PY=${PYTHON:-python3}
NXF=${NEXTFLOW:-nextflow}
INDEX=mpa_vTEST_CHOCOPhlAnSGB_202605

eval "$(conda shell.bash hook)"
MPA426=$(conda run -n mpa426 sh -c 'echo $CONDA_PREFIX')
WOLTKA=$(conda run -n nf-woltka sh -c 'echo $CONDA_PREFIX')

rm -rf "$WORK"; mkdir -p "$WORK/db/metaphlan_4.2.6" "$WORK/db/phix"
"$PY" "$REPO/tests/strainphlan/make_synthetic_data.py" "$WORK/data" >/dev/null
mv "$WORK"/data/db/* "$WORK/db/metaphlan_4.2.6/"
"$MPA426/bin/bowtie2-build" --large-index --quiet "$WORK/db/metaphlan_4.2.6/$INDEX.fna" "$WORK/db/metaphlan_4.2.6/$INDEX"
# PhiX stand-in that matches none of the reads
"$PY" -c "import random; r=random.Random(7); print('>phix_standin'); print(''.join(r.choice('ACGT') for _ in range(5386)))" > "$WORK/db/phix/phix.fa"
"$WOLTKA/bin/minimap2" -d "$WORK/db/phix/phix-db.mmi" "$WORK/db/phix/phix.fa" 2>/dev/null
sed -i.bak "s#refs/#$WORK/data/refs/#" "$WORK/data/reference_sheet.tsv"

cd "$WORK"
run() {
  local name=$1; shift
  "$NXF" -log "$WORK/nextflow.$name.log" run "$REPO/nextflow_scripts/metagenomics_pipeline.nf" \
    --analysis_method strainphlan --fastq_dir "$WORK/data/fastq" \
    --filter_script "$REPO/nextflow_scripts/common/phix-filter.sh" --databases_dir "$WORK/db" \
    --CPUS_PER_TASK 2 --TOTAL_CPUS 2 --max_concurrent_samples 2 \
    -c "$REPO/conf/conda.config" "$@"
}
expect_fail() {
  local name=$1 pattern=$2; shift 2
  if run "$name" --outdir "$WORK/results_bad" "$@" > "$WORK/$name.out" 2>&1; then
    echo "FAIL: run '$name' should have stopped"; exit 1
  fi
  grep -q -- "$pattern" "$WORK/$name.out" "$WORK/nextflow.$name.log" \
    || { echo "FAIL: run '$name' stopped without '$pattern'"; tail -n 30 "$WORK/$name.out"; exit 1; }
  if grep -q "Submitted process > METAPHLAN" "$WORK/nextflow.$name.log"; then
    echo "FAIL: run '$name' reached MetaPhlAn before stopping"; exit 1
  fi
  echo "ok: $name stops before mapping with: $pattern"
}

# 1. auto clades, a MAG placed in the t__SGB90001 tree; then the same run with -resume
run auto --outdir "$WORK/results_auto" --strainphlan.index "$INDEX" \
    --strainphlan.reference_sheet "$WORK/data/reference_sheet.tsv"
run resume --outdir "$WORK/results_auto" --strainphlan.index "$INDEX" \
    --strainphlan.reference_sheet "$WORK/data/reference_sheet.tsv" -resume
n=$(grep -c "Cached process > METAPHLAN" "$WORK/nextflow.resume.log" || true)
[ "$n" -eq 8 ] || { echo "FAIL: -resume reused $n of 8 MetaPhlAn tasks"; exit 1; }
echo "ok: -resume reused all 8 MetaPhlAn tasks"
# 2. listed clades on the same project (-resume): one reconstructable, one only with its 2 references,
#    one too thin, plus strain-sharing calls. Mapping and markers are reused; selection and trees rerun.
cp -r "$WORK/results_auto" "$WORK/results_auto_snapshot"
run list --outdir "$WORK/results_auto" --strainphlan.index "$INDEX" \
    --strainphlan.reference_sheet "$WORK/data/reference_sheet.tsv" \
    --strainphlan.clades t__SGB90001,t__SGB90003,t__SGB90004 \
    --strainphlan.transmission_metadata "$WORK/data/transmission_metadata.tsv" -resume
for p in METAPHLAN_READ_MAPPING_AND_CLASSIFICATION STRAINPHLAN_SAMPLE2MARKERS; do
  n=$(grep -c "Cached process > $p" "$WORK/nextflow.list.log" || true)
  [ "$n" -eq 8 ] || { echo "FAIL: changing clades reran $p ($n of 8 cached)"; exit 1; }
done
grep -q "Submitted process > STRAINPHLAN_CHECK_DATABASE" "$WORK/nextflow.list.log" \
  || { echo "FAIL: changing --strainphlan.clades did not rerun the pre-flight check"; exit 1; }
echo "ok: changing clades reused mapping and markers, reran selection and trees"
# 2b. TreeShrink on (-resume, same outdir): mapping and markers are reused, the trees rerun, and a
#     TreeShrink failure (expected on these small trees) keeps the tree
cp -r "$WORK/results_auto" "$WORK/results_list_snapshot"
run shrink --outdir "$WORK/results_auto" --strainphlan.index "$INDEX" \
    --strainphlan.reference_sheet "$WORK/data/reference_sheet.tsv" --strainphlan.treeshrink true -resume
for p in METAPHLAN_READ_MAPPING_AND_CLASSIFICATION STRAINPHLAN_SAMPLE2MARKERS; do
  n=$(grep -c "Cached process > $p" "$WORK/nextflow.shrink.log" || true)
  [ "$n" -eq 8 ] || { echo "FAIL: turning on treeshrink reran $p ($n of 8 cached)"; exit 1; }
done
grep -q "Submitted process > STRAINPHLAN_CLADE" "$WORK/nextflow.shrink.log" \
  || { echo "FAIL: turning on treeshrink did not rerun the trees"; exit 1; }
echo "ok: turning on treeshrink reused mapping and markers, reran trees"
# 3. pre-flight failures stop the run before MetaPhlAn
expect_fail badclade "not in this database" --strainphlan.index "$INDEX" --strainphlan.clades t__SGB99999
expect_fail species "Species names" --strainphlan.index "$INDEX" --strainphlan.clades s__Testus_alpha
expect_fail version "but 9.9.9 is required" --strainphlan.index "$INDEX" --strainphlan.expected_metaphlan_version 9.9.9
expect_fail latest "'latest' is refused" --strainphlan.index latest

"$PY" "$REPO/tests/strainphlan/check_integration.py" "$WORK"
