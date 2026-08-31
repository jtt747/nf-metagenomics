# Troubleshooting

## Where to look first

When a run fails, work through these in order:

1. `logs/PROJECT_woltka_<jobid>.err` (or `metaphlan_`, `humann_`, …) — the SLURM job's error output, which usually names the failing step
2. `.nextflow.log` — the full Nextflow log
3. The failing task's work directory. Nextflow prints its path on failure; inside are `.command.sh` (exactly what ran), `.command.err`, and `.command.out`

Before a long run, `--validate_params` prints every resolved setting without executing anything, which catches typos and wrong paths in seconds.

## Before the pipeline starts

**FASTQ directory not found / no samples detected**
`--fastq_dir` still has `YOUR_USERNAME` or `PROJECT` as a placeholder, or the reads are not in a `FASTQ` subfolder. Confirm with `ls /tscc/lustre/ddn/scratch/$USER/`.

**A sample is missing, or nothing was detected**
Reads are often named `_1.fastq.gz`, `_R1_001.fastq.gz`, or uncompressed `.fastq`. Rename them, or symlink into the expected pattern:

```bash
cd FASTQ
for f in *_R1_001.fastq.gz; do ln -s "$f" "${f%_R1_001.fastq.gz}_R1.fastq.gz"; done
```

## Environment and setup

**`conda: command not found` or `EnvironmentNameNotFound`**
The environment your method needs has not been created in your account. See [Installation](INSTALL.md#analysis-environments) for which environments each method requires.

**Nextflow fails to start with a Java version error**
TSCC's system Java is 8 and Nextflow cannot use it. Create the `nxf17` conda environment and set `NXF_JAVA_HOME` as in [Installation](INSTALL.md#nextflow). Check with `$NXF_JAVA_HOME/bin/java -version` (should say 17) and `nextflow -version`.

**`ERROR ~ /abs` or another path error at startup**
`--outdir` points somewhere that does not exist or is not writable. Use a scratch path.

**Filter script not found**
When running Nextflow directly rather than through the submission script, `--filter_script` must be an absolute path. Relative paths resolve against the wrong directory once Nextflow relocates work.

## During a run

**A sample is missing from the results**
Check `results/sample_list.tsv`. Files not matching the `_R1` / `_R2` pattern are skipped silently, and an unpaired file is skipped too.

**Very few reads survive filtering**
Almost always the wrong host genome. `HOST="human"` on mouse samples removes little, and the reverse removes too much. Per-sample numbers are in `results/processing_summary.csv`.

**A step is killed for running out of memory**
Raise the memory for that step's label in `conf/tscc.config`. MetaPhlAn with the vJan25 database needs noticeably more than earlier indexes, and `MERGE_HUMANN_RESULTS` is memory-hungry with many samples.

**A step exceeds its time limit**
Two separate limits exist: `#SBATCH --time` in the submission script governs the driver job, and `time` in `conf/tscc.config` governs individual analysis tasks. HUMAnN on deep samples can need more than the 24 hour default for both.

**Everything runs one sample at a time**
`TOTAL_CPUS` divided by `CPUS_PER_TASK` determines concurrency. If they are equal, only one sample runs at a time.

## Method-specific

**Empty or near-empty BIOM tables (Woltka)**
Your coverage thresholds are too strict for your sequencing depth. Look at `combined-coverage-0.biom` — if it has content and the higher thresholds do not, the data are real but shallow.

**HUMAnN cannot find the MetaPhlAn index**
`--humann.metaphlan_index` must match your HUMAnN version's ChocoPhlAn database: vOct22 for HUMAnN 4, `mpa_vJun23_CHOCOPhlAnSGB_202307` for HUMAnN 3.9. Confirm the index actually exists in `--databases_dir`.

**HUMAnN behaves oddly with MetaPhlAn 4.2**
Unsupported. HUMAnN does not work with MetaPhlAn 4.2 or the vJan25 database. Leave `metaphlan_version` at 4.1 for HUMAnN runs.

**`merged_pathcoverage.tsv` appeared instead of `merged_reactions.tsv`**
Not an error. HUMAnN 3.9 produces pathway coverage where HUMAnN 4 produces reactions.

**`--add_viruses` seems to do nothing**
It was removed in MetaPhlAn 4.2 and is silently ignored there. Use `metaphlan_version = "4.1"` if you need viral profiling.

**StrainPhlAn has no alignments to work with**
They were cleaned up. Set `--metaphlan.keep_alignments true` and rerun; there is no way to recover them after the fact.

**A parameter appears to have no effect**
Parameters for methods you are not running are ignored without warning. Confirm the option belongs to your method in [Parameters](PARAMETERS.md), and check for a misspelled key — Nextflow accepts any `--foo.bar` without validating it.

**Config file made parameters null**
Defining a nested map like `params.humann` in a `-c` config replaces the entire map, so omitted keys become null. Pass individual keys on the command line instead.

## Restarting

Fix the problem and resubmit; `-resume` reuses completed work:

```bash
sbatch submit_woltka.sh
```

This only works while `work/` still exists. If resume seems to re-run steps that succeeded, the usual causes are a changed input path, an edited script, or a deleted `work/` directory.

## Still stuck

Open an issue using the [bug report template](../.github/ISSUE_TEMPLATE/bug_report.md) and include the output of `--validate_params`, the failing step name, and the contents of that step's `.command.err`.
