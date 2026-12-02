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
TSCC's system Java is 8 and Nextflow cannot use it. Create the `nxf17` conda environment and set `NXF_JAVA_HOME` as in [Installation](INSTALL.md#java-17-for-nextflow) before installing Nextflow. Check with `$NXF_JAVA_HOME/bin/java -version` (should say 17) and `nextflow -version`.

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
Raise the memory for that step's label in `conf/tscc.config`. MetaPhlAn with the vJan25 and vJan26 databases needs noticeably more than earlier indexes, and `MERGE_HUMANN_RESULTS` is memory-hungry with many samples. The StrainPhlAn labels (`strainphlan`, `strainphlan_db`, `strainphlan_s2m`) retry once with double memory on their own.

**A step exceeds its time limit**
Two separate limits exist: `#SBATCH --time` in the submission script governs the driver job, and `time` in `conf/tscc.config` governs individual analysis tasks. HUMAnN on deep samples can need more than the 24 hour default for both.

**Everything runs one sample at a time**
Check `--max_concurrent_samples`, then check the CPU cap calculated from `TOTAL_CPUS` divided by `CPUS_PER_TASK`. Each process stage uses the lower limit.

**HUMAnN is filling scratch space**
Lower `--max_concurrent_samples` to reduce simultaneous HUMAnN temporary directories, keep `--cleanup_intermediate true`, and use `--keep_filtered_fastq false` if you do not need the cleaned reads as final outputs. Cached task files remain under `work/` for `-resume`; after a successful run, `nextflow clean -f` removes that cache.

## Method-specific

**Empty or near-empty BIOM tables (Woltka)**
Your coverage thresholds are too strict for your sequencing depth. Look at `combined-coverage-0.biom` — if it has content and the higher thresholds do not, the data are real but shallow.

**HUMAnN cannot find the MetaPhlAn index**
`--humann.metaphlan_index` is the marker-gene index used inside HUMAnN. Pair HUMAnN 4 with `mpa_vOct22_CHOCOPhlAnSGB_202403` and HUMAnN 3.9 with a vJun23 index (`mpa_vJun23_CHOCOPhlAnSGB_202307` or `mpa_vJun23_CHOCOPhlAnSGB_202403`). Confirm the index actually exists under `--databases_dir` (on TSCC, `dbmetaphlan_nextflow`).

**HUMAnN 3.9 is using the HUMAnN 4 ChocoPhlAn tree**
`--humann.humann_version "3"` only activates the `humann3` conda env. The pangenome still defaults to `${databases_dir}/dbhumann4_nextflow/chocophlan`. Pass `--humann.nucleotide_db` and `--humann.protein_db` under `databases/humann3.9/`.

**HUMAnN behaves oddly with MetaPhlAn 4.2**
Unsupported. HUMAnN does not work with MetaPhlAn 4.2 or the vJan25 database. Leave `metaphlan_version` at 4.1 for HUMAnN runs.

**`merged_pathcoverage.tsv` appeared instead of `merged_reactions.tsv`**
Not an error. HUMAnN 3.9 produces pathway coverage where HUMAnN 4 produces reactions.

**`--add_viruses` seems to do nothing**
It was removed in MetaPhlAn 4.2 and is silently ignored there. Use `metaphlan_version = "4.1"` if you need viral profiling.

**StrainPhlAn has no alignments to work with**
Use `--analysis_method strainphlan`. It runs MetaPhlAn 4.2.6 and StrainPhlAn together and always keeps the alignments it needs. Alignments from older `metaphlan` runs are vJun23 or vJan25, and StrainPhlAn refuses to mix them with the vJan26 database.

**`strainphlan` stops before mapping**
The pre-flight check (`STRAINPHLAN_CHECK_DATABASE`) names the problem:
- *database pickle not found / Bowtie2 index incomplete*: install the vJan26 database ([Installation](INSTALL.md#reference-databases)) or point `--strainphlan.database_dir` at it.
- *the environment holds MetaPhlAn 4.2.4 but 4.2.6 is required*: create `mpa426` from `envs/mpa426.yml`.
- *requested clade(s) are not in this database*: a typo, or an SGB ID from an older database. Look it up in `strainphlan/database_clades.tsv`.
- *Species names (s__...) are refused*: give `t__SGB…` IDs.
- *reference names collide with sample names / must be unique*: set the `name` column of the reference sheet.

**`metaphlan --version` says 4.2.5 in the `mpa426` env**
Expected. MetaPhlAn 4.2.6 did not update its version string; `conda list metaphlan` shows 4.2.6.

**A StrainPhlAn clade has `status = failed`**
Read `message` in `strainphlan/strainphlan_summary.tsv` and `strainphlan/clades/<SGB>/<SGB>.strainphlan.log`. *"Less than 4 samples remained after filtering"* means too few samples pass the marker filters. Adding samples or reference genomes helps more than loosening `--strainphlan.sample_with_n_markers*`, which admits samples with fewer markers.

**A StrainPhlAn tree job was killed for time**
Trees for the most widespread SGBs are the slowest, more so with `accurate` mode and `mutation_rates` (both defaults). A tree killed at 24 h is retried once with 48 h on TSCC. If it is killed again, raise `time` for the `strainphlan` label in `conf/tscc.config` (the condo QOS allows up to 14 days) and resubmit with `-resume`, or use `--strainphlan.phylophlan_mode fast` for that run.

**A StrainPhlAn clade's message says TreeShrink failed**
The tree, distances and counts are still there (`status = ok`); only `<SGB>/treeshrink/` is missing. `<SGB>.treeshrink.log` has the reason. TreeShrink's statistical test can fail on small trees.

**`strainphlan` selected no clades**
No SGB passes StrainPhlAn's filters in 4 samples. Low counts in `strainphlan/sample_summary.tsv` mean low depth for the abundant species. This is also common in environments the database covers poorly.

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
