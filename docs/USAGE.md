# Usage

How to run the pipeline day to day. For the complete list of options see [Parameters](PARAMETERS.md); for errors see [Troubleshooting](TROUBLESHOOTING.md).

## How a project is organized

One folder per project in scratch, with the reads in a `FASTQ` subfolder:

```
/tscc/lustre/ddn/scratch/<your-username>/MyProject/
├── FASTQ/                 # your paired reads (you create this)
│   ├── sample01_R1.fastq.gz
│   ├── sample01_R2.fastq.gz
│   └── ...
├── submit_woltka.sh       # copied from the pipeline, edited by you
├── logs/                  # SLURM logs (created when you submit)
├── work/                  # Nextflow scratch space (created automatically)
└── results/               # your output (created automatically)
```

Two rules matter:

- **File naming.** Reads must end in `_R1.fastq.gz` and `_R2.fastq.gz`. Whatever comes before `_R1` becomes the sample name everywhere in your results. Files that do not match this pattern are silently skipped, so if a sample is missing from your output, check its filename first.
- **Use scratch, not home.** Intermediate files get large, and home directories are capped at 100 GB. Note that TSCC scratch is cleared every 90 days, so copy anything you want to keep somewhere permanent.

## Running a project

```bash
mkdir -p /tscc/lustre/ddn/scratch/$USER/MyProject/FASTQ
cd /tscc/lustre/ddn/scratch/$USER/MyProject
# put your reads in FASTQ/

cp /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/submit/submit_woltka.sh .
mkdir -p logs
# replace PROJECT, YOUR_EMAIL, and YOUR_USERNAME
sbatch submit_woltka.sh
```

### Choosing a script

`nextflow_scripts/submit/` holds one script per method. Copy the one that matches your question — the command inside is already filled in.

| Script | Method |
|---|---|
| `submit_woltka.sh` | Taxonomy against WoL2 |
| `submit_woltka_functional.sh` | Taxonomy plus MetaCyc functional profiling |
| `submit_metaphlan.sh` | Marker gene taxonomy |
| `submit_humann.sh` | Gene families and pathways |
| `submit_strainphlan.sh` | Strain-level phylogenies with StrainPhlAn (MetaPhlAn 4.2.6, vJan26) |
| `submit_qc_host_filter.sh` | Quality trimming and host removal only, for use in other tools |
| `submit_host_depletion.sh` | Host removal only, for SRA |

### What to edit

Replace the placeholders: `PROJECT`, `YOUR_EMAIL@ucsd.edu`, `YOUR_USERNAME`, and the project folder in `--fastq_dir` / `--outdir`. The command is written out in full:

```bash
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --coverage_thresholds "0,1,5,10,15,20" \
  --max_concurrent_samples 4 --keep_filtered_fastq true \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
```

Change a value in place if you need to. Two that come up:

- **Non-human samples.** Swap `--filter_script` for the mouse, cow, or PhiX script named in the comment above the command.
- **SRA upload.** `submit_host_depletion.sh` already uses a `*-hostonly.sh` filter (no fastp). If you change hosts there, stay on a `-hostonly.sh` script.

### Controlling disk usage

`--max_concurrent_samples 4` limits each per-sample pipeline stage to four simultaneous tasks. Lower it if active HUMAnN tasks are filling scratch; raising it trades more disk and memory for throughput.

Filtered FASTQs are retained by default. The HUMAnN submit script instead uses `--keep_filtered_fastq false`, which removes each sample's published filtered pair after HUMAnN finishes successfully. If HUMAnN fails, that pair remains available for troubleshooting and resume.

These settings do not remove Nextflow's cached files under `work/`, because those files support `-resume`. After the entire run succeeds and you no longer need to resume it, run `nextflow clean -f` from the project directory to reclaim the cache.

### Watching a run

```bash
squeue -u $USER                        # is it still going?
tail -f logs/PROJECT_woltka_*.out      # what is it doing?
```

SLURM logs live in `logs/` and are named after the project and method, so runs of different methods in the same folder do not overwrite each other.

Nextflow prints one line per step showing how many samples have finished. Depending on method and sample count, expect anywhere from under an hour to well over a day.

### Restarting after a failure

Fix whatever went wrong and submit again:

```bash
sbatch submit_woltka.sh
```

Completed steps are reused rather than repeated, because every script ends with `-resume`. Keep the `work/` directory around for this to function; deleting it forces a full restart.

## Guidance per method

### `woltka` — taxonomy at the finest resolution

Maps reads against complete genomes from the Web of Life 2 database, so it can distinguish closely related strains and reports how much of each genome was actually covered.

Coverage thresholds are the option worth knowing about. The pipeline writes one BIOM table per threshold (`0,1,5,10,15,20` by default), where a threshold of 10 keeps only taxa with at least 10% genome coverage. Higher thresholds mean fewer false positives and fewer real low-abundance organisms. Having them all lets you decide after seeing the data. Shallowly sequenced samples may look empty at high thresholds, which is expected.

### `woltka_functional` — taxonomy plus function

Everything `woltka` produces, plus MetaCyc functional profiling across 18 hierarchy levels: genes, proteins, enzymatic reactions, pathways, compounds, regulation, GO terms, and EC numbers.

Stratification is off by default and answers a different question when enabled: instead of "how much of pathway X is present", you get "how much of pathway X comes from each organism". The rank controls how finely contributors are named:

| Rank | Meaning |
|---|---|
| `free` | Groups by lowest common ancestor. Handles genes shared between organisms sensibly — recommended |
| `none` | Genome level, maximum resolution, largest tables |
| `species` | Readable and detailed, a good middle ground |
| `genus`, `family` | Progressively broader and smaller |

Stratified tables are substantially larger and slower to produce, so leave it off unless you need attribution.

### `metaphlan` — fast taxonomy

Profiles against clade-specific marker genes rather than whole genomes. Much faster and lighter than Woltka, at the cost of not seeing organisms without markers. Abundances are relative, not read counts.

Version 4.1 is the default and uses the `mpa` environment. On TSCC the 4.1 marker index is `mpa_vJun23_CHOCOPhlAnSGB_202403` if you do not pass `--metaphlan.index` (or you can set that name explicitly, or `latest`). Version 4.2 uses `mpa42` and is required if you want the newer vJan25 database; set both together, since the older MetaPhlAn cannot read the newer index. On TSCC the vJan25 index is in a separate directory, so also pass `--metaphlan.database_dir /tscc/projects/ps-gilbertlab/databases/metaphlan_4.2.4`. Two behavior differences to be aware of: `--add_viruses` no longer exists in 4.2 and is ignored there, and unclassified estimation is on by default in 4.2 but opt-in in 4.1.

You can set `--metaphlan.stat_q` (default 0.2) to change the robust-average quantile. The same flag is passed through when `analysis_method` is `humann`.

For strain-level analysis, use the `strainphlan` method instead of keeping alignments from a `metaphlan` run. It runs MetaPhlAn and StrainPhlAn together, on the one database. `keep_alignments` still publishes the SAM and bowtie2 files if you want them.

Version 4.2.6 (`--metaphlan.metaphlan_version "4.2.6"`, `mpa426` environment) profiles against the vJan26 database. Pass `--metaphlan.index mpa_vJan26_CHOCOPhlAnSGB_202605 --metaphlan.database_dir /tscc/projects/ps-gilbertlab/databases/metaphlan_4.2.6`. It has the same CLI behaviour as 4.2.

### `humann` — functional profiling

Runs MetaPhlAn to see who is present, then aligns reads against the pangenomes of exactly those organisms to quantify gene families and pathways. This is the most computationally expensive method by a wide margin.

Version 4 is the default. Version 3.9 is available via `humann_version`, which only switches the conda environment (`humann` vs `humann3`) and a few CLI flags. ChocoPhlAn still comes from `--humann.nucleotide_db`, which defaults to `${databases_dir}/dbhumann4_nextflow/chocophlan` for **both** versions. For HUMAnN 3.9 you must also point at the 3.9 trees:

```bash
--humann.humann_version "3" \
--humann.metaphlan_index mpa_vJun23_CHOCOPhlAnSGB_202403 \
--humann.nucleotide_db /tscc/projects/ps-gilbertlab/databases/humann3.9/chocophlan \
--humann.protein_db /tscc/projects/ps-gilbertlab/databases/humann3.9/uniref \
--humann.utility_mapping_db /tscc/projects/ps-gilbertlab/databases/humann3.9/utility_mapping
```

`--humann.metaphlan_index` is the MetaPhlAn marker-gene index used *inside* HUMAnN, not the pangenome. Pair it with the matching ChocoPhlAn tree: HUMAnN 4 with `mpa_vOct22_CHOCOPhlAnSGB_202403` and `dbhumann4_nextflow/chocophlan`; HUMAnN 3.9 with a vJun23 index (`mpa_vJun23_CHOCOPhlAnSGB_202307` or `mpa_vJun23_CHOCOPhlAnSGB_202403`) and `humann3.9/chocophlan`. Neither version works with the vJan25 database, and HUMAnN cannot be combined with MetaPhlAn 4.2.

The MetaPhlAn step inside HUMAnN honors `--metaphlan.stat_q` (default 0.2).

Normalization defaults to Adjusted CPMs, which is depth- and length-corrected and therefore comparable across samples. Raw RPKs or counts are available if you plan to normalize yourself. Output naming is identical between versions, apart from HUMAnN 3 producing `pathcoverage` files where HUMAnN 4 produces `reactions`.

### `strainphlan` — strain-level phylogenies

Answers "which strain of this species does each sample carry, and which samples share one". It runs the same fastp and host removal as the other methods, then:

1. **Pre-flight check** (while reads are filtered). The vJan26 database is installed, the `mpa426` env holds MetaPhlAn 4.2.6, the SGBs you asked for exist, and your reference genomes are readable. A problem here stops the run before any mapping.
2. **MetaPhlAn 4.2.6** profiles each sample against `mpa_vJan26_CHOCOPhlAnSGB_202605` and keeps its read-to-marker alignments (SAM files), which are published under `metaphlan/metaphlan/` so the marker step can be redone without re-mapping. You get ordinary MetaPhlAn profiles there as well.
3. **sample2markers** builds a consensus sequence for every marker each sample covers well enough.
4. **StrainPhlAn** lists every SGB it can reconstruct in at least 4 samples (`print_clades_only.tsv`). It builds one tree per selected SGB, and the pipeline adds pairwise normalised phylogenetic distances.

**Tree settings.** The defaults are the published StrainPhlAn 4 strain-sharing configuration, `--sample_with_n_markers 10 --phylophlan_mode accurate --mutation_rates`, used by Valles-Colomer et al. 2023 (*Nature*, StrainPhlAn 4.0) and Lu et al. 2026 (*Nat Commun*, StrainPhlAn 4.1.4, same filtering code as 4.2.6). `accurate` keeps alignment columns that most of a tree's samples do not cover, which `fast` drops; nothing else differs between the two modes in StrainPhlAn 4.2.6. `mutation_rates` adds pairwise SNV rates for every marker. Those studies built trees only for SGBs in at least 20 samples and 10% of a dataset (Valles-Colomer) or 50 samples (the 2024 Honduras village study); `auto` keeps every SGB in at least 4, so filter `strainphlan_summary.tsv` on `n_samples_in_tree` if you want to match them. For StrainPhlAn's own defaults: `--strainphlan.phylophlan_mode fast --strainphlan.sample_with_n_markers 20 --strainphlan.mutation_rates false`.

**Which SGBs.** `--strainphlan.clades auto` (default) builds a tree for every SGB StrainPhlAn can reconstruct. In gut data that can be hundreds, each its own SLURM job; cap it with `--strainphlan.max_clades N` to keep the N found in the most samples. Or name them: `--strainphlan.clades t__SGB4933,t__SGB1877`, or `--strainphlan.clade_list clades.txt` with one per line. Use SGB IDs (the `t__` level of the profile, or `strainphlan/database_clades.tsv`), not species names. StrainPhlAn 4.2.6 cannot resolve species names to SGBs for vJan26 non-interactively, and the pipeline refuses them. A useful pattern: run `auto` once, read `strainphlan/strainphlan_summary.tsv`, then resubmit with `-resume` and a clade list. Mapping and marker reconstruction are reused; only selection and trees rerun.

**Your own genomes in the trees.** `--strainphlan.reference_sheet` takes a tab-separated file with a header. Use it for isolates, or MAGs from your own assembly workflow:

```
clade	genome	name
t__SGB4933	/tscc/.../mags/bin_0012.fa.gz	MAG_0012
t__SGB4933	/tscc/.../isolates/GCF_000012345.fna
```

`genome` is FASTA (`.fa`, `.fna`, `.fasta`, `.ffn`), plain, `.gz` or `.bz2`. `name` labels the tree tip; it defaults to the file name and must not equal a sample name. You assign each genome to its SGB. StrainPhlAn then finds that SGB's markers in it (BLASTn, ≥ 90% identity) and drops a genome with too few, so check `n_references_in_tree` in the summary. References also count towards the 4-genome minimum, so a listed SGB found in only 2–3 samples is still attempted when it has references. Marker sequences for these SGBs are extracted from the Bowtie2 index once per run.

**Strain sharing.** Every tree comes with `<SGB>.ngd.tsv`: pairwise patristic distance divided by the tree's total branch length. `--strainphlan.transmission_metadata` also runs StrainPhlAn's `strain_transmission.py`. It takes a TSV with a header and the columns `sampleID, subjectID, relation, timepoint`, in that order. `relation` groups subjects who may share strains, such as a household or a mother–infant pair. The cutoff is the `--strainphlan.transmission_threshold` percentile (default 0.03) of distances between subjects in different groups. Pairs from different subjects in the same group at or below it are reported. With one unrelated person per sample there are no groups to call within, so use the distance tables directly.

**Version note.** MetaPhlAn 4.2.6 prints `4.2.5` from `metaphlan --version`, because upstream did not bump the string. The pre-flight check reads the conda package version instead and records both in `strainphlan/database_check.tsv`.

**Resources.** MetaPhlAn runs under the `metaphlan` label (80 GB on TSCC; the vJan26 index is about 39 GB). The StrainPhlAn steps load the database pickle: 32–48 GB to start with, retried once with double memory if killed. Check `peak_rss` in `pipeline_info/trace.txt` after the first run.

### `qc_host_filter` — cleaned reads for other tools

Runs fastp quality trimming, then host and PhiX removal, and stops. No profiling, no merging. Use it when the filtered reads are the deliverable, for example as input to assembly, binning, or a profiler this pipeline does not include.

The reads are identical to those the profiling methods produce, so you can later run a profiling method on the same project with `-resume` and the filtering step is reused rather than repeated. It needs a `*-filter.sh` script; the pipeline stops with an error if given a `*-hostonly.sh` script. Filtered FASTQs are always kept in this mode, and `--keep_filtered_fastq false` is ignored with a warning.

You get `<filter-name>-filtered-fastq/` plus a `processing_summary.csv` showing how many reads each sample retained.

### `host_depletion` — SRA-ready reads

Removes host and PhiX reads and stops. No profiling, no merging.

The reason this is a separate method rather than a flag: every other method runs fastp before host removal, but SRA expects reads that have not been quality processed. This method preserves original read lengths and base qualities, altering the data only by removing host sequence. `submit_host_depletion.sh` already points at a `*-hostonly.sh` filter; do not switch it to a `*-filter.sh` script.

You get `host-depleted-fastq/` plus a `processing_summary.csv` showing how many reads each sample lost, which is a useful sanity check before uploading.

## Running without the submission script

The submission script is a convenience wrapper. The underlying command works anywhere:

```bash
nextflow run /path/to/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /path/to/project/FASTQ \
  --outdir /path/to/project/results \
  --filter_script /path/to/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /path/to/databases \
  -c /path/to/nf-metagenomics/conf/conda.config \
  -c /path/to/nf-metagenomics/conf/tscc.config \
  -resume
```

Use absolute paths throughout when launching from a different directory than the pipeline. Two quick checks before a long run:

```bash
nextflow run <pipeline.nf> --help              # available options
nextflow run <pipeline.nf> --validate_params   # print resolved settings without running
```

### On a non-TSCC cluster

Replace `conf/tscc.config` with a config describing your own scheduler, and keep `conf/conda.config` if your environments use the standard names (`nf-woltka`, `mpa`, `mpa42`, `mpa426`, `humann`, `humann3`). A minimal SLURM config:

```groovy
process {
    executor = 'slurm'
    queue    = 'your-partition'
    cpus     = 16
    memory   = '64 GB'
    time     = '24h'
}
```

Then point `--databases_dir` at your database root. To run on a single machine instead of a cluster, use `-c conf/local.config` and lower `--CPUS_PER_TASK` and `--TOTAL_CPUS` to match the hardware.

## Local development

For testing pipeline logic without real data or databases:

```bash
make demo    # create three empty paired samples under assets/test
make test    # stub run -- exercises the workflow without running any tools (MODE=strainphlan etc.)
make test-strainphlan-python   # unit tests for nextflow_scripts/strainphlan/
make test-strainphlan          # real strainphlan run on synthetic data (needs nf-woltka + mpa426)
make clean   # remove work directories and results
```

Each run writes to `runs/<timestamp>/`. See [`CONTRIBUTING.md`](../CONTRIBUTING.md).
