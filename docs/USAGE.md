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
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
```

Change a value in place if you need to. Two that come up:

- **Non-human samples.** Swap `--filter_script` for the mouse or PhiX script named in the comment above the command.
- **SRA upload.** `submit_host_depletion.sh` already uses a `*-hostonly.sh` filter (no fastp). If you change hosts there, stay on a `-hostonly.sh` script.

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

Version 4.1 is the default and uses the `mpa` environment. Version 4.2 uses `mpa42` and is required if you want the newer vJan25 database; set both together, since the older MetaPhlAn cannot read the newer index. Two behavior differences to be aware of: `--add_viruses` no longer exists in 4.2 and is ignored there, and unclassified estimation is on by default in 4.2 but opt-in in 4.1.

Turn on `keep_alignments` if you intend to run StrainPhlAn later — the intermediate alignments it needs are deleted otherwise, and regenerating them means rerunning everything.

### `humann` — functional profiling

Runs MetaPhlAn to see who is present, then aligns reads against the pangenomes of exactly those organisms to quantify gene families and pathways. This is the most computationally expensive method by a wide margin.

Version 4 is the default. Version 3.9 is available via `humann_version`, but the MetaPhlAn index has to match the ChocoPhlAn database of your chosen version: HUMAnN 4 pairs with vOct22, HUMAnN 3.9 pairs with vJun23. The submission script comments spell out both. Neither version works with the vJan25 database, and HUMAnN cannot be combined with MetaPhlAn 4.2.

Normalization defaults to Adjusted CPMs, which is depth- and length-corrected and therefore comparable across samples. Raw RPKs or counts are available if you plan to normalize yourself. Output naming is identical between versions, apart from HUMAnN 3 producing `pathcoverage` files where HUMAnN 4 produces `reactions`.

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

Replace `conf/tscc.config` with a config describing your own scheduler, and keep `conf/conda.config` if your environments use the standard names (`nf-woltka`, `mpa`, `mpa42`, `humann`, `humann3`). A minimal SLURM config:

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
make test    # stub run -- exercises the workflow without running any tools
make clean   # remove work directories and results
```

Each run writes to `runs/<timestamp>/`. See [`CONTRIBUTING.md`](../CONTRIBUTING.md).
