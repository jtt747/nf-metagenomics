# nf-metagenomics

A Nextflow pipeline for shotgun metagenomic sequencing data. Give it a folder of paired FASTQ files and it cleans the reads, removes host DNA, and tells you which microbes are present and what they are doing.

Built for the Gilbert Lab on TSCC, but it runs anywhere with Nextflow and conda.

## What it does

Every run performs the same three stages:

1. **Find samples** — pairs up `Sample_R1.fastq.gz` and `Sample_R2.fastq.gz` in your input folder
2. **Clean and decontaminate** — trims adapters and low-quality bases with fastp, then removes host and PhiX reads with minimap2
3. **Analyze** — runs the profiling method you chose and merges every sample into combined tables

## Which method should I use?

Pick one based on the question you are asking. Copy that method's script — it is already filled in with the right command.

| What you want to know | Script | Notes |
|---|---|---|
| Which organisms are present, at the finest resolution | `submit_woltka.sh` | Maps against whole genomes (WoL2) and reports coverage, so you can filter out weakly supported hits |
| Which organisms are present, as fast as possible | `submit_metaphlan.sh` | Uses marker genes only, so it is much quicker and lighter on memory |
| Which organisms are present *and* what they are capable of | `submit_woltka_functional.sh` | Woltka taxonomy plus MetaCyc functional profiling, optionally split by which taxa contribute each function |
| What the community is actually doing, gene by gene | `submit_humann.sh` | Gene family and pathway abundances. Slowest option, and includes MetaPhlAn taxonomy for free |
| Which strains of a species each sample carries, and which samples share them | `submit_strainphlan.sh` | MetaPhlAn 4.2.6 on the vJan26 database, then StrainPhlAn: one strain tree per species-level genome bin (SGB), with pairwise strain distances. Includes MetaPhlAn taxonomy |
| Nothing yet — I just need clean, host-free reads for another tool | `submit_qc_host_filter.sh` | Runs the same fastp trimming and host removal as the profiling methods, then stops. The filtered FASTQs are always kept |
| Nothing yet — I just need reads I can upload to SRA | `submit_host_depletion.sh` | Strips host reads *without* quality trimming, which is what SRA expects. Fastest option |

## Quick start on TSCC

Assuming the conda environments are already set up. If not, start with [Installation](docs/INSTALL.md).

**1. Make a project folder in scratch and put your reads in it.**

```bash
mkdir -p /tscc/lustre/ddn/scratch/$USER/MyProject/FASTQ
cd /tscc/lustre/ddn/scratch/$USER/MyProject
# copy or link your reads into FASTQ/
```

Reads must be named `SampleName_R1.fastq.gz` and `SampleName_R2.fastq.gz`. The part before `_R1` becomes the sample name in your results.

**2. Copy the script for your method.**

```bash
cp /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/submit/submit_woltka.sh .
mkdir -p logs
```

**3. Open it and replace the placeholders:** `PROJECT`, `YOUR_EMAIL@ucsd.edu`, `YOUR_USERNAME`, and the `PROJECT` folder in `--fastq_dir` / `--outdir`. Change `--filter_script` if the samples are mouse, cow, or PhiX — the alternatives are listed in the comment above the command.

**4. Submit it.**

```bash
sbatch submit_woltka.sh
```

Check on it with `squeue -u $USER`, and watch progress with `tail -f logs/PROJECT_woltka_*.out`.

If a run dies partway through, fix the problem and submit again. It picks up where it left off rather than starting over.

## Where your results go

Everything lands in `results/` inside your project folder:

```
results/
├── processing_summary.csv     # reads in, reads out, per sample -- start here
├── woltka/ metaphlan/ humann/ strainphlan/   # results for your chosen method
├── reports/                   # per-step logs
└── pipeline_info/             # runtime report, timeline, and workflow diagram
```

See [Output files](docs/OUTPUTS.md) for what each file contains.

## Documentation

- **[Interactive tutorial](docs/tutorial.html)** — guided walkthrough with a command builder for TSCC and elsewhere
- **[Installation](docs/INSTALL.md)** — conda, Java 17, Nextflow, and the analysis environments
- **[Usage](docs/USAGE.md)** — the submission scripts in detail, per-method guidance, and running outside TSCC
- **[Parameters](docs/PARAMETERS.md)** — complete reference for every option
- **[Output files](docs/OUTPUTS.md)** — what the pipeline produces
- **[Troubleshooting](docs/TROUBLESHOOTING.md)** — common errors and how to fix them

## Requirements

Nextflow 24.10+ with Java 17 (via the `nxf17` conda env on TSCC; system Java 8 will not work), conda, and the reference databases. On TSCC the databases already live at `/tscc/projects/ps-gilbertlab/databases` and the pipeline is installed at `/tscc/projects/ps-gilbertlab/nf-metagenomics`, so there is nothing to download.

## Citation

If you use this pipeline, please cite it — see [`CITATION.cff`](CITATION.cff). Licensed under [MIT](LICENSE).

> Developed collaboratively with AI assistance, focusing on reproducible and scalable metagenomics workflows.
