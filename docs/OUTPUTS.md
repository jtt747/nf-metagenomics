# Output files

Everything is written under the `results/` folder in your project directory.

## Start here

`results/processing_summary.csv` has one row per sample with reads before filtering, reads after filtering, and the percentage retained. Check it first on every run. A sample that lost far more reads than its neighbours usually means host contamination, a failed library, or the wrong host genome.

`results/sample_list.tsv` lists the samples the pipeline actually detected. If something is missing from your results, confirm it appears here — files that do not match the `_R1.fastq.gz` / `_R2.fastq.gz` naming pattern are skipped without an error.

## Overall layout

```
results/
├── sample_list.tsv
├── processing_summary.csv
├── <filter-name>-filtered-fastq/    # cleaned reads (all methods except host_depletion)
├── host-depleted-fastq/             # host_depletion only
├── woltka/ metaphlan/ humann/       # results for your chosen method
├── reports/                         # per-step logs
└── pipeline_info/                   # Nextflow report, timeline, trace, diagram
```

The filtered-reads folder is named after the filter script you used, for example `grch38-t2ty-phix-filter-filtered-fastq`, so runs against different host genomes do not overwrite each other.

## By method

### `woltka`

| File | Contents |
|---|---|
| `woltka/taxonomy/combined-coverage-<N>.biom` | Merged feature table across all samples, keeping taxa with at least N% genome coverage. This is your main analysis input |
| `woltka/taxonomy/<sample>/` | Per-sample classification output |
| `woltka/taxonomy/<sample>_processed.cov` | Per-genome coverage statistics for that sample |

One BIOM table is produced per coverage threshold. `combined-coverage-0.biom` includes everything detected; higher numbers are progressively stricter. Comparing a permissive and a strict table is a quick way to gauge how much of your signal is well supported.

BIOM tables load directly into QIIME 2, phyloseq, and the Python `biom-format` library.

### `woltka_functional`

Everything above, plus:

| File | Contents |
|---|---|
| `woltka/functional_merged/merged_*.biom` | Cross-sample tables, one per MetaCyc hierarchy level |
| `woltka/functional/<sample>/metacyc/` | Per-sample tables for each level |

Levels cover genes, proteins, enzymatic reactions, reactions, pathways, super pathways, pathway types, left and right compounds, compound types, regulation, regulators, GO terms, EC numbers, and pathway coverage. Most analyses use the pathway and EC tables; the rest are there when you need them.

With stratification enabled, feature names carry their taxonomic contributor.

### `metaphlan`

| File | Contents |
|---|---|
| `metaphlan/combined-merged_profiles.txt` | Merged relative abundances across all samples — your main analysis input |
| `metaphlan/<sample>_profile.txt` | Per-sample profile |
| `metaphlan/*_gtdb*` | GTDB-named equivalents, when `use_gtdb_taxonomy` is enabled |
| `metaphlan/<sample>.sam.bz2`, `<sample>.bowtie2.bz2` | Alignments, when `keep_alignments` is enabled. Required by StrainPhlAn |

Values are relative abundances that sum to 100% per sample, not read counts.

### `humann`

Merged tables, which are what you analyze:

| File | Contents |
|---|---|
| `humann/merged/merged_genefamilies.tsv` | UniRef gene family abundances |
| `humann/merged/merged_pathabundance.tsv` | MetaCyc pathway abundances |
| `humann/merged/merged_reactions.tsv` | Reaction abundances — HUMAnN 4 only |
| `humann/merged/merged_pathcoverage.tsv` | Pathway presence/absence confidence — HUMAnN 3.9 only |

The last two are the only user-visible difference between HUMAnN versions. Seeing `merged_pathcoverage.tsv` instead of `merged_reactions.tsv` means you ran HUMAnN 3.9, and is correct rather than an error.

Per-sample files use the same numbered naming under both versions:

| File | Contents |
|---|---|
| `humann/<sample>_0.log` | Run log, including how much of the sample aligned |
| `humann/<sample>_1_metaphlan_profile.tsv` | Taxonomic profile used to build the sample-specific database |
| `humann/<sample>_2_genefamilies.tsv` | Gene family abundances |
| `humann/<sample>_3_reactions.tsv` or `_3_pathcoverage.tsv` | Version dependent, as above |
| `humann/<sample>_4_pathabundance.tsv` | Pathway abundances |

MetaPhlAn profiles are also copied to `metaphlan/` and merged there when `merge_metaphlan_profiles` is on, so you get taxonomy alongside function without a second run.

### `host_depletion`

| File | Contents |
|---|---|
| `host-depleted-fastq/<sample>_R1.hostdepleted.fastq.gz` | Host-removed reads, not quality trimmed |
| `host-depleted-fastq/<sample>_R2.hostdepleted.fastq.gz` | Mate pair |

These are ready to upload to SRA. Confirm the retention percentages in `processing_summary.csv` look reasonable before submitting. No profiling or merging is performed.

## Logs and run reports

| Location | Contents |
|---|---|
| `reports/QUALITY_FILTERING_AND_HOST_REMOVAL/` | Per-sample read counts before and after filtering |
| `reports/<METHOD>_*/` | Per-step logs for the analysis stage |
| `reports/CLEANUP/progressive_cleanup.log` | What intermediate files were deleted and when |
| `pipeline_info/report.html` | Runtime, CPU, and memory used by each step. Useful for tuning resources |
| `pipeline_info/timeline.html` | Visual timeline showing what ran in parallel |
| `pipeline_info/trace.txt` | Machine-readable per-task record |
| `pipeline_info/flowchart.svg` | Diagram of the workflow that ran |

## Keeping your results

TSCC scratch is cleared every 90 days. Copy `results/` somewhere permanent when a project finishes. The `work/` directory is safe to delete once you are done, though doing so means `-resume` can no longer reuse anything.
