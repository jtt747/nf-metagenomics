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
├── <filter-name>-filtered-fastq/    # cleaned reads, when keep_filtered_fastq is true
├── host-depleted-fastq/             # host_depletion only
├── woltka/ metaphlan/ humann/ strainphlan/   # results for your chosen method
├── reports/                         # per-step logs
└── pipeline_info/                   # Nextflow report, timeline, trace, diagram
```

The filtered-reads folder is named after the filter script you used, for example `grch38-t2ty-phix-filter-filtered-fastq`, so runs against different host genomes do not overwrite each other. With `--keep_filtered_fastq false`, each pair is removed after that sample finishes downstream analysis successfully; the HUMAnN submit script uses this storage-saving setting by default.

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
| `metaphlan/<sample>.sam.bz2`, `<sample>.bowtie2.bz2` | Alignments, when `keep_alignments` is enabled |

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

### `strainphlan`

Start with `strainphlan/strainphlan_summary.tsv`, one row per candidate SGB:

| Column | Meaning |
|---|---|
| `clade`, `species` | SGB and its vJan26 species label |
| `n_db_markers` | Markers for the SGB in the database |
| `n_samples_reconstructable` | Samples `--print_clades_only` reports for it |
| `n_reference_genomes` | Genomes given in `--strainphlan.reference_sheet` |
| `profile_prevalence`, `profile_mean_relab` | Samples with the SGB in the MetaPhlAn profiles, and its mean relative abundance (%) |
| `selected`, `reason` | Whether a tree was attempted, and why or why not |
| `status` | `ok` (tree built), `failed` (see `message`), `not_selected` |
| `n_samples_in_tree`, `n_references_in_tree`, `n_markers_used` | From StrainPhlAn's `<SGB>.info` |

A clade that fails does not stop the run. The usual message is StrainPhlAn's *"Less than 4 samples remained after filtering"*.

| File | Contents |
|---|---|
| `strainphlan/clades/<SGB>/RAxML_bestTree.<SGB>.StrainPhlAn4.tre` | The strain tree (Newick). Tips are sample names and reference names |
| `strainphlan/clades/<SGB>/<SGB>.ngd.tsv` | Every pair of tips once: patristic distance divided by the tree's total branch length (nGD), as used by `strain_transmission.py`. Comparable within a tree, not across SGBs |
| `strainphlan/clades/<SGB>/<SGB>.ngd_matrix.tsv` | The same distances as a square matrix |
| `strainphlan/clades/<SGB>/<SGB>.StrainPhlAn4_concatenated.aln` | Concatenated marker alignment |
| `strainphlan/clades/<SGB>/<SGB>.info`, `.polymorphic` | Filters and counts; per-sample polymorphic-site rates (a high rate suggests a mix of strains) |
| `strainphlan/clades/<SGB>/<SGB>.mutation`, `<SGB>_mutation_rates/` | With `mutation_rates` (default): pairwise SNV rates over the concatenated alignment, and one table per marker |
| `strainphlan/clades/<SGB>/treeshrink/`, `<SGB>.treeshrink.log` | With `treeshrink`: TreeShrink's outlier tips and pruned tree. The StrainPhlAn tree is left unchanged |
| `strainphlan/clades/<SGB>/<SGB>.transmission_events.info` | With `transmission_metadata`: the threshold and the pairs called shared |
| `strainphlan/clades/<SGB>/<SGB>.strainphlan.log`, `.status.tsv`, `.tips.tsv` | StrainPhlAn log, status line, tips and their type |
| `strainphlan/sample_clade_matrix.tsv` | Samples × SGBs with a tree: 1 if the sample is in that tree |
| `strainphlan/sample_summary.tsv` | Per sample: consensus markers reconstructed, number of trees it is in |
| `strainphlan/print_clades_only.tsv`, `clade_selection.tsv` | Every reconstructable SGB with its samples; why each candidate was or was not selected |
| `strainphlan/consensus_markers/<sample>.json.bz2` | sample2markers output. Rerun `strainphlan` on these directly for a one-off tree without mapping again |
| `strainphlan/clade_markers/<SGB>.fna` | Marker sequences, only for SGBs with reference genomes |
| `strainphlan/database_clades.tsv` | Every vJan26 SGB: species, marker count, lineage. Look SGB IDs up here |
| `strainphlan/database_check.tsv` | Index, pickle MD5, MetaPhlAn conda package (4.2.6) and the version it reports (4.2.5) |
| `metaphlan/combined-merged.txt`, `metaphlan/metaphlan/<sample>_profile.txt` | Ordinary MetaPhlAn 4.2.6 profiles on vJan26 |
| `metaphlan/metaphlan/<sample>.sam.bz2`, `<sample>_bowtie2.bz2` | Each sample's reads mapped to the vJan26 markers (`keep_alignments`, default on). The SAM is the input to `sample2markers.py` |
| `reports/STRAINPHLAN*/` | sample2markers and `--print_clades_only` logs |

### `qc_host_filter`

| File | Contents |
|---|---|
| `<filter-name>-filtered-fastq/<sample>_R1.trimmed.fastq.gz` | Quality-trimmed, host-removed reads |
| `<filter-name>-filtered-fastq/<sample>_R2.trimmed.fastq.gz` | Mate pair |
| `logs/<sample>.fastp.html`, `.fastp.json` | fastp QC report for the sample |
| `logs/<sample>_*.flagstat.txt` | Alignment stats against each host reference |

These files are always kept in this mode, whatever `keep_filtered_fastq` is set to. No profiling or merging is performed.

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
