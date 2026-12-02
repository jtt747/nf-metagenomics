# Parameters

Complete reference for every pipeline option. Most people never need this page — copy the [script for your method](USAGE.md#choosing-a-script) and the flags you can change are already written out in it.

Parameters belonging to a method you are not running are ignored. Passing `--metaphlan.add_viruses` during a `woltka` run has no effect and produces no warning, so check for typos here if an option does not seem to apply.

## Core

Required for every run.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--analysis_method` | string | *required* | `woltka`, `woltka_functional`, `metaphlan`, `humann`, `strainphlan`, `qc_host_filter`, or `host_depletion` |
| `--fastq_dir` | path | *required* | Folder of paired reads named `Sample_R1.fastq.gz` / `Sample_R2.fastq.gz` |
| `--outdir` | path | `${projectDir}/results` | Where results are written. Always set this to a writable scratch path. `--output_dir` is an accepted alias |
| `--filter_script` | path | *required* | Host removal script from `nextflow_scripts/common/`. See [Host filter scripts](#host-filter-scripts) |
| `--databases_dir` | path | `/tscc/projects/ps-gilbertlab/databases` | Root directory holding the reference databases |

## Execution

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--max_concurrent_samples` | int | `4` | Maximum per-sample tasks running at once in each pipeline stage. Lower this for disk-heavy methods such as HUMAnN |
| `--keep_filtered_fastq` | bool | `true` | Keep quality- and host-filtered FASTQs after that sample finishes downstream analysis. The HUMAnN submit script sets this to `false` to reduce published output storage. Always `true` for `qc_host_filter` |
| `--CPUS_PER_TASK` | int | `32` | CPU value used to calculate the legacy CPU concurrency cap |
| `--TOTAL_CPUS` | int | `256` | Total CPU budget used with `CPUS_PER_TASK`. A process uses the lower of this calculated cap and `max_concurrent_samples` |
| `--cleanup_intermediate` | bool | `true` | Delete intermediate SAM/BAM files, temporary FASTQs, bowtie2 indexes, and HUMAnN temp folders as soon as they are no longer needed. Final results, logs, and summaries are always kept. Turn off only when debugging |
| `--scripts_dir` | path | auto-detected | Location of the helper scripts. Detected from the pipeline location; override only for unusual layouts |
| `--help` | flag | `false` | Print available options and exit |
| `--validate_params` | flag | `false` | Print every resolved setting and exit without running |

`max_concurrent_samples` applies separately to each process stage; for example, filtering and HUMAnN tasks can overlap. It limits the large temporary footprint within each stage, but is not a project disk quota. Nextflow also retains cached task files under `work/` for `-resume`; after a successful run, use `nextflow clean -f` from the project directory if you no longer need that cache.

## Host filter scripts

Pass the full path to one of these as `--filter_script`. The `-filter.sh` scripts run fastp quality trimming before host removal; the `-hostonly.sh` scripts skip it and are required for `host_depletion`, because SRA expects untrimmed reads.

| Host | Standard analysis and `qc_host_filter` | `host_depletion` |
|---|---|---|
| Human (GRCh38 + T2T-Y + PhiX) | `common/grch38-t2ty-phix-filter.sh` | `common/grch38-t2ty-phix-hostonly.sh` |
| Mouse (GRCm39 + PhiX) | `common/GRCm39-phix-filter.sh` | `common/GRCm39-phix-hostonly.sh` |
| Cow (Taurus + Indicus + T2T-Y + PhiX) | `common/cow-taurus-indicus-filter.sh` | `common/cow-taurus-indicus-hostonly.sh` |
| PhiX only | `common/phix-filter.sh` | `common/phix-hostonly.sh` |

Using the wrong host genome shows up as an unexpectedly low fraction of reads removed.

## Woltka

Applies to `woltka` and `woltka_functional`.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--coverage_thresholds` | string | `"0,1,5,10,15,20"` | Comma-separated minimum genome-coverage percentages. One BIOM table is written per value |
| `--woltka.database_dir` | path | `${databases_dir}/dbwoltka_nextflow` | WoL2 database root |

### Functional profiling

Applies to `woltka_functional` only. Enabled automatically by the method, so `enabled` rarely needs setting by hand.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--woltka.functional.enabled` | bool | `false` | Set to `true` by the `woltka_functional` method |
| `--woltka.functional.stratification_enabled` | bool | `false` | Report which taxa contribute each function, rather than totals only. Produces much larger tables |
| `--woltka.functional.stratification_rank` | string | `"free"` | Taxonomic level for stratification: `free` (lowest common ancestor, recommended), `none` (genome level), `species`, `genus`, or `family` |
| `--woltka.functional.ranks` | list | `["metacyc"]` | Functional hierarchy to generate |
| `--woltka.functional.coords_file` | path | `${databases_dir}/wol2_functional/.../proteins/coords.txt.xz` | Gene coordinates used for functional mapping |
| `--woltka.functional.database_base` | path | `${databases_dir}/wol2_functional/.../function` | Functional annotation database root |

## MetaPhlAn

Applies to `metaphlan`, and partially to `humann` and `strainphlan`, which run MetaPhlAn internally (`strainphlan` uses `stat_q` and `unclassified_estimation` from here; its database and version come from `--strainphlan.*`).

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--metaphlan.metaphlan_version` | string | `"4.1"` | `"4.1"` uses the `mpa` environment; `"4.2"` uses `mpa42` and is required for the vJan25 database; `"4.2.6"` uses `mpa426` for the vJan26 database (`mpa_vJan26_CHOCOPhlAnSGB_202605`, `database_dir` `${databases_dir}/metaphlan_4.2.6`). Do not set to 4.2 or 4.2.6 when running `humann` |
| `--metaphlan.index` | string | `"latest"` | Database index name. On TSCC, MetaPhlAn 4.1 can use `mpa_vJun23_CHOCOPhlAnSGB_202403` (the script fallback) or `mpa_vOct22_CHOCOPhlAnSGB_202403`. Version 4.2 needs `mpa_vJan25_CHOCOPhlAnSGB_202503`. `"latest"` uses whichever index is installed |
| `--metaphlan.database_dir` | path | `${databases_dir}/dbmetaphlan_nextflow` | Bowtie2 marker database root. For version 4.2 with vJan25 on TSCC, set this to `${databases_dir}/metaphlan_4.2.4` |
| `--metaphlan.add_viruses` | bool | `false` | Include viruses. MetaPhlAn 4.1 only; silently ignored on 4.2, where the flag was removed |
| `--metaphlan.unclassified_estimation` | bool | `true` | Report the fraction of the sample that could not be assigned. Opt-in on 4.1; on by default on 4.2, where setting `false` actively disables it |
| `--metaphlan.stat_q` | float | `0.2` | Quantile used for MetaPhlAn's robust average of marker abundances. `0` is the minimum marker abundance, `1` is the maximum (valid range 0 to 1 inclusive). This is MetaPhlAn's own `--stat_q` default, so leaving it unset preserves current profiles. Passed both to standalone MetaPhlAn (4.1 and 4.2) and to the MetaPhlAn step inside HUMAnN (HUMAnN 3.9 and HUMAnN 4) |
| `--metaphlan.use_gtdb_taxonomy` | bool | `false` | Write an additional merged profile using GTDB names alongside the SGB one |
| `--metaphlan.keep_alignments` | bool | `false` | Publish the bowtie2 and SAM outputs under `metaphlan/`. They cannot be recovered later without rerunning. The `strainphlan` method always keeps them for its own use; this flag only decides whether they are also published |

## HUMAnN

Applies to `humann` only.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--humann.humann_version` | string | `"4"` | `"4"` uses the `humann` environment; `"3"` uses `humann3` (HUMAnN 3.9). This does **not** switch ChocoPhlAn or UniRef paths — those stay on the HUMAnN 4 trees unless you override them |
| `--humann.metaphlan_index` | string | `"mpa_vOct22_CHOCOPhlAnSGB_202403"` | MetaPhlAn marker-gene index used *inside* HUMAnN. Pair with the matching ChocoPhlAn tree: `mpa_vOct22_CHOCOPhlAnSGB_202403` for HUMAnN 4; `mpa_vJun23_CHOCOPhlAnSGB_202307` or `mpa_vJun23_CHOCOPhlAnSGB_202403` for HUMAnN 3.9. vJan25 is not supported by either |
| `--humann.count_normalization` | string | `"Adjusted CPMs"` | How abundances are scaled. See [Normalization](#normalization) |
| `--humann.memory_use` | string | `"maximum"` | `maximum` favours speed, `minimum` favours a smaller memory footprint |
| `--humann.merge_metaphlan_profiles` | bool | `true` | Also merge the MetaPhlAn profiles produced during the HUMAnN run |
| `--humann.nucleotide_db` | path | `${databases_dir}/dbhumann4_nextflow/chocophlan` | ChocoPhlAn pangenome database. For HUMAnN 3.9 on TSCC this must be `${databases_dir}/humann3.9/chocophlan` |
| `--humann.protein_db` | path | `${databases_dir}/dbhumann4_nextflow/uniref` | UniRef protein database. For HUMAnN 3.9 on TSCC this must be `${databases_dir}/humann3.9/uniref` |
| `--humann.utility_mapping_db` | path | `${databases_dir}/dbhumann4_nextflow/utility_mapping` | Utility mapping database. Unused by HUMAnN 3.9 |

### Normalization

| Value | HUMAnN 4 | HUMAnN 3.9 |
|---|---|---|
| `"Adjusted CPMs"` | Copies per million, corrected for gene length and sequencing depth. Comparable across samples | Post-hoc `humann_renorm_table --units cpm`, equivalent in practice |
| `"Adjusted RPKs"` | Reads per kilobase with a genome-coverage correction | Not available; output is left as native RPKs |
| `"RPKs"` | Reads per kilobase. Length-corrected but not depth-corrected | Native output, left unchanged |
| `"Counts"` | Raw read counts | HUMAnN 3.9 cannot produce true counts; behaves the same as `"RPKs"` and is accepted only so the parameter stays compatible across versions |

Use Adjusted CPMs unless you plan to normalize yourself downstream, in which case use RPKs or Counts.

## StrainPhlAn

Applies to `strainphlan` only. Unlike the other maps, these keys are merged with their defaults, so pass only the ones you change.

The tree settings default to the published StrainPhlAn 4 strain-sharing configuration, `--sample_with_n_markers 10 --phylophlan_mode accurate --mutation_rates`: Valles-Colomer et al. 2023 (*Nature* 614:125, StrainPhlAn 4.0) and Lu et al. 2026 (*Nat Commun* 17:3255, StrainPhlAn 4.1.4, which has the same filtering code as 4.2.6). The Honduras village strain-sharing study (*Nature* 2024) used the same `--sample_with_n_markers 10 --phylophlan_mode accurate`. Every other filter is StrainPhlAn 4.2.6's own default. For StrainPhlAn's own defaults, pass `--strainphlan.phylophlan_mode fast --strainphlan.sample_with_n_markers 20 --strainphlan.mutation_rates false`.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--strainphlan.database_dir` | path | `${databases_dir}/metaphlan_4.2.6` | Folder with `<index>.pkl` and the six `<index>.*.bt2l` files (install with `submit/download_metaphlan_db.sh`) |
| `--strainphlan.index` | string | `"mpa_vJan26_CHOCOPhlAnSGB_202605"` | Database name. `latest` is refused, so the profile, SAMs and trees always share one index |
| `--strainphlan.expected_metaphlan_version` | string | `"4.2.6"` | Conda package version the `mpa426` env must hold. MetaPhlAn 4.2.6 itself reports 4.2.5. `""` skips the check |
| `--strainphlan.clades` | string | `"auto"` | `auto` builds a tree for every SGB reconstructable in ≥ 4 samples. Or comma-separated `t__` IDs, e.g. `"t__SGB4933,t__SGB1877"`. Species names are refused |
| `--strainphlan.clade_list` | path | – | File with one `t__` ID per line (`#` comments allowed), instead of `clades` |
| `--strainphlan.min_clade_samples` | int | `4` | Minimum samples for a tree (StrainPhlAn's own minimum is 4) |
| `--strainphlan.max_clades` | int | `0` | Keep the N selected SGBs found in the most samples; `0` = all |
| `--strainphlan.reference_sheet` | path | – | TSV with header `clade, genome[, name]`: isolates or your MAGs to place in the trees. See [Usage](USAGE.md#strainphlan--strain-level-phylogenies) |
| `--strainphlan.keep_alignments` | bool | `true` | Publish each sample's MetaPhlAn SAM under `metaphlan/metaphlan/`. They are the input to `sample2markers.py`; without them, redoing the marker step means re-mapping every sample. `false` leaves them in `work/` only |
| `--strainphlan.s2m_breadth_threshold` | int | `80` | sample2markers `-b`: % of a marker that must be covered |
| `--strainphlan.s2m_min_reads_aligning` | int | `""` (8) | sample2markers `--min_reads_aligning`; empty = StrainPhlAn's Bowtie2 default |
| `--strainphlan.s2m_min_mapping_quality` | int | `""` (10) | sample2markers `--min_mapping_quality`; empty = StrainPhlAn's Bowtie2 default |
| `--strainphlan.s2m_min_base_quality` | int | `30` | sample2markers `--min_base_quality` |
| `--strainphlan.s2m_extra_args` | string | `""` | Appended to `sample2markers.py` |
| `--strainphlan.breadth_thres` | int | `80` | strainphlan `--breadth_thres` |
| `--strainphlan.sample_with_n_markers` | int | `10` | strainphlan `--sample_with_n_markers` (primary sample, absolute). StrainPhlAn's default is 20; 10 is the published configuration. It combines with `sample_with_n_markers_perc` (the larger wins), so it only matters for SGBs with fewer than 80 detected markers |
| `--strainphlan.sample_with_n_markers_perc` | float | `25` | strainphlan `--sample_with_n_markers_perc` (primary sample, %) |
| `--strainphlan.marker_in_n_samples_perc` | float | `50` | strainphlan `--marker_in_n_samples_perc` |
| `--strainphlan.sample_with_n_markers_after_filt` | int | `20` | strainphlan `--sample_with_n_markers_after_filt` |
| `--strainphlan.sample_with_n_markers_after_filt_perc` | float | `25` | strainphlan `--sample_with_n_markers_after_filt_perc` |
| `--strainphlan.polymorphism_perc` | int | `""` | strainphlan `--polymorphism_perc`; empty = no limit |
| `--strainphlan.trim_sequences` | int | `50` | strainphlan `--trim_sequences` |
| `--strainphlan.phylophlan_mode` | string | `"accurate"` | `accurate` (published configuration) or `fast` (StrainPhlAn's default). In StrainPhlAn 4.2.6 both drop only fully invariant alignment columns and both build the tree with RAxML; `fast` also drops columns that ≥ 80% of the tree's samples and references do not cover |
| `--strainphlan.mutation_rates` | bool | `true` | strainphlan `--mutation_rates`: pairwise SNV rates for each marker (`<clade>.mutation`, `<clade>_mutation_rates/`) |
| `--strainphlan.treeshrink` | bool | `false` | TreeShrink outlier calls in `<clade>/treeshrink/`, run with StrainPhlAn's own TreeShrink call after the tree is written, so a TreeShrink failure keeps the tree (noted in `status.tsv`). Off by default: no published StrainPhlAn study found using it |
| `--strainphlan.extra_args` | string | `""` | Appended to `strainphlan`; may not set inputs, outputs, the database or the clade |
| `--strainphlan.transmission_metadata` | path | – | TSV `sampleID, subjectID, relation, timepoint` (header line); runs `strain_transmission.py` per tree |
| `--strainphlan.transmission_threshold` | float | `0.03` | Percentile of between-group distances used as the strain-sharing cutoff |

The `breadth_thres` through `polymorphism_perc` filters are applied both to `--print_clades_only` and to every tree. Every SGB that is listed can therefore get a tree.

## A note on nested parameters

Options like `--humann.memory_use` are nested inside a parameter map. Nextflow replaces the whole map with the keys you pass, on the command line as well as in a `-c` config file. For `--woltka.*`, `--metaphlan.*` and `--humann.*`, any key you leave out is then unset. The submission scripts pass the keys each method needs, so keep them when you edit the command. `--strainphlan.*` keys are merged with their defaults by the pipeline, so you can pass only the ones you change.

Defining the same map inside a `-c` config file behaves the same way, and a key you leave out can make the run fail in a confusing way. If you need to override several values, pass them individually on the command line:

```bash
--humann.nucleotide_db /path/to/chocophlan \
--humann.protein_db /path/to/uniref \
--humann.metaphlan_index mpa_vOct22_CHOCOPhlAnSGB_202403
```

## Nextflow options

These belong to Nextflow itself and take a single dash.

| Option | Description |
|---|---|
| `-resume` | Reuse completed work from a previous run. Always passed by the submission script |
| `-c <file>` | Load a config file. Combine with `-c conf/conda.config -c conf/tscc.config` on TSCC |
| `-log <file>` | Where to write the Nextflow log |
| `-stub-run` | Run the workflow structure without executing any tools. Used by `make test` |
