# Parameters

Complete reference for every pipeline option. Most people never need this page — copy the [script for your method](USAGE.md#choosing-a-script) and the flags you can change are already written out in it.

Parameters belonging to a method you are not running are ignored. Passing `--metaphlan.add_viruses` during a `woltka` run has no effect and produces no warning, so check for typos here if an option does not seem to apply.

## Core

Required for every run.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--analysis_method` | string | *required* | `woltka`, `woltka_functional`, `metaphlan`, `humann`, or `host_depletion` |
| `--fastq_dir` | path | *required* | Folder of paired reads named `Sample_R1.fastq.gz` / `Sample_R2.fastq.gz` |
| `--outdir` | path | `${projectDir}/results` | Where results are written. Always set this to a writable scratch path. `--output_dir` is an accepted alias |
| `--filter_script` | path | *required* | Host removal script from `nextflow_scripts/common/`. See [Host filter scripts](#host-filter-scripts) |
| `--databases_dir` | path | `/tscc/projects/ps-gilbertlab/databases` | Root directory holding the reference databases |

## Execution

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--CPUS_PER_TASK` | int | `32` | CPUs requested per analysis task |
| `--TOTAL_CPUS` | int | `256` | Total CPU budget. Divided by `CPUS_PER_TASK`, this caps how many samples run at once |
| `--cleanup_intermediate` | bool | `true` | Delete intermediate SAM/BAM files, temporary FASTQs, bowtie2 indexes, and HUMAnN temp folders as soon as they are no longer needed. Final results, logs, and summaries are always kept. Turn off only when debugging |
| `--scripts_dir` | path | auto-detected | Location of the helper scripts. Detected from the pipeline location; override only for unusual layouts |
| `--help` | flag | `false` | Print available options and exit |
| `--validate_params` | flag | `false` | Print every resolved setting and exit without running |

## Host filter scripts

Pass the full path to one of these as `--filter_script`. The `-filter.sh` scripts run fastp quality trimming before host removal; the `-hostonly.sh` scripts skip it and are required for `host_depletion`, because SRA expects untrimmed reads.

| Host | Standard analysis | `host_depletion` |
|---|---|---|
| Human (GRCh38 + T2T-Y + PhiX) | `common/grch38-t2ty-phix-filter.sh` | `common/grch38-t2ty-phix-hostonly.sh` |
| Mouse (GRCm39 + PhiX) | `common/GRCm39-phix-filter.sh` | `common/GRCm39-phix-hostonly.sh` |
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

Applies to `metaphlan`, and partially to `humann`, which runs MetaPhlAn internally.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--metaphlan.metaphlan_version` | string | `"4.1"` | `"4.1"` uses the `mpa` environment; `"4.2"` uses `mpa42` and is required for the vJan25 database. Do not set to `"4.2"` when running `humann` |
| `--metaphlan.index` | string | `"latest"` | Database index name, for example `mpa_vJan25_CHOCOPhlAnSGB_202503`. `"latest"` uses whichever index is installed |
| `--metaphlan.database_dir` | path | `${databases_dir}/dbmetaphlan_nextflow` | Bowtie2 marker database root |
| `--metaphlan.add_viruses` | bool | `false` | Include viruses. MetaPhlAn 4.1 only; silently ignored on 4.2, where the flag was removed |
| `--metaphlan.unclassified_estimation` | bool | `true` | Report the fraction of the sample that could not be assigned. Opt-in on 4.1; on by default on 4.2, where setting `false` actively disables it |
| `--metaphlan.use_gtdb_taxonomy` | bool | `false` | Write an additional merged profile using GTDB names alongside the SGB one |
| `--metaphlan.keep_alignments` | bool | `false` | Keep bowtie2 and SAM outputs. Required for StrainPhlAn, and they cannot be recovered later without rerunning |

## HUMAnN

Applies to `humann` only.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--humann.humann_version` | string | `"4"` | `"4"` uses the `humann` environment; `"3"` uses `humann3` (HUMAnN 3.9). Must be paired with a matching `metaphlan_index` |
| `--humann.metaphlan_index` | string | `"mpa_vOct22_CHOCOPhlAnSGB_202403"` | Must match the ChocoPhlAn database of your HUMAnN version: vOct22 for HUMAnN 4, `mpa_vJun23_CHOCOPhlAnSGB_202307` for HUMAnN 3.9. vJan25 is not supported by either |
| `--humann.count_normalization` | string | `"Adjusted CPMs"` | How abundances are scaled. See [Normalization](#normalization) |
| `--humann.memory_use` | string | `"maximum"` | `maximum` favours speed, `minimum` favours a smaller memory footprint |
| `--humann.merge_metaphlan_profiles` | bool | `true` | Also merge the MetaPhlAn profiles produced during the HUMAnN run |
| `--humann.nucleotide_db` | path | `${databases_dir}/dbhumann4_nextflow/chocophlan` | ChocoPhlAn pangenome database |
| `--humann.protein_db` | path | `${databases_dir}/dbhumann4_nextflow/uniref` | UniRef protein database |
| `--humann.utility_mapping_db` | path | `${databases_dir}/dbhumann4_nextflow/utility_mapping` | Utility mapping database. Unused by HUMAnN 3.9 |

### Normalization

| Value | HUMAnN 4 | HUMAnN 3.9 |
|---|---|---|
| `"Adjusted CPMs"` | Copies per million, corrected for gene length and sequencing depth. Comparable across samples | Post-hoc `humann_renorm_table --units cpm`, equivalent in practice |
| `"Adjusted RPKs"` | Reads per kilobase with a genome-coverage correction | Not available; output is left as native RPKs |
| `"RPKs"` | Reads per kilobase. Length-corrected but not depth-corrected | Native output, left unchanged |
| `"Counts"` | Raw read counts | HUMAnN 3.9 cannot produce true counts; behaves the same as `"RPKs"` and is accepted only so the parameter stays compatible across versions |

Use Adjusted CPMs unless you plan to normalize yourself downstream, in which case use RPKs or Counts.

## A note on nested parameters

Options like `--humann.memory_use` are nested inside a parameter map. Setting one key on the command line works exactly as you would expect, and this is what the submission script does.

Defining the same map inside a `-c` config file behaves differently: the whole map is replaced rather than merged, so any key you leave out becomes null and the run fails in a confusing way. If you need to override several values, pass them individually on the command line:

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
