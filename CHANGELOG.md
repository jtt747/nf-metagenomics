# Changelog

## v1.3.3
- Added nextflow.config with profiles (local, conda, docker, singularity, test)
- Implemented --outdir alias and help/validate flags
- Added stub-run support to all processes for CI
- Introduced labels and centralized resource settings
- Emitted trace/timeline/report/DAG under results/pipeline_info
- Added CI GitHub Actions, Makefile, schema, and basic docs


## v1.3.4
- Renamed primary conda environment from `woltka` to `nf-woltka` to avoid
  conflicts with existing user environments.
- Updated all hardcoded activations and conda runs to use `nf-woltka`:
  - `conf/conda.config`
  - `nextflow_scripts/metagenomics_pipeline.nf`
  - `nextflow_scripts/woltka/*.sh`
  - `nextflow_scripts/common/*filter*.sh`
  - `README.md` documentation and verification steps
- `envs/woltka.yml` now defines `name: nf-woltka` (filename unchanged).
- Bumped pipeline version strings to v1.3.4 in code and docs.
 - Overhauled `docs/USAGE.md`:
   - Added a complete Parameters Reference (common + method-specific) with defaults and valid values.
   - Simplified TSCC-ready examples and linked them to relevant sections.
   - Added configuration semantics note for map params (e.g., HUMAnN) to prevent nulls when overriding.
   - Consolidated troubleshooting with direct references to flags and profiles.
   - Updated all example and helper paths to the Gilbert Lab project install at `/tscc/projects/ps-gilbertlab/nf-metagenomics` and added guidance for external users to substitute their own clone paths.
   - Added a concise "For non-TSCC users" section with a minimal template command and notes.

### 2025-08-29 README refresh and docs cleanup
- README updates:
  - Fixed title/version and TOC anchor.
  - Standardized MetaPhlAn casing; corrected env paths to `envs/mpa.yml` and `envs/humann.yml`.
  - Added "Profiles and configs" section describing `conf/` usage and linked to `docs/USAGE.md`.
  - Replaced outdated TSCC installation structure with current repo layout; simplified interactive setup to config-based usage.
  - Added "Continuous Integration" and "Citation" sections referencing `.github/workflows/ci.yml` and `CITATION.cff`.
- Removed `docs/VALIDATION.md` (content redundant with README/USAGE; not referenced elsewhere).

### 2025-08-29 Warning cleanup (no behavior change)
- Pipeline: eliminated CLI-run warnings in `nextflow_scripts/metagenomics_pipeline.nf`:
  - Guarded `params.scripts_dir` initialization with `containsKey` to avoid "undefined parameter" warning.
  - Removed duplicate `params.output_dir = params.outdir` assignment to avoid "defined multiple times" warning.

### 2025-08-29 Logging clarity (no behavior change)
- Config: added `params.label_cpus` map in `conf/tscc.config` to document per-label CPU allocations.
- Pipeline: logging now prints concurrency cap and label CPU map when available, instead of implying a uniform CPUs-per-task.

### 2025-08-30 Woltka BIOM concat improvements
- Standardized Woltka BIOM filenames to `combined-coverage-<threshold>.biom` (was `combined-none.coverage-<threshold>.biom`).
- Refactored `nextflow_scripts/woltka/concat.py`:
  - Import and use `biom_open` for writing BIOM HDF5 files.
  - Simplified threshold parsing and removed unused variables.
  - Minor indentation fixes and logging polish.

### 2025-09-03 README usage alignment with docs/USAGE.md
- Updated `README.md` to treat `docs/USAGE.md` as the canonical run guide.
- Replaced interactive/wizard and manual config snippets with TSCC quick start from `docs/USAGE.md`.
- Added "Helpful commands" (inline `--help` and `--validate_params`).
- Added "Notes" on absolute paths, host filter scripts, TSCC/conda configs, and `--outdir` permissions.
- Added non-TSCC example command and notes.
- Simplified the "Usage" section to point to `docs/USAGE.md` and clarified use of `-resume`.

### 2026-08-23 Documentation restructure and submission scripts
- Replaced the single `submit_pipeline.sh` with one ready-to-run script per method in `nextflow_scripts/submit/` (`submit_woltka.sh`, `submit_woltka_functional.sh`, `submit_metaphlan.sh`, `submit_humann.sh`, `submit_host_depletion.sh`). Each is a short sbatch file with a fully written-out `nextflow run` and that method's flags visible — the same pattern as a QIIME2 tutorial command.
- Split documentation so each fact lives in exactly one place: `README.md` is now a short landing page with a method selection table, and detail moved to `docs/INSTALL.md`, `docs/USAGE.md`, `docs/PARAMETERS.md`, `docs/OUTPUTS.md`, and `docs/TROUBLESHOOTING.md`.
- Corrected documentation drift: `host_depletion`, `metaphlan.metaphlan_version`, `humann.humann_version`, the `*-hostonly.sh` filter scripts, and the `mpa42`/`humann3` environments were missing from the parameter reference.
- Fixed `--help` output, which advertised `-profile local,conda|docker|test` even though the profiles block was removed from `nextflow.config`. It now documents the `-c` config files that actually exist.
- Fixed `Makefile`: recipe lines were indented with spaces instead of tabs and referenced the same nonexistent profiles, so `make test` and `make run-conda` could not run. `make demo` now creates empty gzip files portably.
- `envs/humann.yml` declares `name: humann` instead of `humann-test`, removing the manual rename step.
- `nextflow_schema.json` includes `host_depletion` in the `analysis_method` enum and requires `filter_script`.
- Added `--analysis_method qc_host_filter` and `submit_qc_host_filter.sh`: runs fastp quality trimming and host removal, then stops, keeping the filtered FASTQs for use in other tools. It always keeps filtered reads, and stops with an error if given a `*-hostonly.sh` script.
- Added `--max_concurrent_samples` to cap disk-heavy per-sample work in every process stage and `--keep_filtered_fastq` to discard published filtered reads after successful downstream analysis. The HUMAnN submit script defaults to four concurrent samples and does not retain filtered FASTQs.

### 2026-10-06 Cow host filter scripts
- Added `nextflow_scripts/common/cow-taurus-indicus-filter.sh` and `cow-taurus-indicus-hostonly.sh`: three-pass host removal for bovine samples (Bos taurus, then Bos indicus, then T2T-Y + PhiX), following the same fastp + minimap2 + samtools formatting as the existing `grch38-t2ty-phix-*` scripts. Expects `${DATABASES_DIR}/cow/taurus-db.mmi` and `${DATABASES_DIR}/cow/indicus-db.mmi` in addition to the existing `human/t2ty-phix-db-may2024.mmi` index.
- Documented the new `cow` host option everywhere the existing host filter scripts were listed: `README.md`, `docs/PARAMETERS.md`, `docs/USAGE.md`, `docs/INSTALL.md`, `docs/tutorial.html` (table, host dropdown, config generator, and generated sbatch comments), the `--filter_script` selection comment in `metagenomics_pipeline.nf`, and the comment headers in every `nextflow_scripts/submit/*.sh` script.

### 2026-11-05 MetaPhlAn stat_q
- Added `--metaphlan.stat_q` (default `0.2`, range 0 to 1 inclusive) for the robust-average quantile of marker abundances. Leaving it unset preserves current profiles.
- Passed through for `metaphlan` (MetaPhlAn 4.1 and 4.2) and for the MetaPhlAn step inside `humann` (HUMAnN 3.9 and HUMAnN 4). Values outside 0–1, or non-numeric values, stop the run before samples start. Ignored by `woltka`, `woltka_functional`, `qc_host_filter`, and `host_depletion`.
- Documented in `docs/PARAMETERS.md`, `docs/USAGE.md`, and `docs/tutorial.html`, and included in `submit_metaphlan.sh` and `submit_humann.sh`.

### 2026-11-23 StrainPhlAn analysis method
- Added `--analysis_method strainphlan` and `submit_strainphlan.sh`. After the shared fastp and host removal, it runs MetaPhlAn 4.2.6 on the ChocoPhlAn-SGB vJan26 database (`mpa_vJan26_CHOCOPhlAnSGB_202605`) with `-s`. StrainPhlAn (bundled with 4.2.6) then builds consensus markers per sample (`sample2markers.py`), lists the reconstructable SGBs (`--print_clades_only`), and builds one RAxML strain tree per selected SGB, with pairwise normalised phylogenetic distances. Optional: reference genomes or MAGs placed in the trees (`--strainphlan.reference_sheet`), and `strain_transmission.py` strain-sharing calls (`--strainphlan.transmission_metadata`).
- A pre-flight step (`STRAINPHLAN_CHECK_DATABASE`) runs alongside filtering, and MetaPhlAn waits for it. It checks the database files, that the env holds the MetaPhlAn 4.2.6 conda package (4.2.6 reports itself as 4.2.5), the requested SGB IDs and the reference sheet. `--strainphlan.index latest` and species names are refused. Each SAM header and consensus-marker file is checked against the pinned index.
- `--strainphlan.*` keys are merged with their defaults, so a command line that sets one key keeps the rest. Settings are referenced individually, so `-resume` after changing clades reuses mapping and marker reconstruction and reruns only selection and trees. A clade whose tree cannot be built is recorded in `strainphlan/strainphlan_summary.tsv` and does not stop the run.
- New `mpa426` env (`envs/mpa426.yml`: MetaPhlAn 4.2.6, PhyloPhlAn 3.2.1, RAxML, MAFFT, BLAST+) and `submit/download_metaphlan_db.sh` for the vJan26 database (`databases/metaphlan_4.2.6`). `metaphlan-profiling.sh` also accepts `--metaphlan.metaphlan_version 4.2.6` for plain vJan26 profiling.
- `conf/conda.config`: the `metaphlan` label no longer fails when no `mpa` env exists. `metaphlan-profiling.sh` activates the env for the chosen version itself, so `mpa42`- or `mpa426`-only setups now work.
- `conf/tscc.config`: `strainphlan`, `strainphlan_db` and `strainphlan_s2m` labels. They start at 32–48 GB and retry once with double memory when killed.
- `docs/PARAMETERS.md`: corrected the nested-parameter note. Nextflow replaces a whole map such as `params.metaphlan` with the keys given on the command line, not only in `-c` files.
- Tests: `tests/strainphlan/` holds 23 unit tests (`make test-strainphlan-python`) and a real-tool integration test (`make test-strainphlan`, 50 checks). The integration test runs fastp/PhiX removal, MetaPhlAn 4.2.6 and StrainPhlAn on a synthetic database with known strains, `-resume` behaviour and four pre-flight failures. `make test MODE=strainphlan` stub-runs the workflow.

### 2026-11-23 StrainPhlAn: published strain-sharing configuration by default
- `strainphlan` trees now default to the published StrainPhlAn 4 strain-sharing settings, `--sample_with_n_markers 10 --phylophlan_mode accurate --mutation_rates` (Valles-Colomer et al. 2023, *Nature* 614:125, StrainPhlAn 4.0; Lu et al. 2026, *Nat Commun* 17:3255, StrainPhlAn 4.1.4, which has the same filtering code as 4.2.6). Previously StrainPhlAn's own defaults (`fast`, 20, no mutation rates); pass those three keys to get them back.
- New `--strainphlan.keep_alignments` (default `true`): each sample's MetaPhlAn SAM is published under `metaphlan/metaphlan/`, so the marker step can be redone without re-mapping. Before, a `strainphlan` run kept them only in `work/` unless `--metaphlan.keep_alignments true` was passed.
- `--strainphlan.treeshrink` now runs StrainPhlAn's own TreeShrink call after the tree is written (`nextflow_scripts/strainphlan/treeshrink_step.py`). Inside `strainphlan --treeshrink`, a TreeShrink failure ended StrainPhlAn with an error after the tree was built, and the pipeline then reported the clade as failed. Now the tree is kept and `status.tsv` notes the failure. Still off by default.
- `conf/tscc.config`: a tree job killed at 24 h is retried with 48 h.
- `mutation_rates`, `treeshrink` and `keep_alignments` must be `true` or `false`. The run log prints the tree settings.
- Tests: 25 unit tests; the integration test also checks accurate mode, `sample_with_n_markers 10`, mutation-rate outputs, published SAMs, and a `-resume` run with TreeShrink on.
