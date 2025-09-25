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
