Usage

Quick start (TSCC)
```bash
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
```

Helpful commands
```bash
# Full flag list below; inline help also available
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf --help

# Validate and print current params (no execution)
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf --validate_params
```

Notes
- Gilbert Lab install path for this repository: `/tscc/projects/ps-gilbertlab/nf-metagenomics`. External users should replace this with the absolute path to their own clone on their system/cluster.
- Use absolute paths for the pipeline, configs, and `--filter_script` when running from a separate project directory.
- Set `--filter_script` to match your host: `grch38-t2ty-phix-filter.sh` (human), `GRCm39-phix-filter.sh` (mouse), or `phix-filter.sh`.
- Use `-c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config` to activate lab conda envs (`nf-woltka`, `mpa`, `humann`) and `-c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config` for SLURM on TSCC.
- Only parameters relevant to the chosen `--analysis_method` are applied.
- Ensure `--outdir` points to a writable path (e.g., `/tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results`).

For non-TSCC users
```bash
# Replace /path/to/your/clone with the absolute path to your repo clone
nextflow run /path/to/your/clone/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka \
  --fastq_dir /path/to/your/project/FASTQ \
  --outdir /path/to/your/project/results \
  --filter_script /path/to/your/clone/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  -c /path/to/your/clone/conf/conda.config \
  -c /path/to/your/cluster/config.conf -resume
```
Notes for non-TSCC
- Ensure databases are accessible and update `--databases_dir` accordingly.
- If your cluster uses SLURM/SGE/etc., provide your own profile or config via `-c`.
- Conda environment names are `nf-woltka`, `mpa`, and `humann` by default; adjust if your envs differ.

Parameters reference (complete)

Common
| Flag | Type | Default | Allowed values | Used by | Description |
|---|---|---|---|---|---|
| --analysis_method | string | (required) | woltka, woltka_functional, metaphlan, humann | all | Select analysis workflow. |
| --fastq_dir | path | "/path/to/FASTQ" | | all | Directory with paired FASTQs named Sample_R1.fastq.gz and Sample_R2.fastq.gz. |
| --outdir | path | "${launchDir}/results" | | all | Output directory. Alias of `--output_dir`. |
| --output_dir | path | mirrors `--outdir` | | all | Same as `--outdir`. |
| --filter_script | path | nextflow_scripts/common/specify_filter_script.sh | | host_filter | Host filtering script (human/mouse/phiX). |
| --databases_dir | path | "/tscc/projects/ps-gilbertlab/databases" | | all | Root databases directory. |
| --coverage_thresholds | string | "0,1,5,10,15,20" | CSV of ints | woltka | BIOM coverage thresholds for Woltka. |
| --cleanup_intermediate | bool | true | true,false | all | Remove intermediates to save disk space. |
| --CPUS_PER_TASK | int | 32 | >0 | all | Threads allocated per task. |
| --TOTAL_CPUS | int | 256 | >0 | all | Total CPU budget; sets concurrency. |
| --help | bool | false | true,false | UX | Prints brief usage and exits. |
| --validate_params | bool | false | true,false | UX | Prints resolved params and exits. |

Woltka (taxonomic)
| Flag | Type | Default | Allowed values | Used by | Description |
|---|---|---|---|---|---|
| --woltka.database_dir | path | "${databases_dir}/dbwoltka_nextflow" | | woltka | Woltka database root. |

Woltka + Functional (Method I, MetaCyc)
| Flag | Type | Default | Allowed values | Used by | Description |
|---|---|---|---|---|---|
| --woltka.functional.enabled | bool | false | true,false | woltka_functional | Auto-enabled by method; usually no need to set. |
| --woltka.functional.coords_file | path | "${databases_dir}/wol2_functional/.../proteins/coords.txt.xz" | | woltka_functional | Coordinates file for functional mapping. |
| --woltka.functional.ranks | string or list | ["metacyc"] | e.g., "metacyc" | woltka_functional | Functional hierarchy to generate. |
| --woltka.functional.database_base | path | "${databases_dir}/wol2_functional/.../function" | | woltka_functional | Functional DB base directory. |
| --woltka.functional.stratification_enabled | bool | false | true,false | woltka_functional | Enable Method I stratification. |
| --woltka.functional.stratification_rank | string | "free" | none, free, species, genus, family | woltka_functional | Taxonomic rank when stratification is enabled. |

MetaPhlAn
| Flag | Type | Default | Allowed values | Used by | Description |
|---|---|---|---|---|---|
| --metaphlan.database_dir | path | "${databases_dir}/dbmetaphlan_nextflow" | | metaphlan, humann | MetaPhlAn Bowtie2 DB root. |
| --metaphlan.index | string | "latest" | e.g., mpa_vOct22_CHOCOPhlAnSGB_202403 | metaphlan | MetaPhlAn index name. |
| --metaphlan.add_viruses | bool | false | true,false | metaphlan, humann | Include viral profiling. |
| --metaphlan.unclassified_estimation | bool | true | true,false | metaphlan, humann | Estimate unclassified fraction. |
| --metaphlan.use_gtdb_taxonomy | bool | false | true,false | metaphlan (merge) | Convert merged SGB profiles to GTDB taxonomy. |
| --metaphlan.keep_alignments | bool | false | true,false | metaphlan, humann | Preserve MetaPhlAn bowtie2/SAM outputs (needed for StrainPhlAn). |

HUMAnN
| Flag | Type | Default | Allowed values | Used by | Description |
|---|---|---|---|---|---|
| --humann.nucleotide_db | path | "${databases_dir}/dbhumann4_nextflow/chocophlan" | | humann | ChocoPhlAn nucleotide DB. |
| --humann.protein_db | path | "${databases_dir}/dbhumann4_nextflow/uniref" | | humann | UniRef protein DB. |
| --humann.utility_mapping_db | path | "${databases_dir}/dbhumann4_nextflow/utility_mapping" | | humann | HUMAnN utility mapping DB. |
| --humann.metaphlan_index | string | "mpa_vOct22_CHOCOPhlAnSGB_202403" | valid MetaPhlAn index | humann | MetaPhlAn 4 index used within HUMAnN and for merging. |
| --humann.count_normalization | string | "Adjusted CPMs" | "Adjusted CPMs","Adjusted RPKs","RPKs","Counts" | humann | Output normalization mode. |
| --humann.memory_use | string | "maximum" | minimum, maximum | humann | HUMAnN memory profile. |
| --humann.merge_metaphlan_profiles | bool | true | true,false | humann | Merge MetaPhlAn profiles from HUMAnN. |

Configuration semantics (important)
- Overriding map params in a config replaces the whole map. If you define `params.humann` in a `-c` file, include all required keys; otherwise, omitted keys become null. Safer alternative: pass only the needed keys on the CLI:
```bash
--humann.nucleotide_db /tscc/projects/ps-gilbertlab/databases/dbhumann4_nextflow/chocophlan \
--humann.protein_db /tscc/projects/ps-gilbertlab/databases/dbhumann4_nextflow/uniref \
--humann.utility_mapping_db /tscc/projects/ps-gilbertlab/databases/dbhumann4_nextflow/utility_mapping \
--humann.metaphlan_index mpa_vOct22_CHOCOPhlAnSGB_202403
```

Examples (by method)

Woltka (taxonomic)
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

Woltka + Functional (stratified by species)
```bash
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method woltka_functional \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --woltka.functional.stratification_enabled true \
  --woltka.functional.stratification_rank species \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
```

MetaPhlAn (with viruses + GTDB)
```bash
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method metaphlan \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --metaphlan.add_viruses true --metaphlan.use_gtdb_taxonomy true \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
```

HUMAnN (adjusted CPMs, merge MetaPhlAn profiles)
```bash
nextflow run /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/metagenomics_pipeline.nf \
  --analysis_method humann \
  --fastq_dir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/FASTQ \
  --outdir /tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results \
  --filter_script /tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/grch38-t2ty-phix-filter.sh \
  --databases_dir /tscc/projects/ps-gilbertlab/databases \
  --humann.count_normalization "Adjusted CPMs" --humann.memory_use maximum \
  --humann.merge_metaphlan_profiles true \
  --metaphlan.keep_alignments true \
  --CPUS_PER_TASK 32 --TOTAL_CPUS 256 --cleanup_intermediate true \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/conda.config \
  -c /tscc/projects/ps-gilbertlab/nf-metagenomics/conf/tscc.config -resume
```

Troubleshooting
- If you see an error resembling `ERROR ~ /abs`, it usually means `--outdir` points to a non-existent or non-writable location. Choose a writable scratch path like `/tscc/lustre/ddn/scratch/YOUR_USERNAME/PROJECT/results`.
- When running from a separate project directory, ensure `--filter_script` uses the absolute path to the repository’s script under `/tscc/projects/ps-gilbertlab/nf-metagenomics/nextflow_scripts/common/`.
- Use `--validate_params` to print every resolved parameter and catch typos before launch.
- Set `--metaphlan.database_dir` if your MetaPhlAn Bowtie2 database is not under `${databases_dir}/dbmetaphlan_nextflow`. Use `--metaphlan.keep_alignments true` to retain the bowtie2/SAM outputs required by downstream tools such as StrainPhlAn.
