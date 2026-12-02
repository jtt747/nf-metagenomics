# Installation

**TSCC users:** the pipeline and its databases are already installed at `/tscc/projects/ps-gilbertlab/nf-metagenomics` and `/tscc/projects/ps-gilbertlab/databases`. You still need Java 17, Nextflow, and the conda environments in your own account. Work through the sections below in order — Conda, then [Java 17](#java-17-for-nextflow), then [Nextflow](#nextflow), then [Analysis environments](#analysis-environments) — and skip the rest.

## Conda

Skip this if `conda --version` already works.

```bash
mkdir -p ~/miniconda3
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O ~/miniconda3/miniconda.sh
bash ~/miniconda3/miniconda.sh -b -u -p ~/miniconda3
rm ~/miniconda3/miniconda.sh
~/miniconda3/bin/conda init bash
source ~/.bashrc
```

## Java 17 for Nextflow

This step is required. TSCC's system Java is 8 (`/usr/bin/java`), and Nextflow will not start on it. Every account needs its own Java 17 install — do this before installing Nextflow.

Create a conda environment that exists only to give Nextflow Java 17, then point Nextflow at it and pin the Nextflow version:

```bash
conda create -n nxf17 -y -c conda-forge openjdk=17
echo 'export NXF_JAVA_HOME=$HOME/miniconda3/envs/nxf17' >> ~/.bashrc
echo 'export NXF_VER=24.10.5' >> ~/.bashrc
source ~/.bashrc
```

`NXF_JAVA_HOME` is what Nextflow uses. `java -version` will still show Java 8; that is expected. Confirm Java 17 is in place before continuing:

```bash
$NXF_JAVA_HOME/bin/java -version   # should say 17
```

## Nextflow

```bash
curl -s https://get.nextflow.io | bash
mkdir -p ~/bin && mv nextflow ~/bin/
echo 'export PATH=$PATH:~/bin' >> ~/.bashrc
source ~/.bashrc
```

Confirm Nextflow starts and is using the pinned release:

```bash
nextflow -version                  # should say 24.10.5
```

## Analysis environments

The pipeline activates pre-built conda environments by name; it does not build them on the fly. You only need the ones your analysis method uses.

| Method you plan to run | Environments needed |
|---|---|
| `woltka`, `woltka_functional`, `qc_host_filter`, `host_depletion` | `nf-woltka` |
| `metaphlan` (version 4.1) | `nf-woltka`, `mpa` |
| `metaphlan` (version 4.2) | `nf-woltka`, `mpa42` |
| `humann` (version 4) | `nf-woltka`, `humann` |
| `humann` (version 3.9) | `nf-woltka`, `humann3` |
| `strainphlan` (and `metaphlan` version 4.2.6) | `nf-woltka`, `mpa426` |

`nf-woltka` is always required, because it provides the quality filtering and host removal steps that every method shares.

```bash
cd /tscc/projects/ps-gilbertlab/nf-metagenomics   # or your own clone

conda env create -f envs/woltka.yml     # nf-woltka
conda env create -f envs/mpa.yml        # mpa      -- MetaPhlAn 4.1
conda env create -f envs/mpa42.yml      # mpa42    -- MetaPhlAn 4.2
conda env create -f envs/humann.yml     # humann   -- HUMAnN 4
conda env create -f envs/humann3.yml    # humann3  -- HUMAnN 3.9
conda env create -f envs/mpa426.yml     # mpa426   -- MetaPhlAn 4.2.6 + StrainPhlAn
```

What each one contains:

| Environment | Key software |
|---|---|
| `nf-woltka` | Python 3.9, fastp 0.22, minimap2 2.22, samtools 1.15, woltka 0.1.6, biom-format 2.1.15 |
| `mpa` | Python 3.8, MetaPhlAn 4.1.1, bowtie2 2.5.4, diamond 2.1.11 |
| `mpa42` | Python 3.10, MetaPhlAn 4.2.4, bowtie2 2.5.4, minimap2, diamond 2.1.11 |
| `humann` | Python 3.10, HUMAnN 4.0.0a1, MetaPhlAn 4.1.1, bowtie2 2.5.4, diamond 2.1.11 |
| `humann3` | Python 3.10, HUMAnN 3.9, MetaPhlAn 4.1.1, bowtie2 2.5.4, diamond 2.1.11 |
| `mpa426` | Python 3.11, MetaPhlAn 4.2.6 with StrainPhlAn, PhyloPhlAn 3.2.1, bowtie2 2.5.4, samtools 1.25, RAxML 8.2.13, MAFFT 7.526, BLAST+ 2.17.0 |

Verify whichever you created:

```bash
conda activate nf-woltka && fastp --version && minimap2 --version && woltka --version
conda activate mpa       && metaphlan --version
conda activate humann    && humann --version
conda activate mpa426    && conda list metaphlan   # 4.2.6 (metaphlan --version prints 4.2.5; that is expected)
```

## Reference databases

On TSCC these are shared and already in place under `/tscc/projects/ps-gilbertlab/databases`:

| Directory | Used by |
|---|---|
| `dbwoltka_nextflow` | `woltka`, `woltka_functional` |
| `wol2_functional` | `woltka_functional` |
| `dbmetaphlan_nextflow` | `metaphlan` (version 4.1), `humann` (MetaPhlAn marker indexes) |
| `metaphlan_4.2.4` | `metaphlan` version 4.2 with the vJan25 index — only used if you pass `--metaphlan.database_dir` |
| `dbhumann4_nextflow` | HUMAnN 4 ChocoPhlAn, UniRef, and utility mapping (the pipeline default) |
| `humann3.9` | HUMAnN 3.9 ChocoPhlAn, UniRef, and utility mapping — only used if you pass `--humann.nucleotide_db` / `--humann.protein_db` |
| `metaphlan_4.2.6` | `strainphlan` (default `--strainphlan.database_dir`), and `metaphlan` version 4.2.6: the vJan26 index `mpa_vJan26_CHOCOPhlAnSGB_202605` |
| host genomes (GRCh38-T2T, GRCm39, Bos taurus/indicus, PhiX) | every method |

`metaphlan_4.2.6` is new. Install it once (about 50 GB download, 60 GB on disk) with MetaPhlAn's own installer, which checks the MD5s:

```bash
sbatch nextflow_scripts/submit/download_metaphlan_db.sh /tscc/projects/ps-gilbertlab/databases/metaphlan_4.2.6
```

If compute nodes cannot reach the internet, run the script with `bash` on a login node. The folder must end up holding `mpa_vJan26_CHOCOPhlAnSGB_202605.pkl` and the six `.bt2l` index files; the `strainphlan` pre-flight check looks for exactly these.

Elsewhere, download each tool's database following its own documentation, arrange them under one root directory, and point `--databases_dir` at that root. Individual locations can be overridden separately if your layout differs; see [Parameters](PARAMETERS.md).

## Repository layout

```
nf-metagenomics/
├── nextflow_scripts/
│   ├── metagenomics_pipeline.nf   # the pipeline itself
│   ├── submit/                    # one sbatch script per method; copy into your project
│   ├── common/                    # host filter scripts, sample detection, summary
│   ├── woltka/  metaphlan/  humann/
│   ├── strainphlan/               # StrainPhlAn helper scripts (Python, standard library only)
├── conf/                          # conda.config, tscc.config, local.config
├── envs/                          # conda environment definitions
├── docs/                          # this documentation
├── nextflow.config                # base resource and reporting settings
└── Makefile                       # local development helpers
```

Host filter scripts in `common/` come in pairs: `*-filter.sh` runs fastp before host removal, `*-hostonly.sh` skips it for SRA submission. The host-depletion submit script already uses the `-hostonly.sh` variant.
