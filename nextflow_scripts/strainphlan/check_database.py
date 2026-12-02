#!/usr/bin/env python3
"""Pre-flight checks for --analysis_method strainphlan, run once before any read is mapped.

1. The MetaPhlAn database folder holds <index>.pkl and the six Bowtie2 .bt2l files.
2. The active environment holds the expected MetaPhlAn conda package. MetaPhlAn 4.2.6
   still prints "4.2.5" from `metaphlan --version`, so the version is read from the
   conda package metadata (conda-meta/metaphlan-*.json) instead.
3. The database pickle loads; every SGB, its species and marker count is written to
   database_clades.tsv.
4. Requested clades (--strainphlan.clades / --strainphlan.clade_list) exist in this database.
5. The reference sheet (clade, genome[, name]) is valid: clades exist, genomes exist and
   are FASTA, names are unique and do not collide with sample names.
"""
import argparse
import bz2
import csv
import glob
import hashlib
import json
import os
import pickle
import re
import shutil
import subprocess
import sys

BT2L_SUFFIXES = [".1.bt2l", ".2.bt2l", ".3.bt2l", ".4.bt2l", ".rev.1.bt2l", ".rev.2.bt2l"]
CLADE_RE = re.compile(r"^t__[A-Za-z0-9_.-]+$")
SAFE_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
FASTA_RE = re.compile(r"\.(fa|fna|fasta|ffn)(\.bz2|\.gz)?$", re.IGNORECASE)


def die(msg):
    sys.exit(f"ERROR: {msg}")


def md5sum(path, block=1 << 24):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(block), b""):
            h.update(chunk)
    return h.hexdigest()


def conda_package_version(executable, package):
    """Version of `package` in the conda env that provides `executable` (None if unknown)."""
    exe = shutil.which(executable)
    if not exe:
        return None, None
    prefix = os.path.dirname(os.path.dirname(os.path.realpath(exe)))
    for cand in (os.environ.get("CONDA_PREFIX"), prefix):
        if not cand:
            continue
        for meta in glob.glob(os.path.join(cand, "conda-meta", f"{package}-*.json")):
            try:
                with open(meta) as fh:
                    d = json.load(fh)
            except (OSError, ValueError):
                continue
            if d.get("name") == package:
                return d.get("version"), cand
    return None, prefix


def tool_version(cmd, pattern=None):
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.SubprocessError):
        return "not found"
    out = (r.stdout + "\n" + r.stderr).strip()
    if pattern:
        m = re.search(pattern, out)
        return m.group(1) if m else (out.splitlines()[0] if out else "unknown")
    return out.splitlines()[0] if out else "unknown"


def lineage_species(lineage):
    for part in lineage.split("|"):
        if part.startswith("s__"):
            return part
    return ""


def load_clades(pkl_path):
    with bz2.open(pkl_path, "rb") as fh:
        db = pickle.load(fh)
    if not isinstance(db, dict) or "taxonomy" not in db or "markers" not in db:
        die(f"{pkl_path} is not a MetaPhlAn database pickle (no taxonomy/markers)")
    clades = {}
    for lineage in db["taxonomy"]:
        leaf = lineage.strip().split("|")[-1]
        if leaf.startswith("t__"):
            clades[leaf] = {"lineage": lineage.strip(), "n_markers": 0}
    for _, info in db["markers"].items():
        c = info.get("clade")
        if c in clades:
            clades[c]["n_markers"] += 1
    return clades, len(db["markers"])


def read_requested(clades_param, clade_file):
    if clade_file and os.path.basename(clade_file) != "NO_FILE":
        out = []
        with open(clade_file) as fh:
            for line in fh:
                line = line.split("#", 1)[0].strip()
                if line:
                    out.extend(x.strip() for x in line.replace(",", " ").split() if x.strip())
        if not out:
            die(f"--strainphlan.clade_list {clade_file} lists no clades")
        return out
    if clades_param.strip() == "auto":
        return ["auto"]
    return [x.strip() for x in clades_param.split(",") if x.strip()]


def check_requested(requested, clades):
    if requested == ["auto"]:
        return requested
    bad = [c for c in requested if not CLADE_RE.match(c)]
    if bad:
        die("clades must be t__ IDs such as t__SGB4933 (species names are not accepted): " + ", ".join(bad))
    missing = [c for c in requested if c not in clades]
    if missing:
        die(f"{len(missing)} requested clade(s) are not in this database: " + ", ".join(missing[:20]) +
            ("" if len(missing) <= 20 else " ...") +
            ". SGB IDs can change between database releases; look them up in a profile made with this index.")
    seen, out = set(), []
    for c in requested:
        if c not in seen:
            seen.add(c)
            out.append(c)
    return out


def default_ref_name(path):
    base = os.path.basename(path)
    base = re.sub(r"\.(bz2|gz)$", "", base, flags=re.IGNORECASE)
    return re.sub(r"\.(fa|fna|fasta|ffn)$", "", base, flags=re.IGNORECASE)


def check_references(sheet, clades, sample_names):
    rows = []
    if not sheet or os.path.basename(sheet) == "NO_FILE":
        return rows
    # realpath: the sheet is staged as a symlink, relative genome paths are relative to the original
    base = os.path.dirname(os.path.realpath(sheet))
    with open(sheet, newline="") as fh:
        rdr = csv.DictReader((l for l in fh if l.strip() and not l.startswith("#")), delimiter="\t")
        fields = {f.strip() for f in (rdr.fieldnames or [])}
        if not {"clade", "genome"}.issubset(fields):
            die(f"--strainphlan.reference_sheet {sheet} needs a tab-separated header with columns clade and genome (name optional)")
        for i, r in enumerate(rdr, start=2):
            r = {k.strip(): (v or "").strip() for k, v in r.items() if k}
            clade, genome, name = r.get("clade", ""), r.get("genome", ""), r.get("name", "")
            if not clade or not genome:
                die(f"reference sheet line {i}: clade and genome are required")
            if not CLADE_RE.match(clade):
                die(f"reference sheet line {i}: clade {clade!r} must be a t__ ID")
            if clade not in clades:
                die(f"reference sheet line {i}: clade {clade} is not in this database")
            genome = genome if os.path.isabs(genome) else os.path.join(base, genome)
            if re.search(r"\s", genome):
                die(f"reference sheet line {i}: genome path contains whitespace: {genome!r}")
            if not FASTA_RE.search(genome):
                die(f"reference sheet line {i}: {genome} must be FASTA (.fa/.fna/.fasta/.ffn, optionally .gz or .bz2)")
            if not os.path.isfile(genome) or os.path.getsize(genome) == 0:
                die(f"reference sheet line {i}: genome not found or empty: {genome}")
            name = name or default_ref_name(genome)
            if not SAFE_NAME.match(name):
                die(f"reference sheet line {i}: name {name!r} must use only letters, digits, '.', '_' or '-' "
                    "(set a name column)")
            rows.append({"clade": clade, "genome": genome, "name": name})
    names = [r["name"] for r in rows]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        die("reference names must be unique (they label the tree tips): " + ", ".join(dup))
    clash = sorted(set(names) & set(sample_names))
    if clash:
        die("reference names collide with sample names: " + ", ".join(clash) + " (set a different name column)")
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--db-dir", required=True)
    p.add_argument("--index", required=True)
    p.add_argument("--expected-version", default="")
    p.add_argument("--clades", default="auto")
    p.add_argument("--clade-list", default="")
    p.add_argument("--reference-sheet", default="")
    p.add_argument("--sample-list", required=True)
    p.add_argument("--skip-md5", action="store_true")
    a = p.parse_args(argv)

    if a.index == "latest":
        die("--index latest is refused: name the database so every run is pinned to it")
    pkl = os.path.join(a.db_dir, a.index + ".pkl")
    if not os.path.isfile(pkl):
        die(f"database pickle not found: {pkl}. Install the database with "
            "nextflow_scripts/submit/download_metaphlan_db.sh (docs/INSTALL.md), or set --strainphlan.database_dir")
    missing_bt2 = [a.index + s for s in BT2L_SUFFIXES if not os.path.isfile(os.path.join(a.db_dir, a.index + s))]
    if missing_bt2:
        die(f"Bowtie2 index incomplete in {a.db_dir}; missing: " + ", ".join(missing_bt2))

    conda_ver, env_prefix = conda_package_version("metaphlan", "metaphlan")
    reported = tool_version(["metaphlan", "--version"], r"MetaPhlAn version (\S+)")
    if a.expected_version:
        if conda_ver is None:
            die(f"cannot find the metaphlan conda package metadata under {env_prefix}; "
                "create the mpa426 env from envs/mpa426.yml, or pass --strainphlan.expected_metaphlan_version '' to skip this check")
        if conda_ver != a.expected_version:
            die(f"the environment holds MetaPhlAn {conda_ver} but {a.expected_version} is required "
                f"(env: {env_prefix}). Create the mpa426 env from envs/mpa426.yml")

    clades, n_markers = load_clades(pkl)
    if not clades:
        die(f"{pkl} lists no t__ clades")

    sample_names = []
    with open(a.sample_list) as fh:
        for line in fh:
            if line.strip():
                sample_names.append(line.split("\t")[0])

    if len(sample_names) < 4:
        die(f"{len(sample_names)} sample(s) found; StrainPhlAn needs at least 4 to build any tree")

    requested = check_requested(read_requested(a.clades, a.clade_list), clades)
    refs = check_references(a.reference_sheet, clades, sample_names)
    if requested != ["auto"]:
        unused = sorted({r["clade"] for r in refs} - set(requested))
        for c in unused:
            print(f"WARNING: reference genomes for {c} are not used: the clade was not requested", file=sys.stderr)

    with open("database_clades.tsv", "w") as fh:
        fh.write("clade\tspecies\tn_markers\tlineage\n")
        for c in sorted(clades):
            info = clades[c]
            fh.write(f"{c}\t{lineage_species(info['lineage'])}\t{info['n_markers']}\t{info['lineage']}\n")
    with open("requested_clades.txt", "w") as fh:
        fh.write("\n".join(requested) + "\n")
    with open("references.validated.tsv", "w") as fh:
        fh.write("clade\tgenome\tname\n")
        for r in refs:
            fh.write(f"{r['clade']}\t{r['genome']}\t{r['name']}\n")

    bt2_sizes = sum(os.path.getsize(os.path.join(a.db_dir, a.index + s)) for s in BT2L_SUFFIXES)
    with open("database_check.tsv", "w") as fh:
        fh.write("key\tvalue\n")
        for k, v in [
            ("db_dir", os.path.abspath(a.db_dir)),
            ("index", a.index),
            ("pkl_bytes", os.path.getsize(pkl)),
            ("pkl_md5", "skipped" if a.skip_md5 else md5sum(pkl)),
            ("bowtie2_index_bytes", bt2_sizes),
            ("n_clades", len(clades)),
            ("n_markers", n_markers),
            ("metaphlan_conda_package", conda_ver or "unknown"),
            ("metaphlan_reported_version", reported),
            ("n_samples", len(sample_names)),
            ("clades_requested", "auto" if requested == ["auto"] else len(requested)),
            ("reference_genomes", len(refs)),
        ]:
            fh.write(f"{k}\t{v}\n")

    versions = [
        ("metaphlan", conda_ver or reported),
        ("bowtie2", tool_version(["bowtie2", "--version"], r"version (\S+)")),
        ("samtools", tool_version(["samtools", "--version"], r"samtools (\S+)")),
        ("phylophlan", tool_version(["phylophlan", "--version"], r"PhyloPhlAn version (\S+)")),
        ("raxml", tool_version(["raxmlHPC", "-v"], r"version (\S+)")),
        ("mafft", tool_version(["mafft", "--version"], r"v(\S+)")),
        ("blastn", tool_version(["blastn", "-version"], r"blastn: (\S+)")),
        ("database", a.index),
    ]
    with open("versions.tsv", "w") as fh:
        for tool, ver in versions:
            fh.write(f"CHECK_DATABASE\t{tool}\t{ver}\n")
    print(f"database OK: {len(clades)} clades, {n_markers} markers; MetaPhlAn package {conda_ver} "
          f"(reports {reported}); {len(refs)} reference genome(s)", file=sys.stderr)


if __name__ == "__main__":
    main()
