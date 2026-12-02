#!/usr/bin/env python3
"""Run-level tables for --analysis_method strainphlan.

strainphlan_summary.tsv   one row per candidate clade: selection, tree status and counts
sample_clade_matrix.tsv   samples x clades with a tree: 1 if the sample is a tip of that tree
sample_summary.tsv        per sample: consensus markers reconstructed, trees it is in
"""
import argparse
import csv
import glob
import os


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--selection", required=True)
    p.add_argument("--status-dir", required=True)
    p.add_argument("--tips-dir", required=True)
    p.add_argument("--s2m-dir", required=True)
    a = p.parse_args(argv)

    selection = read_tsv(a.selection)
    status = {}
    for f in sorted(glob.glob(os.path.join(a.status_dir, "*.tsv"))):
        for r in read_tsv(f):
            status[r["clade"]] = r
    tips = {}
    for f in sorted(glob.glob(os.path.join(a.tips_dir, "*.tsv"))):
        for r in read_tsv(f):
            tips.setdefault(r["clade"], {})[r["tip"]] = r["type"]
    s2m = {}
    for f in sorted(glob.glob(os.path.join(a.s2m_dir, "*.tsv"))):
        with open(f) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2:
                    s2m[parts[0]] = parts[1]

    cols = ["clade", "species", "n_db_markers", "n_samples_reconstructable", "n_reference_genomes",
            "profile_prevalence", "profile_mean_relab", "selected", "status", "n_samples_in_tree",
            "n_references_in_tree", "n_markers_used", "reason", "message"]
    n_ok = n_failed = 0
    with open("strainphlan_summary.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in selection:
            st = status.get(r["clade"], {})
            if r["selected"] == "yes":
                state = st.get("status", "not_run")
            else:
                state = "not_selected"
            n_ok += state == "ok"
            n_failed += state in ("failed", "not_run")
            row = dict(r)
            row.update({k: st.get(k, "") for k in ("n_samples_in_tree", "n_references_in_tree",
                                                    "n_markers_used", "message")})
            row["status"] = state
            fh.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")

    tree_clades = sorted(c for c, st in status.items() if st.get("status") == "ok")
    samples = sorted(s2m)
    with open("sample_clade_matrix.tsv", "w") as fh:
        fh.write("\t".join(["sample"] + tree_clades) + "\n")
        for s in samples:
            fh.write("\t".join([s] + ["1" if tips.get(c, {}).get(s) == "sample" else "0"
                                      for c in tree_clades]) + "\n")
    with open("sample_summary.tsv", "w") as fh:
        fh.write("sample\tn_consensus_markers\tn_trees\n")
        for s in samples:
            n = sum(1 for c in tree_clades if tips.get(c, {}).get(s) == "sample")
            fh.write(f"{s}\t{s2m[s]}\t{n}\n")
    print(f"{n_ok} tree(s) built, {n_failed} selected clade(s) without a tree", flush=True)


if __name__ == "__main__":
    main()
