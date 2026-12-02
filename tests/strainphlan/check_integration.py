#!/usr/bin/env python3
"""Checks the strainphlan integration-test outputs against the synthetic truth (run_integration.sh)."""
import bz2
import csv
import json
import os
import sys

WORK = sys.argv[1]
TRUTH = json.load(open(os.path.join(WORK, "data", "truth.json")))
INDEX = TRUTH["index"]
STRAINS = TRUTH["strains"]
FAILS, N = [], [0]


def check(cond, msg):
    N[0] += 1
    if not cond:
        FAILS.append(msg)


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def by(rows, key):
    return {r[key]: r for r in rows}


def ngd(sp, clade):
    return {frozenset((r["tip1"], r["tip2"])): float(r["ngd"])
            for r in tsv(os.path.join(sp, "clades", clade, f"{clade}.ngd.tsv"))}


def strain_structure(sp, clade, label):
    """Every same-strain pair of samples is closer than every different-strain pair."""
    d = ngd(sp, clade)
    same, diff = [], []
    for pair, v in d.items():
        a, b = sorted(pair)
        if a not in STRAINS or b not in STRAINS:
            continue
        (same if STRAINS[a].get(clade) == STRAINS[b].get(clade) else diff).append(v)
    check(same and diff, f"{label} {clade}: tree lacks same- or different-strain pairs")
    if same and diff:
        check(max(same) < min(diff), f"{label} {clade}: strains not separated "
                                     f"(max same {max(same):.4g} >= min different {min(diff):.4g})")
    return d


# ---------------------------------------------------------------- run 1: auto clades
res = os.path.join(WORK, "results_auto_snapshot")
sp = os.path.join(res, "strainphlan")
pc = by(tsv(os.path.join(sp, "print_clades_only.tsv")), "Clade")
check(set(pc) == {"t__SGB90001", "t__SGB90002"}, f"auto: print_clades_only lists {sorted(pc)}")
check(pc.get("t__SGB90001", {}).get("Number_of_samples") == "8", "auto: t__SGB90001 should be in 8 samples")
check(pc.get("t__SGB90002", {}).get("Number_of_samples") == "5", "auto: t__SGB90002 should be in 5 samples")

summ = by(tsv(os.path.join(sp, "strainphlan_summary.tsv")), "clade")
for c, ns, nr in (("t__SGB90001", "8", "1"), ("t__SGB90002", "5", "0")):
    r = summ.get(c, {})
    check(r.get("status") == "ok", f"auto: {c} status {r.get('status')} ({r.get('message')})")
    check(r.get("n_samples_in_tree") == ns, f"auto: {c} samples in tree {r.get('n_samples_in_tree')} != {ns}")
    check(r.get("n_references_in_tree") == nr, f"auto: {c} references in tree {r.get('n_references_in_tree')} != {nr}")
check(summ.get("t__SGB90001", {}).get("species") == "s__Testus_alpha", "auto: species name not joined")
check(summ.get("t__SGB90001", {}).get("profile_prevalence") == "8", "auto: profile prevalence not joined from merged profile")

d1 = strain_structure(sp, "t__SGB90001", "auto")
strain_structure(sp, "t__SGB90002", "auto")
mag = {next(iter(p - {"MAG_alpha_A"})): v for p, v in d1.items() if "MAG_alpha_A" in p}
to_a = [v for s, v in mag.items() if STRAINS[s]["t__SGB90001"] == "A"]
to_other = [v for s, v in mag.items() if STRAINS[s]["t__SGB90001"] != "A"]
check(to_a and to_other and max(to_a) < min(to_other), "auto: MAG_alpha_A not placed with strain A")

check(sorted(os.listdir(os.path.join(sp, "clade_markers"))) == ["t__SGB90001.fna"],
      "auto: clade markers should be extracted only for t__SGB90001 (selected and has a reference)")
mat = by(tsv(os.path.join(sp, "sample_clade_matrix.tsv")), "sample")
for s in STRAINS:
    want = "1" if "t__SGB90002" in STRAINS[s] else "0"
    check(mat.get(s, {}).get("t__SGB90002") == want, f"auto: matrix {s} t__SGB90002 != {want}")
for s in STRAINS:
    with bz2.open(os.path.join(sp, "consensus_markers", f"{s}.json.bz2"), "rt") as fh:
        check(json.load(fh)["database_name"] == INDEX, f"auto: {s} consensus markers not tagged {INDEX}")
merged = open(os.path.join(res, "metaphlan", "combined-merged.txt")).read()
check(merged.startswith(f"#{INDEX}"), "auto: merged profile not from the pinned index")
check("t__SGB90004" in merged, "auto: thin t__SGB90004 should still be profiled by MetaPhlAn")
dbc = {r["key"]: r["value"] for r in tsv(os.path.join(sp, "database_check.tsv"))}
check(dbc.get("metaphlan_conda_package") == "4.2.6", f"auto: MetaPhlAn package {dbc.get('metaphlan_conda_package')}")
check(dbc.get("metaphlan_reported_version") == "4.2.5", "auto: MetaPhlAn 4.2.6 is expected to report itself as 4.2.5")
check(os.path.isfile(os.path.join(res, "processing_summary.csv")), "auto: processing_summary.csv missing")
# published configuration (defaults): accurate mode, sample_with_n_markers 10, mutation rates; SAMs published
for c in ("t__SGB90001", "t__SGB90002"):
    cd = os.path.join(sp, "clades", c)
    info = open(os.path.join(cd, f"{c}.info")).read()
    check("PhyloPhlan phylogenetic precision mode: accurate" in info, f"auto: {c} not built in accurate mode")
    check("Minimum number of markers to make a sample primary: 10" in info, f"auto: {c} sample_with_n_markers != 10")
    check(os.path.isfile(os.path.join(cd, f"{c}.mutation")), f"auto: {c}.mutation missing")
    mr = os.path.join(cd, f"{c}_mutation_rates")
    check(os.path.isdir(mr) and len(os.listdir(mr)) > 0, f"auto: {c}_mutation_rates/ missing or empty")
sams = sorted(f for f in os.listdir(os.path.join(res, "metaphlan", "metaphlan")) if f.endswith(".sam.bz2"))
check(sams == sorted(f"{s}.sam.bz2" for s in STRAINS), f"auto: published SAMs {sams}")

# ---------------------------------------------------------------- run 2: listed clades (same outdir, -resume)
res = os.path.join(WORK, "results_list_snapshot")
sp = os.path.join(res, "strainphlan")
sel = by(tsv(os.path.join(sp, "clade_selection.tsv")), "clade")
check(set(sel) == {"t__SGB90001", "t__SGB90003", "t__SGB90004"}, f"list: selection rows {sorted(sel)}")
check(sel.get("t__SGB90003", {}).get("selected") == "yes", "list: t__SGB90003 should be attempted with references")
check(sel.get("t__SGB90004", {}).get("selected") == "no", "list: t__SGB90004 should not be selected")
summ = by(tsv(os.path.join(sp, "strainphlan_summary.tsv")), "clade")
g = summ.get("t__SGB90003", {})
check(g.get("status") == "ok", f"list: t__SGB90003 status {g.get('status')} ({g.get('message')})")
check(g.get("n_samples_in_tree") == "2" and g.get("n_references_in_tree") == "2",
      f"list: t__SGB90003 tree has {g.get('n_samples_in_tree')} samples / {g.get('n_references_in_tree')} references")
check(summ.get("t__SGB90004", {}).get("status") == "not_selected", "list: t__SGB90004 status")
check(sorted(os.listdir(os.path.join(sp, "clade_markers"))) == ["t__SGB90001.fna", "t__SGB90003.fna"],
      "list: markers should be extracted for t__SGB90001 and t__SGB90003")
gt = by(tsv(os.path.join(sp, "clades", "t__SGB90003", "t__SGB90003.tips.tsv")), "tip")
check({k for k, v in gt.items() if v["type"] == "reference"} == {"ref_gamma_1", "ref_gamma_2"},
      f"list: t__SGB90003 reference tips {sorted(gt)} (names from .fna and .fna.bz2 files)")
ev = os.path.join(sp, "clades", "t__SGB90001", "t__SGB90001.transmission_events.info")
check(os.path.isfile(ev), "list: transmission events file missing")
if os.path.isfile(ev):
    fam = {r["sampleID"]: r["relation"] for r in tsv(os.path.join(WORK, "data", "transmission_metadata.tsv"))}
    pairs = [l.strip().split(" <-> ") for l in open(ev) if "<->" in l]
    check(len(pairs) > 0, "list: no strain-sharing events called within families")
    check(all(fam[a] == fam[b] for a, b in pairs), "list: event between families")
    check(all(STRAINS[a]["t__SGB90001"] == STRAINS[b]["t__SGB90001"] for a, b in pairs),
          "list: event between different strains")

# ---------------------------------------------------------------- run 2b: treeshrink on (-resume)
sp = os.path.join(WORK, "results_auto", "strainphlan")
summ = by(tsv(os.path.join(sp, "strainphlan_summary.tsv")), "clade")
for c in ("t__SGB90001", "t__SGB90002"):
    r = summ.get(c, {})
    cd = os.path.join(sp, "clades", c)
    check(r.get("status") == "ok", f"shrink: {c} status {r.get('status')} ({r.get('message')})")
    check(os.path.isfile(os.path.join(cd, f"RAxML_bestTree.{c}.StrainPhlAn4.tre")), f"shrink: {c} tree missing")
    check(os.path.isfile(os.path.join(cd, f"{c}.info")), f"shrink: {c}.info missing")
    shrunk = os.path.isfile(os.path.join(cd, "treeshrink", f"RAxML_bestTree.{c}.TreeShrink.tre"))
    msg = r.get("message", "")
    check((shrunk and msg == "") or (not shrunk and "TreeShrink failed; tree kept" in msg),
          f"shrink: {c} TreeShrink output {shrunk} does not match message '{msg}'")

print(f"{N[0] - len(FAILS)}/{N[0]} integration checks passed")
for f in FAILS:
    print("FAIL:", f)
sys.exit(1 if FAILS else 0)
