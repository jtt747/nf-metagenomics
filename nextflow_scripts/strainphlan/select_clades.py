#!/usr/bin/env python3
"""Choose the clades that get a StrainPhlAn tree.

Inputs
  --print-clades      strainphlan --print_clades_only output (Clade, Number_of_samples, Samples).
                      These are the clades with >= 4 samples left after StrainPhlAn's own
                      sample/marker filters, run with the same filter settings as the trees.
  --database-clades   clade, species, n_markers, lineage for every clade in the database
  --requested         'auto', or one t__ ID per line (already checked against the database)
  --references        validated reference sheet (clade, genome, name)
  --profile           optional merged MetaPhlAn table, for prevalence / mean abundance columns

Rules
  auto: every clade print_clades_only reports with >= --min-samples samples.
  list: each requested clade that print_clades_only reports with >= --min-samples samples.
        A requested clade that is not reported but has reference genomes is still attempted,
        because references count towards StrainPhlAn's four-genome minimum.
  --max-clades N (> 0, --strainphlan.max_clades): keep the N selected clades found in the most samples.

Outputs: clade_selection.tsv (every candidate with the reason it was or was not selected)
         selected_clades.txt (one clade per line, possibly empty)
"""
import argparse
import csv
import sys


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_print_clades(path):
    out = {}
    for r in read_tsv(path):
        c = (r.get("Clade") or "").strip()
        if not c:
            continue
        n = int(r.get("Number_of_samples") or 0)
        samples = [s for s in (r.get("Samples") or "").split(",") if s]
        out[c] = (n, samples)
    return out


def read_profile(path):
    """clade -> (prevalence, mean relative abundance) for t__ rows of a merged MetaPhlAn table."""
    out = {}
    if not path:
        return out
    with open(path) as fh:
        header = None
        for line in fh:
            if line.startswith("#") and header is None:
                continue
            cols = line.rstrip("\n").split("\t")
            if header is None:
                header = cols
                keep = [i for i, h in enumerate(header)
                        if i > 0 and h not in ("clade_taxid", "NCBI_tax_id", "additional_species")]
                continue
            leaf = cols[0].split("|")[-1]
            if not leaf.startswith("t__"):
                continue
            vals = []
            for i in keep:
                try:
                    vals.append(float(cols[i]))
                except (ValueError, IndexError):
                    vals.append(0.0)
            if vals:
                out[leaf] = (sum(v > 0 for v in vals), sum(vals) / len(vals))
    return out


def select(pc, requested, ref_counts, min_samples, max_clades):
    """Return list of (clade, selected:bool, reason) in a stable order."""
    rows = []
    if requested == ["auto"]:
        cands = sorted(pc, key=lambda c: (-pc[c][0], c))
        for c in cands:
            n = pc[c][0]
            if n >= min_samples:
                rows.append([c, True, "reported by --print_clades_only"])
            else:
                rows.append([c, False, f"{n} samples < --strainphlan.min_clade_samples {min_samples}"])
    else:
        for c in requested:
            n = pc.get(c, (0, []))[0]
            refs = ref_counts.get(c, 0)
            if c in pc and n >= min_samples:
                rows.append([c, True, "requested; reported by --print_clades_only"])
            elif c in pc:
                rows.append([c, False, f"requested; {n} samples < --strainphlan.min_clade_samples {min_samples}"])
            elif refs > 0:
                rows.append([c, True, f"requested; fewer than 4 samples pass the marker filters, "
                                      f"attempted with {refs} reference genome(s)"])
            else:
                rows.append([c, False, "requested; fewer than 4 samples pass StrainPhlAn's marker filters "
                                       "(not reported by --print_clades_only)"])
    if max_clades > 0:
        chosen = [r for r in rows if r[1]]
        chosen.sort(key=lambda r: (-pc.get(r[0], (0, []))[0], r[0]))
        drop = {r[0] for r in chosen[max_clades:]}
        for r in rows:
            if r[0] in drop:
                r[1] = False
                r[2] = f"{r[2]}; beyond --strainphlan.max_clades {max_clades}"
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--print-clades", required=True)
    p.add_argument("--database-clades", required=True)
    p.add_argument("--requested", required=True)
    p.add_argument("--references", required=True)
    p.add_argument("--profile", default="")
    p.add_argument("--min-samples", type=int, default=4)
    p.add_argument("--max-clades", type=int, default=0)
    p.add_argument("--out-table", default="clade_selection.tsv")
    p.add_argument("--out-selected", default="selected_clades.txt")
    a = p.parse_args(argv)

    if a.min_samples < 4:
        sys.exit("ERROR: --min-samples must be at least 4")
    pc = read_print_clades(a.print_clades)
    dbc = {r["clade"]: r for r in read_tsv(a.database_clades)}
    with open(a.requested) as fh:
        requested = [l.strip() for l in fh if l.strip()]
    ref_counts = {}
    for r in read_tsv(a.references):
        ref_counts[r["clade"]] = ref_counts.get(r["clade"], 0) + 1
    prof = read_profile(a.profile)

    rows = select(pc, requested, ref_counts, a.min_samples, a.max_clades)
    with open(a.out_table, "w") as fh:
        fh.write("clade\tspecies\tn_db_markers\tn_samples_reconstructable\tn_reference_genomes\t"
                 "profile_prevalence\tprofile_mean_relab\tselected\treason\n")
        for c, sel, reason in rows:
            d = dbc.get(c, {})
            pv = prof.get(c)
            fh.write("\t".join([
                c, d.get("species", ""), d.get("n_markers", ""), str(pc.get(c, (0, []))[0]),
                str(ref_counts.get(c, 0)),
                str(pv[0]) if pv else "", f"{pv[1]:.5g}" if pv else "",
                "yes" if sel else "no", reason]) + "\n")
    selected = [c for c, sel, _ in rows if sel]
    with open(a.out_selected, "w") as fh:
        fh.write("".join(c + "\n" for c in selected))
    print(f"{len(selected)} clade(s) selected of {len(rows)} candidate(s)", file=sys.stderr)


if __name__ == "__main__":
    main()
