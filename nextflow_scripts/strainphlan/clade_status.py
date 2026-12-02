#!/usr/bin/env python3
"""Status line for one StrainPhlAn clade run (written to stdout, with header).

status: ok      tree written; message = --note, if given (e.g. TreeShrink failed, tree kept)
        failed  strainphlan exited non-zero, or wrote no tree; message = its last ERROR line
Counts come from <clade>.info, which StrainPhlAn writes only on success."""
import argparse
import os
import re


def info_counts(path):
    keys = {
        "n_samples_in_tree": r"Number of samples after filtering:\s*(\d+)",
        "n_references_in_tree": r"Number of references after filtering:\s*(\d+)",
        "n_markers_used": r"Number of markers selected after filtering:\s*(\d+)",
    }
    out = {k: "" for k in keys}
    if os.path.isfile(path):
        txt = open(path).read()
        for k, pat in keys.items():
            m = re.search(pat, txt)
            if m:
                out[k] = m.group(1)
    return out


def last_error(log_path):
    if not os.path.isfile(log_path):
        return "no strainphlan log"
    lines = [l.strip() for l in open(log_path, errors="replace") if l.strip()]
    errs = [l for l in lines if "ERROR" in l or "Error" in l or "Traceback" in l]
    msg = errs[-1] if errs else (lines[-1] if lines else "empty log")
    # keep follow-on lines of StrainPhlAn's two-line "less than 4 samples" message
    if errs and "Less than 4 samples" in msg:
        i = lines.index(errs[-1])
        if i + 1 < len(lines):
            msg += " " + lines[i + 1]
    msg = re.sub(r"^\[.*?\]\s*", "", msg)
    return msg.replace("\t", " ")[:300]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--clade", required=True)
    p.add_argument("--rc", type=int, required=True)
    p.add_argument("--dir", required=True)
    p.add_argument("--tips", required=True)
    p.add_argument("--note", default="", help="message for a clade whose tree was written")
    a = p.parse_args(argv)
    tree = os.path.join(a.dir, f"RAxML_bestTree.{a.clade}.StrainPhlAn4.tre")
    ok = a.rc == 0 and os.path.isfile(tree) and os.path.getsize(tree) > 0
    counts = info_counts(os.path.join(a.dir, f"{a.clade}.info"))
    if ok:
        status, msg = "ok", a.note.replace("\t", " ")[:300]
    else:
        status = "failed"
        msg = last_error(os.path.join(a.dir, f"{a.clade}.strainphlan.log"))
        if a.rc == 0:
            msg = "strainphlan exited 0 but wrote no tree; " + msg
    print("clade\tstatus\tn_samples_in_tree\tn_references_in_tree\tn_markers_used\tmessage")
    print("\t".join([a.clade, status, counts["n_samples_in_tree"], counts["n_references_in_tree"],
                     counts["n_markers_used"], msg]))


if __name__ == "__main__":
    main()
