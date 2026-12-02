#!/usr/bin/env python3
"""TreeShrink on a finished StrainPhlAn tree.

Calls StrainPhlAn's own function (metaphlan.utils.external_exec.execute_treeshrink), with the
arguments `strainphlan --treeshrink` uses: -q 0.05 -m all-genes, centroid rooting when the tree
has >= 100 tips, output in <outdir>/treeshrink/RAxML_bestTree.<clade>.TreeShrink.*.
It runs after StrainPhlAn has written the tree and <clade>.info. Run inside strainphlan, a
TreeShrink failure makes StrainPhlAn exit with an error after the tree is built, so the tree
would be reported as failed. Here a failure is only noted.

Always exits 0. Prints one line: empty when TreeShrink wrote its tree, otherwise a note.
"""
import argparse
import contextlib
import io
import os
import sys


def expected_output(tree, outdir):
    name = os.path.basename(tree).replace(".StrainPhlAn4.tre", ".TreeShrink")
    return os.path.join(outdir, "treeshrink", name + ".tre")


def run(tree, outdir, n_tips, tmp, runner=None):
    """Returns '' on success, else a short note. runner defaults to StrainPhlAn's function."""
    if runner is None:
        from metaphlan.utils.external_exec import execute_treeshrink as runner
    os.makedirs(tmp, exist_ok=True)
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            runner(tree, outdir, tmp=tmp, centroid=n_tips >= 100)
    except SystemExit:
        pass
    except Exception as e:  # noqa: BLE001 - any failure is reported, never fatal
        sys.stderr.write(f"TreeShrink raised {type(e).__name__}: {e}\n")
    sys.stderr.write(buf.getvalue())
    if os.path.isfile(expected_output(tree, outdir)):
        return ""
    clade = os.path.basename(tree).replace("RAxML_bestTree.", "", 1).replace(".StrainPhlAn4.tre", "")
    return f"TreeShrink failed; tree kept (see {clade}.treeshrink.log)"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tree", required=True)
    p.add_argument("--outdir", required=True, help="the clade output folder")
    p.add_argument("--tips", required=True, help="<clade>.tips.tsv from tree_distances.py")
    p.add_argument("--tmp", required=True)
    a = p.parse_args(argv)
    with open(a.tips) as fh:
        n_tips = max(0, sum(1 for line in fh if line.strip()) - 1)
    print(run(a.tree, a.outdir, n_tips, a.tmp))


if __name__ == "__main__":
    main()
