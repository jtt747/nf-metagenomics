#!/usr/bin/env python3
"""One line per sample from a sample2markers.py output (<sample>.json.bz2):
sample, number of consensus markers, database name recorded in the file.
Fails if the file was made against a different database than expected."""
import argparse
import bz2
import json
import sys


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample", required=True)
    p.add_argument("--markers", required=True)
    p.add_argument("--expected-db", default="")
    a = p.parse_args(argv)
    with bz2.open(a.markers, "rt") as fh:
        d = json.load(fh)
    db = d.get("database_name") or "None"
    if a.expected_db and db not in ("None", a.expected_db):
        sys.exit(f"ERROR: {a.markers} was built against {db}, expected {a.expected_db}")
    print(f"{a.sample}\t{len(d.get('consensus_markers', []))}\t{db}")


if __name__ == "__main__":
    main()
