import bz2
import gzip
import importlib.util
import os
import pickle

import pytest

BIN = os.path.join(os.path.dirname(__file__), "..", "..", "nextflow_scripts", "strainphlan")


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BIN, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def write(path, text):
    os.makedirs(os.path.dirname(str(path)) or ".", exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)
    return str(path)


def read_tsv(path):
    import csv
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fake_db(folder, index="mpa_vX_CHOCOPhlAnSGB_000000", clades=("t__SGB1", "t__SGB2"), bt2=True):
    os.makedirs(folder, exist_ok=True)
    tax, markers = {}, {}
    for i, c in enumerate(clades):
        lineage = f"k__Bacteria|p__P|c__C|o__O|f__F|g__G|s__G_sp{i}|{c}"
        tax[lineage] = ("2|1|1|1|1|1|1|", 1000)
        for m in range(3):
            markers[f"{c[3:]}__m{m}"] = {"clade": c, "ext": [], "len": 500}
    with bz2.BZ2File(os.path.join(folder, index + ".pkl"), "w") as fh:
        pickle.dump({"taxonomy": tax, "markers": markers, "merged_taxon": {}}, fh)
    if bt2:
        for s in [".1.bt2l", ".2.bt2l", ".3.bt2l", ".4.bt2l", ".rev.1.bt2l", ".rev.2.bt2l"]:
            write(os.path.join(folder, index + s), "x")
    return index


def gz(path, text="@r\nACGT\n+\nIIII\n"):
    os.makedirs(os.path.dirname(str(path)), exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    return str(path)


@pytest.fixture
def sel():
    return load("select_clades")


@pytest.fixture
def td():
    return load("tree_distances")


@pytest.fixture
def cdb():
    return load("check_database")


@pytest.fixture
def status_mod():
    return load("clade_status")


@pytest.fixture
def summary_mod():
    return load("strainphlan_summary")


@pytest.fixture
def ts_mod():
    return load("treeshrink_step")
