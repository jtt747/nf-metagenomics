"""Unit tests for the strainphlan helper scripts (nextflow_scripts/strainphlan/, standard library only)."""
import bz2
import json
import os

import pytest

from conftest import fake_db, read_tsv, write


# ------------------------------------------------------------------ check_database
def run_cdb(cdb, tmp_path, monkeypatch, extra=(), samples=("S1", "S2", "S3", "S4"), **kw):
    db = tmp_path / "db"
    index = fake_db(str(db), **kw)
    sl = write(tmp_path / "sample_list.tsv", "".join(f"{s}\t/x/{s}_R1\t/x/{s}_R2\n" for s in samples))
    monkeypatch.chdir(tmp_path)
    cdb.main(["--db-dir", str(db), "--index", index, "--sample-list", sl, "--skip-md5"] + list(extra))
    return index


def test_check_database_writes_clades(tmp_path, monkeypatch, cdb):
    run_cdb(cdb, tmp_path, monkeypatch)
    rows = read_tsv(tmp_path / "database_clades.tsv")
    assert [(r["clade"], r["species"], r["n_markers"]) for r in rows] == \
        [("t__SGB1", "s__G_sp0", "3"), ("t__SGB2", "s__G_sp1", "3")]
    assert open(tmp_path / "requested_clades.txt").read() == "auto\n"


def test_check_database_needs_four_samples(tmp_path, monkeypatch, cdb):
    with pytest.raises(SystemExit, match="at least 4"):
        run_cdb(cdb, tmp_path, monkeypatch, samples=("S1", "S2", "S3"))


def test_check_database_requires_bowtie2_index(tmp_path, monkeypatch, cdb):
    with pytest.raises(SystemExit, match="Bowtie2 index incomplete"):
        run_cdb(cdb, tmp_path, monkeypatch, bt2=False)


def test_check_database_refuses_latest_and_unknown_clades(tmp_path, monkeypatch, cdb):
    with pytest.raises(SystemExit, match="not in this database"):
        run_cdb(cdb, tmp_path, monkeypatch, extra=["--clades", "t__SGB1,t__SGB9"])
    with pytest.raises(SystemExit, match="species names are not accepted"):
        run_cdb(cdb, tmp_path, monkeypatch, extra=["--clades", "s__G_sp0"])
    with pytest.raises(SystemExit, match="latest"):
        cdb.main(["--db-dir", str(tmp_path), "--index", "latest", "--sample-list", "x"])


def test_check_database_clade_list_dedups(tmp_path, monkeypatch, cdb):
    cl = write(tmp_path / "clades.txt", "# wanted\nt__SGB2\nt__SGB1, t__SGB2\n")
    run_cdb(cdb, tmp_path, monkeypatch, extra=["--clade-list", cl])
    assert open(tmp_path / "requested_clades.txt").read().split() == ["t__SGB2", "t__SGB1"]


def test_check_database_version_check(tmp_path, monkeypatch, cdb):
    # no metaphlan on PATH in the unit-test environment: a required version cannot be verified
    monkeypatch.setattr(cdb, "conda_package_version", lambda exe, pkg: ("4.2.4", "/env"))
    with pytest.raises(SystemExit, match="holds MetaPhlAn 4.2.4 but 4.2.6 is required"):
        run_cdb(cdb, tmp_path, monkeypatch, extra=["--expected-version", "4.2.6"])
    monkeypatch.setattr(cdb, "conda_package_version", lambda exe, pkg: ("4.2.6", "/env"))
    run_cdb(cdb, tmp_path, monkeypatch, extra=["--expected-version", "4.2.6"])


def test_reference_sheet_validation(tmp_path, monkeypatch, cdb):
    write(tmp_path / "g" / "MAG1.fna.gz", "x")
    write(tmp_path / "g" / "iso.fa", "x")
    sheet = write(tmp_path / "refs.tsv", "clade\tgenome\tname\nt__SGB1\tg/MAG1.fna.gz\t\nt__SGB1\tg/iso.fa\tisolate_1\n")
    run_cdb(cdb, tmp_path, monkeypatch, extra=["--reference-sheet", sheet])
    rows = read_tsv(tmp_path / "references.validated.tsv")
    assert [(r["name"], os.path.basename(r["genome"])) for r in rows] == [("MAG1", "MAG1.fna.gz"), ("isolate_1", "iso.fa")]
    assert os.path.isabs(rows[0]["genome"])


@pytest.mark.parametrize("body,err", [
    ("t__SGB1\tg/MAG1.fna\tS1\n", "collide with sample names"),
    ("t__SGB1\tg/MAG1.fna\t\nt__SGB2\tg2/MAG1.fna\t\n", "must be unique"),
    ("t__SGB7\tg/MAG1.fna\t\n", "not in this database"),
    ("t__SGB1\tg/missing.fna\t\n", "not found or empty"),
    ("t__SGB1\tg/MAG1.txt\t\n", "must be FASTA"),
])
def test_reference_sheet_errors(tmp_path, monkeypatch, cdb, body, err):
    write(tmp_path / "g" / "MAG1.fna", "x"); write(tmp_path / "g2" / "MAG1.fna", "x")
    write(tmp_path / "g" / "MAG1.txt", "x")
    sheet = write(tmp_path / "refs.tsv", "clade\tgenome\tname\n" + body)
    with pytest.raises(SystemExit, match=err):
        run_cdb(cdb, tmp_path, monkeypatch, extra=["--reference-sheet", sheet])


# ------------------------------------------------------------------ select_clades
PC = {"t__A": (10, []), "t__B": (6, []), "t__C": (4, []), "t__D": (5, [])}


def test_auto_selects_all_reported(sel):
    rows = sel.select(PC, ["auto"], {}, 4, 0)
    assert [r[0] for r in rows if r[1]] == ["t__A", "t__B", "t__D", "t__C"]


def test_auto_min_samples_and_max_clades(sel):
    rows = {r[0]: r for r in sel.select(PC, ["auto"], {}, 5, 2)}
    assert [c for c, r in rows.items() if r[1]] == ["t__A", "t__B"]
    assert "beyond --strainphlan.max_clades 2" in rows["t__D"][2]
    assert "4 samples < --strainphlan.min_clade_samples 5" in rows["t__C"][2]


def test_list_with_references(sel):
    rows = {r[0]: r for r in sel.select(PC, ["t__B", "t__X", "t__Y"], {"t__X": 2}, 4, 0)}
    assert rows["t__B"][1] and rows["t__X"][1] and not rows["t__Y"][1]
    assert "attempted with 2 reference genome(s)" in rows["t__X"][2]


def test_select_main_and_profile(tmp_path, monkeypatch, sel):
    write(tmp_path / "pc.tsv", "Clade\tNumber_of_samples\tSamples\nt__SGB1\t4\ta,b,c,d\n")
    write(tmp_path / "db.tsv", "clade\tspecies\tn_markers\tlineage\nt__SGB1\ts__X\t40\tk__|s__X|t__SGB1\n")
    write(tmp_path / "req.txt", "auto\n")
    write(tmp_path / "refs.tsv", "clade\tgenome\tname\n")
    write(tmp_path / "prof.tsv", "#mpa_vJan26\nclade_name\ta\tb\tc\nk__B|s__X|t__SGB1\t10\t0\t20\nk__B|s__X\t10\t0\t20\n")
    monkeypatch.chdir(tmp_path)
    sel.main(["--print-clades", "pc.tsv", "--database-clades", "db.tsv", "--requested", "req.txt",
              "--references", "refs.tsv", "--profile", "prof.tsv"])
    r = read_tsv("clade_selection.tsv")[0]
    assert (r["species"], r["profile_prevalence"], r["profile_mean_relab"], r["selected"]) == ("s__X", "2", "10", "yes")
    assert open("selected_clades.txt").read() == "t__SGB1\n"


def test_select_none(tmp_path, monkeypatch, sel):
    write(tmp_path / "pc.tsv", "Clade\tNumber_of_samples\tSamples\n")
    write(tmp_path / "db.tsv", "clade\tspecies\tn_markers\tlineage\n")
    write(tmp_path / "req.txt", "auto\n")
    write(tmp_path / "refs.tsv", "clade\tgenome\tname\n")
    monkeypatch.chdir(tmp_path)
    sel.main(["--print-clades", "pc.tsv", "--database-clades", "db.tsv", "--requested", "req.txt",
              "--references", "refs.tsv"])
    assert open("selected_clades.txt").read() == ""


# ------------------------------------------------------------------ tree_distances
def test_distances_and_normalisation(td):
    root = td.parse_newick("((a:1,b:2)90:0.5,c:3,'d e':[comment]1.5):0.0;")
    names, dist, total = td.leaf_distances(root)
    assert sorted(names) == ["a", "b", "c", "d e"]
    assert total == pytest.approx(1 + 2 + 0.5 + 3 + 1.5)
    assert dist["a"]["b"] == pytest.approx(3)
    assert dist["a"]["c"] == pytest.approx(4.5)
    assert dist["b"]["d e"] == pytest.approx(4)
    assert dist["c"]["d e"] == pytest.approx(4.5)


def test_tree_errors(td):
    with pytest.raises(ValueError):
        td.parse_newick("((a:1,b:2);")
    with pytest.raises(ValueError, match="duplicate"):
        td.leaf_distances(td.parse_newick("(a:1,a:2,c:1);"))


def test_tree_distances_outputs(tmp_path, td):
    t = write(tmp_path / "t.tre", "((S1:1,S2:1):1,(S3:1,REF:1):1);\n")
    refs = write(tmp_path / "refs.txt", "REF\n")
    td.main(["--tree", t, "--clade", "t__X", "--reference-names", refs, "--out-long", str(tmp_path / "l.tsv"),
             "--out-matrix", str(tmp_path / "m.tsv"), "--out-tips", str(tmp_path / "t.tsv")])
    long = read_tsv(tmp_path / "l.tsv")
    assert len(long) == 6
    d = {(r["tip1"], r["tip2"]): float(r["ngd"]) for r in long}
    assert d[("S1", "S2")] == pytest.approx(2 / 6) and d[("REF", "S1")] == pytest.approx(4 / 6)
    tips = {r["tip"]: r["type"] for r in read_tsv(tmp_path / "t.tsv")}
    assert tips == {"REF": "reference", "S1": "sample", "S2": "sample", "S3": "sample"}
    m = open(tmp_path / "m.tsv").read().splitlines()
    assert m[0] == "ID\tREF\tS1\tS2\tS3" and m[1].split("\t")[1] == "0"


# ------------------------------------------------------------------ clade_status + summary
INFO = """Clade: t__X
Number of samples: 9
Number of markers selected after filtering: 120
Number of samples after filtering: 7
Number of references after filtering: 1
"""


def test_status_ok_and_failed(tmp_path, capsys, status_mod):
    d = tmp_path / "t__X"
    write(d / "t__X.info", INFO)
    write(d / "RAxML_bestTree.t__X.StrainPhlAn4.tre", "(a:1,b:1,c:1,d:1);")
    status_mod.main(["--clade", "t__X", "--rc", "0", "--dir", str(d), "--tips", "x"])
    out = capsys.readouterr().out.splitlines()[1].split("\t")
    assert out[:5] == ["t__X", "ok", "7", "1", "120"]
    d2 = tmp_path / "t__Y"
    write(d2 / "t__Y.strainphlan.log",
          "Mon: Filtering\nMon: [Error] Phylogeny can not be inferred. Less than 4 samples remained after filtering.\n"
          "3 / 9 samples (2 primary) and 50 / 200 markers remained.\n")
    status_mod.main(["--clade", "t__Y", "--rc", "1", "--dir", str(d2), "--tips", "x"])
    out = capsys.readouterr().out.splitlines()[1].split("\t")
    assert out[1] == "failed" and "Less than 4 samples" in out[5] and "3 / 9 samples" in out[5]


def test_status_note_for_kept_tree(tmp_path, capsys, status_mod):
    d = tmp_path / "t__X"
    write(d / "t__X.info", INFO)
    write(d / "RAxML_bestTree.t__X.StrainPhlAn4.tre", "(a:1,b:1,c:1,d:1);")
    status_mod.main(["--clade", "t__X", "--rc", "0", "--dir", str(d), "--tips", "x",
                     "--note", "TreeShrink failed; tree kept"])
    out = capsys.readouterr().out.splitlines()[1].split("\t")
    assert out[1] == "ok" and out[5] == "TreeShrink failed; tree kept"


def test_treeshrink_step(tmp_path, ts_mod):
    tree = write(tmp_path / "t__X" / "RAxML_bestTree.t__X.StrainPhlAn4.tre", "(a:1,b:1,c:1,d:1);")
    out = str(tmp_path / "t__X")
    calls = []

    def ok(t, o, tmp=None, centroid=False):
        calls.append(centroid)
        write(ts_mod.expected_output(t, o), "(a:1,b:1,c:1);")

    def exits(t, o, tmp=None, centroid=False):
        raise SystemExit(1)  # what StrainPhlAn's error(..., exit=True) does

    def raises(t, o, tmp=None, centroid=False):
        raise RuntimeError("R failed")

    assert ts_mod.expected_output(tree, out).endswith("t__X/treeshrink/RAxML_bestTree.t__X.TreeShrink.tre")
    assert ts_mod.run(tree, out, 120, str(tmp_path / "tmp"), runner=ok) == ""
    assert calls == [True]  # centroid rooting from 100 tips, as in StrainPhlAn
    os.remove(ts_mod.expected_output(tree, out))
    assert ts_mod.run(tree, out, 8, str(tmp_path / "tmp"), runner=exits) == \
        "TreeShrink failed; tree kept (see t__X.treeshrink.log)"
    assert "tree kept" in ts_mod.run(tree, out, 8, str(tmp_path / "tmp"), runner=raises)
    assert os.path.isfile(tree)


def test_summary_tables(tmp_path, monkeypatch, summary_mod):
    write(tmp_path / "sel.tsv",
          "clade\tspecies\tn_db_markers\tn_samples_reconstructable\tn_reference_genomes\tprofile_prevalence\t"
          "profile_mean_relab\tselected\treason\n"
          "t__A\ts__a\t10\t4\t0\t\t\tyes\tr\nt__B\ts__b\t10\t5\t0\t\t\tyes\tr\nt__C\ts__c\t10\t4\t0\t\t\tno\tr\n")
    write(tmp_path / "status" / "a.tsv", "clade\tstatus\tn_samples_in_tree\tn_references_in_tree\tn_markers_used\tmessage\n"
          "t__A\tok\t4\t0\t10\t\n")
    write(tmp_path / "status" / "b.tsv", "clade\tstatus\tn_samples_in_tree\tn_references_in_tree\tn_markers_used\tmessage\n"
          "t__B\tfailed\t\t\t\tboom\n")
    write(tmp_path / "tips" / "a.tsv", "clade\ttip\ttype\nt__A\tS1\tsample\nt__A\tS2\tsample\nt__A\tR\treference\n")
    write(tmp_path / "s2m" / "S1.tsv", "S1\t50\tdb\n")
    write(tmp_path / "s2m" / "S2.tsv", "S2\t40\tdb\n")
    write(tmp_path / "s2m" / "S3.tsv", "S3\t0\tdb\n")
    monkeypatch.chdir(tmp_path)
    summary_mod.main(["--selection", "sel.tsv", "--status-dir", "status", "--tips-dir", "tips", "--s2m-dir", "s2m"])
    s = {r["clade"]: r for r in read_tsv("strainphlan_summary.tsv")}
    assert (s["t__A"]["status"], s["t__B"]["status"], s["t__C"]["status"]) == ("ok", "failed", "not_selected")
    assert s["t__B"]["message"] == "boom"
    m = {r["sample"]: r for r in read_tsv("sample_clade_matrix.tsv")}
    assert (m["S1"]["t__A"], m["S3"]["t__A"]) == ("1", "0") and "t__B" not in m["S1"]
    ss = {r["sample"]: r for r in read_tsv("sample_summary.tsv")}
    assert (ss["S1"]["n_trees"], ss["S3"]["n_consensus_markers"]) == ("1", "0")


def test_consensus_stats(tmp_path, capsys):
    from conftest import load
    cs = load("consensus_stats")
    p = tmp_path / "S1.json.bz2"
    with bz2.open(p, "wt") as fh:
        json.dump({"database_name": "mpa_vJan26_CHOCOPhlAnSGB_202605", "consensus_markers": [{}, {}]}, fh)
    cs.main(["--sample", "S1", "--markers", str(p), "--expected-db", "mpa_vJan26_CHOCOPhlAnSGB_202605"])
    assert capsys.readouterr().out == "S1\t2\tmpa_vJan26_CHOCOPhlAnSGB_202605\n"
    with pytest.raises(SystemExit, match="expected mpa_vJan25"):
        cs.main(["--sample", "S1", "--markers", str(p), "--expected-db", "mpa_vJan25_CHOCOPhlAnSGB_202503"])
