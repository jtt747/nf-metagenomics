#!/usr/bin/env python3
"""Synthetic MetaPhlAn database + reads with known strain structure, for the integration test.

Writes into OUTDIR:
  db/mpa_vTEST_CHOCOPhlAnSGB_202605.pkl   MetaPhlAn-format pickle (taxonomy, markers, merged_taxon)
  db/mpa_vTEST_CHOCOPhlAnSGB_202605.fna   marker sequences (build the .bt2l index from this)
  fastq/<sample>_R1.fastq.gz              raw-read naming (the pipeline runs fastp + PhiX removal)
  refs/...                                 reference genomes (.fna.gz, .fna, .fna.bz2)
  reference_sheet.tsv                      clade, genome, name
  transmission_metadata.tsv                sampleID, subjectID, relation, timepoint
  truth.json                               strain of every sample in every clade

Design (8 samples, 30 markers of 700 bp per SGB):
  t__SGB90001  all 8 samples, strains A (S1-S3), B (S4-S6), C (S7-S8), 20x
               + reference "MAG_alpha_A" (strain A, in contigs with random flanks, .fna.gz)
  t__SGB90002  5 samples (S1 S2 S4 S6 S8), strains A (S1 S2) / B (S4 S6 S8), 20x
  t__SGB90003  2 samples (S1 S5), 20x; two reference genomes (.fna and .fna.bz2)
  t__SGB90004  6 samples at 0.7x: profiled by MetaPhlAn, too thin for consensus markers
  plus reads from a genome that is not in the database (unclassified)
"""
import bz2
import gzip
import json
import os
import pickle
import random
import sys

INDEX = "mpa_vTEST_CHOCOPhlAnSGB_202605"
N_MARKERS, MLEN, RLEN = 30, 700, 150
SAMPLES = [f"S{i}" for i in range(1, 9)]
SGBS = {
    "t__SGB90001": ("s__Testus_alpha", {"A": ["S1", "S2", "S3"], "B": ["S4", "S5", "S6"], "C": ["S7", "S8"]}, 20),
    "t__SGB90002": ("s__Testus_beta", {"A": ["S1", "S2"], "B": ["S4", "S6", "S8"]}, 20),
    "t__SGB90003": ("s__Testus_gamma", {"A": ["S1", "S5"]}, 20),
    "t__SGB90004": ("s__Testus_delta", {"A": ["S2", "S3", "S4", "S5", "S6", "S7"]}, 0.7),
}
COMP = str.maketrans("ACGT", "TGCA")


def rseq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng, seq, rate):
    s = list(seq)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def revcomp(s):
    return s.translate(COMP)[::-1]


def reads_from(rng, seq, coverage, err=0.001):
    n = max(1, int(round(len(seq) * coverage / RLEN)))
    out = []
    for _ in range(n):
        start = rng.randint(0, len(seq) - RLEN)
        r = mutate(rng, seq[start:start + RLEN], err)
        out.append(r if rng.random() < 0.5 else revcomp(r))
    return out


def main(outdir):
    rng = random.Random(42)
    for d in ("db", "fastq", "refs"):
        os.makedirs(os.path.join(outdir, d), exist_ok=True)

    taxonomy, markers, base = {}, {}, {}
    for k, (sgb, (species, _strains, _cov)) in enumerate(SGBS.items()):
        sid = sgb[3:]
        genus = species[3:].split("_")[0]
        lineage = (f"k__Bacteria|p__Bacillota|c__Bacilli|o__Testales|f__Testaceae|g__{genus}|"
                   f"{species}|{sgb}")
        taxonomy[lineage] = (f"2|1239|91061|99000|99001|99002|9900{k}|", 3_000_000)
        for m in range(N_MARKERS):
            name = f"{sid}__mk{m:03d}"
            seq = rseq(rng, MLEN)
            base[name] = seq
            markers[name] = {"clade": sgb, "ext": [], "len": MLEN, "taxon": lineage, "score": 1.0}
    with bz2.BZ2File(os.path.join(outdir, "db", INDEX + ".pkl"), "w") as fh:
        pickle.dump({"taxonomy": taxonomy, "markers": markers, "merged_taxon": {}}, fh, protocol=2)
    with open(os.path.join(outdir, "db", INDEX + ".fna"), "w") as fh:
        for name, seq in base.items():
            fh.write(f">{name}\n{seq}\n")

    # strain sequences: 1.5% between strains; each sample adds 0.05% private SNPs
    strain_seq, truth = {}, {s: {} for s in SAMPLES}
    for sgb, (_sp, strains, _cov) in SGBS.items():
        sid = sgb[3:]
        for st, members in strains.items():
            strain_seq[(sgb, st)] = {n: mutate(rng, base[n], 0.015) for n in base if n.startswith(sid + "__")}
            for s in members:
                truth[s][sgb] = st

    other_genome = rseq(rng, 60_000)  # not in the database
    for s in SAMPLES:
        reads = []
        for sgb, (_sp, strains, cov) in SGBS.items():
            st = truth[s].get(sgb)
            if not st:
                continue
            for name, seq in strain_seq[(sgb, st)].items():
                own = mutate(rng, seq, 0.0005)
                if cov >= 1:
                    reads += reads_from(rng, own, cov)
                else:  # thin: on average `cov`x, some markers get nothing
                    n = sum(rng.random() < cov for _ in range(MLEN // RLEN))
                    for _ in range(n):
                        start = rng.randint(0, MLEN - RLEN)
                        reads.append(own[start:start + RLEN])
        reads += reads_from(rng, other_genome, 5)
        rng.shuffle(reads)
        if len(reads) % 2:
            reads.append(reads[0])
        half = len(reads) // 2
        for mate, chunk in (("1", reads[:half]), ("2", reads[half:])):
            with gzip.open(os.path.join(outdir, "fastq", f"{s}_R{mate}.fastq.gz"), "wt") as fh:
                for i, r in enumerate(chunk):
                    fh.write(f"@{s}_{i}/{mate}\n{r}\n+\n{'I' * len(r)}\n")

    def genome_with(markers_seqs, gid):
        contigs, cur = [], []
        for i, seq in enumerate(markers_seqs):
            cur.append(rseq(rng, 400) + seq)
            if len(cur) == 5 or i == len(markers_seqs) - 1:
                contigs.append("".join(cur) + rseq(rng, 400))
                cur = []
        return "".join(f">{gid}_contig{i + 1}\n{c}\n" for i, c in enumerate(contigs))

    alpha_a = [mutate(rng, q, 0.001) for q in strain_seq[("t__SGB90001", "A")].values()]
    with gzip.open(os.path.join(outdir, "refs", "MAG_alpha_A.fna.gz"), "wt") as fh:
        fh.write(genome_with(alpha_a, "MAG_alpha_A"))
    g_seqs = list(strain_seq[("t__SGB90003", "A")].values())
    with open(os.path.join(outdir, "refs", "ref_gamma_1.fna"), "w") as fh:
        fh.write(genome_with([mutate(rng, q, 0.01) for q in g_seqs], "ref_gamma_1"))
    with bz2.open(os.path.join(outdir, "refs", "ref_gamma_2.fna.bz2"), "wt") as fh:
        fh.write(genome_with([mutate(rng, q, 0.02) for q in g_seqs], "ref_gamma_2"))
    with open(os.path.join(outdir, "reference_sheet.tsv"), "w") as fh:
        fh.write("clade\tgenome\tname\n")
        fh.write("t__SGB90001\trefs/MAG_alpha_A.fna.gz\tMAG_alpha_A\n")
        fh.write("t__SGB90003\trefs/ref_gamma_1.fna\t\n")
        fh.write("t__SGB90003\trefs/ref_gamma_2.fna.bz2\t\n")

    # families group samples that share the t__SGB90001 strain, so unrelated pairs differ
    fam = {"S1": "fam1", "S2": "fam1", "S3": "fam1", "S4": "fam2", "S5": "fam2", "S6": "fam2",
           "S7": "fam3", "S8": "fam3"}
    with open(os.path.join(outdir, "transmission_metadata.tsv"), "w") as fh:
        fh.write("sampleID\tsubjectID\trelation\ttimepoint\n")
        for s in SAMPLES:
            fh.write(f"{s}\tsubj_{s}\t{fam[s]}\t1\n")
    with open(os.path.join(outdir, "truth.json"), "w") as fh:
        json.dump({"index": INDEX, "strains": truth}, fh, indent=1)
    print(os.path.join(outdir, "db"))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "synthetic")
