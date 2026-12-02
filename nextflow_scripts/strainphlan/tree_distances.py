#!/usr/bin/env python3
"""Pairwise phylogenetic distances between the tips of a StrainPhlAn tree.

Each distance is the patristic distance (sum of branch lengths on the path between
two tips) divided by the tree's total branch length: the normalised phylogenetic
distance (nGD) that StrainPhlAn's strain_transmission.py uses (its tree_pairwisedist
with normalise=True). Standard library only, so it runs and is tested anywhere.

Outputs
  --out-long    clade, tip1, tip2, ngd, tip1_type, tip2_type   (each pair once)
  --out-matrix  square matrix, tips sorted
  --out-tips    clade, tip, type   (type = sample | reference)
"""
import argparse
import sys


class Node:
    __slots__ = ("name", "length", "children", "parent")

    def __init__(self):
        self.name = ""
        self.length = None
        self.children = []
        self.parent = None


def tokenize(s):
    i, n = 0, len(s)
    while i < n:
        c = s[i]
        if c.isspace():
            i += 1
        elif c == "[":  # comment
            j = s.find("]", i)
            if j < 0:
                raise ValueError("unterminated [comment] in Newick")
            i = j + 1
        elif c in "(),:;":
            yield c
            i += 1
        elif c == "'":
            j, buf = i + 1, []
            while j < n:
                if s[j] == "'" and j + 1 < n and s[j + 1] == "'":
                    buf.append("'")
                    j += 2
                elif s[j] == "'":
                    break
                else:
                    buf.append(s[j])
                    j += 1
            if j >= n:
                raise ValueError("unterminated quoted label in Newick")
            yield ("LABEL", "".join(buf))
            i = j + 1
        else:
            j = i
            while j < n and s[j] not in "(),:;[" and not s[j].isspace():
                j += 1
            yield ("LABEL", s[i:j])
            i = j


def parse_newick(text):
    root = Node()
    cur = root
    expect_length = False
    for tok in tokenize(text.strip()):
        if tok == "(":
            child = Node()
            child.parent = cur
            cur.children.append(child)
            cur = child
        elif tok == ",":
            if cur.parent is None:
                raise ValueError("unexpected ',' at the root of the Newick string")
            sib = Node()
            sib.parent = cur.parent
            cur.parent.children.append(sib)
            cur = sib
        elif tok == ")":
            if cur.parent is None:
                raise ValueError("unbalanced ')' in Newick")
            cur = cur.parent
        elif tok == ":":
            expect_length = True
        elif tok == ";":
            break
        else:
            _, val = tok
            if expect_length:
                cur.length = float(val)
                expect_length = False
            else:
                cur.name = val
    if cur is not root:
        raise ValueError("unbalanced parentheses in Newick")
    return root


def all_nodes(root):
    stack, out = [root], []
    while stack:
        n = stack.pop()
        out.append(n)
        stack.extend(n.children)
    return out


def leaf_distances(root):
    nodes = all_nodes(root)
    leaves = [n for n in nodes if not n.children]
    names = [l.name for l in leaves]
    if any(not x for x in names):
        raise ValueError("tree has unlabelled tips")
    if len(set(names)) != len(names):
        raise ValueError("tree has duplicate tip labels")
    adj = {id(n): [] for n in nodes}
    for n in nodes:
        if n.parent is not None:
            w = n.length or 0.0
            adj[id(n)].append((n.parent, w))
            adj[id(n.parent)].append((n, w))
    leaf_ids = {id(l): l.name for l in leaves}
    dist = {}
    for l in leaves:
        d = {l.name: 0.0}
        seen = {id(l)}
        stack = [(l, 0.0)]
        while stack:
            node, acc = stack.pop()
            for nb, w in adj[id(node)]:
                if id(nb) in seen:
                    continue
                seen.add(id(nb))
                if id(nb) in leaf_ids:
                    d[leaf_ids[id(nb)]] = acc + w
                stack.append((nb, acc + w))
        dist[l.name] = d
    total = sum(n.length for n in nodes if n.length)
    return names, dist, total


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tree", required=True)
    p.add_argument("--clade", required=True)
    p.add_argument("--reference-names", default="", help="file, one reference tip name per line")
    p.add_argument("--out-long", required=True)
    p.add_argument("--out-matrix", required=True)
    p.add_argument("--out-tips", required=True)
    a = p.parse_args(argv)

    refs = set()
    if a.reference_names:
        with open(a.reference_names) as fh:
            refs = {l.strip() for l in fh if l.strip()}
    with open(a.tree) as fh:
        root = parse_newick(fh.read())
    names, dist, total = leaf_distances(root)
    if total <= 0:
        sys.exit(f"ERROR: tree {a.tree} has zero total branch length")
    names = sorted(names)
    kind = {n: ("reference" if n in refs else "sample") for n in names}

    with open(a.out_tips, "w") as fh:
        fh.write("clade\ttip\ttype\n")
        for n in names:
            fh.write(f"{a.clade}\t{n}\t{kind[n]}\n")
    with open(a.out_long, "w") as fh:
        fh.write("clade\ttip1\ttip2\tngd\ttip1_type\ttip2_type\n")
        for i, x in enumerate(names):
            for y in names[i + 1:]:
                fh.write(f"{a.clade}\t{x}\t{y}\t{dist[x][y] / total:.6g}\t{kind[x]}\t{kind[y]}\n")
    with open(a.out_matrix, "w") as fh:
        fh.write("\t".join(["ID"] + names) + "\n")
        for x in names:
            fh.write("\t".join([x] + [f"{dist[x][y] / total:.6g}" for y in names]) + "\n")


if __name__ == "__main__":
    main()
