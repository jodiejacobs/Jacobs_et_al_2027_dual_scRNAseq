#!/usr/bin/env python
"""CDS nucleotide FASTA (5'->3', strand-corrected, stop codon included) by locus tag.

Reads the wMel CDS lines of the GTF/GFF and cuts them from the genome FASTA.
--loci is a TSV/list with a locus_tag column or one tag per line; omit it for every CDS.
"""
import argparse
import gzip
import re

import pandas as pd

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    seqs, name = {}, None
    with op(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gtf", required=True)
    p.add_argument("--genome", required=True)
    p.add_argument("--loci")
    p.add_argument("--prefixes", default="WD,GQX67")
    p.add_argument("--out", required=True)
    a = p.parse_args()
    prefixes = tuple(a.prefixes.split(","))
    genome = read_fasta(a.genome)

    want = None
    if a.loci:
        t = pd.read_csv(a.loci, sep="\t")
        want = set(t["locus_tag"]) if "locus_tag" in t else set(t.columns) | set(t.iloc[:, 0])

    cds = {}
    op = gzip.open if a.gtf.endswith(".gz") else open
    with op(a.gtf, "rt") as f:
        for line in f:
            q = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(q) != 9 or q[2] != "CDS":
                continue
            m = re.search(r'locus_tag[ =]"?([^";]+)', q[8])
            if not m or not m.group(1).startswith(prefixes) or (want and m.group(1) not in want):
                continue
            cds.setdefault(m.group(1), []).append((q[0], int(q[3]), int(q[4]), q[6]))

    n = 0
    with open(a.out, "w") as o:
        for tag, parts in cds.items():
            chrom, strand = parts[0][0], parts[0][3]
            seq = "".join(genome[chrom][s - 1:e] for _, s, e, _ in sorted(parts, key=lambda x: x[1]))
            if strand == "-":
                seq = seq.translate(COMP)[::-1]
            o.write(f">{tag}\n{seq}\n")
            n += 1
    if want and n != len(want):
        print(f"WARNING: {len(want)} loci requested, {n} written; missing: {sorted(want - set(cds))}")
    print(f"{n} CDS written to {a.out}")


if __name__ == "__main__":
    main()
