#!/usr/bin/env python
"""Build the ColabFold complex set for one focus protein.

Complexes (chains joined by ':' in the FASTA, ColabFold's multimer syntax):
  homodimer   focus:focus
  partner     focus:<wMel protein>   partners = products matching --partner_regex,
                                     mobile-element neighbours listed in hits_context.tsv,
                                     and any --extra_partners locus tags
  host        focus:<host protein>   from --host_fasta (optional)
  control     focus:<shuffled copy of each partner>   (same length and composition)
  unrelated   focus:<n random wMel proteins>          (not partners, <= --max_len aa)
AlphaFold gives confident-looking interfaces to unrelated pairs, so read every real
pair against its shuffled control and the unrelated set (see 26_hypo_af_score.py).
"""
import argparse
import gzip
import random
import re

import pandas as pd

MOBILE = re.compile(r"phage|baseplate|terminase|capsid|portal|integrase|transposase|"
                    r"recombinase|resolvase|Rpn|insertion|IS\d", re.I)


def read_fasta(path):
    seqs, name = {}, None
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name and line:
                seqs[name].append(line.replace("*", ""))
    return {k: "".join(v) for k, v in seqs.items()}


def products(gtf):
    out = {}
    op = gzip.open if gtf.endswith(".gz") else open
    with op(gtf, "rt") as f:
        for line in f:
            q = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(q) != 9 or q[2] != "CDS":
                continue
            m = re.search(r'locus_tag[ =]"?([^";]+)', q[8])
            pr = re.search(r'product[ =]"?([^";]+)', q[8])
            if m and pr:
                out.setdefault(m.group(1), pr.group(1))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gtf", required=True)
    p.add_argument("--proteome_faa", required=True)
    p.add_argument("--context", required=True, help="hits_context.tsv")
    p.add_argument("--focus", required=True)
    p.add_argument("--partner_regex", default=r"VirD4|VirB|type IV secretion|type IV coupling")
    p.add_argument("--extra_partners", default="", help="comma-separated wMel locus tags")
    p.add_argument("--host_fasta", default="")
    p.add_argument("--n_unrelated", type=int, default=5)
    p.add_argument("--max_len", type=int, default=600)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--out_fasta", required=True)
    p.add_argument("--out_tsv", required=True)
    a = p.parse_args()

    rng = random.Random(a.seed)
    prot = read_fasta(a.proteome_faa)
    prod = products(a.gtf)
    if a.focus not in prot:
        raise SystemExit(f"focus {a.focus} not in {a.proteome_faa}")
    fs = prot[a.focus]

    partners = {t: "virulence/T4SS" for t, pr in prod.items()
                if t in prot and t != a.focus and re.search(a.partner_regex, pr, re.I)}
    ctx = pd.read_csv(a.context, sep="\t")
    row = ctx[ctx["locus_tag"] == a.focus]
    if len(row) and isinstance(row.iloc[0].get("neighbours"), str):
        for item in row.iloc[0]["neighbours"].split(" | "):
            m = re.match(r"([^(]+)\([+-]\):(.*)", item.strip())
            if m and m.group(1) in prot and MOBILE.search(m.group(2)):
                partners.setdefault(m.group(1), "mobile neighbour")
    for t in filter(None, a.extra_partners.split(",")):
        if t not in prot:
            raise SystemExit(f"extra partner {t} not in proteome")
        partners.setdefault(t, "user")

    rows = []

    def add(name, kind, chain_b, seq_b, partner="", control_for=""):
        rows.append(dict(name=name, kind=kind, chain_a=a.focus, chain_b=chain_b, partner=partner,
                         partner_group=partners.get(partner, kind), control_for=control_for,
                         len_a=len(fs), len_b=len(seq_b), seq=f"{fs}:{seq_b}"))

    def shuffled(s):
        l = list(s)
        rng.shuffle(l)
        return "".join(l)

    add(f"{a.focus}__homodimer", "homodimer", a.focus, fs, partner=a.focus)
    add(f"{a.focus}__shuf_homodimer", "control", "shuffled_self", shuffled(fs), partner=a.focus,
        control_for=f"{a.focus}__homodimer")
    for t in sorted(partners):
        add(f"{a.focus}__{t}", "partner", t, prot[t], partner=t)
        add(f"{a.focus}__shuf_{t}", "control", f"shuffled_{t}", shuffled(prot[t]), partner=t,
            control_for=f"{a.focus}__{t}")
    if a.host_fasta:
        for h, s in read_fasta(a.host_fasta).items():
            h = re.sub(r"[^A-Za-z0-9_.-]", "_", h)
            add(f"{a.focus}__host_{h}", "host", f"host_{h}", s, partner=f"host_{h}")
            add(f"{a.focus}__shuf_host_{h}", "control", f"shuffled_host_{h}", shuffled(s),
                partner=f"host_{h}", control_for=f"{a.focus}__host_{h}")
    pool = sorted(t for t, s in prot.items()
                  if t != a.focus and t not in partners and 30 <= len(s) <= a.max_len)
    for t in rng.sample(pool, min(a.n_unrelated, len(pool))):
        add(f"{a.focus}__unrel_{t}", "unrelated", t, prot[t], partner=t)

    df = pd.DataFrame(rows)
    df.drop(columns="seq").to_csv(a.out_tsv, sep="\t", index=False)
    with open(a.out_fasta, "w") as o:
        for r in rows:
            o.write(f">{r['name']}\n{r['seq']}\n")
    print(f"{len(df)} complexes: {df.kind.value_counts().to_dict()}")
    print("partners:", partners)


if __name__ == "__main__":
    main()
