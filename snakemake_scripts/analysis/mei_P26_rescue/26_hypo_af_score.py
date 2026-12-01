#!/usr/bin/env python
"""Score ColabFold complex predictions and read each against its controls.

Per complex (rank-1 model): iptm, ptm, mean pLDDT, mean inter-chain PAE (both directions).
Per real pair: the matched shuffled control's iptm, delta, and the iptm distribution of the
unrelated wMel set. 'verdict' is only a triage label: supported needs iptm >= 0.6 AND
beating the shuffled control by >= 0.1 AND exceeding every unrelated pair. A low score is
no evidence against an interaction. Also summarises the focus monomer's pLDDT bands.
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd


def load(raw, name):
    f = sorted(glob.glob(os.path.join(raw, f"{name}_scores_rank_001_*.json")))
    return json.load(open(f[0])) if f else None


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", required=True)
    p.add_argument("--raw", required=True)
    p.add_argument("--monomer_json", default="")
    p.add_argument("--out", required=True)
    p.add_argument("--out_monomer", required=True)
    a = p.parse_args()
    m = pd.read_csv(a.manifest, sep="\t")

    recs = []
    for r in m.itertuples():
        j = load(a.raw, r.name)
        d = dict(name=r.name)
        if j is None:
            d["status"] = "missing"
        else:
            pae = np.array(j["pae"])
            la = r.len_a
            d.update(status="ok", iptm=j.get("iptm"), ptm=j.get("ptm"),
                     mean_plddt=float(np.mean(j["plddt"])),
                     interchain_pae=float((pae[:la, la:].mean() + pae[la:, :la].mean()) / 2))
        recs.append(d)
    df = m.merge(pd.DataFrame(recs), on="name")

    ctrl = df[df.kind == "control"].set_index("control_for")["iptm"]
    unrel = df[df.kind == "unrelated"]["iptm"].dropna()
    df["shuffled_control_iptm"] = df["name"].map(ctrl)
    df["delta_vs_shuffled"] = df["iptm"] - df["shuffled_control_iptm"]
    df["unrelated_max_iptm"] = unrel.max() if len(unrel) else np.nan
    df["unrelated_mean_iptm"] = unrel.mean() if len(unrel) else np.nan

    def verdict(r):
        if r.kind not in ("homodimer", "partner", "host") or r.status != "ok":
            return ""
        ok = (r.iptm >= 0.6 and (pd.isna(r.delta_vs_shuffled) or r.delta_vs_shuffled >= 0.1)
              and (pd.isna(r.unrelated_max_iptm) or r.iptm > r.unrelated_max_iptm))
        return "supported" if ok else ("gray" if r.iptm >= 0.4 else "no_support")

    df["verdict"] = df.apply(verdict, axis=1)
    df.sort_values(["kind", "iptm"], ascending=[True, False]).to_csv(a.out, sep="\t", index=False)

    mono = {}
    if a.monomer_json and os.path.exists(a.monomer_json):
        j = json.load(open(a.monomer_json))
        pl = np.array(j["plddt"])
        mono = {"n_aa": len(pl), "mean_plddt": round(float(pl.mean()), 1),
                "frac_gt90": round(float((pl > 90).mean()), 2), "frac_70_90": round(float(((pl > 70) & (pl <= 90)).mean()), 2),
                "frac_50_70": round(float(((pl > 50) & (pl <= 70)).mean()), 2), "frac_lt50": round(float((pl <= 50).mean()), 2),
                "ptm": j.get("ptm"), "mean_pae": round(float(np.mean(j["pae"])), 1) if "pae" in j else None}
    pd.DataFrame([mono]).to_csv(a.out_monomer, sep="\t", index=False)
    print(df[df.kind != "control"][["name", "kind", "iptm", "shuffled_control_iptm", "verdict"]].to_string())


if __name__ == "__main__":
    main()
