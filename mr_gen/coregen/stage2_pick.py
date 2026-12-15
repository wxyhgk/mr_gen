#!/usr/bin/env python3
"""
第一轮（不算 T1）结果 → 挑进第二轮的分子。
  过门槛（同 rank.py）后，按 ΔEST 和 HOMO/LUMO 重叠两项百分位平均排序，取前 N 个，
  再给其中前 --cz-top 个里含 N-苯基的母核加上咔唑闭环变体（coregen.cz_variants），一起进第二轮（含 T1 重组能）。
  --full-gate：门槛里再加 d_HL ≤ 2.5 Å 和 plane_rms ≤ 0.8 Å（run_p9 那一轮的挑法，原来是单独的 pick2.py）。
用法：
  mr-gen stage2-pick s1_out.csv stage1_meta.csv stage2_in.csv --n 300 --cz-top 60
  mr-gen stage2-pick s1_out.csv prod_r9_noS.csv stage2_in.csv --n 250 --cz-top 40 --full-gate   # = 原 run_p9/pick2.py
"""
import argparse

import pandas as pd
from rdkit import Chem

from .coregen import cz_variants
from .rank import gate


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("s1"); ap.add_argument("meta"); ap.add_argument("out")
    ap.add_argument("--n", type=int, default=300); ap.add_argument("--cz-top", type=int, default=60)
    ap.add_argument("--full-gate", action="store_true", help="门槛里也要 d_HL ≤ 2.5 和 plane_rms ≤ 0.8")
    a = ap.parse_args(argv)
    d = pd.read_csv(a.s1); n_all = len(d); d = d[d.status == "ok"].copy()
    m = pd.read_csv(a.meta)[["id", "kind", "rings", "cz"]]
    d = d.merge(m, on="id", how="left")
    g1 = gate(d, full=False)
    g = gate(d, full=True) if a.full_gate else g1
    if a.full_gate:
        print("all", n_all, "ok", len(d), "gate1", int(g1.sum()), "full gate", int(g.sum()))
    d = d[g].copy()
    d["s1score"] = (d.dEST.rank(pct=True) + d.olap_HL.rank(pct=True)) / 2
    d = d.sort_values("s1score").head(a.n)
    rows = [dict(id=r.id, smiles=r.smiles, kind=r.kind, rings=r.rings, cz=r.cz) for r in d.itertuples()]
    seen = {r["smiles"] for r in rows}
    k = 0
    for r in list(rows)[:a.cz_top]:
        mol = Chem.MolFromSmiles(r["smiles"])
        for j, s in enumerate(sorted(cz_variants(mol))):
            if s in seen: continue
            seen.add(s); rows.append(dict(id=f"{r['id']}cz{j}", smiles=s, kind=r["kind"], rings=r["rings"], cz=1)); k += 1
    pd.DataFrame(rows).to_csv(a.out, index=False)
    print("gated", int(d.shape[0]), "picked", a.n, "cz variants", k, "total", len(rows))


if __name__ == "__main__":
    main()
