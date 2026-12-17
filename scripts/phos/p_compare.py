#!/usr/bin/env python3
"""
含 P 分子和只用 B 的分子放进同一个池子用 score3 排，看 P 排在哪、物性差在哪。
  python3 p_compare.py ranked3_BP.csv xtb_out_P.csv xtb_out_B.csv [...] --out dir [--nP 6 --nB 4]
P 分子按 id 开头的 "P" 认（free-gen --phos --id-prefix P）。输出 p_vs_b.txt、p_vs_b.png。
"""
import argparse, os
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw

PROPS = ["A_alt", "S_sep", "fwhm", "dEST", "S1", "f1", "d_HL", "OH_aff", "lam"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ranked"); ap.add_argument("outs", nargs="+")
    ap.add_argument("--out", default="."); ap.add_argument("--nP", type=int, default=6); ap.add_argument("--nB", type=int, default=4)
    a = ap.parse_args()
    r = pd.read_csv(a.ranked)
    x = pd.concat([pd.read_csv(f) for f in a.outs]).drop_duplicates("id")
    extra = [c for c in PROPS if c not in r and c in x]
    r = r.merge(x[["id"] + extra], on="id", how="left")
    r["isP"] = r.id.str.startswith("P")
    g = r[r.orb_gate]
    L = [f"合池 {len(r)}（含 P {int(r.isP.sum())}，只用 B {int((~r.isP).sum())}）；过门槛 {len(g)}："
         f"含 P {int(g.isP.sum())}（{g.isP.sum()/max(r.isP.sum(),1)*100:.1f}%），只用 B {int((~g.isP).sum())}（{(~g.isP).sum()/max((~r.isP).sum(),1)*100:.1f}%）"]
    gP = g[g.isP]
    if len(gP):
        L.append("门槛内含 P 的名次（合池）：" + "，".join(f"{x.id} #{x.rank}" for x in gP.itertuples()))
    top50 = r.nsmallest(50, "rank")
    L.append(f"合池前 50 里含 P {int(top50.isP.sum())} 个")
    L.append("中位数（全部 / 门槛内）：")
    for c in PROPS:
        if c in r:
            L.append(f"  {c}: P {r[r.isP][c].median():.2f} / {gP[c].median() if len(gP) else float('nan'):.2f}；"
                     f"B {r[~r.isP][c].median():.2f} / {g[~g.isP][c].median():.2f}")
    txt = "\n".join(L); print(txt)
    os.makedirs(a.out, exist_ok=True)
    open(os.path.join(a.out, "p_vs_b.txt"), "w").write(txt + "\n")
    pick = pd.concat([gP.nsmallest(a.nP, "rank"), g[~g.isP].nsmallest(a.nB, "rank")])
    if len(pick):
        ms = [Chem.MolFromSmiles(s) for s in pick.smiles]
        lab = [f"#{x.rank} {x.id} A={x.A_alt:.2f} fwhm={x.fwhm:.0f}" for x in pick.itertuples()]
        Draw.MolsToGridImage(ms, molsPerRow=4, subImgSize=(300, 260), legends=lab).save(os.path.join(a.out, "p_vs_b.png"))


if __name__ == "__main__":
    main()
