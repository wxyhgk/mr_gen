#!/usr/bin/env python3
"""
2,000 个一轮：score3 排完后，找以前几轮没见过的轨道 MR 母核。
母核 = 含 B 的稠环骨架（xtb_screen.skeleton_atoms：并环原子 + 环上杂原子），去掉外围苯基后的规范 SMILES。
"以前见过" = score2 free 组、只保留 B 一轮里按轨道判定是 MR 的分子的母核。
用法：python3 new_cores.py ranked3_run2k.csv --old ranked3_score2free.csv ranked3_rulesB.csv --out results [--n 8]
"""
import argparse, os
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw
from mr_gen.coregen.xtb_screen import skeleton_atoms
from mr_gen.coregen import rank2


def core(smi):
    m = Chem.MolFromSmiles(smi)
    return Chem.MolFragmentToSmiles(m, skeleton_atoms(m), canonical=True)


def orb_mr(d):
    return (d.A_alt >= rank2.A_MIN) & (d.S_sep >= rank2.S_MIN)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ranked"); ap.add_argument("--old", nargs="+", required=True)
    ap.add_argument("--out", default="results"); ap.add_argument("--n", type=int, default=8)
    a = ap.parse_args()
    r = pd.read_csv(a.ranked)
    old = pd.concat([pd.read_csv(f) for f in a.old])
    seen = set(old[orb_mr(old)].smiles.map(core))
    seen_mol = set(old.smiles.map(lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s))))
    m = r[orb_mr(r)].copy()
    m["core"] = m.smiles.map(core)
    m["new_core"] = ~m.core.isin(seen)
    m["new_mol"] = ~m.smiles.map(lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s))).isin(seen_mol)
    m.to_csv(os.path.join(a.out, "orbital_mr_run2k.csv"), index=False)
    nc = m[m.new_core & m.orb_gate].sort_values("rank")
    L = [f"轨道 MR {len(m)} 个（过门槛 {int(m.orb_gate.sum())}），母核 {m.core.nunique()} 种；以前没见过的母核 {m[m.new_core].core.nunique()} 种"
         f"（{int(m.new_core.sum())} 个分子，过门槛的 {len(nc)} 个）；结构判定也算 MR 的 {int(m.MR_all.sum())} 个",
         "新母核里过门槛的，按名次：" + "，".join(f"#{x.rank} {x.id}{'' if x.MR_all else '（结构不算 MR）'} fwhm {x.fwhm:.0f} dEST {x.dEST:.2f}"
                                       for x in nc.head(a.n).itertuples())]
    txt = "\n".join(L); print(txt)
    open(os.path.join(a.out, "new_cores.txt"), "w").write(txt + "\n")
    top = nc.head(a.n)
    if len(top):
        Draw.MolsToGridImage([Chem.MolFromSmiles(s) for s in top.smiles], molsPerRow=4, subImgSize=(300, 260),
                             legends=[f"#{x.rank} {x.id} A={x.A_alt:.2f}{' MR(struct)' if x.MR_all else ''}" for x in top.itertuples()]
                             ).save(os.path.join(a.out, "new_cores_top.png"))


if __name__ == "__main__":
    main()
