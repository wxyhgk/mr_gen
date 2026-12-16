#!/usr/bin/env python3
"""
看 HOMO/LUMO 是不是 MR 型（原子间交替），不靠结构规则。

xtb_screen 没存轨道，这里用同一个 RDKit 构象种子重新做 S0 优化（--molden），几何和原来一样
（顺便核对 d_HL 和原结果一致）。每个原子 i 上 HOMO、LUMO 的权重 wH_i、wL_i（各自归一化），
在母核骨架（含 B 的稠环体系）上取差值 Δ_i = wH_i − wL_i，算两个数：

  交替度 A = Σ_键(i,j) −Δ_iΔ_j / Σ_键 |Δ_iΔ_j|      （只算骨架内相邻原子；−1..1）
      MR 型：HOMO 大的原子旁边是 LUMO 大的原子，相邻原子 Δ 符号相反 → A 接近 +1
      成块分开（CT 型）：一整块都是 HOMO 多，相邻原子同号 → A 偏负
  分离度 S = ½ Σ_i |wH_i − wL_i|（全分子；0 = 两轨道分布一样，1 = 完全不重叠）
      S 很小说明 HOMO、LUMO 落在同一批原子上（普通芳烃那种），也不是 MR

用法：python3 orbital_mr.py ranked.csv ids.csv out.csv --nproc 4 --workdir /tmp/orb
"""
import argparse, os, shutil, sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
from rdkit import Chem
from mr_gen.common import embed_uff
from mr_gen.coregen.xtb_screen import run, read_xyz, molden_weights, skeleton_atoms


def metrics(mol, X, wH, wL):
    skel = set(skeleton_atoms(mol))
    D = wH - wL
    num = den = 0.0
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in skel and j in skel:
            p = D[i] * D[j]; num += -p; den += abs(p)
    A = num / den if den > 0 else 0.0
    S = 0.5 * np.abs(D).sum()
    cH = (wH[:, None] * X).sum(0); cL = (wL[:, None] * X).sum(0)
    return dict(A=round(A, 3), S=round(float(S), 3), d_HL_re=round(float(np.linalg.norm(cH - cL)), 3),
                core_H=round(float(wH[list(skel)].sum()), 3), core_L=round(float(wL[list(skel)].sum()), 3))


def one(args):
    rid, smi, wd = args
    d = os.path.join(wd, rid); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    res = dict(id=rid)
    try:
        mol = embed_uff(Chem.MolFromSmiles(smi), seed=7)
        Chem.MolToXYZFile(mol, os.path.join(d, "in.xyz"))
        nel = sum(a.GetAtomicNum() for a in mol.GetAtoms())
        run(["xtb", "in.xyz", "--opt", "--gfn", "2", "--molden"], d, "s0.out")
        X = read_xyz(os.path.join(d, "xtbopt.xyz"))
        wH, wL, _, _ = molden_weights(os.path.join(d, "molden.input"), nel)
        res.update(metrics(mol, X, wH, wL))
        np.savez(os.path.join(wd, rid + ".npz"), wH=wH, wL=wL, X=X)
    except Exception as e:
        res["err"] = str(e)[:100]
    shutil.rmtree(d, ignore_errors=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ranked"); ap.add_argument("ids"); ap.add_argument("out")
    ap.add_argument("--nproc", type=int, default=4); ap.add_argument("--workdir", default="/tmp/orb")
    a = ap.parse_args()
    r = pd.read_csv(a.ranked); ids = set(pd.read_csv(a.ids).id)
    todo = [(x.id, x.smiles, a.workdir) for x in r.itertuples() if x.id in ids]
    os.makedirs(a.workdir, exist_ok=True)
    with Pool(a.nproc) as p:
        out = p.map(one, todo, chunksize=1)
    pd.DataFrame(out).to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
