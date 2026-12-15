#!/usr/bin/env python3
"""
规则三轮（C=O 受体 + 七元环 + B–N 键）：从新全集里抽排序池，能复用 score2 的 xtb 结果就复用。

  新全集 free3_all.csv（mr-gen free-gen --all --acceptor both --hept 1 --bn --id-prefix G）
  → 随机抽 --n 个（固定种子，和 score2 的 free 组一样是均匀随机）+ 4 个文献分子（DABNA-1、DOBNA、OBN、DiKTa，
    只加在新全集里的；它们本来就在全集里，相当于"指定抽中"）
  → 写 pool_in.csv（id,smiles，全部要排序的）、todo_in.csv（还没算过的）、reuse_out.csv（score2 里算过的，
    按规范 SMILES 对上，xtb 结果逐字节相同：同一个 RDKit 构象种子、同一个 xtb）。
用法：python3 scripts/rules3/make_pool.py free3_all.csv ../score2/all_out.csv --outdir . --n 600 --seed 1
"""
import argparse, os
import pandas as pd
from rdkit import Chem
from mr_gen.coregen import rank2


def canon(s):
    m = Chem.MolFromSmiles(s)
    return Chem.MolToSmiles(m) if m else s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("all"); ap.add_argument("old_out"); ap.add_argument("--outdir", default=".")
    ap.add_argument("--n", type=int, default=600); ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    d = pd.read_csv(a.all)
    pick = d.sample(n=a.n, random_state=a.seed)
    known = {canon(s): k for k, s in rank2.ALL_KNOWN.items()}
    kn = d[d.smiles.isin(known)]
    print("文献分子在新全集里：", {known[s]: i for s, i in zip(kn.smiles, kn.id)},
          "不在：", sorted(set(known.values()) - {known[s] for s in kn.smiles}))
    pool = pd.concat([pick, kn]).drop_duplicates("id")
    pool[["id", "smiles"]].to_csv(os.path.join(a.outdir, "pool_in.csv"), index=False)
    old = pd.read_csv(a.old_out)
    old["c"] = old.smiles.map(canon)
    m = pool.merge(old.drop(columns=["id", "smiles"]), left_on="smiles", right_on="c", how="inner").drop(columns=["c"])
    m = m[m.status == "ok"]
    keep = [c for c in old.columns if c != "c"]
    m[keep].to_csv(os.path.join(a.outdir, "reuse_out.csv"), index=False)
    pool[~pool.id.isin(m.id)][["id", "smiles"]].to_csv(os.path.join(a.outdir, "todo_in.csv"), index=False)
    print(f"全集 {len(d)}，池 {len(pool)}，复用 {len(m)}，要算 {len(pool) - len(m)}")
    print(pool.groupby(["acc", "hept"]).size().to_string(), "\nB–N 键：", int((pool.BN > 0).sum()))


if __name__ == "__main__":
    main()
