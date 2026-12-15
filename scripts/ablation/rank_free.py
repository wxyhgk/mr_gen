#!/usr/bin/env python3
"""
消融实验的排序和统计：只按物理目标排序，再看 MR 规则是不是"自己冒出来"。

排序（不看任何 MR 定义）：
  门槛只有一个：f1 ≥ 0.1（S1 要亮，不然不发光），外加 xtb 正常算完、T1 也算出来。
  分数 = 三个物理量的百分位平均（越小越好）：
     lam     S0↔T1 重组能（meV，小 → 发射窄）
     dEST    sTDA 的 S1−T1（eV，小 → 反向系间窜越快；只做相对比较）
     olap_HL HOMO/LUMO 在原子上的重叠（小 → 电荷转移成分、ΔEST 小）
  去掉的主程序门槛：d_HL ≤ 2.5 Å、plane_rms ≤ 0.8 Å、core_H/L ≥ 0.9、|S1_amp| ≥ 0.8、B_pyr < 5°。
  这些都是看着已知 MR 母核定的（或含"母核骨架"概念），留着就等于把答案告诉了程序。
统计：
  前 50、前 100、前 5% 里 R1/R2/R3/MR_all 的比例 vs 全样本（随机基线），倍数和 Fisher 单侧 p 值；
  每个物理量单独区分 MR_all 的 AUC；已知母核在样本里的名次。
用法：python3 scripts/ablation/rank_free.py sample_out.csv sample.csv --known validation/known_out.csv --outdir .
（sample.csv 来自 mr-gen free-gen --all 再抽样，sample_out.csv 来自 mr-gen xtb-screen）
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
from rdkit import Chem

MET = ["lam", "dEST", "olap_HL"]
LAB = ["R1_alt", "R2_para", "R3", "MR_all"]


def auc(pos, neg):
    """pos 比 neg 小（更好）的概率"""
    u, _ = mannwhitneyu(neg, pos, alternative="two-sided")
    return u / (len(pos) * len(neg))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("sample")
    ap.add_argument("--known"); ap.add_argument("--outdir", default=".")
    a = ap.parse_args()
    o = pd.read_csv(a.out); s = pd.read_csv(a.sample)
    d = s.merge(o.drop(columns=["smiles"]), on="id")
    n0 = len(d)
    d = d[(d.status == "ok") & d.lam.notna() & d.dEST.notna()].copy()
    n1 = len(d)
    d = d[d.f1 >= 0.1].copy()
    n2 = len(d)
    for m in MET:
        d["p_" + m] = d[m].rank(pct=True)
    d["score"] = d[["p_" + m for m in MET]].mean(axis=1)
    d = d.sort_values("score").reset_index(drop=True); d["rank"] = d.index + 1
    lines = [f"样本 {n0}；xtb 正常算完 {n1}；f1≥0.1 {n2}（排序池）"]

    base = d[LAB].mean()
    lines.append("\n随机基线（排序池里的比例）：" + "  ".join(f"{k} {base[k]*100:.1f}%" for k in LAB))
    rows = []
    for name, top in [("前 50", d.head(50)), ("前 100", d.head(100)), ("前 5%", d.head(max(1, round(0.05 * len(d)))))]:
        rest = d.iloc[len(top):]
        for k in LAB:
            a1 = int(top[k].sum()); b1 = len(top) - a1; c1 = int(rest[k].sum()); d1 = len(rest) - c1
            p = fisher_exact([[a1, b1], [c1, d1]], alternative="greater")[1]
            fr = top[k].mean()
            rows.append(dict(set=name, n=len(top), label=k, top_frac=round(fr, 3), base=round(base[k], 3),
                             fold=round(fr / base[k], 2) if base[k] else np.nan, p=p))
    enr = pd.DataFrame(rows)
    lines.append("\n富集：\n" + enr.to_string(index=False))

    lines.append("\n单个物理量区分 MR_all 的 AUC（>0.5 表示 MR 分子这一项更小/更好）：")
    pos = d[d.MR_all == 1]; neg = d[d.MR_all == 0]
    for m in MET + ["score"]:
        lines.append(f"  {m:8s} AUC {auc(pos[m].values, neg[m].values):.3f}   中位数 MR {pos[m].median():.3f} / 非 MR {neg[m].median():.3f}")

    lines.append("\n单看一个物理量排序，前 50 名里的比例：")
    for m in MET:
        t = d.sort_values(m).head(50)
        lines.append(f"  只按 {m:8s}: MR_all {t.MR_all.mean()*100:.0f}%  R3 {t.R3.mean()*100:.0f}%  R1 {t.R1_alt.mean()*100:.0f}%  d_HL>2.5Å {(t.d_HL>2.5).mean()*100:.0f}%")

    def bemb(smi):
        mm = Chem.MolFromSmiles(smi); b = [x for x in mm.GetAtoms() if x.GetSymbol() == "B"][0]
        return int(all(mm.GetBondBetweenAtoms(b.GetIdx(), y.GetIdx()).IsInRing() for y in b.GetNeighbors()))
    d["B_embedded"] = d.smiles.map(bemb)
    lines.append("\nB 是否三面都在环里（没挂苯基）：")
    for name, g in [("前 24", d.head(24)), ("前 50", d.head(50)), ("前 100", d.head(100)), ("全池", d)]:
        lines.append(f"  {name}: B 嵌入 {g.B_embedded.mean()*100:.0f}%  MR_all {g.MR_all.mean()*100:.0f}%  d_HL>2.5Å {(g.d_HL>2.5).mean()*100:.0f}%")
    e = d[d.B_embedded == 1]
    lines.append(f"  嵌入 B 的分子共 {len(e)} 个，其中 MR_all {e.MR_all.mean()*100:.0f}%；它们里排最前 20 个中 MR_all {e.head(20).MR_all.mean()*100:.0f}%")

    lines.append("\n五元环：")
    for p in sorted(d.pent.unique()):
        g = d[d.pent == p]
        lines.append(f"  五元环 {p} 个：{len(g)} 个分子，MR_all {g.MR_all.mean()*100:.1f}%，"
                     f"前 100 里占 {int((d.head(100).pent == p).sum())}，score 中位数 {g.score.median():.3f}")

    lines.append("\n已知母核在排序池里的名次（共 %d）：" % len(d))
    for kid, nm in [("F00073", "DABNA-1"), ("F00009", "DOBNA"), ("F00014", "OBN")]:
        r = d[d.id == kid]
        lines.append(f"  {nm}: " + (f"第 {int(r['rank'].iloc[0])} 名（score {r.score.iloc[0]:.3f}，spike={int(r.spike.iloc[0])}）" if len(r) else "不在池里"))
    if a.known:
        k = pd.read_csv(a.known)
        k = k[k.id.isin(["nuDABNA_core", "CzBN"])]
        for _, r in k.iterrows():
            ps = [(d[m] < r[m]).mean() for m in MET]
            sc = np.mean([(d[m] <= r[m]).mean() for m in MET])
            would = int((d.score < sc).sum()) + 1
            lines.append(f"  {r.id}（不在本空间里，只做参照）: 按同一把尺子算 score {sc:.3f}，约排第 {would} 名")

    os.makedirs(a.outdir, exist_ok=True)
    d.to_csv(os.path.join(a.outdir, "ranked_free.csv"), index=False)
    enr.to_csv(os.path.join(a.outdir, "enrichment.csv"), index=False)
    open(os.path.join(a.outdir, "summary.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
