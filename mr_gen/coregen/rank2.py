#!/usr/bin/env python3
"""
rank2：只用物理量的新打分（不写任何 B/N 结构规则），和旧打分放在一起比。

旧打分（消融实验那套，scripts/ablation/rank_free.py）：
  门槛 f1 ≥ 0.1；分数 = lam、dEST、olap_HL 三个百分位的平均（越小越好）。
  毛病：dEST 和 olap_HL 都奖励"HOMO、LUMO 离得远"，于是前排被长程给体–受体分子占满。

新打分（越小越好）：门槛仍只有 f1 ≥ 0.1，加上 xtb/Hessian 都正常算完。四项百分位等权平均
（四项和等权是先定好的，没有拿 MR 标签去调）：
  fwhm    发射半峰宽估计（meV，vibronic.py：Huang–Rhys + 室温低频模展宽）。取代单纯的 lam：
          同样的重组能，落在低频软模（苯基扭转）上的谱更宽。
  dEST    sTDA-xTB 的 S1−T1（eV），小 → 反向系间窜越快（只做相对比较）。
  d_HL    HOMO/LUMO 质心距离（Å）。长程电荷转移的分子 ΔEST 小，但振子强度小、受主体极化影响大、
          谱宽（溶剂/主体重组能 ∝ 偶极变化²，偶极变化 ≈ e·d_HL）。用连续的百分位，不设看着已知分子定的门槛。
  OH_aff  硼的氢氧根亲和能（kcal/mol，GFN2 + ALPB 水）。三配位硼的空 p 轨道怕水、怕亲核进攻，
          亲和越大越不稳。比单纯看硼"露出来多少"（B_sasa，只做参考）更靠谱：平面嵌入的 B 露得不少，
          但要锥化成四配位很费劲，所以亲和反而小（DABNA-1 20、BPh3 38、BMes3 18）。
  去掉了 olap_HL（它和 dEST 一样奖励长程 CT）。
score3（有 A_alt、S_sep 列时才算）：上面的新分数不变，前面加一道轨道门槛
  A_alt ≥ 0.7、S_sep ≥ 0.6（xtb_screen.orbital_alternation：HOMO/LUMO 在相邻原子上交替、两个轨道分得开）
  且 fwhm ≤ 150 meV。过门槛的排前面，门槛内按新分数。这三个数是看对照分子（已知 MR、长程 D–A）定的，
  不像四项权重那样完全没看 MR：门槛本身就是"轨道长得像 MR"的判据。
另给一个 Pareto 排名：四项上谁都不被别人全面压过的是第 1 层，依次往下；层内按新分数排。

MR 判定（沿用消融实验，只用来事后统计，不进打分；受体 = B，没有 B 时是环上的羰基碳）：
  R1_alt  受体与给体的最短路距离都是奇数，给体之间、受体之间都是偶数
  R2_para 凡是含杂原子的六元环，都恰好是一个受体 + 一个对位给体
  R3      有原子在两个以上 1,4-受体/给体环里（B 型：B 至少两个对位给体；DiKTa 型：N 有两个对位羰基）
  OH_aff 对羰基受体算的是 OH⁻ 加到羰基碳上的亲和能（xtb_screen 第 5 条）。
  MR_all = R1 且 R2 且 R3（结构判定）。
  有 A_alt、S_sep 列时另给 MR_orb = A_alt ≥ 0.7 且 S_sep ≥ 0.6（轨道判定）。用户定了两种都报：stats 给 MR_top（结构）、MRorb_top（轨道）、MRboth_top（两种都过）；
  结构判定还留着，生成时 free_gen 打的标签和它一致，可以对照。这里直接从 SMILES 算（mr_labels），与 free_gen 生成时打的标签一致（有测试）。

用法：mr-gen rank2 out.csv [out2.csv ...] --outdir dir [--name 名字] [--pool-file pools.csv --pool 组名]
  pools.csv 两列 id,pool：一个大的 xtb 结果里装着几组样本时，用它只挑其中一组排序。
"""
import argparse
import itertools
import os

import numpy as np
import pandas as pd
from rdkit import Chem

from ..common import acceptor_atoms

KNOWN = {
    "DABNA-1": "c1ccc(cc1)N1c2ccccc2B2c3ccccc3N(c3ccccc3)c3cccc1c23",
    "DOBNA": "c1ccc2c(c1)Oc1cccc3c1B2c1ccccc1O3",
    "OBN": "c1ccc(cc1)N1c2ccccc2B2c3ccccc3Oc3cccc1c23",
}
# 羰基受体的文献分子（DiKTa，也叫 QAO）：单独放，老测试要求 KNOWN 里的都是 B 嵌入型
KNOWN_CO = {"DiKTa": "O=C1c2ccccc2N2c3ccccc3C(=O)c3cccc1c32"}
ALL_KNOWN = {**KNOWN, **KNOWN_CO}
NEW_TERMS = ["fwhm", "dEST", "d_HL", "OH_aff"]
# 轨道门槛（score3）：HOMO/LUMO 要原子间交替（A_alt），两个轨道要分得开（S_sep），半峰宽设上限。
# 数值用只保留 B 一轮的对照定：结构 MR 8 个 A 0.77–0.98（1 个 0.01）、S 0.65–0.72，长程 D–A 的 A 中位 −0.43，
# B–N 普通 π–π* 的 S 中位 0.50；两轮 25 个结构 MR 的 fwhm 24–94 meV，上限 150 留了余量。
# 注意：score2 free 组 17 个结构 MR 里有 7 个 A < 0.7 或 S < 0.6（轨道铺到并上去的萘/菲上），
# 而 41 个结构上不算 MR 的过了门槛（多是咔唑并入的 DABNA 型、单臂 B–S/B–N）。两种判定对不上，见 docs。
A_MIN, S_MIN, FWHM_MAX = 0.7, 0.6, 150.0
OLD_TERMS = ["lam", "dEST", "olap_HL"]
LAB = ["R1_alt", "R2_para", "R3", "MR_all"]


def canon(smi):
    m = Chem.MolFromSmiles(smi)
    return Chem.MolToSmiles(m) if m else smi


KNOWN_CANON = {canon(s): k for k, s in ALL_KNOWN.items()}


def _skeleton(mol, b):
    """b：一个受体原子下标，或一组。返回含受体的稠环体系（共用键的环连成一片）。"""
    bset = {b} if isinstance(b, int) else set(b)
    rings = [set(r) for r in mol.GetRingInfo().AtomRings()]
    todo = [r for r in rings if r & bset]; seen = []; sk = set()
    while todo:
        r = todo.pop()
        if r in seen:
            continue
        seen.append(r); sk |= r
        todo += [r2 for r2 in rings if r2 not in seen and len(r & r2) >= 2]
    return sk


def mr_labels(smi):
    """从 SMILES 算 MR 标签。受体：一个 B；没有 B 时是环上的羰基碳（1 个或多个，DiKTa 型）。
    有两个以上 B、或找不到受体时全记 0。规则见文件头，和 free_gen.labels_multi 一致：
      R1_alt  受体–给体最短路都是奇数，给体–给体、受体–受体都是偶数
      R2_para 凡是含杂原子的六元环，都恰好是一个受体 + 一个对位给体
      R3      有一个原子（受体或给体）同时在两个以上的 1,4-受体/给体环里（B 型 = B 有两个对位给体，
              DiKTa 型 = N 有两个对位羰基）
    B_embedded：B 的三个键都在环里（羰基受体记 0）。"""
    mol = Chem.MolFromSmiles(smi)
    out = dict(R1_alt=0, n_para=0, R2_para=0, R3=0, MR_all=0, B_embedded=0)
    acc = acceptor_atoms(mol)
    bs = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "B"]
    if not acc or len(bs) > 1:
        return out
    if bs:
        batom = mol.GetAtomWithIdx(bs[0])
        out["B_embedded"] = int(all(mol.GetBondBetweenAtoms(bs[0], n.GetIdx()).IsInRing() for n in batom.GetNeighbors()))
    sk = _skeleton(mol, acc)
    if not sk:
        return out
    xs = [i for i in sk if mol.GetAtomWithIdx(i).GetSymbol() in ("N", "O", "S", "Se")]
    D = Chem.GetDistanceMatrix(mol)
    r1 = all(int(D[a, x]) % 2 == 1 for a in acc for x in xs) \
        and all(int(D[x, y]) % 2 == 0 for x, y in itertools.combinations(xs, 2)) \
        and all(int(D[x, y]) % 2 == 0 for x, y in itertools.combinations(acc, 2))
    hexes = [list(r) for r in mol.GetRingInfo().AtomRings() if len(r) == 6 and set(r) <= sk]
    het = set(xs) | set(acc)

    def para(u, w):
        return any(u in r and w in r and abs(r.index(u) - r.index(w)) == 3 for r in hexes)
    pairs = [(a, x) for a in acc for x in xs if para(a, x)]
    r2 = True
    for r in hexes:
        h = [v for v in r if v in het]
        if h and not (len(h) == 2 and sum(v in acc for v in h) == 1 and abs(r.index(h[0]) - r.index(h[1])) == 3):
            r2 = False
    cnt = {}
    for a, x in pairs:
        cnt[a] = cnt.get(a, 0) + 1; cnt[x] = cnt.get(x, 0) + 1
    out.update(R1_alt=int(r1), n_para=len(pairs), R2_para=int(r2), R3=int(max(cnt.values(), default=0) >= 2))
    out["MR_all"] = int(out["R1_alt"] and out["R2_para"] and out["R3"])
    return out


def pareto_layers(V):
    """V: n×k，全部越小越好。返回每行所在的非支配层（1 开始）。"""
    n = len(V); layer = np.zeros(n, int); left = np.arange(n); k = 1
    while len(left):
        sub = V[left]
        dom = np.zeros(len(left), bool)
        for i in range(len(left)):
            le = np.all(sub <= sub[i], axis=1) & np.any(sub < sub[i], axis=1)
            dom[i] = le.any()
        layer[left[~dom]] = k
        left = left[dom]; k += 1
    return layer


def prepare(df):
    """加标签、算新旧分数和 Pareto 层。返回进了排序池的 DataFrame。"""
    d = df.copy()
    d["canon"] = d.smiles.map(canon)
    d["known"] = d.canon.map(KNOWN_CANON).fillna("")
    lab = pd.DataFrame([mr_labels(s) for s in d.smiles], index=d.index)
    for c in lab.columns:
        d[c] = lab[c]
    need = ["lam", "dEST", "olap_HL", "f1", "d_HL", "fwhm", "OH_aff"]
    d = d[(d.status == "ok") & d[need].notna().all(axis=1)]
    if "vib_status" in d:
        d = d[d.vib_status == "ok"]
    d = d[d.f1 >= 0.1].copy()
    for c in set(NEW_TERMS + OLD_TERMS):
        d["p_" + c] = d[c].rank(pct=True)
    d["score_old"] = d[["p_" + c for c in OLD_TERMS]].mean(axis=1)
    d["score_new"] = d[["p_" + c for c in NEW_TERMS]].mean(axis=1)
    d["pareto"] = pareto_layers(d[NEW_TERMS].to_numpy(float))
    if {"A_alt", "S_sep"} <= set(d.columns):
        # MR 按轨道判定（用户 2026-12-17 定）：HOMO/LUMO 原子间交替、两个轨道分得开
        d["MR_orb"] = ((d.A_alt >= A_MIN) & (d.S_sep >= S_MIN)).astype(int)
        d["orb_gate"] = (d.MR_orb == 1) & (d.fwhm <= FWHM_MAX)
    return d.reset_index(drop=True)


GATED = "新分数 + 轨道门槛（score3）"
ORDERS = {
    "旧分数（lam+dEST+olap）": lambda d: d.sort_values("score_old"),
    "只按 lam": lambda d: d.sort_values("lam"),
    "只按 fwhm": lambda d: d.sort_values("fwhm"),
    "新分数（fwhm+dEST+d_HL+OH_aff）": lambda d: d.sort_values("score_new"),
    "新分数去掉 OH_aff": lambda d: d.assign(_s=d[["p_fwhm", "p_dEST", "p_d_HL"]].mean(axis=1)).sort_values("_s"),
    "新分数去掉 d_HL": lambda d: d.assign(_s=d[["p_fwhm", "p_dEST", "p_OH_aff"]].mean(axis=1)).sort_values("_s"),
    "Pareto 层 → 新分数": lambda d: d.sort_values(["pareto", "score_new"]),
    # 过了轨道门槛的排前面（门槛内按新分数），没过的排在后面；没有 A_alt/S_sep 列时不出这一行
    GATED: lambda d: d.assign(_g=~d.orb_gate).sort_values(["_g", "score_new"]),
}


def stats(d, tops=(50, 100, "5%")):
    """每种排法：前 N 名里 MR_all、R3 的比例，长程 CT（d_HL > 2.5 Å，只统计用）的比例，B 嵌入比例，已知分子名次。"""
    rows = []
    for name, f in ORDERS.items():
        if name == GATED and "orb_gate" not in d:
            continue
        o = f(d).reset_index(drop=True)
        r = dict(order=name)
        if "orb_gate" in d:
            r["n_gate"] = int(d.orb_gate.sum())
        for t in tops:
            n = max(1, round(0.05 * len(o))) if t == "5%" else t
            h = o.head(n); t = "5pct" if t == "5%" else t
            r[f"MR_top{t}"] = round(h.MR_all.mean(), 3)
            if "MR_orb" in h:
                r[f"MRorb_top{t}"] = round(h.MR_orb.mean(), 3)
                r[f"MRboth_top{t}"] = round(((h.MR_orb == 1) & (h.MR_all == 1)).mean(), 3)   # 两种判定都过
            r[f"R3_top{t}"] = round(h.R3.mean(), 3)
            r[f"CT_top{t}"] = round((h.d_HL > 2.5).mean(), 3)
            r[f"Bemb_top{t}"] = round(h.B_embedded.mean(), 3)
        for k in ALL_KNOWN:
            idx = o.index[o.known == k]
            r[k] = int(idx[0]) + 1 if len(idx) else None
        rows.append(r)
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--name", default="pool")
    ap.add_argument("--pool-file", default="")
    ap.add_argument("--pool", default="")
    a = ap.parse_args(argv)
    df = pd.concat([pd.read_csv(f) for f in a.inputs]).drop_duplicates("smiles")
    if a.pool_file:
        pf = pd.read_csv(a.pool_file)
        df = df[df.id.isin(pf[pf.pool == a.pool].id)]
    d = prepare(df)
    st = stats(d)
    os.makedirs(a.outdir, exist_ok=True)
    cols = ["id", "known", "score_new", "pareto", "score_old", "fwhm", "lam", "lam_low", "dEST", "d_HL", "OH_aff", "B_sasa",
            "olap_HL", "f1", "S1", "MR_all", "MR_orb", "R1_alt", "R2_para", "R3", "B_embedded", "smiles"]
    d.sort_values("score_new")[[c for c in cols if c in d]].to_csv(os.path.join(a.outdir, "ranked2.csv"), index=False)
    st.to_csv(os.path.join(a.outdir, "compare.csv"), index=False)
    base = d[LAB + ["B_embedded"]].mean()
    lines = [f"[{a.name}] 输入 {len(df)}，进排序池 {len(d)}（f1≥0.1 且 xtb/Hessian 都算完）",
             "随机基线：" + "  ".join(f"{k} {base[k]*100:.1f}%" for k in LAB + ["B_embedded"])
             + f"  d_HL>2.5Å {(d.d_HL > 2.5).mean()*100:.1f}%"
             + (f"  MR_orb {d.MR_orb.mean()*100:.1f}%  两种都过 {((d.MR_orb == 1) & (d.MR_all == 1)).mean()*100:.1f}%"
                if "MR_orb" in d else ""),
             "", st.to_string(index=False)]
    open(os.path.join(a.outdir, "summary.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    main()
