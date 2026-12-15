#!/usr/bin/env python3
"""
把 xtb_screen.py 的结果排序。

门槛（不过就淘汰）：
  status = ok
  f1 >= 0.1           S1 要亮（sTDA 振子强度）
  |S1_amp| >= 0.8     S1 主要是 HOMO→LUMO（MR 发光的典型样子）
  core_H, core_L >= 0.9   HOMO/LUMO 都在母核骨架上，不跑到 N-苯基上
  B_pyr < 5°          B 保持平面三配位
  d_HL <= 2.5 Å       HOMO/LUMO 质心距离：MR 是"短程"电荷转移（Pershin 2019 Nat. Commun.），
                      已知母核 0.7–2.1 Å；更大说明 HOMO、LUMO 各占一半分子，成了长程 D–A 型
  plane_rms <= 0.8 Å  骨架偏离平面的均方根：扭曲会展宽光谱、降低稳定性（Sci. Adv. 2023 eadh1434），
                      已知母核最大 0.57 Å（ν-DABNA）。含七元环的分子改看每个六元环自己的平整度（见 plane_ok）

打分（越小越好）：三个量在整个池子里的百分位取平均
  lam      S0↔T1 的总重组能（meV）  → 越小，振动展宽越小，峰越窄
  dEST     sTDA-xTB 的 S1−T1（eV）  → 越小越利于反向系间窜越
  olap_HL  HOMO/LUMO 原子层面的重叠 → 越小越"交替"

颜色：sTDA-xTB 的 S1 系统性偏高约 0.52 eV（DABNA-1、ν-DABNA、DOBNA 三个点的平均），
      S1_cal = S1 − 0.52，λ_cal = 1239.84 / S1_cal（nm）。

用法：mr-gen rank out.csv [更多 out.csv ...] --known known_out.csv --top 60 --outdir dir
"""
import argparse, os
import numpy as np
import pandas as pd

SHIFT = 0.52


PLANE_RMS_MAX = 0.8      # 整个骨架偏离平面（Å），只含五、六元环的分子用
HEX_RMS_MAX = 0.30       # 含七元环的分子改用这个：骨架里每个六元环各自偏离自己平面的最大值（Å）。
                         # 七元环本身必然不平（船式/鞍形），整体 plane_rms 对它没意义；要看的是旁边的苯环有没有被拧歪。
                         # 0.30 ≈ 不含七元环、已过 plane_rms ≤ 0.8 的 327 个分子里 plane_rms_hex 的 99% 分位（0.32），
                         # 意思是"六元环的扭曲不比已接受的普通分子更厉害"（docs/coregen_runs.md 规则三轮）。
                         # 实测含七元环的分子 98% 以上能过；它们不平的代价主要体现在半峰宽上（rank2 的 fwhm）。


def plane_ok(d):
    """平面门槛：没有七元环 → plane_rms ≤ 0.8；有七元环 → plane_rms_hex ≤ HEX_RMS_MAX。
    老结果没有 n_hept / plane_rms_hex 两列时，和以前一样只看 plane_rms。"""
    ok = d.plane_rms <= PLANE_RMS_MAX
    if "n_hept" in d and "plane_rms_hex" in d:
        h = d.n_hept.fillna(0) > 0
        ok = ok.where(~h, d.plane_rms_hex <= HEX_RMS_MAX)
    return ok


def gate(d, full=True):
    """门槛（见上）。full=False 时不看 d_HL 和平面（第一轮挑人时用过）。"""
    g = (d.f1 >= 0.1) & (d.S1_amp.abs() >= 0.8) & (d.core_H >= 0.9) & (d.core_L >= 0.9) & (d.B_pyr < 5)
    if full:
        g = g & (d.d_HL <= 2.5) & plane_ok(d)
    return g


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--known", default="")
    ap.add_argument("--meta", nargs="*", default=[], help="生成时的 csv（带 kind/rings/cz），用来合并说明列")
    ap.add_argument("--top", type=int, default=60)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args(argv)
    d = pd.concat([pd.read_csv(f) for f in a.inputs]).drop_duplicates("smiles")
    d["group"] = "generated"
    if a.known:
        k = pd.read_csv(a.known); k["group"] = "known"
        d = pd.concat([d[~d.smiles.isin(k.smiles)], k])
    if a.meta:
        m = pd.concat([pd.read_csv(f) for f in a.meta])[["smiles", "kind", "rings", "cz"]].drop_duplicates("smiles")
        d = d.merge(m, on="smiles", how="left")
    d = d[d.status == "ok"].copy()
    d["gate"] = gate(d)
    for c in ["lam", "dEST", "olap_HL"]:
        d[c + "_pct"] = d[c].rank(pct=True)
    d["score"] = (d.lam_pct + d.dEST_pct + d.olap_HL_pct) / 3
    d["S1_cal"] = (d.S1 - SHIFT).round(3)
    d["nm_cal"] = (1239.84 / d.S1_cal).round(0)
    d["color"] = pd.cut(d.nm_cal, [0, 440, 470, 500, 560, 9999],
                        labels=["紫/深蓝(<440)", "蓝(440-470)", "天蓝(470-500)", "绿(500-560)", "黄红(>560)"])
    g = d[d.gate].sort_values("score").reset_index(drop=True)
    g["rank"] = np.arange(1, len(g) + 1)
    ref = d[d.id == "DABNA1"]
    if len(ref):
        r = ref.iloc[0]
        g["beats_DABNA1"] = (g.lam < r.lam) & (g.dEST < r.dEST) & (g.olap_HL < r.olap_HL)
    os.makedirs(a.outdir, exist_ok=True)
    cols = ["rank", "id", "group", "kind", "rings", "cz", "score", "lam", "dEST", "olap_HL", "d_HL", "S1", "S1_cal",
            "nm_cal", "color", "f1", "gap", "plane_rms", "beats_DABNA1", "smiles"]
    cols = [c for c in cols if c in g.columns]
    g[cols].to_csv(os.path.join(a.outdir, "ranked.csv"), index=False)
    g[cols].head(a.top).to_csv(os.path.join(a.outdir, "top.csv"), index=False)
    print("池子", len(d), "过门槛", len(g))
    if "known" in set(g.group):
        print(g[g.group == "known"][["rank", "id", "score", "lam", "dEST", "olap_HL", "nm_cal"]].to_string(index=False))
    print(g[cols].head(25).drop(columns=["smiles"]).to_string(index=False))

if __name__ == "__main__":
    main()
