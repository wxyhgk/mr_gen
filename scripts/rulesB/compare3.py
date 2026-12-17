#!/usr/bin/env python3
"""
score3（新分数 + 轨道门槛）：把 orbital_mr.py 算的 A、S 并进 xtb 结果，用 rank2 重排，和 score2 比。
  python3 compare3.py --pool NAME xtb_out.csv [...] --orb orb_out.csv [...] [--meta all.csv] [--ids pool_in.csv] --outdir dir
可以对几个池各跑一次（例如 score2 的 free 组和只保留 B 那一轮），summary 里写门槛内多少个、其中 MR 多少、已知分子名次。
"""
import argparse, os
import pandas as pd
from mr_gen.coregen import rank2

NEW = "新分数（fwhm+dEST+d_HL+OH_aff）"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outs", nargs="+"); ap.add_argument("--orb", nargs="+", required=True)
    ap.add_argument("--pool", required=True); ap.add_argument("--meta", default="")
    ap.add_argument("--ids", default=""); ap.add_argument("--outdir", default="results")
    a = ap.parse_args()
    o = pd.concat([pd.read_csv(f) for f in a.outs]).drop_duplicates("id")
    if a.ids:
        o = o[o.id.isin(pd.read_csv(a.ids).id)]
    orb = pd.concat([pd.read_csv(f) for f in a.orb]).drop_duplicates("id")[["id", "A", "S"]]
    o = o.drop(columns=[c for c in ("A_alt", "S_sep") if c in o]).merge(
        orb.rename(columns={"A": "A_alt", "S": "S_sep"}), on="id", how="left")
    if a.meta:
        meta = pd.read_csv(a.meta); keep = [c for c in ("id", "hept", "BN") if c in meta]
        o = o.merge(meta[keep], on="id", how="left")
    d = rank2.prepare(o)
    miss = int(d.A_alt.isna().sum())
    st = rank2.stats(d)
    os.makedirs(a.outdir, exist_ok=True)
    st.to_csv(os.path.join(a.outdir, f"compare3_{a.pool}.csv"), index=False)
    r = rank2.ORDERS[rank2.GATED](d).reset_index(drop=True); r.index += 1
    cols = ["id", "known", "orb_gate", "score_new", "A_alt", "S_sep", "fwhm", "dEST", "d_HL", "OH_aff", "MR_all"] + \
           [c for c in ("hept", "BN") if c in r] + ["smiles"]
    r[cols].to_csv(os.path.join(a.outdir, f"ranked3_{a.pool}.csv"), index_label="rank")
    g = d[d.orb_gate]
    s2 = st[st.order == NEW].iloc[0]; s3 = st[st.order == rank2.GATED].iloc[0]
    L = [f"[{a.pool}] 排序池 {len(d)}（A 缺 {miss}），结构 MR {int(d.MR_all.sum())}",
         f"门槛 A≥{rank2.A_MIN}、S≥{rank2.S_MIN}、fwhm≤{rank2.FWHM_MAX:.0f}：过 {len(g)} 个，其中结构 MR {int(g.MR_all.sum())}"
         f"（{g.MR_all.mean()*100:.0f}%）；结构 MR 过门槛 {int(g.MR_all.sum())}/{int(d.MR_all.sum())}",
         f"  单看 A、S：过 {int(((d.A_alt >= rank2.A_MIN) & (d.S_sep >= rank2.S_MIN)).sum())}；单看 fwhm 上限：去掉 {int((d.fwhm > rank2.FWHM_MAX).sum())}",
         f"前 50 MR：score2 {s2.MR_top50*100:.0f}% → score3 {s3.MR_top50*100:.0f}%；前 50 长程 D–A：{s2.CT_top50*100:.0f}% → {s3.CT_top50*100:.0f}%；"
         f"前 5% MR：{s2.MR_top5pct*100:.0f}% → {s3.MR_top5pct*100:.0f}%"]
    L.append(f"按轨道判定（MR_orb）：池里 {int(d.MR_orb.sum())} 个；前 50 MR score2 {s2.MRorb_top50*100:.0f}% → score3 {s3.MRorb_top50*100:.0f}%；"
             f"前 5% {s2.MRorb_top5pct*100:.0f}% → {s3.MRorb_top5pct*100:.0f}%")
    for k in rank2.ALL_KNOWN:
        if pd.notna(s3.get(k)):
            L.append(f"  {k}: {int(s2[k])} → {int(s3[k])}")
    if "BN" in d:
        L.append(f"门槛内含 B–N 键 {int((g.BN > 0).sum())}，含七元环 {int((g.hept == 1).sum())}")
    nm = g[g.MR_all == 0]
    if len(nm):
        L.append("门槛内不是结构 MR 的：" + "；".join(f"{x.id} A={x.A_alt:.2f} S={x.S_sep:.2f} fwhm={x.fwhm:.0f}"
                                                 for x in nm.itertuples()))
    mo = d[(d.MR_all == 1) & ~d.orb_gate]
    if len(mo):
        L.append("结构 MR 但没过门槛：" + "；".join(f"{x.id}{'('+x.known+')' if x.known else ''} A={x.A_alt:.2f} S={x.S_sep:.2f} fwhm={x.fwhm:.0f}"
                                                for x in mo.itertuples()))
    L.append("门槛内按新分数：" + "，".join(f"{x.id}{'('+x.known+')' if x.known else ''}{'*' if x.MR_all else ''}"
                                         for x in g.sort_values("score_new").itertuples()))
    txt = "\n".join(L); print(txt)
    open(os.path.join(a.outdir, f"summary3_{a.pool}.txt"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
