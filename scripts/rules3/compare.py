#!/usr/bin/env python3
"""
规则三轮：新池用 rank2（score2 打分，四项等权）排序，和 score2 的 free 组基线比。
  输出 summary.txt、ranked_free3.csv、compare.csv；另按类别（受体 B/C=O、有无七元环、有无 B–N 键）看前 50。
用法：python3 scripts/rules3/compare.py pool_out.csv reuse_out.csv --meta free3_all.csv \
        --baseline ../score2/results/compare_all.csv --outdir results
"""
import argparse, os
import pandas as pd
from mr_gen.coregen import rank2

NEW = "新分数（fwhm+dEST+d_HL+OH_aff）"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outs", nargs="+"); ap.add_argument("--meta", required=True)
    ap.add_argument("--baseline", required=True); ap.add_argument("--outdir", default="results")
    ap.add_argument("--pool", default="", help="pool_in.csv：只排这些 id")
    ap.add_argument("--extra", default="", help="另一组 id（如 43 个 C=O 型 MR）：一个一个放进池里，看各自排第几")
    a = ap.parse_args()
    o_all = pd.concat([pd.read_csv(f) for f in a.outs]).drop_duplicates("id")
    o = o_all[o_all.id.isin(pd.read_csv(a.pool).id)] if a.pool else o_all
    meta = pd.read_csv(a.meta)[["id", "kind", "acc", "nA", "hept", "BN", "rings", "pent"]]
    d = rank2.prepare(o.merge(meta, on="id", how="left"))
    os.makedirs(a.outdir, exist_ok=True)
    r = d.sort_values("score_new").reset_index(drop=True); r.index += 1
    cols = ["id", "known", "kind", "acc", "hept", "BN", "score_new", "fwhm", "dEST", "d_HL", "OH_aff", "f1",
            "plane_rms", "plane_rms_hex", "MR_all", "R1_alt", "R2_para", "R3", "smiles"]
    r[[c for c in cols if c in r]].to_csv(os.path.join(a.outdir, "ranked_free3.csv"), index_label="rank")
    st = rank2.stats(d); st.to_csv(os.path.join(a.outdir, "compare.csv"), index=False)
    b = pd.read_csv(a.baseline); b = b[b.pool == "free"]
    L = [f"输入 {len(o)}，进排序池 {len(d)}（f1≥0.1 且 xtb/Hessian 都算完）",
         f"池里随机基线：MR_all {d.MR_all.mean()*100:.1f}%（{int(d.MR_all.sum())} 个），d_HL>2.5Å {(d.d_HL > 2.5).mean()*100:.1f}%",
         "池里构成：" + "；".join(f"{k} {v}" for k, v in d.groupby(["acc", "hept"]).size().items())
         + f"；含 B–N 键 {int((d.BN > 0).sum())}",
         "", "== 新分数，新池 vs score2 free 组基线 =="]
    nb = b[b.order == NEW].iloc[0]; nn = st[st.order == NEW].iloc[0]
    for k, lab in [("MR_top50", "前 50 MR"), ("CT_top50", "前 50 长程 D–A"), ("MR_top5pct", "前 5% MR")]:
        L.append(f"{lab}: 基线 {nb[k]*100:.0f}% → 新池 {nn[k]*100:.0f}%")
    for k in rank2.ALL_KNOWN:
        L.append(f"{k}: 基线 {nb.get(k, '—') if k in nb and pd.notna(nb.get(k)) else '—'} → 新池 {nn[k] if pd.notna(nn[k]) else '不在池里'}（共 {len(d)}）")
    top = r.head(50)
    L += ["", "== 新分数前 50 的构成 ==",
          f"受体 B {int((top.acc == 'B').sum())}，C=O {int((top.acc == 'CO').sum())}；含七元环 {int((top.hept == 1).sum())}；含 B–N 键 {int((top.BN > 0).sum())}",
          "各类在池里的 MR 比例 / 进前 50 的个数 / 其中 MR："]
    for name, m in [("B 受体", d.acc == "B"), ("C=O 受体", d.acc == "CO"), ("七元环", d.hept == 1), ("B–N 键", d.BN > 0)]:
        t = top[top.id.isin(d[m].id)]
        L.append(f"  {name}: 池 {int(m.sum())}，MR {d[m].MR_all.mean()*100:.1f}%；前 50 里 {len(t)} 个，其中 MR {int(t.MR_all.sum())}")
    L += ["", "前 20：", r.head(20)[["id", "known", "kind", "hept", "BN", "score_new", "fwhm", "dEST", "d_HL", "OH_aff", "MR_all"]].to_string()]
    L += ["", st.to_string(index=False)]
    if a.extra:
        L += ["", "== 额外一组：每个分子单独放进池里（池里其余分子不变）时的名次 =="]
        ex = o_all[o_all.id.isin(pd.read_csv(a.extra).id)].merge(meta, on="id", how="left")
        ranks = []
        for _, row in ex.iterrows():
            dd = rank2.prepare(pd.concat([o.merge(meta, on="id", how="left"), row.to_frame().T]).reset_index(drop=True))
            dd = dd.sort_values("score_new").reset_index(drop=True)
            hit = dd.index[dd.id == row.id]
            ranks.append((row.id, int(hit[0]) + 1 if len(hit) else None, len(dd)))
        rk = pd.DataFrame(ranks, columns=["id", "rank", "n"]); rk.to_csv(os.path.join(a.outdir, "extra_ranks.csv"), index=False)
        ok = rk.dropna()
        L.append(f"{len(rk)} 个里进了排序池的 {len(ok)} 个；名次中位数 {ok['rank'].median():.0f}（池约 {int(ok.n.median())}）；"
                 f"进前 50 的 {int((ok['rank'] <= 50).sum())} 个，进前 5% 的 {int((ok['rank'] <= 0.05 * ok.n).sum())} 个")
    txt = "\n".join(L); open(os.path.join(a.outdir, "summary.txt"), "w").write(txt + "\n"); print(txt)


if __name__ == "__main__":
    main()
