#!/usr/bin/env python3
"""
把一次 xtb-screen（--hess --boh）的结果按 pools.csv 分成几组，各自用 rank2 排序，汇总成一张表。
用法：python3 scripts/score2/compare_pools.py all_out.csv pools.csv --outdir results
"""
import argparse, os, sys
import pandas as pd
from mr_gen.coregen import rank2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("pools"); ap.add_argument("--outdir", default="results")
    a = ap.parse_args()
    o = pd.read_csv(a.out).drop_duplicates("id"); pf = pd.read_csv(a.pools)
    os.makedirs(a.outdir, exist_ok=True)
    tabs = []; lines = []
    for name in pf.pool.unique():
        d = rank2.prepare(o[o.id.isin(pf[pf.pool == name].id)])
        d.sort_values("score_new").to_csv(os.path.join(a.outdir, f"ranked_{name}.csv"), index=False)
        st = rank2.stats(d); st.insert(0, "pool", name); st.insert(1, "n", len(d)); tabs.append(st)
        base = d[["R1_alt", "R3", "MR_all", "B_embedded"]].mean()
        lines.append(f"[{name}] 进排序池 {len(d)}；基线 MR_all {base.MR_all*100:.1f}%  R3 {base.R3*100:.1f}%  "
                     f"B 嵌入 {base.B_embedded*100:.1f}%  d_HL>2.5Å {(d.d_HL > 2.5).mean()*100:.1f}%")
    t = pd.concat(tabs)
    t.to_csv(os.path.join(a.outdir, "compare_all.csv"), index=False)
    pd.set_option("display.width", 250)
    txt = "\n".join(lines) + "\n\n" + t.to_string(index=False)
    open(os.path.join(a.outdir, "summary.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
