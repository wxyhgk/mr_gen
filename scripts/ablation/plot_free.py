#!/usr/bin/env python3
"""画图：前 24 名结构（标出是否满足 MR 规则）+ 按名次累计的 MR 比例 vs 随机基线。
用法：python3 scripts/ablation/plot_free.py ranked_free.csv --outdir ."""
import argparse, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from rdkit import Chem
from rdkit.Chem import Draw

for f in font_manager.findSystemFonts():
    if "wqy" in f.lower() or "noto" in f.lower() and "cjk" in f.lower():
        font_manager.fontManager.addfont(f); plt.rcParams["font.family"] = font_manager.FontProperties(fname=f).get_name(); break
plt.rcParams["axes.unicode_minus"] = False

ap = argparse.ArgumentParser(); ap.add_argument("ranked"); ap.add_argument("--outdir", default="."); a = ap.parse_args()
d = pd.read_csv(a.ranked)
top = d.head(24)
ms = [Chem.MolFromSmiles(s) for s in top.smiles]
lg = [f"#{r['rank']} {r['id']} {'MR' if r.MR_all else ('交替' if r.R1_alt else '非MR')}\nlam {r.lam:.0f} dEST {r.dEST:.2f} ov {r.olap_HL:.2f}" for _, r in top.iterrows()]
Draw.MolsToGridImage(ms, molsPerRow=6, subImgSize=(300, 260), legends=[l.replace("交替", "R1").replace("非MR", "nonMR") for l in lg]).save(os.path.join(a.outdir, "top24_free.png"))

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
k = np.arange(1, len(d) + 1)
for lab, c in [("MR_all", "C0"), ("R1_alt", "C1"), ("R2_para", "C2")]:
    cum = d[lab].cumsum().values / k
    ax[0].plot(k, cum, color=c, label=f"{lab}（前 k 名里的比例）")
    ax[0].axhline(d[lab].mean(), color=c, ls=":", lw=1)
ax[0].set_xscale("log"); ax[0].set_xlabel("前 k 名"); ax[0].set_ylabel("比例"); ax[0].legend(fontsize=8)
ax[0].set_title("虚线 = 随机基线")
ax[1].hist(d[d.MR_all == 0].score, bins=30, alpha=.6, density=True, label="不满足 MR 规则")
ax[1].hist(d[d.MR_all == 1].score, bins=15, alpha=.6, density=True, label="碰巧满足 MR 规则")
ax[1].set_xlabel("物理分数（越小越好）"); ax[1].legend(fontsize=8)
plt.tight_layout(); plt.savefig(os.path.join(a.outdir, "enrichment.png"), dpi=150)
