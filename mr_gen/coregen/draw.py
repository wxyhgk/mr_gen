#!/usr/bin/env python3
"""画排序结果的结构图：mr-gen draw top.csv out.png [--n 24] [--cols 4]"""
import argparse
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdDepictor, Draw
rdDepictor.SetPreferCoordGen(True)

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("csv"); ap.add_argument("png")
    ap.add_argument("--n", type=int, default=24); ap.add_argument("--cols", type=int, default=4)
    a = ap.parse_args(argv)
    d = pd.read_csv(a.csv).head(a.n)
    ms, lg = [], []
    for _, r in d.iterrows():
        m = Chem.MolFromSmiles(r.smiles); rdDepictor.Compute2DCoords(m); ms.append(m)
        tag = r.id if r.get("group", "") != "known" else f"[known] {r.id}"
        lg.append(f"#{r['rank']} {tag}  {r.get('kind','')}\n"
                  f"lam {r.lam:.0f} meV  dEST {r.dEST:.2f} eV  ~{r.nm_cal:.0f} nm  f {r.f1:.2f}")
    opts = Draw.MolDrawOptions(); opts.legendFontSize = 15; opts.legendFraction = 0.2
    img = Draw.MolsToGridImage(ms, molsPerRow=a.cols, subImgSize=(380, 340), legends=lg, drawOptions=opts)
    img.save(a.png)

if __name__ == "__main__":
    main()
