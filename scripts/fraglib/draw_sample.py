"""从合并后的 molecules.csv 里挑一批分子画图（不需要拼接时的原子标记）。
用法: python3 scripts/fraglib/draw_sample.py run4/molecules.csv run4/sample.png --n 24 --seed 7
挑法: 拼了 ≥3 步、稳定性分 ≥ 0；按 9 个核平均分名额，每个核里按“带螺环 / 双硼 / 氘代 / 其他”轮流挑，
      同一组里用 Morgan 指纹 MaxMin 挑最分散的，画出来有交叉键或特别长的键就跳过。
"""
import argparse, csv, os, random
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from rdkit.SimDivFilters import rdSimDivPickers
from mr_gen.pipeline import mr_pipeline as mp
from mr_gen.bridge import bay_bridge as bb
from mr_gen.common import draw_grid

ap = argparse.ArgumentParser()
ap.add_argument("csv"); ap.add_argument("png")
ap.add_argument("--n", type=int, default=24); ap.add_argument("--seed", type=int, default=7)
ap.add_argument("--min-stab", type=float, default=0.0); ap.add_argument("--min-steps", type=int, default=3)
a = ap.parse_args()

rows = [r for r in csv.DictReader(open(a.csv))
        if float(r["stab_score"]) >= a.min_stab and int(r["n_steps"]) >= a.min_steps]
def kind(r):
    if int(r["n_spiro"]) > 0: return "spiro"
    if int(r["n_B"]) >= 2: return "dimer"
    if int(r["n_D"]) > 0: return "D"
    return "other"
cores = sorted({r["core"] for r in rows})
kinds = ["spiro", "dimer", "D", "other"]
pool = {(c, k): [r for r in rows if r["core"] == c and kind(r) == k] for c in cores for k in kinds}
fpg = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
picker = rdSimDivPickers.MaxMinPicker()
order = {}
for key, lst in pool.items():
    random.Random(a.seed).shuffle(lst)
    lst = lst[:3000]
    if len(lst) < 2:
        order[key] = lst; continue
    fps = [fpg.GetFingerprint(Chem.MolFromSmiles(r["smiles"])) for r in lst]
    idx = picker.LazyBitVectorPick(fps, len(fps), min(len(fps), 40), seed=a.seed)
    order[key] = [lst[i] for i in idx]

show, k_i = [], 0
quota = {c: a.n // len(cores) + (i < a.n % len(cores)) for i, c in enumerate(cores)}
for c in cores:
    got, tries = 0, 0
    while got < quota[c] and tries < 200:
        k = kinds[(k_i + tries) % len(kinds)]; tries += 1
        if not order[(c, k)]: continue
        r = order[(c, k)].pop(0)
        m = Chem.MolFromSmiles(r["smiles"])
        try:
            dm = bb.depict(m, [])
        except Exception:
            continue
        if mp.clean_drawing(dm):
            show.append((dm, r)); got += 1
    k_i += 1
legend = lambda r: f"{r['id']}  {r['formula']}  stab={r['stab_score']}\n{r['recipe'][:60]}"
draw_grid([s[0] for s in show], [legend(s[1]) for s in show], a.png, per_row=4, sub=(460, 400))
with open(os.path.splitext(a.png)[0] + ".csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(show[0][1])); w.writeheader(); w.writerows([s[1] for s in show])
print("drew", len(show), [ (s[1]["id"], kind(s[1])) for s in show])
