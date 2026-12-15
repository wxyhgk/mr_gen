"""只画带螺环的分子：主骨架平铺，螺环另一侧的环系按透视压扁（像斜着看一个垂直于纸面的环）。
不需要拼接时的原子标记：螺原子 = 同时属于两个只共用这一个原子的环；
把它从分子里拿掉，分出去的、不含 B 的那一块就是“垂直的那一侧”。
用法: python3 scripts/fraglib/draw_spiro.py run4/molecules.csv run4/spiro_sample.png --n 24
"""
import argparse, csv, math, os, random, itertools
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdFingerprintGenerator
from rdkit.SimDivFilters import rdSimDivPickers
from mr_gen.pipeline import mr_pipeline as mp
from mr_gen.common import draw_grid, rot2d as rot, seg_cross
rdDepictor.SetPreferCoordGen(True)

K, LEAN = 0.5, 0.25   # 垂直方向压到一半，再斜一点


def spiro_sides(m):
    """返回 [(X, deco 原子列表)]，deco = 螺原子 X 另一侧、不含 B 的那块。"""
    ri = m.GetRingInfo()
    rings = [set(r) for r in ri.AtomRings()]
    out = []
    for a in m.GetAtoms():
        x = a.GetIdx()
        rx = [r for r in rings if x in r]
        if len(rx) < 2 or not any(len(r1 & r2) == 1 for r1, r2 in itertools.combinations(rx, 2)):
            continue
        rw = Chem.RWMol(m)
        for b in list(rw.GetAtomWithIdx(x).GetBonds()):
            rw.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        frags = Chem.GetMolFrags(rw.GetMol(), asMols=False, sanitizeFrags=False)
        frags = [set(f) for f in frags if x not in f]
        if len(frags) < 2:
            continue
        noB = [f for f in frags if not any(m.GetAtomWithIdx(i).GetSymbol() == "B" for i in f)]
        if not noB:
            continue
        deco = min(noB, key=len)
        if len(deco) > 40:
            continue
        out.append((x, sorted(deco)))
    return out


def sub2d(m, atoms):
    """取原分子里的一部分原子，单独算二维坐标，返回 {原编号: xy}。"""
    atoms = sorted(atoms)
    mp_ = {o: n for n, o in enumerate(atoms)}
    rw = Chem.RWMol()
    for o in atoms:
        a = m.GetAtomWithIdx(o)
        na = Chem.Atom(a.GetAtomicNum()); na.SetIsAromatic(a.GetIsAromatic())
        na.SetFormalCharge(a.GetFormalCharge()); na.SetNoImplicit(True)
        na.SetNumExplicitHs(a.GetTotalNumHs())
        rw.AddAtom(na)
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in mp_ and j in mp_:
            rw.AddBond(mp_[i], mp_[j], b.GetBondType())
    s = rw.GetMol()
    s.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(s)
    rdDepictor.Compute2DCoords(s)
    P = s.GetConformer().GetPositions()[:, :2]
    return {o: P[mp_[o]] for o in atoms}


def penalty(xy, ids, bonds, L):
    S = set(ids)
    others = [i for i in range(len(xy)) if i not in S and not np.isnan(xy[i, 0])]
    pen = 0.0
    if others:
        D = np.linalg.norm(xy[ids][:, None, :] - xy[others][None, :, :], axis=2)
        pen += float(np.clip(0.9 * L - D, 0, None).sum()) * 5
    myb = [b for b in bonds if b[0] in S or b[1] in S]
    oth = [b for b in bonds if b[0] not in S and b[1] not in S and not np.isnan(xy[b[0], 0]) and not np.isnan(xy[b[1], 0])]
    for (i, j) in myb:
        for (k, l) in oth:
            if len({i, j, k, l}) == 4 and seg_cross(xy[i], xy[j], xy[k], xy[l]):
                pen += 3
    return pen


def depict_spiro(m):
    sides = spiro_sides(m)
    deco_all = set(i for _, d in sides for i in d)
    keep = [i for i in range(m.GetNumAtoms()) if i not in deco_all]
    core = sub2d(m, keep)
    xy = np.full((m.GetNumAtoms(), 2), np.nan)
    for i, p in core.items():
        xy[i] = p
    # B 朝上
    bidx = [i for i in keep if m.GetAtomWithIdx(i).GetSymbol() == "B"]
    cen = xy[keep].mean(0)
    if bidx:
        v = xy[bidx].mean(0) - cen
        xy[keep] = rot(xy[keep], cen, math.pi / 2 - math.atan2(v[1], v[0]))
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]
    L = float(np.median([np.linalg.norm(xy[i] - xy[j]) for i, j in bonds if i in core and j in core]))
    for x, deco in sorted(sides, key=lambda s: -len(s[1])):
        part = sub2d(m, [x] + deco)
        P0 = np.array([part[i] for i in deco]); X0 = part[x]
        Lp = float(np.median([np.linalg.norm(part[i] - part[j]) for i, j in bonds if i in part and j in part]))
        P0 = (P0 - X0) * (L / Lp)
        # 这一侧自己的轴：从 X 指向它的重心
        ax = P0.mean(0); ax /= np.linalg.norm(ax)
        s0 = P0 @ ax; t0 = P0 @ np.array([-ax[1], ax[0]])
        nb = [n.GetIdx() for n in m.GetAtomWithIdx(x).GetNeighbors() if n.GetIdx() not in deco]
        u = xy[x] - xy[nb].mean(0); u /= np.linalg.norm(u)
        w = np.array([-u[1], u[0]])
        best = None
        for sgn in (1, -1):
            for lean in (LEAN, -LEAN):
                for dth in (0, 15, -15, 30, -30, 45, -45, 60, -60):
                    s = s0 + lean * sgn * t0
                    P = xy[x] + np.outer(s, u) + np.outer(K * sgn * t0, w)
                    P = rot(P, xy[x], math.radians(dth))
                    trial = xy.copy(); trial[deco] = P
                    pen = penalty(trial, deco, bonds, L) + abs(dth) * 0.003
                    if best is None or pen < best[0]:
                        best = (pen, P)
        xy[deco] = best[1]
    out = Chem.Mol(m)
    conf = Chem.Conformer(m.GetNumAtoms())
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, (float(xy[i, 0]), float(xy[i, 1]), 0.0))
    out.RemoveAllConformers(); out.AddConformer(conf)
    return out, [x for x, _ in sides]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv"); ap.add_argument("png")
    ap.add_argument("--n", type=int, default=24); ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--min-stab", type=float, default=0.0)
    a = ap.parse_args()
    rows = [r for r in csv.DictReader(open(a.csv)) if int(r["n_spiro"]) > 0 and float(r["stab_score"]) >= a.min_stab]
    cores = sorted({r["core"] for r in rows})
    fpg = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    picker = rdSimDivPickers.MaxMinPicker()
    order = {}
    for c in cores:
        lst = [r for r in rows if r["core"] == c]
        random.Random(a.seed).shuffle(lst)
        # 双螺环的放前面一点
        lst = sorted(lst[:2500], key=lambda r: -int(r["n_spiro"]))
        fps = [fpg.GetFingerprint(Chem.MolFromSmiles(r["smiles"])) for r in lst]
        idx = picker.LazyBitVectorPick(fps, len(fps), min(len(fps), 60), seed=a.seed)
        order[c] = [lst[i] for i in idx]
    quota = {c: a.n // len(cores) + (i < a.n % len(cores)) for i, c in enumerate(cores)}
    show = []
    for c in cores:
        got = 0
        while got < quota[c] and order[c]:
            r = order[c].pop(0)
            m = Chem.MolFromSmiles(r["smiles"])
            try:
                dm, X = depict_spiro(m)
            except Exception:
                continue
            if X and mp.clean_drawing(dm):
                show.append((dm, X, r)); got += 1
    legend = lambda r: f"{r['id']}  {r['formula']}  stab={r['stab_score']}\n{r['recipe'][:62]}"
    draw_grid([s[0] for s in show], [legend(s[2]) for s in show], a.png, per_row=4, sub=(460, 420),
                 highlights=[s[1] for s in show])
    with open(os.path.splitext(a.png)[0] + ".csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(show[0][2])); w.writeheader(); w.writerows([s[2] for s in show])
    print("drew", len(show), [(s[2]["id"], s[2]["n_spiro"]) for s in show])


if __name__ == "__main__":
    main()
