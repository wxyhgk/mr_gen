#!/usr/bin/env python3
"""
bay_bridge.py — 湾区插桥生成器 (bay-region bridge insertion for MR-TADF scaffolds)

规则 (rule)
  1. 找两个带 H 的芳香碳 a、b：拓扑距离正好 4 根键，中间 3 个原子都连 3 个重原子
     （稠合原子），a、b 不在同一个环里。
  2. 几何检查：把母体做一次 3D (ETKDG + UFF)，a…b 距离 < --max-dist (默认 3.8 Å)。
     真正的湾区 a…b 约 3.2–3.5 Å；反式 "Z 字" 位点约 4.8 Å，会被筛掉。
  3. 在 a、b 之间插入一个桥原子 X，闭合成新的六元环 X-a-…-b。
  4. 1 个或多个位点组合（端点不能重叠），规范 SMILES 去重。

二维排版
  - 先把骨架（含桥原子、不含螺环/取代基部分）用 CoordGen 排成标准六边形；
  - 桥上的其余部分（芴、甲基、苯基……）用预先排好的刚性模板，
    以桥原子为支点贴上去，朝外，在若干转角/镜像里挑重叠最少的那个。

用法示例
  mr-gen bridge --smiles "c1ccc2c(c1)c1cccc3c1n2-c1cncc2c1B3c1cccc3c4ccccc4n-2c13" \
      --name m9 --max-bridges 2 --out out_m9 --grid 48
  mr-gen bridge --input scaffolds.smi --bridges spiroF,CMe2,O --symmetric-only
  mr-gen bridge --list-bridges
（也可以 python -m mr_gen bridge ...）
"""
import argparse, csv, itertools, math, os, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdDepictor
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from rdkit.Chem.Draw import rdMolDraw2D

from ..common import embed3d, write_xyz, draw_grid, strip_h, rot2d as _rot, seg_cross as _seg_cross

RDLogger.DisableLog("rdApp.*")
rdDepictor.SetPreferCoordGen(True)

# ---------------------------------------------------------------------------
# 桥库：两个 * 都连在桥原子上。想加新桥，在这里加一行即可。
# ---------------------------------------------------------------------------
BRIDGES = {
    "spiroF":  "*C1(*)c2ccccc2-c2ccccc21",           # 螺芴
    "spiroXan": "*C1(*)c2ccccc2Oc2ccccc21",          # 螺氧杂蒽 (spiro-xanthene)
    "spiroAcr": "*C1(*)c2ccccc2C(C)(C)c2ccccc21",    # 螺二甲基蒽 (spiro-DMAC 型)
    "CMe2":    "*C(*)(C)C",
    "CPh2":    "*C(*)(c1ccccc1)c1ccccc1",
    "O":       "*O*",
    "S":       "*S*",
    "NPh":     "*N(*)c1ccccc1",
    "SiPh2":   "*[Si](*)(c1ccccc1)c1ccccc1",
    "SiMe2":   "*[Si](*)(C)C",
    "CO":      "*C(*)=O",
    "SO2":     "*S(*)(=O)=O",
}
DEFAULT_BRIDGES = ["spiroF", "CMe2", "O", "S", "NPh", "SiPh2"]


def bridge_template(name):
    """解析桥 SMILES，返回 (frag, X 索引, [两个 * 的索引], 2D 模板坐标)。"""
    frag = Chem.MolFromSmiles(BRIDGES[name])
    if frag is None:
        raise ValueError(f"bad bridge SMILES for {name}")
    dummies = [a.GetIdx() for a in frag.GetAtoms() if a.GetAtomicNum() == 0]
    xs = {n.GetIdx() for d in dummies for n in frag.GetAtomWithIdx(d).GetNeighbors()}
    if len(dummies) != 2 or len(xs) != 1:
        raise ValueError(f"bridge {name}: need exactly two * on the same atom")
    x = xs.pop()
    rdDepictor.Compute2DCoords(frag)
    xy = frag.GetConformer().GetPositions()[:, :2].copy()
    return frag, x, dummies, xy


# ---------------------------------------------------------------------------
# 1. 位点识别
# ---------------------------------------------------------------------------
def find_bay_sites(mol, max_dist=3.8, geom=True):
    D = Chem.GetDistanceMatrix(mol)
    ri = mol.GetRingInfo()
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    pos = None
    if geom:
        mh = embed3d(mol)
        pos = mh.GetConformer().GetPositions() if mh is not None else None
    cand = [a.GetIdx() for a in mol.GetAtoms()
            if a.GetSymbol() == "C" and a.GetIsAromatic() and a.GetTotalNumHs() >= 1]
    sites = []
    for a, b in itertools.combinations(cand, 2):
        if D[a, b] != 4 or ri.AreAtomsInSameRing(a, b):
            continue
        path = list(Chem.GetShortestPath(mol, a, b))
        mid = path[1:-1]
        if not all(mol.GetAtomWithIdx(i).GetDegree() == 3 and mol.GetAtomWithIdx(i).IsInRing()
                   for i in mid):
            continue
        d = float(np.linalg.norm(pos[a] - pos[b])) if pos is not None else float("nan")
        if pos is not None and d > max_dist:
            continue
        sites.append(dict(a=a, b=b, path=path,
                          type="-".join(mol.GetAtomWithIdx(i).GetSymbol() for i in path),
                          dist=round(d, 2),
                          cls=tuple(sorted((ranks[a], ranks[b]))) + tuple(sorted(ranks[i] for i in mid))))
    # 对称等价位点给同一个字母，用 A1/A2 区分
    classes = {}
    for s in sites:
        classes.setdefault(s["cls"], []).append(s)
    for k, (cls, ss) in enumerate(sorted(classes.items(), key=lambda kv: kv[1][0]["a"])):
        for j, s in enumerate(ss):
            s["label"] = chr(65 + k) + (str(j + 1) if len(ss) > 1 else "")
            s["class"] = chr(65 + k)
    return sorted(sites, key=lambda s: s["label"])


# ---------------------------------------------------------------------------
# 2. 插桥
# ---------------------------------------------------------------------------
def insert_bridges(core, picks):
    """picks: [(site, bridge_name), ...] → (产物 mol, [每个桥的信息])"""
    rw = Chem.RWMol(core)
    n0 = core.GetNumAtoms()
    for i in range(n0):
        rw.GetAtomWithIdx(i).SetIntProp("core_idx", i)
    to_remove = []
    for bi, (site, bname) in enumerate(picks):
        frag, x, dummies, _ = bridge_template(bname)
        off = rw.GetNumAtoms()
        for at in frag.GetAtoms():
            new = Chem.Atom(at)
            new.SetIntProp("bridge_id", bi)
            new.SetIntProp("tmpl_idx", at.GetIdx())
            rw.AddAtom(new)
        for bd in frag.GetBonds():
            rw.AddBond(bd.GetBeginAtomIdx() + off, bd.GetEndAtomIdx() + off, bd.GetBondType())
            if bd.GetIsAromatic():
                rw.GetBondBetweenAtoms(bd.GetBeginAtomIdx() + off, bd.GetEndAtomIdx() + off).SetIsAromatic(True)
        rw.AddBond(x + off, site["a"], Chem.BondType.SINGLE)
        rw.AddBond(x + off, site["b"], Chem.BondType.SINGLE)
        for c in (site["a"], site["b"]):
            strip_h(rw.GetAtomWithIdx(c))
        to_remove += [d + off for d in dummies]
    for i in sorted(to_remove, reverse=True):
        rw.RemoveAtom(i)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    info = []
    for bi, (site, bname) in enumerate(picks):
        _, x, _, _ = bridge_template(bname)
        atoms = [a.GetIdx() for a in m.GetAtoms() if a.HasProp("bridge_id") and a.GetIntProp("bridge_id") == bi]
        X = [i for i in atoms if m.GetAtomWithIdx(i).GetIntProp("tmpl_idx") == x][0]
        info.append(dict(name=bname, X=X, atoms=atoms, deco=[i for i in atoms if i != X],
                         a=site["a"], b=site["b"]))
    return m, info


def core_partition(mol, n0):
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))[:n0]
    groups = {}
    for i, r in enumerate(ranks):
        groups.setdefault(r, set()).add(i)
    return sorted(tuple(sorted(g)) for g in groups.values())


def enumerate_products(core, sites, bridges, max_bridges=2, same_bridge=False, symmetric_only=False):
    n0 = core.GetNumAtoms()
    parent_part = core_partition(core, n0)
    seen, out = set(), []
    for k in range(1, max_bridges + 1):
        for combo in itertools.combinations(sites, k):
            ends = [e for s in combo for e in (s["a"], s["b"])]
            if len(set(ends)) != len(ends):
                continue
            for bset in itertools.product(bridges, repeat=k):
                if same_bridge and len(set(bset)) > 1:
                    continue
                try:
                    m, info = insert_bridges(core, list(zip(combo, bset)))
                except Exception:
                    continue
                smi = Chem.MolToSmiles(m)
                if smi in seen:
                    continue
                sym = core_partition(m, n0) == parent_part
                if symmetric_only and not sym:
                    continue
                seen.add(smi)
                out.append(dict(mol=m, info=info, smiles=smi,
                                sites="+".join(s["label"] for s in combo),
                                site_types="+".join(s["type"] for s in combo),
                                bridges="+".join(bset), n_bridges=k, symmetric=sym))
    return out


# ---------------------------------------------------------------------------
# 3. 二维排版
# ---------------------------------------------------------------------------
L = 1.5  # RDKit 默认键长


def _fit2d(src, dst, reflect):
    """最小二乘刚性变换 src→dst (可镜像)。返回函数 f(points)."""
    src = np.asarray(src, float); dst = np.asarray(dst, float)
    if reflect:
        src = src * np.array([1, -1])
    cs, cd = src.mean(0), dst.mean(0)
    H = (src - cs).T @ (dst - cd)
    U, _, Vt = np.linalg.svd(H)
    R = (U @ Vt).T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1; R = (U @ Vt).T
    def f(p):
        p = np.asarray(p, float)
        if reflect:
            p = p * np.array([1, -1])
        return (p - cs) @ R.T + cd
    return f


def _penalty(P, cand, xy, placed, bonds, X):
    others = [j for j in placed if j != X]
    O = xy[others]
    pen = 0.0
    for p in P:
        d = np.linalg.norm(O - p, axis=1)
        pen += float(np.sum(np.clip(1.25 * L - d, 0, None) ** 2)) * 10
    get = lambda q: cand[q] if q in cand else xy[q]
    newb = [(i, j) for i, j in bonds if (i in cand or j in cand)]
    oldb = [(i, j) for i, j in bonds if i in placed and j in placed]
    for i, j in newb:
        for k, l in oldb:
            if len({i, j, k, l}) == 4 and _seg_cross(get(i), get(j), xy[k], xy[l]):
                pen += 100
    return pen


def _place(prod, info, xy0, keep, k, lean):
    """把每个桥的模板贴到骨架上。k<1 时把螺环在垂直于外向轴的方向压缩（透视）。"""
    xy = xy0.copy()
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in prod.GetBonds()]
    ring_atoms = prod.GetRingInfo()
    placed = set(keep)
    ccen = xy0[keep].mean(0)
    total = 0.0
    for b in sorted(info, key=lambda b: -len(b["deco"])):
        if not b["deco"]:
            continue
        frag, x, dummies, txy = bridge_template(b["name"])
        spiro = ring_atoms.NumAtomRings(b["X"]) > 1     # X 同时在骨架环和桥自己的环里
        # 螺环：用统一的 k、lean；非螺环（Ph2、Me2 等）：先试平铺，挤的话允许压扁
        n_branch = sum(1 for n in prod.GetAtomWithIdx(b["X"]).GetNeighbors() if n.GetIdx() in b["deco"])
        if spiro:
            opts = [(k, lean, 0.0)]
        elif n_branch >= 2:
            opts = [(1.0, 0.0, 0.0), (0.55, 0.0, 0.5)]
        else:
            opts = [(1.0, 0.0, 0.0)]
        src = [txy[x], txy[dummies[0]], txy[dummies[1]]]
        Xp = xy[b["X"]]
        u0 = Xp - (xy[b["a"]] + xy[b["b"]]) / 2
        u0 /= np.linalg.norm(u0)
        best = None
        for reflect in (False, True):
            for order in ((b["a"], b["b"]), (b["b"], b["a"])):
                f = _fit2d(src, [Xp, xy[order[0]], xy[order[1]]], reflect)
                ids = list(b["deco"])
                base = np.array([f(txy[prod.GetAtomWithIdx(i).GetIntProp("tmpl_idx")][None])[0] for i in ids])
                # 透视：局部坐标 s(沿外向轴) t(垂直)
                q = base - Xp
                sc = q @ u0
                tc = q @ np.array([-u0[1], u0[0]])
                for kk, ll, kpen in opts:
                  for lsgn in ((1, -1) if ll else (1,)):
                    sc2 = sc + lsgn * ll * tc
                    base2 = Xp + np.outer(sc2, u0) + np.outer(kk * tc, [-u0[1], u0[0]])
                    for dth in (0, 10, -10, 20, -20, 30, -30, 40, -40):
                        P = _rot(base2, Xp, math.radians(dth))
                        cand = dict(zip(ids, P))
                        pen = _penalty(P, cand, xy, placed, bonds, b["X"])
                        pen += kpen + abs(dth) * 0.002 - 0.01 * float(np.linalg.norm(P.mean(0) - ccen))
                        if best is None or pen < best[0]:
                            best = (pen, cand)
        for i, p in best[1].items():
            xy[i] = p
        placed |= set(best[1])
        total += best[0]
    return xy, total


PERSP_K, PERSP_LEAN = 0.5, 0.2


def depict(prod, info, style="persp", orient_B_up=True):
    """返回带 2D 坐标的 prod 副本。
    style: flat = 螺环平铺；persp = 螺环按透视压扁；auto = 平铺不重叠就平铺，否则整分子统一用透视。"""
    deco_all = sorted({i for b in info for i in b["deco"]})
    keep = [i for i in range(prod.GetNumAtoms()) if i not in set(deco_all)]
    rw = Chem.RWMol(prod)
    for i in reversed(deco_all):
        rw.RemoveAtom(i)
    core = rw.GetMol()
    core.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(core)
    rdDepictor.Compute2DCoords(core)
    cxy = core.GetConformer().GetPositions()[:, :2]
    if orient_B_up:  # 让 B 朝上（如有）
        bidx = [a.GetIdx() for a in core.GetAtoms() if a.GetSymbol() == "B"]
        cen = cxy.mean(0)
        if bidx:
            v = cxy[bidx].mean(0) - cen
            if np.linalg.norm(v) > 1e-3:
                cxy = _rot(cxy, cen, math.pi / 2 - math.atan2(v[1], v[0]))
    xy = np.full((prod.GetNumAtoms(), 2), np.nan)
    for new, old in enumerate(keep):
        xy[old] = cxy[new]
    if style == "persp":
        xy, _ = _place(prod, info, xy, keep, PERSP_K, PERSP_LEAN)
    else:
        xy2, pen = _place(prod, info, xy, keep, 1.0, 0.0)
        if style == "auto" and pen > 3.0:
            xy2, _ = _place(prod, info, xy, keep, PERSP_K, PERSP_LEAN)
        xy = xy2
    m = Chem.Mol(prod)
    conf = Chem.Conformer(m.GetNumAtoms())
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, (float(xy[i, 0]), float(xy[i, 1]), 0.0))
    conf.Set3D(False)
    m.RemoveAllConformers(); m.AddConformer(conf)
    return m


def draw_one(m, path, size=(700, 560), legend="", highlight=()):
    d = rdMolDraw2D.MolDraw2DCairo(*size)
    o = d.drawOptions()
    o.bondLineWidth = 2; o.legendFontSize = 22; o.padding = 0.08
    o.setHighlightColour((1.0, 0.55, 0.55))
    rdMolDraw2D.PrepareAndDrawMolecule(d, m, legend=legend, highlightAtoms=list(highlight))
    d.FinishDrawing()
    open(path, "wb").write(d.GetDrawingText())


def draw_sites(core, sites, path):
    m = depict(core, [])
    d = rdMolDraw2D.MolDraw2DCairo(700, 560)
    o = d.drawOptions(); o.bondLineWidth = 2
    hl, cols = [], {}
    palette = [(1, .6, .6), (.6, .8, 1), (.6, .95, .6), (1, .85, .5), (.85, .7, 1)]
    for s in sites:
        c = palette[(ord(s["class"]) - 65) % len(palette)]
        for i in (s["a"], s["b"]):
            hl.append(i); cols[i] = c
            m.GetAtomWithIdx(i).SetProp("atomNote", s["label"])
    rdMolDraw2D.PrepareAndDrawMolecule(d, m, highlightAtoms=hl, highlightAtomColors=cols,
                                       legend="bay sites: " + ", ".join(f'{s["label"]} {s["type"]}' for s in sites))
    d.FinishDrawing()
    open(path, "wb").write(d.GetDrawingText())


# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--smiles", action="append", help="input scaffold SMILES (repeatable)")
    ap.add_argument("--name", action="append", help="name for each --smiles")
    ap.add_argument("--input", help="file: 'SMILES name' per line")
    ap.add_argument("--bridges", default=",".join(DEFAULT_BRIDGES))
    ap.add_argument("--max-bridges", type=int, default=2)
    ap.add_argument("--same-bridge", action="store_true", help="multi-site products use one bridge type")
    ap.add_argument("--symmetric-only", action="store_true", help="keep only products with the scaffold's symmetry")
    ap.add_argument("--max-dist", type=float, default=3.8, help="3D a…b cutoff in Å for a real bay")
    ap.add_argument("--no-geom", action="store_true", help="skip the 3D bay check (topology only)")
    ap.add_argument("--out", default="bridge_out")
    ap.add_argument("--grid", type=int, default=48, help="molecules per scaffold in the grid image (0 = none)")
    ap.add_argument("--draw-all", action="store_true", help="one PNG per product")
    ap.add_argument("--xyz", action="store_true", help="3D xyz (ETKDG + MMFF/UFF) per product")
    ap.add_argument("--list-bridges", action="store_true")
    a = ap.parse_args(argv)

    if a.list_bridges:
        for k, v in BRIDGES.items():
            print(f"{k:10s} {v}")
        return
    jobs = []
    for i, s in enumerate(a.smiles or []):
        jobs.append((s, (a.name or [])[i] if a.name and i < len(a.name) else f"scaf{i+1}"))
    if a.input:
        for line in open(a.input):
            p = line.split()
            if p and not p[0].startswith("#"):
                jobs.append((p[0], p[1] if len(p) > 1 else f"scaf{len(jobs)+1}"))
    if not jobs:
        ap.error("give --smiles or --input")
    bridges = [b.strip() for b in a.bridges.split(",") if b.strip()]
    for b in bridges:
        if b not in BRIDGES:
            ap.error(f"unknown bridge {b}; see --list-bridges")
    os.makedirs(a.out, exist_ok=True)

    rows = []
    for smi, name in jobs:
        core = Chem.MolFromSmiles(smi)
        if core is None:
            print(f"[skip] cannot parse {name}", file=sys.stderr); continue
        sites = find_bay_sites(core, a.max_dist, geom=not a.no_geom)
        print(f"{name}: {len(sites)} bay sites:",
              ", ".join(f'{s["label"]}({s["type"]}, {s["dist"]} Å)' for s in sites))
        draw_sites(core, sites, os.path.join(a.out, f"{name}_sites.png"))
        prods = enumerate_products(core, sites, bridges, a.max_bridges, a.same_bridge, a.symmetric_only)
        print(f"  {len(prods)} unique products")
        gm, gl, gh = [], [], []
        for k, p in enumerate(prods):
            pid = f"{name}_{k+1:04d}"
            m = p["mol"]
            rows.append(dict(id=pid, scaffold=name, smiles=p["smiles"], n_bridges=p["n_bridges"],
                             sites=p["sites"], site_types=p["site_types"], bridges=p["bridges"],
                             symmetric=int(p["symmetric"]), formula=CalcMolFormula(m),
                             mw=round(Descriptors.MolWt(m), 2)))
            need = (a.grid and len(gm) < a.grid) or a.draw_all
            if need:
                dm = depict(m, p["info"])
                hl = [b["X"] for b in p["info"]]
                if a.grid and len(gm) < a.grid:
                    gm.append(dm); gh.append(hl); gl.append(f'{pid}  {p["sites"]}: {p["bridges"]}')
                if a.draw_all:
                    os.makedirs(os.path.join(a.out, "png"), exist_ok=True)
                    draw_one(dm, os.path.join(a.out, "png", pid + ".png"),
                             legend=f'{pid}  {p["sites"]}: {p["bridges"]}', highlight=hl)
            if a.xyz:
                os.makedirs(os.path.join(a.out, "xyz"), exist_ok=True)
                write_xyz(m, os.path.join(a.out, "xyz", pid + ".xyz"), p["smiles"])
        if gm:
            draw_grid(gm, gl, os.path.join(a.out, f"{name}_grid.png"), highlights=gh)
    if rows:
        with open(os.path.join(a.out, "products.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader(); w.writerows(rows)
        print(f"wrote {len(rows)} rows → {os.path.join(a.out, 'products.csv')}")


if __name__ == "__main__":
    main()
