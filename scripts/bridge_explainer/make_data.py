#!/usr/bin/env python3
"""Precompute every number and picture for the bay-bridge explainer page.
Runs the real generator (mr_gen.bridge.bay_bridge) on molecule 9 and writes data.json.
用法: python3 scripts/bridge_explainer/make_data.py && python3 scripts/bridge_explainer/build.py  → index.html"""
import os, json, math, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
import numpy as np
from mr_gen.bridge import bay_bridge as bb
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdDepictor
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

SMI = "c1ccc2c(c1)c1cccc3c1n2-c1cncc2c1B3c1cccc3c4ccccc4n-2c13"
core = Chem.MolFromSmiles(SMI)
n0 = core.GetNumAtoms()

def r(v, k=2): return round(float(v), k)

def mol_json(m, xy, scale=1.0):
    """Atoms/bonds with Kekulé orders; double bonds in rings get an inner line toward the ring centre."""
    mk = Chem.Mol(m); Chem.Kekulize(mk, clearAromaticFlags=False)
    ri = mk.GetRingInfo()
    xy = np.asarray(xy)[:, :2] * np.array([1, -1]) * scale
    atoms = [[a.GetSymbol(), r(xy[a.GetIdx(), 0]), r(xy[a.GetIdx(), 1]), a.GetTotalNumHs()] for a in mk.GetAtoms()]
    bonds = []
    for bd in mk.GetBonds():
        i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        o = 2 if bd.GetBondType() == Chem.BondType.DOUBLE else 1
        rec = [i, j, o]
        if o == 2:
            rings = [rg for rg in ri.BondRings() if bd.GetIdx() in rg]
            p, q = xy[i], xy[j]
            if rings:
                rg = min(rings, key=len)
                ats = {mk.GetBondWithIdx(b).GetBeginAtomIdx() for b in rg} | {mk.GetBondWithIdx(b).GetEndAtomIdx() for b in rg}
                c = xy[list(ats)].mean(0)
                mid = (p + q) / 2; v = c - mid; v /= np.linalg.norm(v)
                off = v * 0.25 * np.linalg.norm(q - p)
                sh = (q - p) * 0.14
                rec += [r(p[0] + off[0] + sh[0]), r(p[1] + off[1] + sh[1]), r(q[0] + off[0] - sh[0]), r(q[1] + off[1] - sh[1])]
            else:  # C=O / S=O: draw both lines offset to the sides
                n = np.array([-(q - p)[1], (q - p)[0]]); n /= np.linalg.norm(n)
                rec += ["sym", r(n[0] * 0.12), r(n[1] * 0.12)]
        bonds.append(rec)
    return dict(atoms=atoms, bonds=bonds)

# ---------------------------------------------------------------- step 1
dm = bb.depict(core, [])
cxy = dm.GetConformer().GetPositions()
D = Chem.GetDistanceMatrix(core)
ri = core.GetRingInfo()
step1 = dict(
    smiles=SMI, formula=CalcMolFormula(core), mw=r(Descriptors.MolWt(core)),
    n_atoms=n0, n_bonds=core.GetNumBonds(), n_H=sum(a.GetTotalNumHs() for a in core.GetAtoms()),
    n_rings=ri.NumRings(),
    elem={s: sum(1 for a in core.GetAtoms() if a.GetSymbol() == s) for s in ("C", "N", "B")},
    deg={str(d): sum(1 for a in core.GetAtoms() if a.GetDegree() == d) for d in (2, 3)},
    atom_info=[dict(i=a.GetIdx(), s=a.GetSymbol(), deg=a.GetDegree(), h=a.GetTotalNumHs(),
                    nb=[n.GetIdx() for n in a.GetNeighbors()], ring=a.IsInRing()) for a in core.GetAtoms()],
    mol=mol_json(core, cxy),
)

# ---------------------------------------------------------------- step 2/3
mh = bb.embed3d(core)
P = mh.GetConformer().GetPositions()
used_mmff = AllChem.MMFFHasAllMoleculeParams(Chem.AddHs(core))
Hof = {}
for a in mh.GetAtoms():
    if a.GetSymbol() == "H":
        Hof[a.GetNeighbors()[0].GetIdx()] = a.GetIdx()
CH = [a.GetIdx() for a in core.GetAtoms() if a.GetSymbol() == "C" and a.GetIsAromatic() and a.GetTotalNumHs() >= 1]
pairs = list(itertools.combinations(CH, 2))
cands = []
for a, b in pairs:
    if D[a, b] != 4: continue
    path = list(Chem.GetShortestPath(core, a, b)); mid = path[1:-1]
    same = ri.AreAtomsInSameRing(a, b)
    degs = [core.GetAtomWithIdx(i).GetDegree() for i in mid]
    fused = all(d == 3 for d in degs)
    d = float(np.linalg.norm(P[a] - P[b]))
    dhh = float(np.linalg.norm(P[Hof[a]] - P[Hof[b]]))
    cands.append(dict(a=a, b=b, path=path, type="-".join(core.GetAtomWithIdx(i).GetSymbol() for i in path),
                      mid_deg=degs, same_ring=bool(same), fused=fused, d=r(d), dHH=r(dhh),
                      ok=bool(fused and not same and d < 3.8)))
sites = bb.find_bay_sites(core)
lab = {(s["a"], s["b"]): s["label"] for s in sites}
for c in cands:
    c["label"] = lab.get((c["a"], c["b"]), "")
# 3D in its own frame: PCA so the core plane faces the viewer
heavy = P[:n0]; cen = heavy.mean(0)
_, _, Vt = np.linalg.svd(heavy - cen)
Q = (P - cen) @ Vt.T
# keep B on top in 3D view as well
bi = [a.GetIdx() for a in core.GetAtoms() if a.GetSymbol() == "B"][0]
th = math.pi / 2 - math.atan2(Q[bi, 1], Q[bi, 0])
R = np.array([[math.cos(th), -math.sin(th), 0], [math.sin(th), math.cos(th), 0], [0, 0, 1]])
Q = Q @ R.T
step23 = dict(
    CH=CH, n_pairs=len(pairs), n_d4=len(cands), n_notsame=sum(1 for c in cands if not c["same_ring"]),
    n_fused=sum(1 for c in cands if c["fused"] and not c["same_ring"]), n_pass=sum(c["ok"] for c in cands),
    cands=cands, cutoff=3.8, ff="MMFF" if used_mmff else "UFF",
    xyz=dict(atoms=[[a.GetSymbol(), r(Q[a.GetIdx(), 0]), r(Q[a.GetIdx(), 1]), r(Q[a.GetIdx(), 2])] for a in mh.GetAtoms()],
             bonds=[[bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()] for bd in mh.GetBonds()], H=Hof),
    sites=[dict(label=s["label"], a=s["a"], b=s["b"], type=s["type"], dist=s["dist"], path=s["path"]) for s in sites],
)

# ---------------------------------------------------------------- step 4
siteA1 = [s for s in sites if s["label"] == "A1"][0]
frag, x, dummies, txy = bb.bridge_template("spiroF")
fragj = mol_json(frag, txy)
p1, info1 = bb.insert_bridges(core, [(siteA1, "spiroF")])
dp1 = bb.depict(p1, info1)
ring6 = [siteA1["a"]] + siteA1["path"][1:-1] + [siteA1["b"]]
step4 = dict(
    bridge_smiles=bb.BRIDGES["spiroF"], frag=fragj, frag_X=x, frag_dummies=dummies,
    frag_formula=CalcMolFormula(Chem.MolFromSmiles(bb.BRIDGES["spiroF"].replace("*", "[H]"))),
    site=siteA1["label"], a=siteA1["a"], b=siteA1["b"], path=siteA1["path"],
    product=mol_json(p1, dp1.GetConformer().GetPositions()), X=info1[0]["X"], deco=info1[0]["deco"],
    product_formula=CalcMolFormula(p1), product_mw=r(Descriptors.MolWt(p1)),
    ring_atoms=ring6 + [info1[0]["X"]],
)

# ---------------------------------------------------------------- step 5
bridges = bb.DEFAULT_BRIDGES
seen = set(); rows = []
dup_example = None
first_smiles = {}
for k in (1, 2):
    for combo in itertools.combinations(sites, k):
        ends = [e for s in combo for e in (s["a"], s["b"])]
        overlap = len(set(ends)) != len(ends)
        raw = new = 0
        for bset in itertools.product(bridges, repeat=k):
            if overlap: break
            raw += 1
            m, _ = bb.insert_bridges(core, list(zip(combo, bset)))
            smi = Chem.MolToSmiles(m)
            key = "+".join(s["label"] for s in combo) + ":" + "+".join(bset)
            if smi in seen:
                if dup_example is None and k == 1:
                    dup_example = dict(this=key, same_as=first_smiles[smi], smiles=smi)
                continue
            seen.add(smi); first_smiles[smi] = key; new += 1
        rows.append(dict(k=k, sites="+".join(s["label"] for s in combo), ends=ends, overlap=overlap,
                         raw=raw, new=new))
prods = bb.enumerate_products(core, sites, bridges, 2)
prods_sym = bb.enumerate_products(core, sites, bridges, 2, symmetric_only=True)
step5 = dict(bridges=bridges, rows=rows, total=len(prods), total_sym=len(prods_sym), dup=dup_example,
             sym_list=[f'{p["sites"]}:{p["bridges"]}' for p in prods_sym],
             raw_total=sum(r_["raw"] for r_ in rows))
# canonical rank example: A1 vs A2 atoms share ranks
ranks = list(Chem.CanonicalRankAtoms(core, breakTies=False))
step5["rank_example"] = dict(A1=[ranks[siteA1["a"]], ranks[siteA1["b"]]],
                             A2=[ranks[s["a"]] for s in sites if s["label"] == "A2"] + [ranks[s["b"]] for s in sites if s["label"] == "A2"])

# ---------------------------------------------------------------- step 6
siteA2 = [s for s in sites if s["label"] == "A2"][0]
pt, infot = bb.insert_bridges(core, [(siteA1, "spiroF"), (siteA2, "spiroF")])
naive = Chem.Mol(pt); rdDepictor.Compute2DCoords(naive)
# core-only layout (X kept, decorations removed), B up — same code path as depict()
deco_all = sorted({i for b_ in infot for i in b_["deco"]})
keep = [i for i in range(pt.GetNumAtoms()) if i not in set(deco_all)]
rw = Chem.RWMol(pt)
for i in reversed(deco_all): rw.RemoveAtom(i)
cm = rw.GetMol(); cm.UpdatePropertyCache(strict=False); Chem.GetSymmSSSR(cm)
rdDepictor.Compute2DCoords(cm)
cxy2 = cm.GetConformer().GetPositions()[:, :2]
bidx = [a.GetIdx() for a in cm.GetAtoms() if a.GetSymbol() == "B"]
cen = cxy2.mean(0); v = cxy2[bidx].mean(0) - cen
cxy2 = bb._rot(cxy2, cen, math.pi / 2 - math.atan2(v[1], v[0]))
xy0 = np.full((pt.GetNumAtoms(), 2), np.nan)
for new, old in enumerate(keep): xy0[old] = cxy2[new]
core_only = mol_json(cm, cxy2)

# trace of orientation choice for the first bridge (same maths as bb._place)
def trace_first(k, lean):
    prod, info = pt, infot
    xy = xy0.copy()
    bonds = [(b_.GetBeginAtomIdx(), b_.GetEndAtomIdx()) for b_ in prod.GetBonds()]
    placed = set(keep); ccen = xy0[keep].mean(0)
    b = sorted(info, key=lambda b_: -len(b_["deco"]))[0]
    frag, x, dummies, txy = bb.bridge_template(b["name"])
    src = [txy[x], txy[dummies[0]], txy[dummies[1]]]
    Xp = xy[b["X"]]; u0 = Xp - (xy[b["a"]] + xy[b["b"]]) / 2; u0 /= np.linalg.norm(u0)
    out = []
    for reflect in (False, True):
        for oi, order in enumerate(((b["a"], b["b"]), (b["b"], b["a"]))):
            f = bb._fit2d(src, [Xp, xy[order[0]], xy[order[1]]], reflect)
            ids = list(b["deco"])
            base = np.array([f(txy[prod.GetAtomWithIdx(i).GetIntProp("tmpl_idx")][None])[0] for i in ids])
            q = base - Xp; sc = q @ u0; tc = q @ np.array([-u0[1], u0[0]])
            best = None
            for lsgn in ((1, -1) if lean else (1,)):
                sc2 = sc + lsgn * lean * tc
                base2 = Xp + np.outer(sc2, u0) + np.outer(k * tc, [-u0[1], u0[0]])
                for dth in (0, 10, -10, 20, -20, 30, -30, 40, -40):
                    Pp = bb._rot(base2, Xp, math.radians(dth))
                    cand = dict(zip(ids, Pp))
                    raw = bb._penalty(Pp, cand, xy, placed, bonds, b["X"])
                    pen = raw + abs(dth) * 0.002 - 0.01 * float(np.linalg.norm(Pp.mean(0) - ccen))
                    if best is None or pen < best[0]:
                        best = (pen, cand, dth, lsgn, raw)
            xx = xy.copy()
            for i, p in best[1].items(): xx[i] = p
            sub = [i for i in range(prod.GetNumAtoms()) if not np.isnan(xx[i, 0]) and (i in keep or i in b["atoms"])]
            # draw subset: core + this bridge
            rw2 = Chem.RWMol(prod)
            drop = [i for i in range(prod.GetNumAtoms()) if i not in sub]
            for i in reversed(drop): rw2.RemoveAtom(i)
            sm = rw2.GetMol(); sm.UpdatePropertyCache(strict=False); Chem.GetSymmSSSR(sm)
            # split the raw penalty into its two parts
            Pb = np.array(list(best[1].values()))
            others = [j for j in placed if j != b["X"]]
            ov = sum(float(np.sum(np.clip(1.25 * bb.L - np.linalg.norm(xy[others] - p, axis=1), 0, None) ** 2)) * 10 for p in Pb)
            ncross = int(round((best[4] - ov) / 100))
            out.append(dict(reflect=reflect, order=oi, dth=best[2], lean=best[3], raw=r(best[4], 2), pen=r(best[0], 3),
                            ov=r(ov, 2), ncross=ncross,
                            mol=mol_json(sm, xx[sub]), X=sub.index(b["X"]),
                            deco=[sub.index(i) for i in b["deco"]]))
    return out

tr = trace_first(bb.PERSP_K, bb.PERSP_LEAN)
flat = bb.depict(pt, infot, style="flat")
final = bb.depict(pt, infot)
Xs = [b_["X"] for b_ in infot]; decos = sorted({i for b_ in infot for i in b_["deco"]})
def min_nb(m):
    """closest pair of atoms that are not bonded, and the median bond length, in drawing units"""
    A = m.GetConformer().GetPositions()[:, :2]
    bs = {(b_.GetBeginAtomIdx(), b_.GetEndAtomIdx()) for b_ in m.GetBonds()}
    md = min(float(np.linalg.norm(A[i] - A[j])) for i in range(len(A)) for j in range(i + 1, len(A)) if (i, j) not in bs and (j, i) not in bs)
    bl = float(np.median([np.linalg.norm(A[i] - A[j]) for i, j in bs]))
    return dict(min=r(md), bond=r(bl))
step6 = dict(gap=dict(naive=min_nb(naive), flat=min_nb(flat), final=min_nb(final)), naive=mol_json(naive, naive.GetConformer().GetPositions()),
             core_only=core_only, core_X=[keep.index(x_) for x_ in Xs],
             trace=tr, flat=mol_json(flat, flat.GetConformer().GetPositions()),
             final=mol_json(final, final.GetConformer().GetPositions()), X=Xs, deco=decos,
             k=bb.PERSP_K, lean=bb.PERSP_LEAN, formula=CalcMolFormula(pt), mw=r(Descriptors.MolWt(pt)),
             smiles=Chem.MolToSmiles(pt))

# ---------------------------------------------------------------- picker
pick = {}
opts = {"A1": [siteA1], "B": [s for s in sites if s["label"] == "B"], "A1+A2": [siteA1, siteA2],
        "A1+A2+B": [siteA1, siteA2] + [s for s in sites if s["label"] == "B"]}
for bn in bb.BRIDGES:
    for on, ss in opts.items():
        m, info = bb.insert_bridges(core, [(s, bn) for s in ss])
        d_ = bb.depict(m, info)
        pick[f"{bn}|{on}"] = dict(mol=mol_json(d_, d_.GetConformer().GetPositions()),
                                  X=[b_["X"] for b_ in info], deco=sorted({i for b_ in info for i in b_["deco"]}),
                                  formula=CalcMolFormula(m), mw=r(Descriptors.MolWt(m)), smiles=Chem.MolToSmiles(m),
                                  sym=bb.core_partition(m, n0) == bb.core_partition(core, n0))
lib = [dict(name=k_, smiles=v_) for k_, v_ in bb.BRIDGES.items()]

out = dict(step1=step1, step23=step23, step4=step4, step5=step5, step6=step6, pick=pick, lib=lib,
           site_opts=list(opts))
json.dump(out, open(os.path.join(HERE, "data.json"), "w"), ensure_ascii=False, separators=(",", ":"))
# console summary
print(step1["formula"], step1["n_atoms"], step1["n_bonds"], step1["n_rings"], step1["deg"], step1["elem"])
print("CH", len(CH), "pairs", len(pairs), "d4", step23["n_d4"], "notsame", step23["n_notsame"], "fused", step23["n_fused"], "pass", step23["n_pass"], step23["ff"])
for c in cands: print(c["a"], c["b"], c["type"], c["mid_deg"], c["d"], c["dHH"], c["ok"], c["label"])
print("frag", step4["frag_formula"], "prod", step4["product_formula"], step4["product_mw"])
for row in rows: print(row)
print("total", step5["total"], "sym", step5["total_sym"], "raw", step5["raw_total"], step5["dup"], step5["rank_example"])
print("target", step6["formula"], step6["mw"])
for t in tr: print(t["reflect"], t["order"], t["dth"], t["lean"], t["raw"], t["ov"], t["ncross"], t["pen"])
print(os.path.getsize(os.path.join(HERE, "data.json")))
