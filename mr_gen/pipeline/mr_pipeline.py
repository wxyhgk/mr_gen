#!/usr/bin/env python3
"""
mr_pipeline.py — 多套规则串联生成 MR-TADF 分子 (chained rule-based generator)

思路
  每条规则是一个"操作"：输入一个分子，输出一串分子。操作可以按任意顺序串起来，
  上一步的全部产物就是下一步的输入。每一步之后都做：RDKit 规范化 + 去重 → 合理性过滤
  → (可选) 只留保持对称的 → (可选) 用指纹挑最分散的 N 个。每一步的数目都记下来。

规则 (操作)
  aza     芳香 CH → N（吡啶型氮）。不许出现 N–N 相连。
  fuse    在一个全碳六元环的 CH=CH 边上再并一个环：苯、吡啶、噻吩、呋喃、苯并噻吩、
          苯并呋喃、N-苯基吲哚、二甲基茚、螺芴茚（见 FUSE 表，可自己加）。
          两端的 CH 都不能是湾区 H，免得形成拥挤的"峡湾"。rings=benzo/thieno 选环。
          （老写法 benzo 仍可用，等于 fuse:rings=benzo）
  bridge  湾区插桥（调用 mr_gen.bridge.bay_bridge 的找位点和桥库）：螺芴、螺氧杂蒽、
          CMe2、O、S、NPh、SiPh2 ……
  subst   在 CH 上挂取代基：tBu Me Ph CN F，以及给体 Cz(咔唑-9-基) DPA(二苯胺基)。
          拥挤规则：非 F 基团不能离 B、咔唑型 N、桥原子 2 根键以内，不能挂在湾区 H 上，
          两个非 F 基团不能互为邻位。
  只在"骨架原子"（种子 + aza + fuse 产生的原子）上动手，不改桥和取代基自己。

每一步的写法  name:key=val,key=val
  n=0-2        这一步加几次（0 表示也保留原样）
  keep=500     这一步做完最多留多少个（按 Morgan 指纹 MaxMin 挑最分散的）
  per_mol=20   每个输入分子最多出多少个（固定随机种子抽样，防止爆炸）
  sym=1        只留保持输入对称性的产物
  bridges=spiroF/CMe2/O   (bridge) 用哪些桥，用 / 隔开
  groups=tBu/Ph/CN        (subst) 用哪些取代基
多步用 ; 隔开，例如
  --steps "aza:n=0-1; fuse:n=0-1,rings=benzo/thieno/spiroIndeno; bridge:n=1-2,bridges=spiroF/spiroXan/CMe2/O; subst:n=0-2,per_mol=12"

全局过滤  --max-mw 1200 --max-heavy 90 --max-aza 2

用法
  mr-gen pipeline --out run1                    # 用默认两种种子和默认流程
  mr-gen pipeline --smiles "<SMILES>" --name foo --steps "bridge:n=1-2; subst:n=0-1"
  mr-gen pipeline --list
"""
import argparse, csv, itertools, json, math, os, random, time
from collections import Counter

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from ..bridge import bay_bridge as bb
from ..common import parse_range, strip_h, sanitized, maxmin_indices, write_xyz, seg_cross, draw_grid, read_core_table

RDLogger.DisableLog("rdApp.*")

SEEDS = {
    "parent": "c1cc2c3c(c1)-n1c4ccccc4c4cccc(c41)B3c1cccc3c4ccccc4n-2c13",
    "m9":     "c1ccc2c(c1)c1cccc3c1n2-c1cncc2c1B3c1cccc3c4ccccc4n-2c13",
}

GROUPS = {
    "tBu": "*C(C)(C)C",
    "Me":  "*C",
    "Ph":  "*c1ccccc1",
    "CN":  "*C#N",
    "F":   "*F",
    "Cz":  "*n1c2ccccc2c2ccccc21",
    "DPA": "*N(c1ccccc1)c1ccccc1",
}
DEFAULT_GROUPS = ["tBu", "Ph", "CN", "F", "Cz"]
DEFAULT_BRIDGES = ["spiroF", "spiroXan", "spiroAcr", "CMe2", "O", "SiPh2"]
SPIRO = {"spiroF", "spiroXan", "spiroAcr"}

DEFAULT_STEPS = ("aza:n=0-1; fuse:n=0-1,keep=400; "
                 "bridge:n=1-2,keep=1500; "
                 "subst:n=0-2,per_mol=12")


# ---------------------------------------------------------------------------
# 记录：分子 + 它经历过的规则
# ---------------------------------------------------------------------------
class Rec:
    __slots__ = ("mol", "seed", "hist", "smi")

    def __init__(self, mol, seed, hist):
        self.mol, self.seed, self.hist = mol, seed, list(hist)
        self.smi = Chem.MolToSmiles(mol)


def origin(at):
    return at.GetProp("origin") if at.HasProp("origin") else "core"


def core_ch(m):
    """骨架上带 H 的芳香碳。"""
    return [a.GetIdx() for a in m.GetAtoms()
            if origin(a) == "core" and a.GetSymbol() == "C" and a.GetIsAromatic()
            and a.GetTotalNumHs() >= 1]


_bay_cache = {}


def _core_only(m):
    """去掉桥和取代基（只留骨架原子），返回 (骨架分子, 骨架索引→原索引)。"""
    keep = [a.GetIdx() for a in m.GetAtoms() if origin(a) == "core"]
    if len(keep) == m.GetNumAtoms():
        return Chem.Mol(m), list(range(m.GetNumAtoms()))
    rw = Chem.RWMol(m)
    for a in rw.GetAtoms():
        a.SetIntProp("oidx", a.GetIdx())
    for i in sorted(set(range(m.GetNumAtoms())) - set(keep), reverse=True):
        rw.RemoveAtom(i)
    for a in rw.GetAtoms():
        strip_h(a)
        if a.GetSymbol() == "N" and a.GetIsAromatic() and a.GetDegree() == 2:
            a.SetNoImplicit(True)
    c = rw.GetMol()
    Chem.SanitizeMol(c)
    return c, [a.GetIntProp("oidx") for a in c.GetAtoms()]


def bay_sites(m):
    """真正的湾区位点。几何检查（3D）只在"骨架"上做一次并缓存——桥和取代基
    不改变湾区在哪；两端必须在当前分子里还带 H。"""
    core, back = _core_only(m)
    key = Chem.MolToSmiles(core)
    ranks = list(Chem.CanonicalRankAtoms(core))
    if key not in _bay_cache:
        sites = bb.find_bay_sites(core)
        _bay_cache[key] = [dict(s, path=[ranks[i] for i in s["path"]]) for s in sites]
    inv = {r: i for i, r in enumerate(ranks)}
    out = []
    for s in _bay_cache[key]:
        path = [back[inv[r]] for r in s["path"]]
        a, b = path[0], path[-1]
        if m.GetAtomWithIdx(a).GetTotalNumHs() < 1 or m.GetAtomWithIdx(b).GetTotalNumHs() < 1:
            continue
        out.append(dict(s, a=a, b=b, path=path))
    return out


def bay_endpoints(m):
    return {i for s in bay_sites(m) for i in (s["a"], s["b"])}


# ---------------------------------------------------------------------------
# 单次操作：一个分子 → 一串 (分子, 本次历史记号)
# ---------------------------------------------------------------------------
def op_aza_once(m, opt):
    out = []
    for i in core_ch(m):
        at = m.GetAtomWithIdx(i)
        if any(n.GetSymbol() == "N" and n.GetIsAromatic() for n in at.GetNeighbors()):
            continue  # 不要 N–N
        if not at.IsInRingSize(6):
            continue
        rw = Chem.RWMol(m)
        a = rw.GetAtomWithIdx(i)
        a.SetAtomicNum(7); a.SetNumExplicitHs(0); a.SetNoImplicit(True)
        try:
            out.append((sanitized(rw), "aza"))
        except Exception:
            pass
    return out


# 并环库：两个虚原子 [1*] [2*] 分别接到被并的那条 CH=CH 边的两端（凯库勒式写法）。
# 每种可以写几个模板（比如吡啶 N 的不同位置）；两端还会互换一次，再按规范 SMILES 去重。
FUSE = {
    "benzo":       ["[1*]C=CC=C[2*]"],                                  # 苯并
    "pyrido":      ["[1*]N=CC=C[2*]", "[1*]C=NC=C[2*]"],                # 吡啶并
    "thieno":      ["[1*]SC=C[2*]"],                                    # 噻吩并
    "furo":        ["[1*]OC=C[2*]"],                                    # 呋喃并
    "benzothieno": ["[1*]SC1=CC=CC=C1[2*]"],                            # 苯并噻吩并（二苯并噻吩型）
    "benzofuro":   ["[1*]OC1=CC=CC=C1[2*]"],                            # 苯并呋喃并（二苯并呋喃型）
    "indolo":      ["[1*]N(C1=CC=CC=C1)C1=CC=CC=C1[2*]"],               # N-苯基吲哚并（吲哚并咔唑型）
    "indeno":      ["[1*]C(C)(C)C1=CC=CC=C1[2*]"],                      # 二甲基茚并（芴型，sp3 C）
    "spiroIndeno": ["[1*]C1(C2=CC=CC=C2C2=CC=CC=C12)C1=CC=CC=C1[2*]"],  # 螺芴茚并（芴型 + 螺芴）
}
DEFAULT_RINGS = list(FUSE)
SPIRO_FUSE = {"spiroIndeno"}


def fuse_edges(m):
    """能并环的边：全碳芳香六元环上的 CH=CH，两端都不是湾区 H（免得挤出"峡湾"）。"""
    bays = bay_endpoints(m)
    ri = m.GetRingInfo()
    out = []
    for bd in m.GetBonds():
        i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        ai, aj = m.GetAtomWithIdx(i), m.GetAtomWithIdx(j)
        if not bd.GetIsAromatic():
            continue
        if any(origin(a) != "core" or a.GetSymbol() != "C" or a.GetTotalNumHs() < 1 for a in (ai, aj)):
            continue
        if i in bays or j in bays:
            continue
        if any(i in ring and j in ring and len(ring) == 6 and
               all(m.GetAtomWithIdx(k).GetSymbol() == "C" and m.GetAtomWithIdx(k).GetIsAromatic() for k in ring)
               for ring in ri.AtomRings()):
            out.append((i, j))
    return out


_frag_cache = {}


def _fuse_frag(smi):
    if smi not in _frag_cache:
        f = Chem.MolFromSmiles(smi, sanitize=False)
        Chem.SanitizeMol(f, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY)
        ends = {}
        for a in f.GetAtoms():
            if a.GetAtomicNum() == 0:
                ends[a.GetIsotope()] = (a.GetIdx(), a.GetNeighbors()[0].GetIdx())
        _frag_cache[smi] = (f, ends)
    return _frag_cache[smi]


def op_fuse_once(m, opt):
    rings = opt.get("rings", DEFAULT_RINGS)
    out = []
    for i, j in fuse_edges(m):
        for rname in rings:
            for smi in FUSE[rname]:
                f, ends = _fuse_frag(smi)
                for ei, ej in ((i, j), (j, i)):
                    rw = Chem.RWMol(m)
                    Chem.Kekulize(rw, clearAromaticFlags=True)
                    mp = {}
                    for at in f.GetAtoms():
                        if at.GetAtomicNum() == 0:
                            continue
                        na = Chem.Atom(at.GetAtomicNum())
                        na.SetProp("origin", "core"); na.SetProp("fused", rname)
                        mp[at.GetIdx()] = rw.AddAtom(na)
                    for bd in f.GetBonds():
                        a, b = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
                        if a in mp and b in mp:
                            rw.AddBond(mp[a], mp[b], bd.GetBondType())
                    rw.AddBond(mp[ends[1][1]], ei, Chem.BondType.SINGLE)
                    rw.AddBond(mp[ends[2][1]], ej, Chem.BondType.SINGLE)
                    for k in (ei, ej):
                        strip_h(rw.GetAtomWithIdx(k))
                    try:
                        out.append((sanitized(rw), rname))
                    except Exception:
                        pass
    return out


def _attach(rw, smi, anchor, props):
    """把 *X 片段接到 anchor 上，返回 {片段原子索引: 新索引}。不留虚原子，老原子索引不变。"""
    frag = Chem.MolFromSmiles(smi)
    dummies = [a.GetIdx() for a in frag.GetAtoms() if a.GetAtomicNum() == 0]
    mp = {}
    for at in frag.GetAtoms():
        if at.GetAtomicNum() == 0:
            continue
        na = Chem.Atom(at)
        for k, v in props.items():
            (na.SetIntProp if isinstance(v, int) else na.SetProp)(k, v)
        na.SetIntProp("tmpl_idx", at.GetIdx())
        mp[at.GetIdx()] = rw.AddAtom(na)
    for bd in frag.GetBonds():
        i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        if i in mp and j in mp:
            rw.AddBond(mp[i], mp[j], bd.GetBondType())
            if bd.GetIsAromatic():
                rw.GetBondBetweenAtoms(mp[i], mp[j]).SetIsAromatic(True)
    for d in dummies:
        nb = frag.GetAtomWithIdx(d).GetNeighbors()[0].GetIdx()
        tgt = anchor if not isinstance(anchor, list) else anchor.pop(0)
        rw.AddBond(mp[nb], tgt, Chem.BondType.SINGLE)
        strip_h(rw.GetAtomWithIdx(tgt))
    return mp


def _next_bid(m):
    ids = [a.GetIntProp("brid") for a in m.GetAtoms() if a.HasProp("brid")]
    return max(ids) + 1 if ids else 0


def op_bridge(m, nmin, nmax, opt):
    """一次性枚举 1..nmax 个位点的组合（位点只算一次，免得重复做 3D）。"""
    sites = bay_sites(m)
    names = opt.get("bridges", DEFAULT_BRIDGES)
    same = bool(int(opt.get("same", 0)))
    out = [(m, None)] if nmin == 0 else []
    for k in range(max(1, nmin), nmax + 1):
        for combo in itertools.combinations(sites, k):
            ends = [e for s in combo for e in (s["a"], s["b"])]
            if len(set(ends)) != len(ends):
                continue
            for bset in itertools.product(names, repeat=k):
                if same and len(set(bset)) > 1:
                    continue
                rw = Chem.RWMol(m)
                bid = _next_bid(m)
                for s, bname in zip(combo, bset):
                    _attach(rw, bb.BRIDGES[bname], [s["a"], s["b"]],
                            {"origin": "bridge", "brid": bid, "bname": bname})
                    bid += 1
                try:
                    mm = sanitized(rw)
                except Exception:
                    continue
                out.append((mm, "bridge(" + ",".join(f"{s['label']}:{b}" for s, b in zip(combo, bset)) + ")"))
    return out


def _bridge_atoms(m):
    return [a.GetIdx() for a in m.GetAtoms() if a.HasProp("brid") and a.GetIntProp("tmpl_idx") == _bridge_x(a.GetProp("bname"))]


_bx = {}


def _bridge_x(name):
    if name not in _bx:
        _bx[name] = bb.bridge_template(name)[1]
    return _bx[name]


def op_subst_once(m, opt, limit=None, rng=None):
    groups = opt.get("groups", DEFAULT_GROUPS)
    choices = subst_choices(m, groups)
    if limit and len(choices) > limit:
        choices = rng.sample(choices, limit)
    out = []
    for i, g in choices:
        rw = Chem.RWMol(m)
        _attach(rw, GROUPS[g], i, {"origin": "sub", "grp": g})
        rw.GetAtomWithIdx(i).SetProp("subst", g)
        try:
            out.append((sanitized(rw), g))
        except Exception:
            pass
    return out


def subst_choices(m, groups):
    """能挂的 (位置, 基团)。"""
    D = Chem.GetDistanceMatrix(m)
    bays = bay_endpoints(m)
    hot = [a.GetIdx() for a in m.GetAtoms()
           if a.GetSymbol() == "B" or (a.GetSymbol() == "N" and a.GetIsAromatic() and a.GetDegree() == 3
                                       and origin(a) == "core")]
    hot += _bridge_atoms(m)
    hot += [a.GetIdx() for a in m.GetAtoms() if a.HasProp("fused") and a.GetSymbol() == "C"
            and a.GetDegree() == 4]                     # 茚、螺芴茚里的 sp3 C
    subs = [a.GetIdx() for a in m.GetAtoms() if a.HasProp("subst") and a.GetProp("subst") != "F"]
    out = []
    for i in core_ch(m):
        crowded = (i in bays or any(D[i, h] <= 2 for h in hot) or any(D[i, s] <= 1 for s in subs))
        for g in groups:
            if g != "F" and crowded:
                continue
            out.append((i, g))
    return out


ONCE = {"aza": lambda m, opt, limit=None, rng=None: op_aza_once(m, opt),
        "fuse": lambda m, opt, limit=None, rng=None: op_fuse_once(m, opt),
        "subst": op_subst_once}


# ---------------------------------------------------------------------------
# 过滤、对称、挑选
# ---------------------------------------------------------------------------
def partition(m, n0):
    ranks = list(Chem.CanonicalRankAtoms(m, breakTies=False))[:n0]
    g = {}
    for i, r in enumerate(ranks):
        g.setdefault(r, []).append(i)
    return sorted(tuple(v) for v in g.values())


def _bulky(nb):
    """环外、伸出平面的大基团原子：季碳 sp3 C（螺碳、CMe2、tBu、CF3）、Si、SO2 的 S"""
    if nb.GetIsAromatic():
        return False
    s, hv = nb.GetSymbol(), nb.GetDegree()
    return (s == "C" and hv >= 4) or s == "Si" or (s in ("S", "P") and hv >= 3)


def ortho_bulk(m):
    """两个伸出平面的大基团挂在相邻两个芳香原子上（邻位）就算撞。
    例：螺茚的螺碳旁边又插了 CMe2 桥，甲基会顶到螺芴的苯环上（UFF 多出约 20 kcal/mol）。
    四个原子同在一个环里的不算（比如螺吖啶自己环里的 CMe2 和螺碳）。"""
    rings = [set(r) for r in m.GetRingInfo().AtomRings()]
    for bd in m.GetBonds():
        a, b = bd.GetBeginAtom(), bd.GetEndAtom()
        if not (a.GetIsAromatic() and b.GetIsAromatic()):
            continue
        for x in [n.GetIdx() for n in a.GetNeighbors() if _bulky(n)]:
            for y in [n.GetIdx() for n in b.GetNeighbors() if _bulky(n)]:
                if x == y:
                    continue
                q = {a.GetIdx(), b.GetIdx(), x, y}
                if any(q <= r for r in rings):
                    continue
                return True
    return False


def passes(m, args):
    if ortho_bulk(m):
        return "ortho_bulk"
    if m.GetNumHeavyAtoms() > args.max_heavy:
        return "heavy"
    if Descriptors.MolWt(m) > args.max_mw:
        return "mw"
    for bd in m.GetBonds():
        a, b = bd.GetBeginAtom(), bd.GetEndAtom()
        if a.GetSymbol() == "N" and b.GetSymbol() == "N" and a.GetIsAromatic() and b.GetIsAromatic():
            return "NN"
    n_pyr = sum(1 for a in m.GetAtoms() if a.GetSymbol() == "N" and a.GetIsAromatic()
                and a.GetDegree() == 2 and origin(a) == "core")
    if n_pyr > args.max_aza:
        return "aza"
    return None


def maxmin(recs, n, seed=42):
    if len(recs) <= n:
        return recs
    return [recs[i] for i in maxmin_indices([r.mol for r in recs], n, seed=seed)]


def parse_steps(text):
    steps = []
    for chunk in text.split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        name, _, rest = chunk.partition(":")
        name = name.strip()
        if name == "benzo":                 # 老写法：benzo = 只并苯环
            name, rest = "fuse", (rest + ",rings=benzo") if rest.strip() else "rings=benzo"
        if name not in ("aza", "fuse", "bridge", "subst"):
            raise SystemExit(f"unknown step {name}")
        opt = {}
        for kv in filter(None, (x.strip() for x in rest.split(","))):
            k, _, v = kv.partition("=")
            opt[k.strip()] = v.strip()
        if "bridges" in opt:
            opt["bridges"] = opt["bridges"].split("/")
            for b in opt["bridges"]:
                if b not in bb.BRIDGES:
                    raise SystemExit(f"unknown bridge {b}")
        if "rings" in opt:
            opt["rings"] = opt["rings"].split("/")
            for g in opt["rings"]:
                if g not in FUSE:
                    raise SystemExit(f"unknown ring {g}")
        if "groups" in opt:
            opt["groups"] = opt["groups"].split("/")
            for g in opt["groups"]:
                if g not in GROUPS:
                    raise SystemExit(f"unknown group {g}")
        opt["n"] = parse_range(opt.get("n", "1" if name == "bridge" else "0-1"))
        steps.append((name, opt))
    return steps


def run_step(recs, name, opt, args, rng):
    nmin, nmax = opt["n"]
    per_mol = int(opt["per_mol"]) if "per_mol" in opt else None
    sym = bool(int(opt.get("sym", 0)))
    seen, out = {}, []
    stats = Counter()
    for r in recs:
        n0 = r.mol.GetNumAtoms()
        part0 = partition(r.mol, n0) if sym else None
        if name == "bridge":
            cand = [(m, tag) for m, tag in op_bridge(r.mol, nmin, nmax, opt)]
            cand = [(m, [tag] if tag else []) for m, tag in cand]
        else:
            layer = [(r.mol, [])]
            cand = list(layer) if nmin == 0 else []
            local = {r.smi}
            if name == "subst":  # 不抽样时会有多少（粗估：c 个单取代选择 → 约 c + c(c-1)/2 个双取代）
                c = len(subst_choices(r.mol, opt.get("groups", DEFAULT_GROUPS)))
                stats["est_full"] += 1 + sum(math.comb(c, j) for j in range(1, nmax + 1))
            for k in range(1, nmax + 1):
                nxt = []
                if per_mol and len(layer) > per_mol:
                    layer = rng.sample(layer, per_mol)
                lim = per_mol if (k == 1 or not per_mol) else max(2, -(-per_mol // max(1, len(layer))))
                for m, tags in layer:
                    for mm, tag in ONCE[name](m, opt, lim, rng):
                        s = Chem.MolToSmiles(mm)
                        if s in local:
                            continue
                        local.add(s)
                        nxt.append((mm, tags + [tag]))
                layer = nxt
                if k >= nmin:
                    cand += layer
        stats["raw"] += len(cand)
        mine = []
        for m, tags in cand:
            s = Chem.MolToSmiles(m)
            if s in seen:
                stats["dup"] += 1
                continue
            seen[s] = True
            why = passes(m, args)
            if why:
                stats["fail_" + why] += 1
                continue
            if sym and partition(m, n0) != part0:
                stats["asym"] += 1
                continue
            if name in ("subst", "fuse"):
                hist = r.hist + ([f"{name}({'+'.join(tags)})"] if tags else [])
            else:
                hist = r.hist + ([f"{name}({len(tags)})"] if tags else [])
            if name == "bridge":
                hist = r.hist + tags
            mine.append(Rec(m, r.seed, hist))
        if per_mol and len(mine) > per_mol:
            stats["per_mol_cut"] += len(mine) - per_mol
            keep0 = [x for x in mine if x.smi == r.smi]
            rest = [x for x in mine if x.smi != r.smi]
            mine = keep0 + rng.sample(rest, per_mol - len(keep0))
        out += mine
    stats["kept_before_pick"] = len(out)
    if "keep" in opt:
        out = maxmin(out, int(opt["keep"]))
    stats["out"] = len(out)
    return out, stats


# ---------------------------------------------------------------------------
# 统计与输出
# ---------------------------------------------------------------------------
def describe(r):
    m = r.mol
    bridges = [a.GetProp("bname") for a in m.GetAtoms()
               if a.HasProp("brid") and a.GetIntProp("tmpl_idx") == _bridge_x(a.GetProp("bname"))]
    subs = [a.GetProp("subst") for a in m.GetAtoms() if a.HasProp("subst")]
    n_aza = sum(int(h[4:-1]) for h in r.hist if h.startswith("aza("))
    fused = [x for h in r.hist if h.startswith("fuse(") for x in h[5:-1].split("+")]
    return dict(seed=r.seed, smiles=r.smi, rules=" > ".join(r.hist) or "(none)",
                n_aza=n_aza, fused="+".join(fused),
                bridges="+".join(sorted(bridges)),
                n_spiro=sum(b in SPIRO for b in bridges) + sum(f in SPIRO_FUSE for f in fused),
                substituents="+".join(sorted(subs)),
                formula=CalcMolFormula(m), mw=round(Descriptors.MolWt(m), 2),
                heavy_atoms=m.GetNumHeavyAtoms())


def bridge_info(m):
    by = {}
    for a in m.GetAtoms():
        if a.HasProp("brid"):
            by.setdefault(a.GetIntProp("brid"), []).append(a.GetIdx())
    info = []
    for bid, atoms in sorted(by.items()):
        name = m.GetAtomWithIdx(atoms[0]).GetProp("bname")
        x = _bridge_x(name)
        X = [i for i in atoms if m.GetAtomWithIdx(i).GetIntProp("tmpl_idx") == x][0]
        ab = [n.GetIdx() for n in m.GetAtomWithIdx(X).GetNeighbors() if not n.HasProp("brid")]
        info.append(dict(name=name, X=X, atoms=atoms, deco=[i for i in atoms if i != X], a=ab[0], b=ab[1]))
    return info


def short_label(d):
    parts = []
    if d["n_aza"]:
        parts.append(f"+{d['n_aza']}N")
    if d["fused"]:
        c = Counter(d["fused"].split("+"))
        parts.append(" ".join(f"{k}x{v}" if v > 1 else k for k, v in c.items()))
    if d["bridges"]:
        c = Counter(d["bridges"].split("+"))
        parts.append(" ".join(f"{k}x{v}" if v > 1 else k for k, v in c.items()))
    if d["substituents"]:
        c = Counter(d["substituents"].split("+"))
        parts.append(" ".join(f"{k}x{v}" if v > 1 else k for k, v in c.items()))
    return " | ".join(parts)


def pick_showcase(recs, descs, n, rng_seed=7):
    """偏好：至少一个螺环桥、至少用了 3 种规则。"""
    def score(d):
        kinds = (d["n_aza"] > 0) + bool(d["fused"]) + bool(d["bridges"]) + bool(d["substituents"])
        return kinds, d["n_spiro"]
    pool = [(r, d) for r, d in zip(recs, descs) if d["n_spiro"] >= 1 and score(d)[0] >= 3]
    if len(pool) < n:
        pool = [(r, d) for r, d in zip(recs, descs) if d["n_spiro"] >= 1] or list(zip(recs, descs))
    dmap = {id(r): d for r, d in pool}
    # 按并的环分组，每组轮流挑，这样各种并环都能出现
    groups = {}
    for r, d in pool:
        groups.setdefault(d["fused"].split("+")[0] if d["fused"] else "-", []).append(r)
    quota = {g: n // len(groups) + (k < n % len(groups)) for k, g in enumerate(sorted(groups))}
    good = []
    for g in sorted(groups):
        got = 0
        for r in maxmin(groups[g], 4 * quota[g] + 4, seed=rng_seed):
            if got >= quota[g]:
                break
            dm = bb.depict(r.mol, bridge_info(r.mol))
            if clean_drawing(dm):
                good.append((r, dm)); got += 1
    good.sort(key=lambda x: (dmap[id(x[0])]["fused"].split("+")[0], x[0].seed, dmap[id(x[0])]["heavy_atoms"]))
    return [(r, dmap[id(r)], dm) for r, dm in good]


def clean_drawing(dm):
    """二维图里没有特别长的键、没有键交叉（以典型键长为尺子）。"""
    P = dm.GetConformer().GetPositions()[:, :2]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in dm.GetBonds()]
    lens = np.array([np.linalg.norm(P[i] - P[j]) for i, j in bonds])
    L = float(np.median(lens))
    if lens.max() > 2.0 * L:
        return False
    for (i, j), (k, l) in itertools.combinations(bonds, 2):
        if len({i, j, k, l}) == 4 and seg_cross(P[i], P[j], P[k], P[l]):
            return False
    return True


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--smiles", action="append")
    ap.add_argument("--name", action="append")
    ap.add_argument("--seed-csv", help="从排序结果表（id, smiles 列）读种子，例如 orbital_mr_run2k.csv")
    ap.add_argument("--seed-gate", action="store_true", help="--seed-csv 里只要 orb_gate=True 的")
    ap.add_argument("--seed-new", action="store_true", help="--seed-csv 里只要 new_core=True 的")
    ap.add_argument("--seed-ids", help="--seed-csv 里只要这些 id，逗号隔开")
    ap.add_argument("--steps", default=DEFAULT_STEPS)
    ap.add_argument("--max-mw", type=float, default=1200)
    ap.add_argument("--max-heavy", type=int, default=90)
    ap.add_argument("--max-aza", type=int, default=2, help="骨架上吡啶型 N 最多几个（含种子自带的）")
    ap.add_argument("--out", default="pipeline_out")
    ap.add_argument("--showcase", type=int, default=24)
    ap.add_argument("--xyz-showcase", action="store_true", help="给展示的分子写 3D xyz")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args(argv)

    if args.list:
        print("bridges:"); [print(f"  {k:9s} {v}") for k, v in bb.BRIDGES.items()]
        print("groups:"); [print(f"  {k:9s} {v}") for k, v in GROUPS.items()]
        print("rings:"); [print(f"  {k:12s} {' '.join(v)}") for k, v in FUSE.items()]
        print("default steps:", DEFAULT_STEPS)
        return

    seeds = []
    if args.seed_csv:
        seeds = [(cid, smi) for cid, smi, _ in read_core_table(args.seed_csv, args.seed_gate, args.seed_ids,
                                                                 args.seed_new)]
    if args.smiles:
        for i, s in enumerate(args.smiles):
            seeds.append(((args.name or [])[i] if args.name and i < len(args.name) else f"seed{i+1}", s))
    elif not seeds:
        seeds = list(SEEDS.items())
    recs = []
    for name, s in seeds:
        m = Chem.MolFromSmiles(s)
        if m is None:
            raise SystemExit(f"cannot parse {name}")
        for a in m.GetAtoms():
            a.SetProp("origin", "core")
        recs.append(Rec(m, name, []))

    steps = parse_steps(args.steps)
    os.makedirs(args.out, exist_ok=True)
    rng = random.Random(args.seed)
    log = [dict(step="seeds", **{"out": len(recs)})]
    print(f"seeds: {len(recs)}")
    for k, (name, opt) in enumerate(steps, 1):
        t = time.time()
        n_in = len(recs)
        recs, st = run_step(recs, name, opt, args, rng)
        row = dict(step=f"{k}. {name} n={opt['n'][0]}-{opt['n'][1]}", inputs=n_in, **st,
                   seconds=round(time.time() - t, 1))
        log.append(row)
        print("  ".join(f"{a}={b}" for a, b in row.items()))

    descs = [describe(r) for r in recs]
    rows = [dict(id=f"{d['seed']}_{i+1:05d}", **d) for i, d in enumerate(descs)]
    with open(os.path.join(args.out, "products.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    with open(os.path.join(args.out, "counts.json"), "w") as f:
        json.dump(dict(steps=args.steps, max_mw=args.max_mw, max_heavy=args.max_heavy, log=log), f,
                  indent=1, ensure_ascii=False)
    print(f"wrote {len(rows)} → {os.path.join(args.out, 'products.csv')}")

    if args.showcase:
        idmap = {id(r): row["id"] for r, row in zip(recs, rows)}
        show = pick_showcase(recs, descs, args.showcase)
        if not show:
            print("showcase: nothing clean to draw"); return
        ms, legs, hls = [], [], []
        for r, d, dm in show:
            info = bridge_info(r.mol)
            ms.append(dm)
            hls.append([b["X"] for b in info])
            legs.append(f"{idmap[id(r)]}  {d['formula']}\n{short_label(d)}")
        draw_grid(ms, legs, os.path.join(args.out, "showcase.png"), per_row=4, sub=(460, 400),
                     highlights=hls)
        with open(os.path.join(args.out, "showcase.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["id"] + list(descs[0]))
            w.writeheader()
            for r, d, _ in show:
                w.writerow(dict(id=idmap[id(r)], **d))
        if args.xyz_showcase:
            os.makedirs(os.path.join(args.out, "xyz"), exist_ok=True)
            for r, d, _ in show:
                write_xyz(r.mol, os.path.join(args.out, "xyz", idmap[id(r)] + ".xyz"), r.smi)
        print("showcase:", os.path.join(args.out, "showcase.png"))


if __name__ == "__main__":
    main()
