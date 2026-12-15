"""
splice.py — 拼接算法包

每种拼接算法由两部分组成：
  找位点  sites_xxx(mol)            → 这个分子上能用这种方法接的位置
  拼上去  do_xxx(mol, 位点, 片段)    → 新分子
算法和片段的"接口类型"一一对应，所以只会把对得上的两头连起来：
  bond    单键相连     核上的芳香 CH  +  bond 片段（一个 *）
  fuse    并环         核上的 CH=CH 边 + fuse 片段（[1*] [2*]）
  bridge  湾区插桥     核上的湾区两个 CH + bridge 片段（两个 * 在同一原子）
  spiro   螺接         sp3 的 C(CH3)2   + spiro 片段（[1*] [2*] 都接到这个 C 上）
  aza     氮杂         核上的芳香 CH → N（不需要片段）
  swap    换杂原子     核环里的 O / S / Se / N-芳基 互换（O↔S↔Se↔NPh），会造出库里没有的新核
  link    双核相连     从库里再拿一个核，用单键和当前分子连成"二聚体"（以后的步骤两个核上都能动）
  deut    氘代         （拼完以后的收尾步）把 1–3 个芳环上的 H 全换成 D，D 能延长器件寿命
只在核原子上动手（核 + 并上去的环都算核），挂上去的取代基、桥不再被改。
找湾区、画图、并环的边等底层函数直接用 mr_gen.pipeline.mr_pipeline 和 mr_gen.bridge.bay_bridge 里的。
"""
import os
from rdkit import Chem

from ..bridge import bay_bridge as bb
from ..pipeline import mr_pipeline as mp
from ..common import strip_h, sanitized

HERE = os.path.dirname(os.path.abspath(__file__))   # library.tsv 在这里
origin = mp.origin
ROLES = ("core", "bond", "fuse", "bridge", "spiro")


# ---------------------------------------------------------------------------
# 片段库
# ---------------------------------------------------------------------------
class Frag:
    def __init__(self, name, role, bulk, smiles, note=""):
        self.name, self.role, self.bulk, self.smiles, self.note = name, role, bulk, smiles, note

    def __repr__(self):
        return f"Frag({self.name}, {self.role})"


def load_library(path=os.path.join(HERE, "library.tsv")):
    lib = {r: [] for r in ROLES}
    header = None
    for line in open(path, encoding="utf-8"):
        if not line.strip() or line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if header is None:
            header = p
            continue
        d = dict(zip(header, p))
        f = Frag(d["name"], d["role"], d.get("bulk", "-"), d["smiles"], d.get("note", ""))
        if f.role not in lib:
            raise ValueError(f"{f.name}: unknown role {f.role}")
        if Chem.MolFromSmiles(f.smiles) is None and f.role != "fuse":
            raise ValueError(f"{f.name}: bad SMILES")
        if f.role == "bridge":
            bb.BRIDGES[f.name] = f.smiles          # 让画图用的桥模板认识它
        if f.role == "fuse":
            mp._fuse_frag(f.smiles)                # 先解析一遍，写错了马上报
        lib[f.role].append(f)
    return lib


def core_mol(frag):
    m = Chem.MolFromSmiles(frag.smiles)
    for a in m.GetAtoms():
        a.SetProp("origin", "core")
    return m


# ---------------------------------------------------------------------------
# 找位点
# ---------------------------------------------------------------------------
def _hot_atoms(m):
    """挂大基团要躲开的原子：B、咔唑/胺型 N、桥原子、核里的 sp3 季碳。"""
    hot = []
    for a in m.GetAtoms():
        s = a.GetSymbol()
        if s == "B":
            hot.append(a.GetIdx())
        elif s == "N" and a.GetDegree() == 3 and origin(a) == "core":
            hot.append(a.GetIdx())
        elif s == "C" and not a.GetIsAromatic() and a.GetDegree() == 4 and origin(a) == "core":
            hot.append(a.GetIdx())
    return hot + mp._bridge_atoms(m)


def main_core(m):
    """主共轭骨架：含 B 的那一片环原子（经 sp3 碳连出去的部分不算，比如螺芴那一半）。
    并环、挂基团、氮杂、插桥都只在这里做。"""
    ok = {a.GetIdx() for a in m.GetAtoms()
          if origin(a) == "core" and a.IsInRing() and not (a.GetSymbol() == "C" and not a.GetIsAromatic()
                                                         and a.GetDegree() == 4)}
    start = [i for i in ok if m.GetAtomWithIdx(i).GetSymbol() == "B"]
    seen, stack = set(start), list(start)
    while stack:
        i = stack.pop()
        for n in m.GetAtomWithIdx(i).GetNeighbors():
            j = n.GetIdx()
            if j in ok and j not in seen:
                seen.add(j); stack.append(j)
    return seen


def sites_bond(m, small=False):
    """能挂单键片段的 CH。small=True（F）不管拥挤规则。"""
    main = main_core(m)
    ch = [i for i in mp.core_ch(m) if i in main]
    if small:
        return ch
    D = Chem.GetDistanceMatrix(m)
    bays = mp.bay_endpoints(m)
    hot = _hot_atoms(m)
    subs = [a.GetIdx() for a in m.GetAtoms() if a.HasProp("subst") and a.GetProp("subst") != "F"]
    return [i for i in ch if i not in bays and all(D[i, h] > 2 for h in hot)
            and all(D[i, s] > 1 for s in subs)]


def sites_fuse(m):
    main = main_core(m)
    return [e for e in mp.fuse_edges(m) if e[0] in main and e[1] in main]


def sites_bridge(m):
    main = main_core(m)
    return [s for s in mp.bay_sites(m) if all(i in main for i in s["path"])]


def sites_spiro(m):
    """环里的 sp3 C，带两个甲基（茚并、DMAC 里的 CMe2）；不动桥上的。"""
    out = []
    for a in m.GetAtoms():
        if a.GetSymbol() != "C" or a.GetIsAromatic() or a.GetDegree() != 4 or not a.IsInRing():
            continue
        if origin(a) == "bridge":
            continue
        me = [n.GetIdx() for n in a.GetNeighbors()
              if n.GetSymbol() == "C" and n.GetDegree() == 1 and n.GetTotalNumHs() == 3]
        if len(me) == 2:
            out.append((a.GetIdx(), tuple(me)))
    return out


def sites_aza(m):
    out = []
    main = main_core(m)
    for i in mp.core_ch(m):
        if i not in main:
            continue
        at = m.GetAtomWithIdx(i)
        if at.IsInRingSize(6) and not any(n.GetSymbol() == "N" and n.GetIsAromatic() for n in at.GetNeighbors()):
            out.append(i)
    return out


# ---------------------------------------------------------------------------
# 拼上去
# ---------------------------------------------------------------------------
def do_bond(m, i, frag):
    rw = Chem.RWMol(m)
    mp._attach(rw, frag.smiles, i, {"origin": "sub", "grp": frag.name})
    rw.GetAtomWithIdx(i).SetProp("subst", frag.name)
    return sanitized(rw)


def do_fuse(m, edge, frag, flip=False):
    i, j = (edge[1], edge[0]) if flip else edge
    f, ends = mp._fuse_frag(frag.smiles)
    rw = Chem.RWMol(m)
    Chem.Kekulize(rw, clearAromaticFlags=True)
    idx = {}
    for at in f.GetAtoms():
        if at.GetAtomicNum() == 0:
            continue
        na = Chem.Atom(at.GetAtomicNum())
        na.SetProp("origin", "core"); na.SetProp("fused", frag.name)
        idx[at.GetIdx()] = rw.AddAtom(na)
    for bd in f.GetBonds():
        a, b = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        if a in idx and b in idx:
            rw.AddBond(idx[a], idx[b], bd.GetBondType())
    rw.AddBond(idx[ends[1][1]], i, Chem.BondType.SINGLE)
    rw.AddBond(idx[ends[2][1]], j, Chem.BondType.SINGLE)
    for k in (i, j):
        strip_h(rw.GetAtomWithIdx(k))
    return sanitized(rw)


def do_bridge(m, site, frag):
    rw = Chem.RWMol(m)
    mp._attach(rw, frag.smiles, [site["a"], site["b"]],
               {"origin": "bridge", "brid": mp._next_bid(m), "bname": frag.name})
    return sanitized(rw)


def do_spiro(m, site, frag):
    c, methyls = site
    org = origin(m.GetAtomWithIdx(c))
    rw = Chem.RWMol(m)
    mp._attach(rw, frag.smiles, [c, c], {"origin": org, "spiro": frag.name})
    for k in sorted(methyls, reverse=True):
        rw.RemoveAtom(k)
    return sanitized(rw)


def do_aza(m, i, frag=None):
    rw = Chem.RWMol(m)
    a = rw.GetAtomWithIdx(i)
    a.SetAtomicNum(7); a.SetNumExplicitHs(0); a.SetNoImplicit(True)
    return sanitized(rw)


SWAP_TO = ("O", "S", "Se", "NPh")


def _aryl_branch(m, n_idx, main):
    """N 上挂的那个芳基（不在环里跟核连着的）的全部原子；拿不出来就返回 None。"""
    n = m.GetAtomWithIdx(n_idx)
    ex = [nb for nb in n.GetNeighbors() if not m.GetBondBetweenAtoms(n_idx, nb.GetIdx()).IsInRing()]
    if len(ex) != 1 or not ex[0].GetIsAromatic():
        return None
    seen, stack = {ex[0].GetIdx()}, [ex[0].GetIdx()]
    while stack:
        i = stack.pop()
        for nb in m.GetAtomWithIdx(i).GetNeighbors():
            j = nb.GetIdx()
            if j == n_idx or j in seen:
                continue
            if j in main and j not in seen and m.GetAtomWithIdx(j).HasProp("fused"):
                return None
            seen.add(j); stack.append(j)
    if any(n_idx == j for j in seen):
        return None
    # 芳基如果通过别的路又连回核（比如被桥锁住了），就不能拿掉
    core_ring = {i for i in main} - seen
    for i in seen:
        for nb in m.GetAtomWithIdx(i).GetNeighbors():
            if nb.GetIdx() in core_ring and nb.GetIdx() != n_idx:
                return None
    return seen


def sites_swap(m):
    """核环里能换的杂原子：环里两配位的 O/S/Se，或带一个芳基的环内 N（咔唑那种全在环里的 N 不动）。"""
    main = main_core(m)
    out = []
    for i in main:
        a = m.GetAtomWithIdx(i)
        if not a.IsInRing() or origin(a) != "core":
            continue
        if a.GetSymbol() in ("O", "S", "Se") and a.GetDegree() == 2:
            out.append(i)
        elif a.GetSymbol() == "N" and a.GetDegree() == 3 and _aryl_branch(m, i, main):
            out.append(i)
    return out


def do_swap(m, i, target):
    a = m.GetAtomWithIdx(i)
    cur = "NPh" if a.GetSymbol() == "N" else a.GetSymbol()
    if target == cur:
        return None
    rw = Chem.RWMol(m)
    if cur == "NPh":
        for k in sorted(_aryl_branch(m, i, main_core(m)), reverse=True):
            rw.RemoveAtom(k)
            if k < i:
                i -= 1
    at = rw.GetAtomWithIdx(i)
    at.SetNumExplicitHs(0); at.SetNoImplicit(True); at.SetFormalCharge(0)
    if target == "NPh":
        at.SetAtomicNum(7)
        mp._attach(rw, "*c1ccccc1", i, {"origin": "core"})
    else:
        at.SetAtomicNum({"O": 8, "S": 16, "Se": 34}[target])
    at.SetProp("swapped", f"{cur}>{target}")
    return sanitized(rw)


def sites_link(m):
    return sites_bond(m)


def do_link(m, i, partner):
    """partner 是库里的一个核；在它自己能挂基团的 CH 里随便挑一个（由调用方传 j），连单键。"""
    p, j = partner
    rw = Chem.RWMol(Chem.CombineMols(m, p))
    jj = m.GetNumAtoms() + j
    rw.AddBond(i, jj, Chem.BondType.SINGLE)
    for k in (i, jj):
        strip_h(rw.GetAtomWithIdx(k))
    return sanitized(rw)


def deut_rings(m):
    """能氘代的芳香六元环：环上至少 2 个 CH。"""
    out = []
    for r in m.GetRingInfo().AtomRings():
        if len(r) != 6 or not all(m.GetAtomWithIdx(i).GetIsAromatic() for i in r):
            continue
        ch = [i for i in r if m.GetAtomWithIdx(i).GetSymbol() == "C" and m.GetAtomWithIdx(i).GetTotalNumHs() == 1]
        if len(ch) >= 2:
            out.append(ch)
    return out


def do_deut(m, rings):
    rw = Chem.RWMol(m)
    done = set()
    for ch in rings:
        for i in ch:
            if i in done:
                continue
            at = rw.GetAtomWithIdx(i)
            if at.GetTotalNumHs() != 1:
                continue
            d = Chem.Atom(1); d.SetIsotope(2); d.SetProp("origin", "sub")
            k = rw.AddAtom(d)
            rw.AddBond(i, k, Chem.BondType.SINGLE)
            at.SetNumExplicitHs(0); at.SetNoImplicit(True)
            done.add(i)
    return sanitized(rw)


METHODS = {
    #  name     (找位点,          拼上去,     要哪类片段)
    "bond":   (sites_bond,    do_bond,    "bond"),
    "fuse":   (sites_fuse,    do_fuse,    "fuse"),
    "bridge": (sites_bridge,  do_bridge,  "bridge"),
    "spiro":  (sites_spiro,   do_spiro,   "spiro"),
    "aza":    (sites_aza,     do_aza,     None),
    "swap":   (sites_swap,    do_swap,    None),
    "link":   (sites_link,    do_link,    "core"),
}


def n_options(m, lib):
    """这个分子拼一步一共有多少种做法（位点数 × 片段数，并环两种朝向）。"""
    small = [f for f in lib["bond"] if f.bulk == "small"]
    large = [f for f in lib["bond"] if f.bulk != "small"]
    return {
        "bond": len(sites_bond(m, True)) * len(small) + len(sites_bond(m)) * len(large),
        "fuse": len(sites_fuse(m)) * len(lib["fuse"]) * 2,
        "bridge": len(sites_bridge(m)) * len(lib["bridge"]),
        "spiro": len(sites_spiro(m)) * len(lib["spiro"]),
        "aza": len(sites_aza(m)),
        "swap": len(sites_swap(m)) * (len(SWAP_TO) - 1),
        "link": len(sites_bond(m)) * sum(len(sites_bond(core_mol(c))) for c in lib["core"]),
    }


def random_step(m, method, lib, rng):
    """用某种算法随机拼一步：随机位点 + 随机对得上的片段。没有位点返回 None。"""
    finder, doer, role = METHODS[method]
    if method == "swap":
        sites = finder(m)
        if not sites:
            return None
        i = rng.choice(sites)
        a = m.GetAtomWithIdx(i)
        cur = "NPh" if a.GetSymbol() == "N" else a.GetSymbol()
        tgt = rng.choice([t for t in SWAP_TO if t != cur])
        try:
            new = do_swap(m, i, tgt)
        except Exception:
            return None
        return (new, f"swap:{cur}>{tgt}") if new is not None else None
    if method == "link":
        sites = finder(m)
        frag = rng.choice(lib["core"])
        pm = core_mol(frag)
        for at in pm.GetAtoms():
            at.SetProp("unit", "2")
        psites = sites_bond(pm)
        if not sites or not psites:
            return None
        try:
            new = do_link(m, rng.choice(sites), (pm, rng.choice(psites)))
        except Exception:
            return None
        return new, f"link:{frag.name}"
    if method == "bond":
        frag = rng.choice(lib["bond"])
        sites = finder(m, small=frag.bulk == "small")
    else:
        frag = rng.choice(lib[role]) if role else None
        sites = finder(m)
    if not sites:
        return None
    site = rng.choice(sites)
    try:
        if method == "fuse":
            new = doer(m, site, frag, flip=rng.random() < 0.5)
        else:
            new = doer(m, site, frag)
    except Exception:
        return None
    return new, f"{method}:{frag.name}" if frag else method
