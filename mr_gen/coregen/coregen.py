#!/usr/bin/env python3
"""
MR 母核自动生成器（六边形格子 + 掺杂规则）

思路：
  1. 在六边形格子上枚举 n 个六元环稠合成的骨架（polyhex，自由形状，去掉旋转/镜像重复）。
  2. 往骨架的顶点上放杂原子：
       B   只能放在"三连"顶点（骨架里有 3 个邻居）→ B 被完全包在骨架里（空气稳定性）
       给体 X 放在"二连"顶点：N(连一个苯基) / O / S；放在三连顶点：N（桥连 N）
  3. 多重共振（MR）规则：
       R1 六元环格子是二分图（顶点分两类，相邻顶点类别相反）。
          所有 B 必须同一类，所有给体必须是另一类。
          → B 的空 p 轨道拉走的是和 B 同类的碳（邻位/对位）上的电子（LUMO），
            N 的孤对电子推到和 N 同类的碳上（HOMO），两类碳正好错开 = HOMO/LUMO 交替。
       R2 含杂原子的六元环里只能是"一个 B + 一个给体，并且处于对位"（1,4-BX 环）。
       R3 每个 B 至少在 2 个这样的 1,4-BX 环里；每个给体至少在 1 个里。
       R4 杂原子互不相连（没有 B–N、N–N 键）。
       R5 剩下的碳必须能画出凯库勒式（碳子图有完美匹配）。
       R6 每个碳都要落在某个全碳苯环里（杂环必须两边都并着苯环，不留 B–CH=CH– 这种乙烯片段）。
  4. 可选 --cz：把 N-苯基的邻位碳和骨架上 N 旁边的 CH 连起来，闭成咔唑（五元环）。

用法：
  mr-gen coregen --rings 4-6 --nb 1-2 --nx 2-4 --donors N,O,S --out cores.csv
"""
import argparse, itertools, math, sys, csv
from collections import defaultdict
import networkx as nx
from rdkit import Chem
from rdkit import RDLogger

from ..common import parse_range, strip_h
RDLogger.DisableLog("rdApp.*")

# ---------- 1. polyhex 枚举 ----------
NB6 = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]

def _transforms(cells):
    out = []
    cube = [(q, r, -q - r) for q, r in cells]
    for refl in (False, True):
        pts = [(x, z, y) for x, y, z in cube] if refl else cube
        for rot in range(6):
            p2 = []
            for x, y, z in pts:
                for _ in range(rot):
                    x, y, z = -z, -x, -y
                p2.append((x, y))
            mq = min(p[0] for p in p2); mr = min(p[1] for p in p2)
            out.append(tuple(sorted((q - mq, r - mr) for q, r in p2)))
    return out

def canon_shape(cells):
    return min(_transforms(cells))

def enum_polyhex(nmax):
    level = {canon_shape([(0, 0)])}
    res = {1: level}
    for n in range(2, nmax + 1):
        nxt = set()
        for s in level:
            ss = set(s)
            for q, r in s:
                for dq, dr in NB6:
                    c = (q + dq, r + dr)
                    if c not in ss:
                        nxt.add(canon_shape(list(ss | {c})))
        level = nxt
        res[n] = level
    return res

# ---------- 2. 骨架原子图 ----------
SQ3 = math.sqrt(3)

def hex_vertices(q, r):
    cx = SQ3 * (q + r / 2.0); cy = 1.5 * r
    vs = []
    for k in range(6):
        th = math.radians(30 + 60 * k)
        x = cx + math.cos(th); y = cy + math.sin(th)
        vs.append(((round(x / (SQ3 / 2)), round(y * 2)), k % 2, (x, y)))
    return vs

def shape_graph(cells):
    """返回 (G, rings)：G 节点带 color(0/1)、xy；rings = 每个六元环的 6 个顶点（按环顺序）"""
    G = nx.Graph(); rings = []
    for q, r in cells:
        vs = hex_vertices(q, r)
        ring = []
        for key, col, xy in vs:
            if key not in G:
                G.add_node(key, color=col, xy=xy)
            ring.append(key)
        for i in range(6):
            G.add_edge(ring[i], ring[(i + 1) % 6])
        rings.append(ring)
    return G, rings

def has_hole(G, rings):
    # 欧拉公式：平面图的面数 = E - V + 2；无洞时 = 环数 + 1（外面）
    return (G.number_of_edges() - G.number_of_nodes() + 2) != len(rings) + 1

# ---------- 3. 掺杂 ----------
def para_pairs(rings):
    """每个环里的对位顶点对"""
    pp = []
    for ring in rings:
        for i in range(3):
            pp.append((ring[i], ring[i + 3], ring))
    return pp

def dopings(G, rings, nb_range, nx_range, donor_types, max_heavy, relax=False):
    """relax=True：故意放宽 R1/R2，允许同一环里 B 与给体处于间位（用来造"违反规则"的对照组）"""
    deg = dict(G.degree())
    para = defaultdict(set)
    for ring in rings:
        for i in range(6):
            for d in ((2, 3, 4) if relax else (3,)):
                para[ring[i]].add(ring[(i + d) % 6])
    ring_of = defaultdict(list)
    for i, ring in enumerate(rings):
        for v in ring:
            ring_of[v].append(i)
    b_cand = [v for v in G if deg[v] == 3]
    for nb in range(nb_range[0], nb_range[1] + 1):
        for Bs in itertools.combinations(b_cand, nb):
            if not relax and len({G.nodes[b]["color"] for b in Bs}) != 1:
                continue                                  # R1：B 同类
            if any(G.has_edge(a, b) for a, b in itertools.combinations(Bs, 2)):
                continue
            # 候选给体：和某个 B 在同一环对位（R2/R3），自然是另一类
            xc = sorted({x for b in Bs for x in para[b]} - set(Bs))
            for nxx in range(nx_range[0], nx_range[1] + 1):
                for Xs in itertools.combinations(xc, nxx):
                    het = set(Bs) | set(Xs)
                    # R2：每个环里的杂原子要么没有，要么恰好 {B, X} 且对位
                    ok = True
                    for ring in rings:
                        h = [v for v in ring if v in het]
                        if not h:
                            continue
                        if len(h) != 2:
                            ok = False; break
                        i, j = ring.index(h[0]), ring.index(h[1])
                        dd = abs(i - j)
                        if (h[0] in Bs) == (h[1] in Bs) or (dd != 3 if not relax else dd == 1 or dd == 5):
                            ok = False; break
                    if not ok:
                        continue
                    # R3：每个 B 至少 2 个对位给体
                    if any(len(para[b] & set(Xs)) < 2 for b in Bs):
                        continue
                    # 杂原子互不相连（R4）
                    if any(G.has_edge(u, v) for u, v in itertools.combinations(het, 2)):
                        continue
                    # 记录是否符合 MR 交替规则（R1：B 一类、给体另一类）
                    cols_b = {G.nodes[b]["color"] for b in Bs}; cols_x = {G.nodes[x]["color"] for x in Xs}
                    mr_ok = len(cols_b) == 1 and len(cols_x) == 1 and cols_b != cols_x
                    # R6：每个碳都要在某个全碳六元环（苯环）里 → 不出现 B–CH=CH–X 这种孤立的杂环乙烯片段
                    carb = [r for r in rings if not (set(r) & het)]
                    incarb = set(v for r in carb for v in r)
                    if any(v not in incarb for v in G if v not in het):
                        continue
                    # R5：碳子图完美匹配
                    C = G.subgraph([v for v in G if v not in het])
                    M = nx.max_weight_matching(C, maxcardinality=True)
                    if 2 * len(M) != C.number_of_nodes():
                        continue
                    # 给体类型
                    opts = []
                    for x in Xs:
                        if deg[x] == 3:
                            opts.append(["N3"] if "N" in donor_types else [])
                        else:
                            opts.append([t for t in donor_types])
                    if any(not o for o in opts):
                        continue
                    for types in itertools.product(*opts):
                        heavy = G.number_of_nodes() + 6 * sum(1 for t in types if t == "N")
                        if heavy > max_heavy:
                            continue
                        yield Bs, Xs, types, M, mr_ok

def add_phenyl(m, at):
    """在 RWMol 的原子 at 上挂一个苯基（凯库勒式），返回苯基 6 个原子的索引。"""
    ph = [m.AddAtom(Chem.Atom("C")) for _ in range(6)]
    for i in range(6):
        m.AddBond(ph[i], ph[(i + 1) % 6], Chem.BondType.DOUBLE if i % 2 == 0 else Chem.BondType.SINGLE)
    m.AddBond(at, ph[0], Chem.BondType.SINGLE)
    return ph


def build_mol(G, Bs, Xs, types, M):
    idx = {}
    m = Chem.RWMol()
    sym = {}
    for b in Bs: sym[b] = "B"
    for x, t in zip(Xs, types): sym[x] = {"N": "N", "N3": "N", "O": "O", "S": "S"}[t]
    for v in G:
        a = Chem.Atom(sym.get(v, "C"))
        idx[v] = m.AddAtom(a)
    dbl = {frozenset(e) for e in M}
    for u, v in G.edges():
        bt = Chem.BondType.DOUBLE if frozenset((u, v)) in dbl else Chem.BondType.SINGLE
        m.AddBond(idx[u], idx[v], bt)
    nph = []
    for x, t in zip(Xs, types):
        if t == "N":          # 二连 N 挂一个苯基
            nph.append((idx[x], add_phenyl(m, idx[x])))
    mol = m.GetMol()
    Chem.SanitizeMol(mol)
    return mol, nph, idx

def cz_variants(mol):
    """N-苯基 → 咔唑：苯基邻位 C 与骨架上 N 旁边碳的邻位 CH 成键（五元环）。每个 N-Ph 可开/闭（两侧之一）。"""
    outs = set()
    # 简化：按 N 分组，每个 N 的可选闭环方式
    per_n = defaultdict(set)
    for mt in mol.GetSubstructMatches(Chem.MolFromSmarts("[cH1:1]:[c:2]-[n,N;X3:3]")):
        o, ipso, n = mt
        if mol.GetAtomWithIdx(ipso).IsInRing() and not mol.GetBondBetweenAtoms(ipso, n).IsInRing():
            # ipso 在苯基上：找 N 在骨架上的邻居 c4 及其 CH 邻居 c5
            for nbA in mol.GetAtomWithIdx(n).GetNeighbors():
                c4 = nbA.GetIdx()
                if c4 == ipso: continue
                for nbB in nbA.GetNeighbors():
                    c5 = nbB.GetIdx()
                    if c5 != n and nbB.GetSymbol() == "C" and nbB.GetTotalNumHs() == 1:
                        per_n[n].add((o, c5))
    ns = list(per_n)
    for choice in itertools.product(*[[None] + sorted(per_n[n]) for n in ns]):
        if all(c is None for c in choice):
            continue
        rw = Chem.RWMol(mol)
        used = set()
        okk = True
        for c in choice:
            if c is None: continue
            if c[0] in used or c[1] in used: okk = False; break
            used |= set(c)
            rw.AddBond(c[0], c[1], Chem.BondType.SINGLE)
        if not okk: continue
        try:
            mm = rw.GetMol()
            for a in mm.GetAtoms(): strip_h(a)
            Chem.SanitizeMol(mm)
            outs.add(Chem.MolToSmiles(mm))
        except Exception:
            pass
    return outs

def describe(types, nb):
    c = defaultdict(int)
    for t in types: c[{"N": "N", "N3": "N", "O": "O", "S": "S"}[t]] += 1
    return f"B{nb}" + "".join(f"{k}{c[k]}" for k in ("N", "O", "S") if c[k])

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--rings", default="4-6")
    ap.add_argument("--nb", default="1-2")
    ap.add_argument("--nx", default="2-4")
    ap.add_argument("--donors", default="N,O,S")
    ap.add_argument("--max-heavy", type=int, default=60)
    ap.add_argument("--cz", action="store_true", help="另外生成 N-苯基闭环成咔唑的变体")
    ap.add_argument("--relax", action="store_true", help="只输出违反 MR 规则的异构体（对照组）")
    ap.add_argument("--prefix", default="core")
    ap.add_argument("--out", default="cores.csv")
    a = ap.parse_args(argv)
    rr = parse_range(a.rings); nbr = parse_range(a.nb); nxr = parse_range(a.nx)
    dt = a.donors.split(",")
    shapes = enum_polyhex(rr[1])
    seen = {}
    stats = defaultdict(int)
    for n in range(rr[0], rr[1] + 1):
        for si, s in enumerate(sorted(shapes[n])):
            G, rings = shape_graph(s)
            if has_hole(G, rings):
                stats["shape_hole"] += 1; continue
            stats["shapes"] += 1
            for Bs, Xs, types, M, mr_ok in dopings(G, rings, nbr, nxr, dt, a.max_heavy, a.relax):
                if a.relax and mr_ok:
                    continue          # 对照组只要"违反规则"的
                stats["dopings"] += 1
                try:
                    mol, nph, idx = build_mol(G, Bs, Xs, types, M)
                except Exception:
                    stats["sanitize_fail"] += 1; continue
                smi = Chem.MolToSmiles(mol)
                if smi in seen: continue
                seen[smi] = dict(smiles=smi, rings=n, shape="".join(f"{q},{r};" for q, r in s),
                                 kind=describe(types, len(Bs)), cz=0, mr_rule=int(mr_ok))
                if a.cz:
                    for cs in cz_variants(mol):
                        if cs not in seen:
                            seen[cs] = dict(smiles=cs, rings=n, shape=seen[smi]["shape"],
                                            kind=describe(types, len(Bs)), cz=1, mr_rule=int(mr_ok))
    rows = list(seen.values())
    for r in rows:
        m = Chem.MolFromSmiles(r["smiles"])
        r["heavy"] = m.GetNumHeavyAtoms()
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "smiles", "kind", "rings", "cz", "mr_rule", "heavy", "shape"])
        w.writeheader()
        for i, r in enumerate(sorted(rows, key=lambda r: (r["rings"], r["heavy"], r["smiles"]))):
            r["id"] = f"{a.prefix}{i:05d}"; w.writerow(r)
    print(dict(stats), "unique:", len(rows), file=sys.stderr)

if __name__ == "__main__":
    main()
