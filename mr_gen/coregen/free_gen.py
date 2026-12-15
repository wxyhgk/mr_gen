#!/usr/bin/env python3
"""
消融对照：去掉 MR 规则的随机母核生成器（可带五元环）。

只保留通用化学规则：
  G1 骨架：4–7 个六元环稠合（polyhex，无洞）；可把其中 0–2 个六元环"缩"成五元环：
     删掉该环上一个只属于这个环的二连顶点，把它两个邻居直接连起来（像咔唑/二苯并呋喃中间那个环）。
     两个五元环不能共用顶点。
  G2 价态：B 只放六元环里（不放五元环 = 不出现硼杂环戊二烯，反芳香）；
     B 在三连顶点 = 三个环键，在二连顶点就挂一个苯基（B-Ph）。
     N 在二连顶点挂苯基（N-Ph），三连顶点 = 三个环键。O、S 只放二连顶点。
  G2' 五元环芳香性（休克尔 4n+2）：每个五元环里恰好一个给体（N/O/S 提供一对 π 电子），不放 B。
  G3 杂原子互不相连（无 B–N、N–N、N–O 等键）
  G4 剩下的碳能画出凯库勒式（碳子图完美匹配）
  G5 每个碳都在某个全碳苯环里（不留裸露乙烯片段）
去掉的（这些才是 MR 规则，只事后统计）：
  R1 交替：B 与给体的最短路距离全是奇数，给体之间全是偶数（纯六元环时就是格子两类顶点）
  R2 凡是含杂原子的六元环，都恰好是一个 B + 一个对位给体
  R3 B 至少有两个对位给体
抽样方式（分层，固定随机种子）：
  六元环数 n ∈ {4,5,6,7} 等概率 → 五元环数 p ∈ {0,1,2} 等概率 → 该 n 的骨架形状等概率
  → 该形状上合法的缩环方式等概率 → 给体数 k ∈ {1,2,3} 等概率（k ≥ p）
  → 在这张骨架图上，把满足 G2–G5 的全部 (B 位, 给体位) 组合穷举出来，等概率取一个
  → 每个给体位的元素在允许的里面等概率取（二连：N/O/S；三连：N）。
  B 个数固定 1。同一分子（规范 SMILES）只留一次。
用法：mr-gen free-gen --all --out free_all.csv          # 穷举全集（本轮实际用的）
      mr-gen free-gen --n 1200 --seed 1 --out free.csv     # 分层抽样（备用）
      mr-gen free-gen --count --rings 5 --pent 0     # 只数某一层有多少合法分子
      mr-gen free-gen --all --r1-only --out r1.csv   # 只留 B/给体交替（R1）的，其它照样放开
（原来放在 coregen/ablation/ 里；coregen5 要用这里的缩环函数，所以搬进包里。）
"""
import argparse, csv, itertools, random, sys
import networkx as nx
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from .coregen import enum_polyhex, shape_graph, has_hole, add_phenyl


def contractions(G, rings, p):
    """返回所有合法的 p 个缩环方式：[(ring_index, deleted_vertex), ...]"""
    cnt = {v: sum(v in r for r in rings) for v in G}
    opts = []
    for i, r in enumerate(rings):
        for v in r:
            if G.degree(v) == 2 and cnt[v] == 1:
                opts.append((i, v))
    out = []
    for combo in itertools.combinations(opts, p):
        idxs = [c[0] for c in combo]
        if len(set(idxs)) < p:
            continue
        vs = [set(rings[i]) for i in idxs]
        if any(a & b for a, b in itertools.combinations(vs, 2)):
            continue
        out.append(combo)
    return out


def make_graph(G0, rings0, combo):
    G = G0.copy()
    hexes, pents = [], []
    for i, r in enumerate(rings0):
        hit = [v for (j, v) in combo if j == i]
        if hit:
            v = hit[0]; k = r.index(v)
            a, b = r[k - 1], r[(k + 1) % 6]
            G.remove_node(v); G.add_edge(a, b)
            pents.append([x for x in r if x != v])
        else:
            hexes.append(list(r))
    return G, hexes, pents


def placements(G, hexes, pents, k):
    """穷举满足 G2–G5 的 (B, Xs)。用位掩码加速。"""
    V = sorted(G.nodes); ix = {v: i for i, v in enumerate(V)}
    nbm = [0] * len(V)
    for u, v in G.edges():
        nbm[ix[u]] |= 1 << ix[v]; nbm[ix[v]] |= 1 << ix[u]
    hm = [sum(1 << ix[v] for v in r) for r in hexes]
    pm = [sum(1 << ix[v] for v in r) for r in pents]
    allm = (1 << len(V)) - 1
    inpent = 0
    for m in pm: inpent |= m
    b_cand = [i for i in range(len(V)) if not (inpent >> i) & 1]
    free = [i for i in range(len(V)) if not (inpent >> i) & 1]
    pent_lists = [[i for i in range(len(V)) if (m >> i) & 1] for m in pm]
    out = []
    kmatch = {}
    np_ = len(pm)
    if k < np_:
        return [], V
    for b in b_cand:
        for pchoice in itertools.product(*pent_lists) if pent_lists else [()]:
            for rest in itertools.combinations([i for i in free if i != b], k - np_):
                xs = tuple(pchoice) + rest
                het = 1 << b
                ok = True
                for x in xs:
                    if (het >> x) & 1: ok = False; break
                    het |= 1 << x
                if not ok: continue
                # G3
                if any(nbm[h] & het for h in [b, *xs]): continue
                # G5
                cov = 0
                for m in hm:
                    if not (m & het): cov |= m
                if (allm & ~het) & ~cov: continue
                # G4
                if het not in kmatch:
                    C = G.subgraph([V[i] for i in range(len(V)) if not (het >> i) & 1])
                    M = nx.max_weight_matching(C, maxcardinality=True)
                    kmatch[het] = M if 2 * len(M) == C.number_of_nodes() else None
                if kmatch[het] is None: continue
                # 每个给体位至少有一种合法元素（三连只能 N，自然有）
                out.append((b, tuple(sorted(xs)), kmatch[het]))
    # 去掉同一组合因五元环枚举顺序重复的
    uniq = {}
    for b, xs, M in out:
        uniq[(b, xs)] = M
    return [(b, xs, M) for (b, xs), M in uniq.items()], V


def build(G, V, sym, M):
    m = Chem.RWMol(); idx = {}
    for v in V:
        idx[v] = m.AddAtom(Chem.Atom(sym.get(v, "C")))
    dbl = {frozenset(e) for e in M}
    for u, v in G.edges():
        m.AddBond(idx[u], idx[v], Chem.BondType.DOUBLE if frozenset((u, v)) in dbl else Chem.BondType.SINGLE)
    for v, s in sym.items():
        if s in ("N", "B") and G.degree(v) == 2:
            add_phenyl(m, idx[v])
    mol = m.GetMol(); Chem.SanitizeMol(mol)
    return mol


def labels(G, hexes, b, Xs):
    d = nx.single_source_shortest_path_length(G, b)
    r1 = all(d[x] % 2 == 1 for x in Xs)
    for x, y in itertools.combinations(Xs, 2):
        if nx.shortest_path_length(G, x, y) % 2: r1 = False
    def para(u, w):
        return any(u in r and w in r and abs(r.index(u) - r.index(w)) == 3 for r in hexes)
    npara = sum(para(b, x) for x in Xs)
    r2 = True
    for r in hexes:
        h = [v for v in r if v == b or v in Xs]
        if h and not (len(h) == 2 and b in h and abs(r.index(h[0]) - r.index(h[1])) == 3):
            r2 = False
    r3 = npara >= 2
    return int(r1), npara, int(r2), int(r3)


def load_shapes(nmax):
    shp = enum_polyhex(nmax); S = {}
    for n in range(4, nmax + 1):
        S[n] = []
        for s in sorted(shp[n]):
            G, rings = shape_graph(s)
            if not has_hole(G, rings): S[n].append((G, rings))
    return S


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=1200); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--nmax", type=int, default=7); ap.add_argument("--max-heavy", type=int, default=60)
    ap.add_argument("--out", default="free.csv")
    ap.add_argument("--count", action="store_true"); ap.add_argument("--all", action="store_true", help="穷举全部合法分子"); ap.add_argument("--rings", type=int); ap.add_argument("--pent", type=int)
    ap.add_argument("--r1-only", action="store_true", help="生成时就要求 R1（B 与给体隔位交替），R2/R3 仍不管")
    a = ap.parse_args(argv)
    rng = random.Random(a.seed)
    S = load_shapes(a.nmax)
    cache = {}

    def get(n, si, combo, k):
        key = (n, si, combo, k)
        if key not in cache:
            G0, r0 = S[n][si]
            G, hx, pt = make_graph(G0, r0, combo)
            P, V = placements(G, hx, pt, k)
            cache[key] = (G, hx, pt, V, P)
        return cache[key]

    def mols_of(G, hx, V, b, xs, M, els):
        sym = {V[b]: "B", **{V[x]: e for x, e in zip(xs, els)}}
        return build(G, V, sym, M)

    if a.all or a.count:
        layers = [(a.rings, a.pent)] if a.count else [(n, p) for n in range(4, a.nmax + 1) for p in (0, 1, 2)]
        rows = {}
        for n, p in layers:
            for si in range(len(S[n])):
                G0, r0 = S[n][si]
                for combo in contractions(G0, r0, p):
                    for k in (1, 2, 3):
                        G, hx, pt, V, P = get(n, si, tuple(combo), k)
                        for b, xs, M in P:
                            opts = [["N"] if G.degree(V[x]) == 3 else ["N", "O", "S"] for x in xs]
                            for els in itertools.product(*opts):
                                try: mol = mols_of(G, hx, V, b, xs, M, els)
                                except Exception: continue
                                if mol.GetNumHeavyAtoms() > a.max_heavy: continue
                                smi = Chem.MolToSmiles(mol)
                                if smi in rows: continue
                                r1, npara, r2, r3 = labels(G, hx, V[b], [V[x] for x in xs])
                                if a.r1_only and not r1: continue
                                kind = "B1" + "".join(f"{e}{els.count(e)}" for e in "NOS" if els.count(e))
                                rows[smi] = dict(smiles=smi, kind=kind, rings=n, pent=p, nX=k,
                                                 R1_alt=r1, n_para=npara, R2_para=r2, R3=r3,
                                                 MR_all=int(r1 and r2 and r3), heavy=mol.GetNumHeavyAtoms())
                cache.clear()
        out = sorted(rows.values(), key=lambda r: (r["rings"], r["pent"], r["heavy"], r["smiles"]))
        for i, r in enumerate(out): r["id"] = f"F{i:05d}"
        with open(a.out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["id"] + [c for c in out[0] if c != "id"]); w.writeheader(); w.writerows(out)
        print("unique molecules:", len(out), file=sys.stderr)
        return

    seen = {}; draws = 0; empty = 0
    contr_cache = {}
    while len(seen) < a.n:
        draws += 1
        n = rng.choice(range(4, a.nmax + 1)); p = rng.choice((0, 1, 2))
        si = rng.randrange(len(S[n]))
        if (n, si, p) not in contr_cache:
            G0, r0 = S[n][si]; contr_cache[(n, si, p)] = contractions(G0, r0, p)
        C = contr_cache[(n, si, p)]
        if not C: empty += 1; continue
        combo = tuple(rng.choice(C))
        k = rng.choice([k for k in (1, 2, 3) if k >= p])
        G, hx, pt, V, P = get(n, si, combo, k)
        if not P: empty += 1; continue
        b, xs, M = rng.choice(P)
        els = [("N" if G.degree(V[x]) == 3 else rng.choice("NOS")) for x in xs]
        try:
            mol = mols_of(G, hx, V, b, xs, M, els)
        except Exception:
            continue
        if mol.GetNumHeavyAtoms() > a.max_heavy: continue
        smi = Chem.MolToSmiles(mol)
        if smi in seen: continue
        r1, npara, r2, r3 = labels(G, hx, V[b], [V[x] for x in xs])
        if a.r1_only and not r1: continue
        kind = "B1" + "".join(f"{e}{els.count(e)}" for e in "NOS" if els.count(e))
        seen[smi] = dict(id=f"F{len(seen):05d}", smiles=smi, kind=kind, rings=n, pent=p, nX=k,
                         R1_alt=r1, n_para=npara, R2_para=r2, R3=r3, MR_all=int(r1 and r2 and r3),
                         heavy=mol.GetNumHeavyAtoms())
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(next(iter(seen.values())).keys())); w.writeheader()
        w.writerows(seen.values())
    print("draws", draws, "empty", empty, "kept", len(seen), file=sys.stderr)


if __name__ == "__main__":
    main()
