#!/usr/bin/env python3
"""
带五元环的 MR 母核生成器（主生成器 coregen.py 的扩展）。

骨架：n 个六元环稠合（polyhex，无洞），其中 p 个六元环"缩"成五元环：
  删掉只属于这个环的一个二连顶点，把它的两个邻居直接连上（同 ablation/free_gen.py）。
  两个五元环不共用顶点。
规则（MR 规则照旧，五元环部分用通用芳香性规则补上）：
  R1 交替：B 到每个给体的最短路长度是奇数，给体两两之间是偶数，B 之间是偶数。
     纯六元环时就是"格子两类顶点"；有五元环后图不再是二分图，所以改用最短路奇偶来判断。
  R2 凡是含杂原子的六元环，都恰好是 1 个 B + 1 个对位给体（1,4-BX 环）。
  R3 每个 B 至少有 2 个对位给体。
  R4 杂原子互不相连。
  R5 碳能画出凯库勒式。
  R6 每个碳都在某个全碳苯环里。
  P1 每个五元环恰好 1 个给体（N/O/S 提供 2 个 π 电子 → 休克尔 6π，像吡咯/呋喃/噻吩），
     五元环里不放 B（硼杂环戊二烯是 4π 反芳香，不稳定）。
  B 只放三连顶点（三面都在环里，嵌在骨架里）。
  给体：二连顶点 N(挂苯基)/O/S；三连顶点只能 N。
  给体候选 = B 在某个六元环里的对位顶点 ∪ 五元环上的顶点（再由 R1/R2 筛）。
用法：
  mr-gen coregen5 --rings 4-8 --pent 1-2 --nb 1 --nx 2-4 --out cores5.csv
"""
import argparse, csv, itertools, sys
import networkx as nx
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from .coregen import enum_polyhex, shape_graph, has_hole
from .free_gen import contractions, make_graph, build
from ..common import parse_range


def dopings(G, hexes, pents, nb_range, nx_range, donors):
    deg = dict(G.degree())
    inpent = {v for r in pents for v in r}
    para = {v: set() for v in G}
    for r in hexes:
        for i in range(6):
            para[r[i]].add(r[(i + 3) % 6])
    dist = dict(nx.all_pairs_shortest_path_length(G))
    b_cand = [v for v in G if deg[v] == 3 and v not in inpent]
    kcache = {}
    for nb in range(nb_range[0], nb_range[1] + 1):
        for Bs in itertools.combinations(b_cand, nb):
            if any(dist[a][b] % 2 or G.has_edge(a, b) for a, b in itertools.combinations(Bs, 2)):
                continue
            xc = sorted(({x for b in Bs for x in para[b]} | inpent) - set(Bs))
            xc = [x for x in xc if all(dist[b][x] % 2 == 1 for b in Bs)]          # R1（对 B）
            for k in range(nx_range[0], nx_range[1] + 1):
                for Xs in itertools.combinations(xc, k):
                    if any(dist[x][y] % 2 for x, y in itertools.combinations(Xs, 2)):
                        continue                                              # R1（给体之间）
                    het = set(Bs) | set(Xs)
                    if any(sum(v in het for v in r) != 1 or any(v in Bs for v in r) for r in pents):
                        continue                                              # P1
                    if any(G.has_edge(u, v) for u, v in itertools.combinations(het, 2)):
                        continue                                              # R4
                    ok = True
                    for r in hexes:                                           # R2
                        h = [v for v in r if v in het]
                        if not h: continue
                        if len(h) != 2 or (h[0] in Bs) == (h[1] in Bs) or abs(r.index(h[0]) - r.index(h[1])) != 3:
                            ok = False; break
                    if not ok: continue
                    if any(len(para[b] & set(Xs)) < 2 for b in Bs):
                        continue                                              # R3
                    # 五元环外的给体必须和某个 B 对位（同主生成器）
                    if any(x not in inpent and not any(x in para[b] for b in Bs) for x in Xs):
                        continue
                    carb = [r for r in hexes if not (set(r) & het)]           # R6
                    inc = {v for r in carb for v in r}
                    if any(v not in inc for v in G if v not in het):
                        continue
                    key = frozenset(het)                                      # R5
                    if key not in kcache:
                        C = G.subgraph([v for v in G if v not in het])
                        M = nx.max_weight_matching(C, maxcardinality=True)
                        kcache[key] = M if 2 * len(M) == C.number_of_nodes() else None
                    if kcache[key] is None: continue
                    opts = [["N"] if deg[x] == 3 else list(donors) for x in Xs]
                    if "N" not in donors and any(deg[x] == 3 for x in Xs): continue
                    for els in itertools.product(*opts):
                        yield Bs, Xs, els, kcache[key]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--rings", default="4-8"); ap.add_argument("--pent", default="1-2")
    ap.add_argument("--nb", default="1"); ap.add_argument("--nx", default="2-4")
    ap.add_argument("--donors", default="N,O,S"); ap.add_argument("--max-heavy", type=int, default=60)
    ap.add_argument("--prefix", default="P"); ap.add_argument("--out", default="cores5.csv")
    a = ap.parse_args(argv)
    rr = parse_range(a.rings); pr = parse_range(a.pent); nbr = parse_range(a.nb); nxr = parse_range(a.nx)
    don = a.donors.split(",")
    shp = enum_polyhex(rr[1]); seen = {}; stat = {}
    for n in range(rr[0], rr[1] + 1):
        for s in sorted(shp[n]):
            G0, r0 = shape_graph(s)
            if has_hole(G0, r0): continue
            for p in range(pr[0], pr[1] + 1):
                for combo in contractions(G0, r0, p):
                    G, hx, pt = make_graph(G0, r0, combo)
                    V = sorted(G.nodes)
                    for Bs, Xs, els, M in dopings(G, hx, pt, nbr, nxr, don):
                        sym = {b: "B" for b in Bs}; sym.update({x: e for x, e in zip(Xs, els)})
                        try:
                            mol = build(G, V, sym, M)
                        except Exception:
                            continue
                        if mol.GetNumHeavyAtoms() > a.max_heavy: continue
                        smi = Chem.MolToSmiles(mol)
                        if smi in seen: continue
                        kind = f"B{len(Bs)}" + "".join(f"{e}{els.count(e)}" for e in "NOS" if els.count(e))
                        pd_ = sum(1 for x in Xs if any(x in r for r in pt))
                        seen[smi] = dict(smiles=smi, kind=kind, rings=n, pent=p, cz=0, mr_rule=1,
                                         heavy=mol.GetNumHeavyAtoms(), pent_donor=pd_)
                        stat[(n, p)] = stat.get((n, p), 0) + 1
        print("rings", n, {k: v for k, v in stat.items() if k[0] == n}, "total", len(seen), file=sys.stderr, flush=True)
    rows = sorted(seen.values(), key=lambda r: (r["rings"], r["pent"], r["heavy"], r["smiles"]))
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "smiles", "kind", "rings", "pent", "cz", "mr_rule", "heavy", "pent_donor"])
        w.writeheader()
        for i, r in enumerate(rows):
            r["id"] = f"{a.prefix}{i:05d}"; w.writerow(r)
    print("unique:", len(rows), file=sys.stderr)


if __name__ == "__main__":
    main()
