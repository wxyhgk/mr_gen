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
规则三轮（2026-12-15，加选项才生效；不加时输出和以前逐字节一样）：
  --acceptor CO|both  受体可以是羰基 C=O（DiKTa/QAO 这类）：羰基碳只放六元环的二连顶点（环外双键连 O），
                      1–--max-co（默认 2）个；它在杂原子位里算受体，不进五元环，不挨着其它杂原子位（没有酰胺、1,2-二酮）。
                      both = B 型和 C=O 型都生成，同一个分子不混用。
  --hept 1            允许一个七元环：在只属于一个六元环的边中间插一个顶点（"扩环"，和缩环对称）。
                      插进去的顶点不在任何苯环里，按 G5 只能放杂原子/受体。七元环不要求休克尔规则：
                      它能折成船式避开反芳香性（二苯并氮杂䓬、硼杂䓬都是稳定化合物），代价是不平，平面门槛另算（rank.plane_ok）。
                      不加螺旋烯（格子枚举本来就排除了重叠的形状）。
  --bn                允许 B 和 N 直接成键（1,2-氮杂硼杂苯单元）；那个给体位只能放 N。其它杂原子之间仍不相连。
  MR 标签（labels_multi）对 C=O 同样适用：受体 = B 或羰基碳；R3 改成"有原子在两个以上 1,4-受体/给体环里"
  （B 型就是 B 有两个对位给体，结果和以前一样；DiKTa 型是 N 有两个对位羰基）。
  --phos              P 当可选给体（2026-12-17）：三价，和 N 一样放（三连顶点 N/P；二连顶点 N/O/S/P，二连上的 P 挂苯基）。
                      五元环里的 P = 磷杂环戊二烯，照样算一个给体。杂原子之间仍不相连；--bn 时挨着 B 的位只放 N（不生成 B–P 键）。
  --nproc 4           --all 按形状并行，结果和单进程一样。
用法：mr-gen free-gen --all --out free_all.csv          # 穷举全集（本轮实际用的）
      mr-gen free-gen --n 1200 --seed 1 --out free.csv     # 分层抽样（备用）
      mr-gen free-gen --count --rings 5 --pent 0     # 只数某一层有多少合法分子
      mr-gen free-gen --all --r1-only --out r1.csv   # 只留 B/给体交替（R1）的，其它照样放开
      mr-gen free-gen --all --acceptor both --hept 1 --bn --id-prefix G --nproc 4 --out free3_all.csv   # 三条新规则全开
（原来放在 coregen/ablation/ 里；coregen5 要用这里的缩环函数，所以搬进包里。）
"""
import argparse, csv, itertools, random, sys
from multiprocessing import Pool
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


def expansions(G, rings, h, combo=()):
    """返回所有合法的 h 个扩环方式：[(ring_index, (u, v)), ...]。
    扩环 = 在只属于这个环的一条边 u–v 中间插一个新顶点，六元环变七元环。
    七元环之间不共用环；已经缩成五元环的环不能再扩，被删掉的顶点不能当边的端点。"""
    if h == 0:
        return [()]
    pent_idx = {i for i, _ in combo}; gone = {v for _, v in combo}
    ecnt = {}
    for r in rings:
        for k in range(6):
            e = frozenset((r[k], r[(k + 1) % 6])); ecnt[e] = ecnt.get(e, 0) + 1
    opts = []
    for i, r in enumerate(rings):
        if i in pent_idx:
            continue
        for k in range(6):
            u, v = r[k], r[(k + 1) % 6]
            if ecnt[frozenset((u, v))] == 1 and u not in gone and v not in gone:
                opts.append((i, (u, v)))
    out = []
    for c in itertools.combinations(opts, h):
        if len({i for i, _ in c}) == h:
            out.append(c)
    return out


def make_graph(G0, rings0, combo, exp=(), with_hepts=False):
    """combo：缩环（六→五）；exp：扩环（六→七）。
    with_hepts=False 时返回 (G, hexes, pents)（老接口），True 时多返回 hepts。"""
    G = G0.copy()
    hexes, pents, hepts = [], [], []
    for i, r in enumerate(rings0):
        hit = [v for (j, v) in combo if j == i]
        ex = [e for (j, e) in exp if j == i]
        if hit:
            v = hit[0]; k = r.index(v)
            a, b = r[k - 1], r[(k + 1) % 6]
            G.remove_node(v); G.add_edge(a, b)
            pents.append([x for x in r if x != v])
        elif ex:
            u, v = ex[0]; k = r.index(u)
            w = (10 ** 6 + i, 0)                       # 新顶点的名字，和格点坐标不会撞
            G.remove_edge(u, v); G.add_edge(u, w); G.add_edge(w, v)
            G.nodes[w]["color"] = -1
            hepts.append(r[:k + 1] + [w] + r[k + 1:])
        else:
            hexes.append(list(r))
    return (G, hexes, pents, hepts) if with_hepts else (G, hexes, pents)


def placements(G, hexes, pents, k, acc="B", nacc=1, bn=False):
    """穷举满足 G2–G5 的 (受体位, 给体位)。用位掩码加速。
    acc="B"：受体是 nacc 个 B（任意度数，不进五元环）；acc="CO"：受体是 nacc 个羰基碳 C(=O)，
    只放二连顶点（环外双键连 O），不进五元环。
    G3：杂原子位互不相邻；bn=True 时例外允许 B 与给体位相邻（那个给体位之后只能放 N，见 bn_sites）。
    返回 [(A, xs, M)]，A、xs 都是顶点下标元组。"""
    V = sorted(G.nodes); ix = {v: i for i, v in enumerate(V)}
    nbm = [0] * len(V)
    for u, v in G.edges():
        nbm[ix[u]] |= 1 << ix[v]; nbm[ix[v]] |= 1 << ix[u]
    hm = [sum(1 << ix[v] for v in r) for r in hexes]
    pm = [sum(1 << ix[v] for v in r) for r in pents]
    allm = (1 << len(V)) - 1
    inpent = 0
    for m in pm: inpent |= m
    inhex = 0
    for m in hm: inhex |= m
    must = allm & ~inhex
    if acc == "B":
        a_cand = [i for i in range(len(V)) if not (inpent >> i) & 1]
    else:
        a_cand = [i for i in range(len(V)) if not (inpent >> i) & 1 and G.degree(V[i]) == 2]
    free = [i for i in range(len(V)) if not (inpent >> i) & 1]
    pent_lists = [[i for i in range(len(V)) if (m >> i) & 1] for m in pm]
    out = []
    kmatch = {}
    np_ = len(pm)
    if k < np_:
        return [], V
    allow_ax = bn and acc == "B"
    for A in itertools.combinations(a_cand, nacc):
        am = 0
        for b in A: am |= 1 << b
        if any(nbm[b] & am for b in A): continue          # 受体之间不相邻
        for pchoice in itertools.product(*pent_lists) if pent_lists else [()]:
            # 剪枝（不改变结果）：不在任何六元环里的顶点（如七元环插进去的那个）不可能是"全碳苯环里的碳"，
            # 按 G5 只能是杂原子位；受体、五元环给体没占到的，必须由剩下的给体占。
            mrest = must & ~am
            for x in pchoice: mrest &= ~(1 << x)
            mlist = [i for i in range(len(V)) if (mrest >> i) & 1]
            if len(mlist) > k - np_ or any((inpent >> i) & 1 for i in mlist): continue
            pool = [i for i in free if not (am >> i) & 1 and not (mrest >> i) & 1
                    and (allow_ax or not (nbm[i] & am))]      # 剪枝：G3 下不能挨着受体的直接去掉
            for rest0 in itertools.combinations(pool, k - np_ - len(mlist)):
                rest = tuple(sorted(mlist + list(rest0))) if mlist else rest0
                xs = tuple(pchoice) + rest
                het = am; xm = 0
                ok = True
                for x in xs:
                    if (het >> x) & 1: ok = False; break
                    het |= 1 << x; xm |= 1 << x
                if not ok: continue
                # G3（给体之间不相邻；受体–给体不相邻，除非允许 B–N）
                if any(nbm[x] & xm for x in xs): continue
                if not allow_ax and any(nbm[b] & xm for b in A): continue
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
                out.append((A, tuple(sorted(xs)), kmatch[het]))
    # 去掉同一组合因五元环枚举顺序重复的
    uniq = {}
    for A, xs, M in out:
        uniq[(A, xs)] = M
    return [(A, xs, M) for (A, xs), M in uniq.items()], V


def bn_sites(G, V, A, xs):
    """和 B 直接相连的给体位（只能放 N）。"""
    aset = {V[b] for b in A}
    return {x for x in xs if any(G.has_edge(V[x], a) for a in aset)}


def build(G, V, sym, M):
    """sym：顶点 → "B"/"N"/"O"/"S"/"P"/"CO"（羰基碳，挂环外 =O）。二连顶点上的 N、B、P 挂苯基。"""
    m = Chem.RWMol(); idx = {}
    for v in V:
        idx[v] = m.AddAtom(Chem.Atom("C" if sym.get(v) == "CO" else sym.get(v, "C")))
    dbl = {frozenset(e) for e in M}
    for u, v in G.edges():
        m.AddBond(idx[u], idx[v], Chem.BondType.DOUBLE if frozenset((u, v)) in dbl else Chem.BondType.SINGLE)
    for v, s in sym.items():
        if s in ("N", "B", "P") and G.degree(v) == 2:
            add_phenyl(m, idx[v])
        elif s == "CO":
            o = m.AddAtom(Chem.Atom("O")); m.AddBond(idx[v], o, Chem.BondType.DOUBLE)
    mol = m.GetMol(); Chem.SanitizeMol(mol)
    return mol


def labels_multi(G, hexes, As, Xs):
    """MR 标签（受体 As 可以是 1 个 B，也可以是 1–2 个羰基碳）。
    R1 交替：受体–给体最短路都是奇数，给体–给体、受体–受体都是偶数
    R2 凡是含杂原子位的六元环，都恰好是一个受体 + 一个对位给体
    R3 多重共振：有一个原子（受体或给体）在两个以上的 1,4-受体/给体环里
       （B 型 = B 有两个对位给体；DiKTa 型 = N 有两个对位羰基）
    返回 (R1, 对位对数, R2, R3)。"""
    As = list(As); Xs = list(Xs)
    r1 = True
    for a in As:
        d = nx.single_source_shortest_path_length(G, a)
        if any(d[x] % 2 == 0 for x in Xs): r1 = False
    for x, y in itertools.combinations(Xs, 2):
        if nx.shortest_path_length(G, x, y) % 2: r1 = False
    for x, y in itertools.combinations(As, 2):
        if nx.shortest_path_length(G, x, y) % 2: r1 = False
    def para(u, w):
        return any(u in r and w in r and abs(r.index(u) - r.index(w)) == 3 for r in hexes)
    pairs = [(a, x) for a in As for x in Xs if para(a, x)]
    r2 = True
    for r in hexes:
        h = [v for v in r if v in As or v in Xs]
        if h and not (len(h) == 2 and sum(v in As for v in h) == 1 and abs(r.index(h[0]) - r.index(h[1])) == 3):
            r2 = False
    cnt = {}
    for a, x in pairs:
        cnt[a] = cnt.get(a, 0) + 1; cnt[x] = cnt.get(x, 0) + 1
    r3 = max(cnt.values(), default=0) >= 2
    return int(r1), len(pairs), int(r2), int(r3)


def labels(G, hexes, b, Xs):
    """老接口：一个 B。"""
    return labels_multi(G, hexes, [b], Xs)


def load_shapes(nmax):
    shp = enum_polyhex(nmax); S = {}
    for n in range(4, nmax + 1):
        S[n] = []
        for s in sorted(shp[n]):
            G, rings = shape_graph(s)
            if not has_hole(G, rings): S[n].append((G, rings))
    return S


def acc_configs(mode, max_co):
    """受体方案：[(类型, 个数)]。"""
    out = []
    if mode in ("B", "both"): out.append(("B", 1))
    if mode in ("CO", "both"): out += [("CO", n) for n in range(1, max_co + 1)]
    return out


def _graph_places(S, a, n, si, combo, ex, k, acc, nacc):
    G0, r0 = S[n][si]
    G, hx, pt, hp = make_graph(G0, r0, combo, ex, with_hepts=True)
    P, V = placements(G, hx, pt, k, acc=acc, nacc=nacc, bn=a.bn)
    return G, hx, pt, hp, V, P


def _elem_opts(a, G, V, A, xs):
    bs = bn_sites(G, V, A, xs) if a.bn else set()
    ph = getattr(a, "phos", False)
    three = ["N", "P"] if ph else ["N"]
    two = ["N", "O", "S", "P"] if ph else ["N", "O", "S"]
    # 挨着 B 的位（--bn）只放 N：不生成 B–P 键
    return [["N"] if x in bs else (three if G.degree(V[x]) == 3 else two) for x in xs]


def _make_row(a, ext, G, hx, V, acc, A, xs, M, els, n, p, h, k):
    sym = {**{V[x]: e for x, e in zip(xs, els)}, **{V[b]: ("B" if acc == "B" else "CO") for b in A}}
    mol = build(G, V, sym, M)
    if mol.GetNumHeavyAtoms() > a.max_heavy: return None, None
    r1, npara, r2, r3 = labels_multi(G, hx, [V[b] for b in A], [V[x] for x in xs])
    if a.r1_only and not r1: return None, None
    kind = (f"B{len(A)}" if acc == "B" else f"CO{len(A)}") + "".join(f"{e}{els.count(e)}" for e in "NOSP" if els.count(e))
    row = dict(smiles=Chem.MolToSmiles(mol), kind=kind, rings=n, pent=p, nX=k,
               R1_alt=r1, n_para=npara, R2_para=r2, R3=r3, MR_all=int(r1 and r2 and r3), heavy=mol.GetNumHeavyAtoms())
    if ext:
        nbn = sum(1 for b in A for x, e in zip(xs, els) if acc == "B" and e == "N" and G.has_edge(V[b], V[x]))
        row.update(acc=acc, nA=len(A), hept=h, BN=nbn)
        if getattr(a, "phos", False):
            row["nP"] = els.count("P")
    return row["smiles"], row


def _shape_rows(S, a, cfgs, ext, n, p, si):
    """一个 (六元环数, 五元环数, 形状) 上的全部合法分子：[(smiles, row)]。"""
    G0, r0 = S[n][si]
    res = []; seen = set()
    for combo in contractions(G0, r0, p):
        for h in range(a.hept + 1):
            for ex in expansions(G0, r0, h, combo):
                for acc, nacc in cfgs:
                    for k in (1, 2, 3):
                        G, hx, pt, hp, V, P = _graph_places(S, a, n, si, tuple(combo), tuple(ex), k, acc, nacc)
                        for A, xs, M in P:
                            for els in itertools.product(*_elem_opts(a, G, V, A, xs)):
                                try: smi, row = _make_row(a, ext, G, hx, V, acc, A, xs, M, els, n, p, h, k)
                                except Exception: continue
                                if smi is None or smi in seen: continue
                                seen.add(smi); res.append((smi, row))
    return res


_JOB = None


def _shape_job(t):
    S, a, cfgs, ext = _JOB
    return _shape_rows(S, a, cfgs, ext, *t)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=1200); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--nmax", type=int, default=7); ap.add_argument("--max-heavy", type=int, default=60)
    ap.add_argument("--out", default="free.csv")
    ap.add_argument("--count", action="store_true"); ap.add_argument("--all", action="store_true", help="穷举全部合法分子"); ap.add_argument("--rings", type=int); ap.add_argument("--pent", type=int)
    ap.add_argument("--r1-only", action="store_true", help="生成时就要求 R1（B 与给体隔位交替），R2/R3 仍不管")
    ap.add_argument("--acceptor", choices=["B", "CO", "both"], default="B",
                    help="受体：B（默认，1 个）、CO（羰基，1–--max-co 个，只放二连顶点）、both（两种都生成，不混用）")
    ap.add_argument("--max-co", type=int, default=2)
    ap.add_argument("--hept", type=int, default=0, help="最多几个七元环（扩环：在只属于一个环的边上插一个顶点）")
    ap.add_argument("--bn", action="store_true", help="允许 B 和 N 直接成键（1,2-氮杂硼杂苯单元）")
    ap.add_argument("--phos", action="store_true", help="P 当可选给体：三价，放法和 N 一样（三连顶点 N/P，二连顶点 N/O/S/P，二连上的 P 挂苯基）")
    ap.add_argument("--id-prefix", default="F")
    ap.add_argument("--nproc", type=int, default=1, help="--all 时并行的进程数（结果和单进程一样）")
    a = ap.parse_args(argv)
    rng = random.Random(a.seed)
    S = load_shapes(a.nmax)
    cache = {}
    ext = a.acceptor != "B" or a.hept > 0 or a.bn or a.phos       # 用了新规则才多写几列，老命令输出逐字节不变
    cfgs = acc_configs(a.acceptor, a.max_co)

    def get(n, si, combo, ex, k, acc, nacc):
        key = (n, si, combo, ex, k, acc, nacc)
        if key not in cache:
            cache[key] = _graph_places(S, a, n, si, combo, ex, k, acc, nacc)
        return cache[key]

    def make_row(*args):
        return _make_row(a, ext, *args)

    def elem_opts(G, V, A, xs):
        return _elem_opts(a, G, V, A, xs)

    if a.all or a.count:
        layers = [(a.rings, a.pent)] if a.count else [(n, p) for n in range(4, a.nmax + 1) for p in (0, 1, 2)]
        tasks = [(n, p, si) for n, p in layers for si in range(len(S[n]))]
        rows = {}
        if a.nproc > 1:
            global _JOB
            _JOB = (S, a, cfgs, ext)
            with Pool(a.nproc) as pool:
                for part in pool.imap(_shape_job, tasks, chunksize=1):
                    for smi, row in part:
                        if smi not in rows: rows[smi] = row
        else:
            for t in tasks:
                for smi, row in _shape_rows(S, a, cfgs, ext, *t):
                    if smi not in rows: rows[smi] = row
        key = (lambda r: (r["rings"], r["pent"], r["hept"], r["heavy"], r["smiles"])) if ext else \
              (lambda r: (r["rings"], r["pent"], r["heavy"], r["smiles"]))
        out = sorted(rows.values(), key=key)
        for i, r in enumerate(out): r["id"] = f"{a.id_prefix}{i:05d}"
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
        h, ex = 0, ()
        if a.hept:
            h = rng.choice(range(a.hept + 1))
            E = expansions(S[n][si][0], S[n][si][1], h, combo)
            if not E: empty += 1; continue
            ex = tuple(rng.choice(E))
        acc, nacc = rng.choice(cfgs) if ext else ("B", 1)
        k = rng.choice([k for k in (1, 2, 3) if k >= p])
        G, hx, pt, hp, V, P = get(n, si, combo, ex, k, acc, nacc)
        if not P: empty += 1; continue
        A, xs, M = rng.choice(P)
        if ext:
            els = [rng.choice(o) for o in elem_opts(G, V, A, xs)]
        else:
            els = [("N" if G.degree(V[x]) == 3 else rng.choice("NOS")) for x in xs]
        try:
            smi, row = make_row(G, hx, V, acc, A, xs, M, els, n, p, h, k)
        except Exception:
            continue
        if smi is None or smi in seen: continue
        seen[smi] = dict(id=f"{a.id_prefix}{len(seen):05d}", **row)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(next(iter(seen.values())).keys())); w.writeheader()
        w.writerows(seen.values())
    print("draws", draws, "empty", empty, "kept", len(seen), file=sys.stderr)


if __name__ == "__main__":
    main()
