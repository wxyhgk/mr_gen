#!/usr/bin/env python3
"""
assemble.py — 从片段库随机拼分子

每个分子这样拼出来：
  1. 随机挑一个核（library.tsv 里 role=core 的）
  2. 随机决定拼几步（--steps，默认 2-5）
  3. 每一步：按权重随机挑一种拼接算法（bond/fuse/bridge/spiro/aza），
     在当前分子上随机挑一个能用的位点，再随机挑一个接口对得上的片段，拼上去
     （这种算法没有位点了或者用满了次数，就换一种）
  4. 收尾：按 --deut 的概率把 1–3 个芳环上的 H 全换成 D（氘代）
  5. 合理性过滤 + 文献稳定性规则（stability.py：磷氧、吖啶类 C–N 直接扔；砜、二芳胺、苄位 C–H 等扣分）（分子量、重原子数、N–N、吡啶 N 个数），规范 SMILES 去重
重复到凑够 --n 个不同的分子。

用法
  mr-gen assemble --n 3000 --out rand1
  mr-gen assemble --n 500 --cores CzBN,azaCzBN --weights bond=1,fuse=3,bridge=3,spiro=3
  mr-gen assemble --n 2000 --weights swap=3,link=1 --deut 0.5   # 多造新核、二聚体、氘代
  mr-gen assemble --core-csv orbital_mr_run2k.csv --core-gate --core-new --core-only --n 9000
                                         # 用 score3 排序表里过门槛的新母核当核（不用库里原来的核）
  mr-gen assemble --list                 # 看片段库
  mr-gen assemble --draw-library lib.png # 画出片段库
片段库默认用包里自带的 library.tsv（--lib 可换成自己的）。
"""
import argparse, csv, json, os, random, time
from collections import Counter
from types import SimpleNamespace

from rdkit import Chem
from rdkit.Chem import Descriptors, Draw
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from . import splice as sp
from . import stability as st
from ..common import parse_range, draw_grid, write_xyz, read_core_table

mp, bb = sp.mp, sp.bb
SPIRO_BRIDGES = {"spiroF", "spiroXan", "spiroAcr", "spiroAd"}
BAN_IDS = {r[0] for r in st.RULES if r[1] == "ban"}
NEW_CORES = {"DSBNA", "SBN", "OBS", "SeBN"}
# 第二版加进来的片段（展示"新东西"时用）
NEW_TAGS = {f"bond:{x}" for x in "CD3 tBu_d9 Ph_d5 Cz_d8 Ad Trip SF5 POPh2 BMes2 Trz PXZ".split()} | \
    {f"fuse:{x}" for x in "naphtho pyrazino thiazolo oxazolo selenopheno azaborino".split()} | \
    {f"bridge:{x}" for x in "Se CO SO2 SiMe2 POPh BMes spiroAd".split()} | \
    {f"spiro:{x}" for x in "adamantylidene cyclopentyl".split()}

DEF_WEIGHTS = "bond=3,fuse=2,bridge=2,spiro=3,aza=1,swap=1,link=0.5"
DEF_MAXPER = "bond=3,fuse=2,bridge=2,spiro=2,aza=1,swap=2,link=1"


def kv(text, cast=float):
    return {k.strip(): cast(v) for k, v in (x.split("=") for x in text.split(",") if x.strip())}


def build_one(core, lib, rng, nsteps, weights, maxper):
    m = sp.core_mol(core)
    used = Counter()
    recipe = []
    for _ in range(nsteps):
        methods = [k for k in weights if weights[k] > 0 and used[k] < maxper.get(k, 99)]
        done = False
        while methods and not done:
            meth = rng.choices(methods, [weights[k] for k in methods])[0]
            res = None
            for _try in range(4):                     # 换个片段多试几次
                res = sp.random_step(m, meth, lib, rng)
                if res:
                    break
            if res:
                m, tag = res
                used[meth] += 1
                recipe.append(tag)
                done = True
            else:
                methods.remove(meth)
        if not done:
            break
    return m, recipe


def describe(m, core, recipe):
    n_spiro = sum(1 for t in recipe if t.startswith("spiro:") or t in
                  ("fuse:spiroIndeno",) or (t.startswith("bridge:") and t[7:] in SPIRO_BRIDGES))
    return dict(core=core.name, smiles=Chem.MolToSmiles(m), recipe=" > ".join(recipe),
                n_steps=len(recipe), n_spiro=n_spiro,
                n_D=sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 1 and a.GetIsotope() == 2),
                n_B=sum(1 for a in m.GetAtoms() if a.GetSymbol() == "B"),
                new_parts=",".join(t for t in recipe if t in NEW_TAGS or t.split(":")[0] in ("swap", "link", "deut")),
                formula=CalcMolFormula(m, True).replace('[2H]', 'D'), mw=round(Descriptors.MolWt(m), 2),
                heavy_atoms=m.GetNumHeavyAtoms())


def _lab(t):
    k, _, v = t.partition(":")
    return {"link": f"+{v}", "deut": f"D-{v}"}.get(k, v or k)


def short(recipe):
    c = Counter(_lab(t) for t in recipe)
    return " ".join(f"{k}x{v}" if v > 1 else k for k, v in c.items())


def draw_library(lib, path):
    ms, legs = [], []
    for role in sp.ROLES:
        for f in lib[role]:
            s = f.smiles
            m = Chem.MolFromSmiles(s, sanitize=role != "fuse")
            if role == "fuse":
                m.UpdatePropertyCache(strict=False)
            ms.append(m); legs.append(f"{role}: {f.name}")
    img = Draw.MolsToGridImage(ms, molsPerRow=7, subImgSize=(260, 220), legends=legs)
    img.save(path)



def _new_group(row):
    """展示 2 按"新在哪"分组：换杂原子 / 双核 / 氘代 / 新核 / 新片段"""
    parts = row["new_parts"]
    for g in ("link", "swap", "deut"):
        if g + ":" in parts:
            return g
    if row["core"] in NEW_CORES:
        return "newcore"
    return "newfrag"


def pick_show(pairs, n, seed, key, prefer, group="core"):
    by = {}
    for (m, rec), row in pairs:
        g = row["core"] if group == "core" else _new_group(row)
        by.setdefault(g, []).append((m, rec, row))
    if not by:
        return []
    names = sorted(by)
    quota = {c: n // len(names) + (k < n % len(names)) for k, c in enumerate(names)}
    show = []
    for c in names:
        pool = sorted(by[c], key=lambda x: key(x[2]))
        pool = [p for p in pool if prefer(p[2])] or pool
        recs = [mp.Rec(p[0], c, []) for p in pool]
        back = {id(r): p for r, p in zip(recs, pool)}
        got = 0
        for r in mp.maxmin(recs, 4 * quota[c] + 4, seed=seed):
            if got >= quota[c]:
                break
            m, rec, row = back[id(r)]
            try:
                dm = bb.depict(m, mp.bridge_info(m))
            except Exception:
                continue
            if mp.clean_drawing(dm):
                show.append((dm, rec, row)); got += 1
    return show


def write_show(show, rows, out, name, xyz):
    if not show:
        return
    draw_grid([s[0] for s in show],
                 [f"{s[2]['id']}  {s[2]['formula']}  stab={s[2].get('stab_score', '')}\n{short(s[1])}" for s in show],
                 os.path.join(out, name + ".png"), per_row=4, sub=(460, 400),
                 highlights=[[b["X"] for b in mp.bridge_info(s[0])] for s in show])
    with open(os.path.join(out, name + ".csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows([s[2] for s in show])
    if xyz:
        os.makedirs(os.path.join(out, "xyz"), exist_ok=True)
        for dm, rec, row in show:
            write_xyz(Chem.MolFromSmiles(row["smiles"]), os.path.join(out, "xyz", row["id"] + ".xyz"),
                         row["smiles"])

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lib", default=os.path.join(sp.HERE, "library.tsv"))
    ap.add_argument("--n", type=int, default=3000, help="要多少个不同的分子")
    ap.add_argument("--steps", default="2-5", help="每个分子拼几步，例如 3 或 2-5")
    ap.add_argument("--cores", help="只用这些核，逗号隔开")
    ap.add_argument("--core-csv", help="从排序结果表（id, smiles 列）再读一批核，例如 orbital_mr_run2k.csv")
    ap.add_argument("--core-gate", action="store_true", help="--core-csv 里只要 orb_gate=True 的")
    ap.add_argument("--core-new", action="store_true", help="--core-csv 里只要 new_core=True 的")
    ap.add_argument("--core-only", action="store_true", help="只用 --core-csv 的核，不用库里原来的核")
    ap.add_argument("--weights", default=DEF_WEIGHTS, help="各算法被挑中的权重，0 = 不用")
    ap.add_argument("--max-per", default=DEF_MAXPER, help="每个分子里各算法最多用几次")
    ap.add_argument("--no-stability", dest="stability", action="store_false",
                    help="不用文献稳定性规则（stability.py）")
    ap.add_argument("--min-stab", type=float, default=None, help="稳定性分数低于这个就扔掉，例如 -1")
    ap.add_argument("--deut", type=float, default=0.2, help="拼完以后做氘代的概率")
    ap.add_argument("--ban-elements", default="", help="不要含这些元素的分子，逗号隔开，例如 S 或 S,Se")
    ap.add_argument("--max-mw", type=float, default=1200)
    ap.add_argument("--max-heavy", type=int, default=90)
    ap.add_argument("--max-aza", type=int, default=2)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="assemble_out")
    ap.add_argument("--showcase", type=int, default=24)
    ap.add_argument("--xyz-showcase", action="store_true")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--draw-library", metavar="PNG")
    a = ap.parse_args(argv)

    lib = sp.load_library(a.lib)
    if a.core_csv:
        extra = [sp.Frag(cid, "core", "-", smi, f"来自 {os.path.basename(a.core_csv)}")
                 for cid, smi, _ in read_core_table(a.core_csv, a.core_gate, new_only=a.core_new)]
        lib["core"] = extra if a.core_only else lib["core"] + extra
        print(f"从 {a.core_csv} 读进 {len(extra)} 个核，现在共 {len(lib['core'])} 个")
    ban_el = {e.strip() for e in a.ban_elements.split(",") if e.strip()}
    if ban_el:
        def _has_ban(smi):
            m0 = Chem.MolFromSmiles(smi.replace("[1*]", "*").replace("[2*]", "*"), sanitize=False)
            return m0 is None or any(at.GetSymbol() in ban_el for at in m0.GetAtoms())
        for role in sp.ROLES:
            before = len(lib[role])
            lib[role] = [f for f in lib[role] if not _has_ban(f.smiles)]
            print(f"禁用元素 {sorted(ban_el)}: [{role}] {before} → {len(lib[role])}")
        sp.SWAP_TO = tuple(t for t in sp.SWAP_TO if t not in ban_el)
    if a.list:
        for role in sp.ROLES:
            print(f"[{role}] {len(lib[role])}")
            for f in lib[role]:
                print(f"  {f.name:14s} {f.smiles:55s} {f.note}")
        return
    if a.draw_library:
        draw_library(lib, a.draw_library); print("wrote", a.draw_library); return

    cores = lib["core"]
    if a.cores:
        want = a.cores.split(",")
        cores = [c for c in cores if c.name in want]
    lo, hi = parse_range(a.steps)
    weights, maxper = kv(a.weights), kv(a.max_per, int)
    fargs = SimpleNamespace(max_mw=a.max_mw, max_heavy=a.max_heavy, max_aza=a.max_aza)
    rng = random.Random(a.seed)
    os.makedirs(a.out, exist_ok=True)

    # 每个核拼一步有多少种做法
    opt_table = {}
    for c in cores:
        opt_table[c.name] = sp.n_options(sp.core_mol(c), lib)
        print(f"{c.name:8s} 一步可选: " + "  ".join(f"{k}={v}" for k, v in opt_table[c.name].items())
              + f"  合计 {sum(opt_table[c.name].values())}")

    t0 = time.time()
    seen, rows, mols = set(), [], []
    stats = Counter()
    attempts = 0
    while len(rows) < a.n and attempts < 30 * a.n:
        attempts += 1
        core = rng.choice(cores)
        m, recipe = build_one(core, lib, rng, rng.randint(lo, hi), weights, maxper)
        if recipe and a.deut > 0 and rng.random() < a.deut:
            rings = sp.deut_rings(m)
            if rings:
                pick = rng.sample(rings, min(len(rings), rng.randint(1, 3)))
                m = sp.do_deut(m, pick)
                recipe.append(f"deut:{len(pick)}ring")
        if not recipe:
            stats["empty"] += 1; continue
        if ban_el and any(at.GetSymbol() in ban_el for at in m.GetAtoms()):
            stats["ban_element"] += 1; continue
        why = mp.passes(m, fargs)
        if why:
            stats["fail_" + why] += 1; continue
        ban, score, flags = st.evaluate(m) if a.stability else (False, 0.0, "")
        if ban:
            for f in flags.split():
                if f.split("*")[0] in BAN_IDS:
                    stats["ban_" + f.split("*")[0]] += 1
            continue
        if a.min_stab is not None and score < a.min_stab:
            stats["low_stab"] += 1; continue
        smi = Chem.MolToSmiles(m)
        if smi in seen:
            stats["dup"] += 1; continue
        seen.add(smi)
        d = describe(m, core, recipe)
        d.update(stab_score=score, stab_flags=flags)
        rows.append(dict(id=f"{core.name}_{len(rows)+1:05d}", **d))
        mols.append((m, recipe))
        if len(rows) % 500 == 0:
            print(f"  {len(rows)} / {a.n}  ({time.time()-t0:.0f} s)")
    stats["attempts"] = attempts
    stats["kept"] = len(rows)
    use = Counter(t.split(":")[0] for _, r in mols for t in r)
    frag_use = Counter(t for _, r in mols for t in r)
    print("stats:", dict(stats))
    print("算法用了多少次:", dict(use))

    with open(os.path.join(a.out, "molecules.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    with open(os.path.join(a.out, "stats.json"), "w") as f:
        json.dump(dict(args=vars(a), one_step_options=opt_table, stats=stats, method_use=use,
                       fragment_use=frag_use, per_core=Counter(r["core"] for r in rows),
                       seconds=round(time.time() - t0, 1)), f, ensure_ascii=False, indent=1)

    # 展示 1：每个核分几个名额，偏好拼了 ≥3 步、带螺环的，按指纹挑最分散、画得清楚的
    # 展示 2（showcase_new）：只挑用到第二版新东西的（新核、新片段、换杂原子、双核、氘代）
    if a.showcase:
        pairs = list(zip(mols, rows))
        show = pick_show([p for p in pairs if p[1]["n_steps"] >= 3], a.showcase, a.seed,
                         key=lambda row: (-row["n_spiro"], -row.get("stab_score", 0)),
                         prefer=lambda row: row["n_spiro"] > 0 and row.get("stab_score", 0) >= 0)
        write_show(show, rows, a.out, "showcase", a.xyz_showcase)
        newp = [p for p in pairs if p[1]["new_parts"] or p[1]["core"] in NEW_CORES]
        show2 = pick_show(newp, a.showcase, a.seed + 1, key=lambda row: (-len(row["new_parts"].split(",")), -row.get("stab_score", 0)),
                          prefer=lambda row: bool(row["new_parts"]) and row.get("stab_score", 0) >= 0, group="new")
        write_show(show2, rows, a.out, "showcase_new", a.xyz_showcase)
    print(f"wrote {len(rows)} → {a.out}  ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
