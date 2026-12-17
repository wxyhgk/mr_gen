#!/usr/bin/env python3
"""
summarize.py — 新母核拼接结果的统计和代表分子图

输入：母核表（score3 排序表，带 id/smiles/fwhm/dEST/orb_gate/new_core）、
      pipeline_per_core.py 的 products.csv、assemble 各分片的 molecules.csv + stats.json
输出（都在 --out 下）：
  per_core.csv     每个母核：两种拼法各出多少、过稳定性规则多少、带螺多少、是否含 S
  summary.txt      总数（全部 / 不含 S 的母核 / 成品里不含 S 的分子）
  all_products.csv 两种拼法合并（source 列标 pipeline / fraglib），去重
  reps.csv         画进图里的代表分子
  rep_top8.png     排名前 8 的新母核：每行 母核 + 两个拼好的分子（图注英文，[S] = 母核含 S）
  rep_noS.png      不含 S 的新母核，同上（只挑成品里也不含 S、Se 的）
  rep_rest.png     其余母核各一个拼好的分子
画图用 mr_mcs 的 align_grid（每个分子按自己的母核对齐，B 朝上，螺环斜着画），
候选里挑 mr_mcs score 版面分最低的。需要 mr_mcs 在 PYTHONPATH 里。

用法
  PYTHONPATH=../mr_mcs python scripts/assemble_new/summarize.py --cores cores_in.csv \
      --pipeline pipeline/products.csv --fraglib fraglib/shard*/ --out .
"""
import argparse, csv, glob, json, os, random
from collections import Counter, defaultdict

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

from mr_gen.common import read_core_table
from mr_gen.fraglib import stability as st



def has_el(smi, el):
    m = Chem.MolFromSmiles(smi)
    return any(a.GetSymbol() == el for a in m.GetAtoms())


def load(a):
    cores = read_core_table(a.cores, gate_only=True, new_only=True)
    rows = []
    for r in csv.DictReader(open(a.pipeline)):
        rows.append(dict(id="P_" + r["id"], core=r["core"], source="pipeline", smiles=r["smiles"],
                         recipe=r["rules"], n_spiro=int(r["n_spiro"]), mw=float(r["mw"]),
                         heavy=int(r["heavy_atoms"]), formula=r["formula"],
                         stab_ban=r["stab_ban"] == "True", stab_score=float(r["stab_score"]),
                         stab_flags=r["stab_flags"]))
    frag_stats = Counter()
    for d in a.fraglib:
        js = json.load(open(os.path.join(d, "stats.json")))
        frag_stats.update(js["stats"])
        for r in csv.DictReader(open(os.path.join(d, "molecules.csv"))):
            rows.append(dict(id="F_" + r["id"], core=r["core"], source="fraglib", smiles=r["smiles"],
                             recipe=r["recipe"], n_spiro=int(r["n_spiro"]), mw=float(r["mw"]),
                             heavy=int(r["heavy_atoms"]), formula=r["formula"], stab_ban=False,
                             stab_score=float(r["stab_score"]), stab_flags=r["stab_flags"]))
    seen, uniq = set(), []
    for r in rows:
        if r["smiles"] in seen:
            continue
        seen.add(r["smiles"])
        r["has_S"] = has_el(r["smiles"], "S")
        uniq.append(r)
    return cores, uniq, frag_stats


def pick(rows, rng, n):
    """偏好：不扣分、带螺、拼了好几步、不太大。返回候选（多给一些，画的时候挑版面好的）。"""
    ok = [r for r in rows if not r["stab_ban"] and r["stab_score"] >= 0 and r["heavy"] <= 75]
    ok = ok or [r for r in rows if not r["stab_ban"]]
    rng.shuffle(ok)
    ok.sort(key=lambda r: (-(r["n_spiro"] > 0), -min(r["recipe"].count(">"), 3)))
    return ok[:n]


POOL = None
TIMEOUT = 8


def _align1(job):
    (name, smi), ref = job
    from mr_mcs.align_mr import align_grid
    Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)
    from mr_mcs.score_layout import score_mols
    try:
        r = align_grid([(name, smi)], out=None, ref=ref, timeout=TIMEOUT, verbose=False)[0]
        r["score"] = score_mols([r], ref)[name][0]       # 版面分也在子进程里算（里面又要找一次 MCS）
        return r
    except Exception as e:
        print(f"  画不了 {name}: {e!r}", flush=True)
        return None


def draw(groups, path, ncols):
    """groups: [(母核 id, 母核 smiles, 图注, [候选行...] 或 [], 要几个)]"""
    from mr_mcs.align_mr import draw_grid
    mols, legs, hls, picked = [], [], [], []
    for cid, csmi, clab, cands, k in groups:
        items = [(cid, csmi)] + [(r["id"], r["smiles"]) for r in cands]
        # 一个一个对齐（4 个进程并行）：哪个出错或超时就跳过哪个，不连累整组
        res = [x for x in POOL.map(_align1, [(it, csmi) for it in items]) if x]
        if not res or res[0]["name"] != cid:
            continue
        sc = {x["name"]: (x["score"],) for x in res}
        core_res, prod = res[0], res[1:]
        by = {r["id"]: r for r in cands}
        prod.sort(key=lambda x: sc[x["name"]][0])
        chosen = []
        for x in prod:          # 两个代表尽量一个来自 pipeline、一个来自 fraglib
            if len(chosen) >= k:
                break
            if k >= 2 and chosen and by[chosen[0]["name"]]["source"] == by[x["name"]]["source"] \
                    and any(by[y["name"]]["source"] != by[chosen[0]["name"]]["source"] for y in prod):
                continue
            chosen.append(x)
        for x in prod:
            if len(chosen) >= k:
                break
            if x not in chosen:
                chosen.append(x)
        if clab:
            mols.append(core_res["mol"]); legs.append(clab); hls.append([])
        for x in chosen:
            r = by[x["name"]]
            mols.append(x["mol"]); hls.append([mi for _, mi in x["mapping"]])
            lab = "pipeline" if r["source"] == "pipeline" else "fraglib"
            legs.append(f"{r['id'][2:]} ({lab}) {r['formula']}" + (" spiro" if r["n_spiro"] else ""))
            picked.append(dict(r, layout_score=round(sc[x["name"]][0], 2)))
    draw_grid(mols, legs, hls, path, ncols=ncols, size=420)   # 图注用英文：RDKit 读不了 .ttc 中文字体
    return picked


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cores", required=True)
    ap.add_argument("--pipeline", required=True)
    ap.add_argument("--fraglib", nargs="+", required=True)
    ap.add_argument("--out", default=".")
    ap.add_argument("--top", type=int, default=8)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--no-draw", action="store_true")
    ap.add_argument("-j", type=int, default=4, help="对齐画图用几个进程")
    a = ap.parse_args(argv)
    cores, rows, fst = load(a)
    rng = random.Random(a.seed)
    by = defaultdict(list)
    for r in rows:
        by[r["core"]].append(r)

    per = []
    for cid, smi, meta in cores:
        rr = by[cid]
        d = dict(rank=meta["rank"], core=cid, core_has_S=has_el(smi, "S"), fwhm=meta["fwhm"], dEST=meta["dEST"],
                 smiles=smi)
        for src in ("pipeline", "fraglib"):
            x = [r for r in rr if r["source"] == src]
            d[f"{src}_n"] = len(x)
            d[f"{src}_stable"] = sum(not r["stab_ban"] for r in x)
            d[f"{src}_no_penalty"] = sum(not r["stab_ban"] and r["stab_score"] >= 0 for r in x)
            d[f"{src}_spiro"] = sum(r["n_spiro"] > 0 for r in x)
            d[f"{src}_noS_mol"] = sum(not r["has_S"] for r in x)
        d["total"] = len(rr)
        per.append(d)
    with open(os.path.join(a.out, "per_core.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per[0])); w.writeheader(); w.writerows(per)
    with open(os.path.join(a.out, "all_products.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    def tot(sel, key):
        return sum(d[key] for d in per if sel(d))
    lines = []
    for lab, sel in (("全部 34 个新母核", lambda d: True), ("不含 S 的母核", lambda d: not d["core_has_S"]),
                     ("含 S 的母核", lambda d: d["core_has_S"])):
        nc = sum(1 for d in per if sel(d))
        lines.append(f"{lab}（{nc} 个）:")
        for src, name in (("pipeline", "串联 aza→fuse→bridge→subst"), ("fraglib", "片段库随机拼")):
            lines.append(f"  {name}: {tot(sel, src+'_n')} 个；过稳定性禁用规则 {tot(sel, src+'_stable')}；"
                         f"一分不扣 {tot(sel, src+'_no_penalty')}；带螺 {tot(sel, src+'_spiro')}；"
                         f"成品不含 S {tot(sel, src+'_noS_mol')}")
        lines.append(f"  合计 {tot(sel, 'total')} 个（两种拼法去重后）")
    bans = {k: v for k, v in fst.items() if k.startswith("ban_")}
    lines.append(f"片段库被稳定性规则当场扔掉的（不在上面的数里）: {sum(bans.values())} 个 {bans}")
    lines.append(f"片段库其他过滤: " + str({k: v for k, v in fst.items() if not k.startswith('ban_')}))
    sw = [r for r in rows if r["source"] == "fraglib" and "swap:" in r["recipe"]]
    lines.append(f"片段库里用了 swap（换掉母核上的给体原子 O/S/Se/NPh，母核就不再是算过门槛的那个）: {len(sw)} 个")
    pf = Counter(f.split("*")[0] for r in rows if r["source"] == "pipeline" for f in r["stab_flags"].split())
    lines.append(f"串联产物稳定性标记: {dict(pf)}")
    ff = Counter(f.split("*")[0] for r in rows if r["source"] == "fraglib" for f in r["stab_flags"].split())
    lines.append(f"片段库产物稳定性标记: {dict(ff)}")
    open(os.path.join(a.out, "summary.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    if a.no_draw:
        return
    global POOL
    from multiprocessing import Pool
    Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)
    POOL = Pool(a.j)

    smi = {cid: s for cid, s, _ in cores}
    meta = {cid: m for cid, _, m in cores}
    order = [cid for cid, _, _ in cores]

    def lab(cid):
        m = meta[cid]
        return f"core {cid}  #{m['rank']}  fwhm {float(m['fwhm']):.0f} meV" + ("  [S]" if has_el(smi[cid], "S") else "")

    def cands(cid, n=4, noS=False):
        pool = [r for r in by[cid] if not noS or not (r["has_S"] or "Se" in r["formula"])]
        p = pick([r for r in pool if r["source"] == "pipeline"], rng, n // 2)
        q = pick([r for r in pool if r["source"] == "fraglib"], rng, n // 2)
        return p + q

    reps = []
    print("画图（每个分子按自己的母核对齐）……", flush=True)
    top = order[:a.top]
    reps += draw([(c, smi[c], lab(c), cands(c), 2) for c in top], os.path.join(a.out, "rep_top8.png"), 3)
    noS = [c for c in order if not has_el(smi[c], "S")]
    reps += draw([(c, smi[c], lab(c), cands(c, noS=True), 2) for c in noS], os.path.join(a.out, "rep_noS.png"), 3)
    rest = [c for c in order if c not in top and c not in noS]
    reps += draw([(c, smi[c], None, cands(c, 2), 1) for c in rest], os.path.join(a.out, "rep_rest.png"), 4)
    with open(os.path.join(a.out, "reps.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(reps[0])); w.writeheader(); w.writerows(reps)
    print("wrote reps:", len(reps))


if __name__ == "__main__":
    main()
