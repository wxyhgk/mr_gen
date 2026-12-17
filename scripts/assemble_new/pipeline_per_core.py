#!/usr/bin/env python3
"""
pipeline_per_core.py — 每个母核单独跑一遍 mr-gen pipeline，再合到一起

为什么分开跑：pipeline 的 keep= 是对整批分子一起挑的，34 个种子放一起跑，
种子之间分到的数目会差很多；每个种子单独跑，每个母核出的个数就差不多。
每个种子一个子目录（<out>/per_core/<id>/），合并结果写 <out>/products.csv，
并用 fraglib 的文献稳定性规则（stability.py）给每个分子打分（只记下来，不删）。

用法
  python scripts/assemble_new/pipeline_per_core.py --cores cores_in.csv --gate --new --out pipeline -j 3
"""
import argparse, csv, os, sys, time
from concurrent.futures import ProcessPoolExecutor

from rdkit import Chem

from mr_gen.common import read_core_table
from mr_gen.fraglib import stability as st
from mr_gen.pipeline import mr_pipeline as mp

STEPS = "aza:n=0-1; fuse:n=0-1,keep=60; bridge:n=0-2,keep=200; subst:n=0-2,per_mol=6,keep=300"


def one(job):
    cid, path, steps, out, seed = job
    d = os.path.join(out, "per_core", cid)
    log = os.path.join(d, "run.log")
    os.makedirs(d, exist_ok=True)
    t = time.time()
    with open(log, "w") as f:
        old = sys.stdout
        sys.stdout = f
        try:
            mp.main(["--seed-csv", path, "--seed-ids", cid, "--steps", steps, "--out", d,
                     "--showcase", "0", "--seed", str(seed)])
        finally:
            sys.stdout = old
    return cid, round(time.time() - t, 1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cores", required=True)
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--new", action="store_true")
    ap.add_argument("--steps", default=STEPS)
    ap.add_argument("--out", default="pipeline")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("-j", type=int, default=2)
    a = ap.parse_args(argv)
    cores = read_core_table(a.cores, a.gate, new_only=a.new)
    jobs = [(cid, a.cores, a.steps, a.out, a.seed) for cid, _, _ in cores]
    t0 = time.time()
    with ProcessPoolExecutor(a.j) as ex:
        for cid, sec in ex.map(one, jobs):
            print(f"{cid}: {sec} s", flush=True)
    rows, seen = [], set()
    for cid, _, _ in cores:
        for r in csv.DictReader(open(os.path.join(a.out, "per_core", cid, "products.csv"))):
            if r["smiles"] in seen:
                continue
            seen.add(r["smiles"])
            ban, score, flags = st.evaluate(Chem.MolFromSmiles(r["smiles"]))
            r.update(core=cid, stab_ban=ban, stab_score=score, stab_flags=flags)
            rows.append(r)
    with open(os.path.join(a.out, "products.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    print(f"wrote {len(rows)} → {a.out}/products.csv  ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
