"""把几个并行跑出来的 molecules.csv 合并、按 SMILES 去重、重新编号。
用法: python3 scripts/fraglib/merge_runs.py OUT_DIR N shard1 shard2 ...
（并行跑几份 mr-gen assemble，每份换一个 --seed，再用这个合并）
"""
import csv, json, os, sys
from collections import Counter

out, n, shards = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
os.makedirs(out, exist_ok=True)
seen, rows, stats, secs = set(), [], Counter(), []
dup = 0
for s in shards:
    with open(os.path.join(s, "molecules.csv")) as f:
        for r in csv.DictReader(f):
            if r["smiles"] in seen:
                dup += 1; continue
            seen.add(r["smiles"]); rows.append(r)
    js = json.load(open(os.path.join(s, "stats.json")))
    stats.update(js["stats"]); secs.append(js["seconds"])
rows = rows[:n]
cnt = Counter()
for r in rows:
    cnt[r["core"]] += 1
    r["id"] = f"{r['core']}_{cnt[r['core']]:05d}"
with open(os.path.join(out, "molecules.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
sc = [float(r["stab_score"]) for r in rows]
summary = dict(
    kept=len(rows), cross_shard_dup=dup, shard_seconds=secs, shard_stats=dict(stats),
    per_core=dict(cnt),
    spiro=sum(int(r["n_spiro"]) > 0 for r in rows),
    deuterated=sum(int(r["n_D"]) > 0 for r in rows),
    two_boron=sum(int(r["n_B"]) >= 2 for r in rows),
    stab_ge0=sum(x >= 0 for x in sc), stab_gt0=sum(x > 0 for x in sc),
    stab_le_m2=sum(x <= -2 for x in sc), stab_mean=round(sum(sc) / len(sc), 2),
)
json.dump(summary, open(os.path.join(out, "stats.json"), "w"), ensure_ascii=False, indent=1)
print(json.dumps(summary, ensure_ascii=False, indent=1))
