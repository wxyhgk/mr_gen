"""网页一键生成用：把 GitHub Actions 表单里填的参数翻译成 mr-gen 命令并运行。

参数从环境变量读（workflow 里把表单的值放进环境变量），这样表单里写什么都不会被当成 shell 命令执行。

  GEN        assemble / pipeline / bridge
  N          分子数（assemble 用）
  CORES      母核：assemble 是库里的核名，逗号隔开；pipeline/bridge 可以填核名或 SMILES
  BAN        不要的元素，例如 S,Se（assemble 用；pipeline/bridge 跑完再过滤）
  STEPS      pipeline 的 --steps（空 = 默认流程）
  BRIDGES    bridge 用哪些桥，逗号隔开（空 = 默认）
  SEED       随机种子
  EXTRA      其他参数，原样加在命令后面（按 shell 规则切词，但不经过 shell）

用法: python scripts/web/run_job.py OUTDIR
"""
import csv
import os
import shlex
import sys

from rdkit import Chem

from mr_gen.cli import main as mr_gen_main
from mr_gen.fraglib import splice


def env(name, default=""):
    return (os.environ.get(name) or default).strip()


def core_smiles():
    """library.tsv 里 role=core 的 名字 → SMILES。"""
    return {f.name: f.smiles for f in splice.load_library()["core"]}


def resolve_scaffolds(text):
    """'azaCzBN, CzBN' 或 SMILES → [(名字, SMILES)]。"""
    cores = core_smiles()
    out = []
    for i, tok in enumerate([t.strip() for t in text.replace("\n", ",").split(",") if t.strip()]):
        if tok in cores:
            out.append((tok, cores[tok]))
        elif Chem.MolFromSmiles(tok) is not None:
            out.append((f"input{i + 1}", tok))
        else:
            sys.exit(f"看不懂这个母核：{tok}（填库里的核名，例如 {', '.join(cores)}，或者一个 SMILES）")
    return out


def ban_filter(path, elements):
    """pipeline/bridge 没有 --ban-elements，跑完在 CSV 里删掉含这些元素的分子。"""
    ban = {e.strip() for e in elements.split(",") if e.strip()}
    if not ban or not os.path.exists(path):
        return
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
        fields = rows[0].keys() if rows else []
    keep = []
    for r in rows:
        m = Chem.MolFromSmiles(r["smiles"])
        if m is not None and not ({a.GetSymbol() for a in m.GetAtoms()} & ban):
            keep.append(r)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(fields))
        w.writeheader()
        w.writerows(keep)
    print(f"去掉含 {','.join(sorted(ban))} 的分子：{len(rows)} → {len(keep)}")


def build_argv(out):
    gen = env("GEN", "assemble")
    seed = env("SEED", "1")
    argv = [gen, "--out", out]
    if gen == "assemble":
        n = int(float(env("N", "500")))
        if not 1 <= n <= 50000:
            sys.exit(f"分子数 {n} 不行：填 1 到 50000（再多就分几次跑，换随机种子）")
        argv += ["--n", str(n), "--seed", str(int(float(seed)))]
        if env("CORES"):
            argv += ["--cores", env("CORES").replace(" ", "")]
        if env("BAN"):
            argv += ["--ban-elements", env("BAN").replace(" ", "")]
    elif gen == "pipeline":
        argv += ["--seed", str(int(float(seed)))]
        for name, smi in (resolve_scaffolds(env("CORES")) if env("CORES") else []):
            argv += ["--smiles", smi, "--name", name]
        if env("STEPS"):
            argv += ["--steps", env("STEPS")]
    elif gen == "bridge":
        scaffolds = resolve_scaffolds(env("CORES") or "azaCzBN")
        for name, smi in scaffolds:
            argv += ["--smiles", smi, "--name", name]
        if env("BRIDGES"):
            argv += ["--bridges", env("BRIDGES").replace(" ", "")]
    else:
        sys.exit(f"不认识的生成器：{gen}（assemble / pipeline / bridge）")
    argv += shlex.split(env("EXTRA"))
    return gen, argv


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "job_out"
    gen, argv = build_argv(out)
    print("运行: mr-gen " + " ".join(shlex.quote(a) for a in argv), flush=True)
    rc = mr_gen_main(argv)
    if rc:
        sys.exit(rc)
    if gen in ("pipeline", "bridge"):
        ban_filter(os.path.join(out, "products.csv"), env("BAN"))
    with open(os.path.join(out, "command.txt"), "w") as f:
        f.write("mr-gen " + " ".join(shlex.quote(a) for a in argv) + "\n")


if __name__ == "__main__":
    main()
