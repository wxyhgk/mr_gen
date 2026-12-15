#!/usr/bin/env python3
"""
xtb 初筛：对每个母核 SMILES 做
  1) RDKit 生成 3D → GFN2-xTB 基态 S0 优化（--molden 拿轨道）
  2) GFN2-xTB 三重态 T1 优化（--uhf 2），外加两个单点 → 重组能
  3) sTDA-xTB（xtb4stda + stda）在 S0 几何上算单重态/三重态激发
输出每个分子一行 CSV。

需要环境变量（scripts/install_tools.sh 会写好 env.sh）：
  PATH 里有 xtb、xtb4stda、stda；XTB4STDAHOME 指向放 .param_stda1.xtb/.param_stda2.xtb 的目录

用法：
  mr-gen xtb-screen in.csv out.csv --workdir /tmp/xtbrun --nproc 4 [--keep-xyz dir]
in.csv 至少有 id, smiles 两列。
"""
import argparse, csv, math, os, re, shutil, subprocess, sys
from multiprocessing import Pool
import numpy as np
from rdkit import Chem
from rdkit import RDLogger

from ..common import HARTREE as HART, embed_uff, total_energy, xtb_env
RDLogger.DisableLog("rdApp.*")

def run(cmd, cwd, log, timeout=900):
    with open(os.path.join(cwd, log), "w") as f:
        p = subprocess.run(cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, env=xtb_env(), timeout=timeout)
    return p.returncode

def read_xyz(path):
    L = open(path).read().split("\n")
    n = int(L[0]); out = []
    for l in L[2:2 + n]:
        s = l.split(); out.append([float(s[1]), float(s[2]), float(s[3])])
    return np.array(out)

# ---------- molden：每个原子上 HOMO/LUMO 的权重 ----------
NF = {"s": 1, "p": 3, "d": 6, "f": 10}

def molden_weights(path, nel):
    txt = open(path).read().split("\n")
    i = txt.index("[GTO]") + 1
    nfun = []  # 每个原子的基函数个数
    while not txt[i].startswith("[MO]"):
        s = txt[i].split()
        if len(s) == 2 and s[1] == "0" and s[0].isdigit():
            nfun.append(0)
        elif len(s) == 3 and s[0] in NF:
            nfun[-1] += NF[s[0]]
        i += 1
    owner = np.concatenate([[a] * n for a, n in enumerate(nfun)])
    nbf = len(owner)
    mos = []; ene = []; occ = []
    i += 1
    while i < len(txt):
        if txt[i].startswith("Ene="):
            ene.append(float(txt[i].split()[1]))
            occ.append(float(txt[i + 2].split()[1]))
            c = np.zeros(nbf); j = i + 3
            while j < len(txt) and txt[j].strip() and not txt[j].startswith("Sym="):
                k, v = txt[j].split(); c[int(k) - 1] = float(v); j += 1
            mos.append(c); i = j
        else:
            i += 1
    occ = np.array(occ)
    h = int(np.where(occ > 1.0)[0].max()); l = h + 1
    def w(c):
        ww = np.bincount(owner, weights=c ** 2, minlength=len(nfun))
        return ww / ww.sum()
    return w(mos[h]), w(mos[l]), ene[h] * HART, ene[l] * HART

# ---------- sTDA 输出 ----------
def parse_stda(path, n=3):
    L = open(path, errors="ignore").read().split("\n")
    for k, l in enumerate(L):
        if "excitation energies, transition moments and TDA amplitudes" in l:
            out = []
            for m in L[k + 2:k + 2 + n]:
                s = m.split()
                if len(s) < 4: break
                lead = re.findall(r"([-0-9.]+)\(\s*(\d+)->\s*(\d+)\)", m)
                out.append(dict(e=float(s[1]), f=float(s[3]),
                                amp=float(lead[0][0]) if lead else 0.0,
                                trans=f"{lead[0][1]}->{lead[0][2]}" if lead else ""))
            return out
    return []

def skeleton_atoms(mol):
    """含 B 的稠环体系（并环原子 = 共用键的环连成一片）+ 环上杂原子"""
    ri = mol.GetRingInfo()
    rings = [set(r) for r in ri.AtomRings()]
    bidx = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "B"]
    sys_ = set()
    todo = [r for r in rings if any(b in r for b in bidx)]
    seen = []
    while todo:
        r = todo.pop()
        if r in seen: continue
        seen.append(r); sys_ |= r
        for r2 in rings:
            if r2 not in seen and len(r & r2) >= 2:
                todo.append(r2)
    return sorted(sys_)

def plane_rms(X):
    c = X - X.mean(0)
    _, s, vt = np.linalg.svd(c)
    d = c @ vt[2]
    return float(np.sqrt((d ** 2).mean())), vt[2]

def b_pyr(mol, X):
    out = 0.0
    for a in mol.GetAtoms():
        if a.GetSymbol() != "B": continue
        nb = [n.GetIdx() for n in a.GetNeighbors()]
        if len(nb) != 3: continue
        tot = 0
        for i in range(3):
            for j in range(i + 1, 3):
                u = X[nb[i]] - X[a.GetIdx()]; v = X[nb[j]] - X[a.GetIdx()]
                tot += math.degrees(math.acos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))
        out = max(out, 360 - tot)
    return out

def one(args):
    rid, smi, wd, keep, do_t1 = args
    d = os.path.join(wd, rid)
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    res = dict(id=rid, smiles=smi, status="ok")
    try:
        mol = embed_uff(Chem.MolFromSmiles(smi), seed=7)
        Chem.MolToXYZFile(mol, os.path.join(d, "in.xyz"))
        nel = sum(a.GetAtomicNum() for a in mol.GetAtoms())
        # 1) S0
        run(["xtb", "in.xyz", "--opt", "--gfn", "2", "--molden"], d, "s0.out")
        if not os.path.exists(os.path.join(d, "xtbopt.xyz")):
            res["status"] = "s0_fail"; return res
        shutil.move(os.path.join(d, "xtbopt.xyz"), os.path.join(d, "s0.xyz"))
        e_s0 = total_energy(os.path.join(d, "s0.out"))
        # 拓扑检查：优化后键连没变（xtb 会写 xtbtopo.mol；这里用距离判据简单查 B 的三个键）
        X = read_xyz(os.path.join(d, "s0.xyz"))
        for b in mol.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if np.linalg.norm(X[i] - X[j]) > 2.0:
                res["status"] = "bond_broken"; return res
        wH, wL, eH, eL = molden_weights(os.path.join(d, "molden.input"), nel)
        heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
        skel = skeleton_atoms(mol)
        res["HOMO"] = round(eH, 3); res["LUMO"] = round(eL, 3); res["gap"] = round(eL - eH, 3)
        # HOMO/LUMO 原子层面的重叠（Bhattacharyya 系数，0=完全错开，1=完全一样）
        res["olap_HL"] = round(float(np.sqrt(wH * wL).sum()), 3)
        cH = (wH[:, None] * X).sum(0); cL = (wL[:, None] * X).sum(0)
        res["d_HL"] = round(float(np.linalg.norm(cH - cL)), 3)          # 质心距离 Å
        res["core_H"] = round(float(wH[skel].sum()), 3)                  # 落在母核骨架上的比例
        res["core_L"] = round(float(wL[skel].sum()), 3)
        # 硼、给体原子上的分量
        res["wL_B"] = round(float(sum(wL[a.GetIdx()] for a in mol.GetAtoms() if a.GetSymbol() == "B")), 3)
        res["wH_X"] = round(float(sum(wH[a.GetIdx()] for a in mol.GetAtoms()
                                    if a.GetSymbol() in "NOS" and a.GetIdx() in skel)), 3)
        rms, _ = plane_rms(X[skel]); res["plane_rms"] = round(rms, 3)
        res["B_pyr"] = round(b_pyr(mol, X), 2)
        res["n_skel"] = len(skel)
        # 2) T1 优化 + 单点
        if not do_t1:
            pass
        else:
          shutil.copy(os.path.join(d, "s0.xyz"), os.path.join(d, "t_in.xyz"))
          run(["xtb", "t_in.xyz", "--opt", "--gfn", "2", "--uhf", "2"], d, "t1.out")
          if os.path.exists(os.path.join(d, "xtbopt.xyz")):
              shutil.move(os.path.join(d, "xtbopt.xyz"), os.path.join(d, "t1.xyz"))
              e_t1 = total_energy(os.path.join(d, "t1.out"))
              run(["xtb", "s0.xyz", "--sp", "--gfn", "2", "--uhf", "2"], d, "t1_at_s0.out")
              run(["xtb", "t1.xyz", "--sp", "--gfn", "2"], d, "s0_at_t1.out")
              e_t1s0 = total_energy(os.path.join(d, "t1_at_s0.out"))
              e_s0t1 = total_energy(os.path.join(d, "s0_at_t1.out"))
              res["T1_ad"] = round((e_t1 - e_s0) * HART, 3)
              res["lam_T1"] = round((e_t1s0 - e_t1) * HART * 1000, 1)     # meV
              res["lam_S0"] = round((e_s0t1 - e_s0) * HART * 1000, 1)
              res["lam"] = round(res["lam_T1"] + res["lam_S0"], 1)
              X1 = read_xyz(os.path.join(d, "t1.xyz"))
              res["rmsd_T1"] = round(float(np.sqrt(((X1[heavy] - X[heavy]) ** 2).sum(1).mean())), 3)
          else:
              res["status"] = "t1_fail"
        # 3) sTDA-xTB
        run(["xtb4stda", "s0.xyz"], d, "x4s.out")
        run(["stda", "-xtb", "-e", "8"], d, "stda_s.out")
        run(["stda", "-xtb", "-e", "8", "-t"], d, "stda_t.out")
        S = parse_stda(os.path.join(d, "stda_s.out"), 3)
        T = parse_stda(os.path.join(d, "stda_t.out"), 3)
        if S and T:
            res["S1"] = S[0]["e"]; res["f1"] = S[0]["f"]; res["S1_amp"] = S[0]["amp"]
            res["T1"] = T[0]["e"]; res["T2"] = T[1]["e"] if len(T) > 1 else ""
            res["dEST"] = round(S[0]["e"] - T[0]["e"], 3)
            res["dS1T2"] = round(S[0]["e"] - T[1]["e"], 3) if len(T) > 1 else ""
        else:
            res["status"] = "stda_fail"
        if keep:
            os.makedirs(keep, exist_ok=True)
            shutil.copy(os.path.join(d, "s0.xyz"), os.path.join(keep, rid + ".xyz"))
    except Exception as e:
        res["status"] = "error:" + type(e).__name__
    finally:
        shutil.rmtree(d, ignore_errors=True)
    return res

COLS = ["id", "smiles", "status", "HOMO", "LUMO", "gap", "olap_HL", "d_HL", "core_H", "core_L", "wL_B", "wH_X",
        "plane_rms", "B_pyr", "n_skel", "T1_ad", "lam_T1", "lam_S0", "lam", "rmsd_T1",
        "S1", "f1", "S1_amp", "T1", "T2", "dEST", "dS1T2"]

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("inp"); ap.add_argument("out")
    ap.add_argument("--workdir", default="/tmp/xtbrun")
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--keep-xyz", default="")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--no-t1", action="store_true", help="跳过 T1 优化（快一半，用于第一轮）")
    a = ap.parse_args(argv)
    rows = list(csv.DictReader(open(a.inp)))
    if a.limit: rows = rows[:a.limit]
    done = set()
    if os.path.exists(a.out):
        done = {r["id"] for r in csv.DictReader(open(a.out))}
    todo = [(r["id"], r["smiles"], a.workdir, a.keep_xyz, not a.no_t1) for r in rows if r["id"] not in done]
    os.makedirs(a.workdir, exist_ok=True)
    new = not os.path.exists(a.out)
    with open(a.out, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, extrasaction="ignore")
        if new: w.writeheader()
        with Pool(a.nproc) as p:
            for k, r in enumerate(p.imap_unordered(one, todo), 1):
                w.writerow(r); f.flush()
                if k % 50 == 0: print(f"{k}/{len(todo)}", file=sys.stderr, flush=True)

if __name__ == "__main__":
    main()
