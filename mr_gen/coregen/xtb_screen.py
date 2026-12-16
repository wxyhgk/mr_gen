#!/usr/bin/env python3
"""
xtb 初筛：对每个母核 SMILES 做
  1) RDKit 生成 3D → GFN2-xTB 基态 S0 优化（--molden 拿轨道）
  2) GFN2-xTB 三重态 T1 优化（--uhf 2），外加两个单点 → 重组能
  3) sTDA-xTB（xtb4stda + stda）在 S0 几何上算单重态/三重态激发
  4) 可选 --hess：S0 几何上的 GFN2 Hessian → Huang–Rhys 因子 → 发射半峰宽估计（vibronic.py），
     外加硼原子的溶剂可及面积 B_sasa（Å²，只做参考）
  5) 可选 --boh：受体的氢氧根亲和能 OH_aff（kcal/mol，GFN2 + ALPB 水），越大越容易被水/亲核试剂进攻。
     受体是 B；分子里没有 B 时是环上的羰基碳（OH⁻ 加到 C=O 碳上，同样是亲核加成到受体的空 π* 上）。
     ΔE = E(分子–OH⁻ 加合物) − E(分子) − E(OH⁻)，OH_aff = −ΔE；OH⁻ 放在 B 平面上没那么挤的一面。
     它同时包含电子效应（给体推电子给 B）和空间/刚性效应（平面嵌入的 B 要锥化很费劲，均三甲苯基挡路）。
     例：BMes3 18、DABNA-1 20、DOBNA 32、BPh3 38（越小越稳）。
输出每个分子一行 CSV。

需要环境变量（scripts/install_tools.sh 会写好 env.sh）：
  PATH 里有 xtb、xtb4stda、stda；XTB4STDAHOME 指向放 .param_stda1.xtb/.param_stda2.xtb 的目录

用法：
  mr-gen xtb-screen in.csv out.csv --workdir /tmp/xtbrun --nproc 4 [--keep-xyz dir] [--hess]
in.csv 至少有 id, smiles 两列。
"""
import argparse, csv, math, os, re, shutil, subprocess, sys
from multiprocessing import Pool
import numpy as np
from rdkit import Chem
from rdkit import RDLogger

from ..common import HARTREE as HART, acceptor_atoms, embed_uff, total_energy, xtb_env
from . import vibronic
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
    """含受体（B，或没有 B 时的环上羰基碳）的稠环体系（并环原子 = 共用键的环连成一片）+ 环上杂原子"""
    ri = mol.GetRingInfo()
    rings = [set(r) for r in ri.AtomRings()]
    bidx = acceptor_atoms(mol)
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

def orbital_alternation(mol, wH, wL, skel=None):
    """HOMO/LUMO 是不是 MR 型（原子间交替）。Δ_i = wH_i − wL_i（每个原子上的轨道权重差）。
    交替度 A = Σ_骨架内相邻(i,j) −Δ_iΔ_j / Σ |Δ_iΔ_j|（−1..1）：相邻原子 Δ 一正一负（MR 型）→ 接近 +1，
      一整块都是 HOMO 多（成块分开的电荷转移）→ 偏负。
    分离度 S = ½ Σ_i |Δ_i|（0..1）：0 = 两个轨道落在同一批原子上（普通 π–π*），1 = 完全不重叠。"""
    skel = set(skeleton_atoms(mol) if skel is None else skel)
    D = np.asarray(wH) - np.asarray(wL)
    num = den = 0.0
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in skel and j in skel:
            q = D[i] * D[j]; num -= q; den += abs(q)
    return (num / den if den > 0 else 0.0), 0.5 * float(np.abs(D).sum())


def ring_plane_rms(mol, X, skel, size=6):
    """骨架里每个 size 元环各自偏离自己最佳平面的均方根（Å），取最大。
    七元环本身不平，整个骨架的 plane_rms 会被它拉大；但旁边的苯环如果被扭歪，这里会看出来。"""
    sk = set(skel); vals = []
    for r in mol.GetRingInfo().AtomRings():
        if len(r) == size and set(r) <= sk:
            vals.append(plane_rms(X[list(r)])[0])
    return max(vals) if vals else 0.0


def n_hept(mol, skel):
    sk = set(skel)
    return sum(1 for r in mol.GetRingInfo().AtomRings() if len(r) == 7 and set(r) <= sk)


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

# 范德华半径（Bondi），算 SASA 用
VDW = {"H": 1.10, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "Si": 2.10, "P": 1.80,
       "S": 1.80, "Cl": 1.75, "Se": 1.90, "Br": 1.85}

def atom_sasa(X, radii, i, probe=1.4, npts=2000):
    """第 i 个原子的溶剂可及面积（Å²）：在它扩大了探针半径的球面上均匀撒点（斐波那契球），
    数没被其它原子（同样扩大）的球挡住的点占多少。"""
    X = np.asarray(X, float); R = np.asarray(radii, float) + probe
    k = np.arange(npts) + 0.5
    phi = np.arccos(1 - 2 * k / npts); th = math.pi * (1 + 5 ** 0.5) * k
    P = X[i] + R[i] * np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)
    others = [j for j in range(len(X)) if j != i and np.linalg.norm(X[j] - X[i]) < R[i] + R[j]]
    free = np.ones(npts, bool)
    for j in others:
        free &= ((P - X[j]) ** 2).sum(1) > R[j] ** 2
    return float(4 * math.pi * R[i] ** 2 * free.mean())

def b_sasa(mol, X, probe=1.4):
    """硼原子的溶剂可及面积（Å²，探针 1.4 Å，Bondi 半径），多个 B 取最大。"""
    radii = [VDW.get(a.GetSymbol(), 2.0) for a in mol.GetAtoms()]
    vals = [atom_sasa(X, radii, a.GetIdx(), probe) for a in mol.GetAtoms() if a.GetSymbol() == "B"]
    return max(vals) if vals else float("nan")

def vib_block(d, mol, X0, res, T=300.0):
    """S0 几何上：Hessian + S0/T1 两个梯度 → 垂直梯度 Huang–Rhys → 发射半峰宽估计。结果写进 res。"""
    sub = {}
    for name, extra in [("hess", ["--hess"]), ("g0", ["--grad"]), ("g1", ["--grad", "--uhf", "2"])]:
        hd = os.path.join(d, name); os.makedirs(hd, exist_ok=True)
        shutil.copy(os.path.join(d, "s0.xyz"), os.path.join(hd, "s0.xyz"))
        run(["xtb", "s0.xyz", "--gfn", "2"] + extra, hd, name + ".out", timeout=3600)
        sub[name] = hd
    hp = os.path.join(sub["hess"], "hessian")
    if not os.path.exists(hp):
        res["vib_status"] = "hess_fail"; return
    H = vibronic.read_hessian(hp)
    g0 = vibronic.read_gradient(os.path.join(sub["g0"], "gradient"))
    g1 = vibronic.read_gradient(os.path.join(sub["g1"], "gradient"))
    sym = [a.GetSymbol() for a in mol.GetAtoms()]
    nu, S, lam = vibronic.huang_rhys_vg(H, X0, g1, g0, sym)
    sp = vibronic.spectrum_fwhm(nu, S, T=T)
    res["lam_vg"] = round(float(lam.sum()), 1)
    res["lam_low"] = round(sp["lam_low"], 1)
    res["lam_high"] = round(sp["lam_high"], 1)
    res["S_high"] = round(sp["S_high"], 3)
    res["sigma_low"] = round(sp["sigma_low"], 1)
    res["fwhm"] = round(sp["fwhm"], 1)
    res["n_drop"] = int(len(H) - 6 - len(nu))   # 丢掉的软模/小虚频个数
    res["vib_status"] = "ok"

_OH_E = {}

def oh_energy(wd):
    """OH⁻ 在 ALPB 水里的能量（Hartree），每个进程算一次。"""
    if "e" not in _OH_E:
        d = os.path.join(wd, f"_oh_{os.getpid()}"); os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "oh.xyz"), "w").write("2\n\nO 0 0 0\nH 0 0 0.97\n")
        run(["xtb", "oh.xyz", "--opt", "--gfn", "2", "--alpb", "water", "--chrg", "-1"], d, "oh.out")
        _OH_E["e"] = total_energy(os.path.join(d, "oh.out"))
        shutil.rmtree(d, ignore_errors=True)
    return _OH_E["e"]

def _wxyz(path, sym, X):
    open(path, "w").write(f"{len(sym)}\n\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, X)))

def oh_affinity(d, mol, X0, wd):
    """受体的氢氧根亲和能（kcal/mol，正值越大越容易被进攻）。见文件头第 5 条。
    受体 = B；没有 B 时是环上的羰基碳（OH⁻ 加到 C=O 的碳上成四面体醇盐，同一种亲核加成）。"""
    sym = [a.GetSymbol() for a in mol.GetAtoms()]
    bs = acceptor_atoms(mol)
    od = os.path.join(d, "boh"); os.makedirs(od, exist_ok=True)
    _wxyz(os.path.join(od, "m.xyz"), sym, X0)
    run(["xtb", "m.xyz", "--opt", "--gfn", "2", "--alpb", "water"], od, "m.out")
    e0 = total_energy(os.path.join(od, "m.out"))
    Xw = read_xyz(os.path.join(od, "xtbopt.xyz"))
    best = None
    for b in bs:
        nb = [n.GetIdx() for n in mol.GetAtomWithIdx(b).GetNeighbors()]
        if len(nb) != 3:
            continue
        nrm = np.cross(Xw[nb[1]] - Xw[nb[0]], Xw[nb[2]] - Xw[nb[0]]); nrm /= np.linalg.norm(nrm)
        def crowd(sgn):
            P = Xw[b] + sgn * 2.5 * nrm
            return int((np.linalg.norm(Xw - P, axis=1) < 3.0).sum())
        for sgn in sorted((1, -1), key=crowd)[:1]:
            fd = os.path.join(od, f"b{b}_{'p' if sgn > 0 else 'm'}"); os.makedirs(fd, exist_ok=True)
            O = Xw[b] + sgn * 1.55 * nrm; H = O + sgn * 0.97 * nrm
            _wxyz(os.path.join(fd, "a.xyz"), sym + ["O", "H"], np.vstack([Xw, O, H]))
            run(["xtb", "a.xyz", "--opt", "--gfn", "2", "--alpb", "water", "--chrg", "-1"], fd, "a.out")
            try:
                e = total_energy(os.path.join(fd, "a.out"))
                Y = read_xyz(os.path.join(fd, "xtbopt.xyz"))
            except Exception:
                continue
            if np.linalg.norm(Y[b] - Y[len(sym)]) > 2.0:      # OH⁻ 没留在 B 上：这一面算不上亲和
                continue
            aff = -(e - e0 - oh_energy(wd)) * 627.509
            best = aff if best is None else max(best, aff)
    return best

def one(args):
    rid, smi, wd, keep, do_t1 = args[:5]
    do_hess = len(args) > 5 and args[5]
    do_boh = len(args) > 6 and args[6]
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
        acc = acceptor_atoms(mol)
        acc_o = [n.GetIdx() for i in acc for n in mol.GetAtomWithIdx(i).GetNeighbors()
                 if n.GetSymbol() == "O" and not n.IsInRing()]
        res["wL_A"] = round(float(sum(wL[i] for i in acc + acc_o)), 3)      # LUMO 在受体（B 或 C=O）上的分量
        res["wH_X"] = round(float(sum(wH[a.GetIdx()] for a in mol.GetAtoms()
                                    if a.GetSymbol() in "NOS" and a.GetIdx() in skel)), 3)
        rms, _ = plane_rms(X[skel]); res["plane_rms"] = round(rms, 3)
        res["plane_rms_hex"] = round(ring_plane_rms(mol, X, skel), 3)
        res["n_hept"] = n_hept(mol, skel)
        A, S = orbital_alternation(mol, wH, wL, skel)
        res["A_alt"] = round(A, 3); res["S_sep"] = round(S, 3)
        res["B_pyr"] = round(b_pyr(mol, X), 2)
        res["n_skel"] = len(skel)
        res["B_sasa"] = round(b_sasa(mol, X), 2)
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
              if do_hess:
                  try:
                      vib_block(d, mol, X, res)
                  except Exception as e:
                      res["vib_status"] = "error:" + type(e).__name__
          else:
              res["status"] = "t1_fail"
        if do_boh:
            try:
                aff = oh_affinity(d, mol, X, wd)
                res["OH_aff"] = round(aff, 1) if aff is not None else 0.0
            except Exception as e:
                res["OH_aff"] = ""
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
        "S1", "f1", "S1_amp", "T1", "T2", "dEST", "dS1T2",
        "B_sasa", "vib_status", "lam_vg", "lam_low", "lam_high", "S_high", "sigma_low", "fwhm", "n_drop", "OH_aff",
        "wL_A", "plane_rms_hex", "n_hept", "A_alt", "S_sep"]

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("inp"); ap.add_argument("out")
    ap.add_argument("--workdir", default="/tmp/xtbrun")
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--keep-xyz", default="")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--no-t1", action="store_true", help="跳过 T1 优化（快一半，用于第一轮）")
    ap.add_argument("--hess", action="store_true", help="另算 S0 的 Hessian 和 S0/T1 梯度，估发射半峰宽（慢一些）")
    ap.add_argument("--boh", action="store_true", help="另算硼的氢氧根亲和能 OH_aff（稳定性代理）")
    a = ap.parse_args(argv)
    rows = list(csv.DictReader(open(a.inp)))
    if a.limit: rows = rows[:a.limit]
    done = set()
    if os.path.exists(a.out):
        done = {r["id"] for r in csv.DictReader(open(a.out))}
    todo = [(r["id"], r["smiles"], a.workdir, a.keep_xyz, not a.no_t1, a.hess, a.boh) for r in rows if r["id"] not in done]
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
