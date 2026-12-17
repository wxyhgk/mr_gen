"""
common.py — 几个子模块都要用的小工具，原来在各个脚本里各写了一份，现在只留这一份。

  parse_range      "2-5" → (2, 5)，"3" → (3, 3)
  strip_h          改了连接以后，让 RDKit 重新算这个原子上的隐式 H
  sanitized        RWMol → 检查过的 Mol
  embed3d          ETKDG 3D + MMFF（没参数就 UFF），插桥、写 xyz 用
  embed_uff        ETKDG 3D + UFF，xtb 计算的初始结构用
  write_xyz        写 xyz 文件
  rot2d, seg_cross 二维排版用的旋转和线段相交判断
  maxmin_indices   Morgan 指纹 + MaxMin，挑最分散的 n 个
  draw_grid        网格图
  HARTREE, xtb_env, total_energy   跑 xtb 用
  read_core_table  从排序结果表（id, smiles, 可选 orb_gate）读母核，给组装和串联当核/种子
"""
import math
import os

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Draw, rdFingerprintGenerator
from rdkit.SimDivFilters import rdSimDivPickers

HARTREE = 27.211386  # eV


# ---------------------------------------------------------------------------
# 参数
# ---------------------------------------------------------------------------
def parse_range(s):
    if "-" in s:
        a, b = s.split("-")
        return int(a), int(b)
    return int(s), int(s)


# ---------------------------------------------------------------------------
# 分子编辑
# ---------------------------------------------------------------------------
def strip_h(at):
    """清掉显式 H 记号，让 RDKit 按新的连接重新算隐式 H。"""
    at.SetNumExplicitHs(0)
    at.SetNoImplicit(False)


def sanitized(rw):
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return m


# ---------------------------------------------------------------------------
# 3D 结构
# ---------------------------------------------------------------------------
def embed3d(mol, seed=7):
    """加 H → ETKDGv3 → MMFF（缺参数就 UFF）。失败返回 None。"""
    mh = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3(); ps.randomSeed = seed
    if AllChem.EmbedMolecule(mh, ps) != 0:
        ps.useRandomCoords = True
        if AllChem.EmbedMolecule(mh, ps) != 0:
            return None
    if AllChem.MMFFHasAllMoleculeParams(mh):
        AllChem.MMFFOptimizeMolecule(mh, maxIters=5000)
    else:
        AllChem.UFFOptimizeMolecule(mh, maxIters=5000)
    return mh


def embed_uff(mol, seed, max_iters=3000):
    """加 H → ETKDG（失败就随机初始坐标再来一次）→ UFF。xtb 计算的起点。"""
    mh = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mh, randomSeed=seed) != 0:
        AllChem.EmbedMolecule(mh, randomSeed=seed, useRandomCoords=True)
    AllChem.UFFOptimizeMolecule(mh, maxIters=max_iters)
    return mh


def write_xyz(mol, path, comment=""):
    mh = embed3d(mol)
    if mh is None:
        return False
    P = mh.GetConformer().GetPositions()
    with open(path, "w") as f:
        f.write(f"{mh.GetNumAtoms()}\n{comment}\n")
        for a, p in zip(mh.GetAtoms(), P):
            f.write(f"{a.GetSymbol():2s} {p[0]:12.6f} {p[1]:12.6f} {p[2]:12.6f}\n")
    return True


# ---------------------------------------------------------------------------
# 二维几何
# ---------------------------------------------------------------------------
def rot2d(p, c, th):
    """点集 p 绕 c 转 th 弧度。"""
    c_, s_ = math.cos(th), math.sin(th)
    q = p - c
    return np.stack([q[:, 0] * c_ - q[:, 1] * s_, q[:, 0] * s_ + q[:, 1] * c_], 1) + c


def seg_cross(p1, p2, p3, p4):
    """线段 p1p2 和 p3p4 是否真正相交（端点相碰不算）。"""
    def cr(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    d1, d2, d3, d4 = cr(p3, p4, p1), cr(p3, p4, p2), cr(p1, p2, p3), cr(p1, p2, p4)
    return (d1 * d2 < -1e-9) and (d3 * d4 < -1e-9)


# ---------------------------------------------------------------------------
# 挑分散的分子、画图
# ---------------------------------------------------------------------------
_fpg = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def morgan_fp(m):
    return _fpg.GetFingerprint(m)


def maxmin_indices(mols, n, seed=42):
    """按 Morgan 指纹（半径 2，2048 位）用 MaxMin 挑最分散的 n 个，返回下标。"""
    fps = [_fpg.GetFingerprint(m) for m in mols]
    picker = rdSimDivPickers.MaxMinPicker()
    return list(picker.LazyBitVectorPick(fps, len(fps), n, seed=seed))


def draw_grid(ms, legends, path, per_row=4, sub=(380, 320), highlights=None):
    img = Draw.MolsToGridImage(ms, molsPerRow=per_row, subImgSize=sub, legends=legends,
                               highlightAtomLists=highlights, useSVG=False)
    img.save(path)


# ---------------------------------------------------------------------------
# xtb
# ---------------------------------------------------------------------------
def xtb_env():
    """单线程跑 xtb（并行靠多进程）。"""
    return dict(os.environ, OMP_NUM_THREADS="1", OMP_STACKSIZE="1G", MKL_NUM_THREADS="1")


def total_energy(path):
    """xtb 输出里最后一个 TOTAL ENERGY（Hartree）；没有就 None。"""
    e = None
    for line in open(path, errors="ignore"):
        if "TOTAL ENERGY" in line:
            e = float(line.split()[3])
    return e


def acceptor_atoms(mol):
    """受体原子下标：有 B 就是全部 B；没有 B 时是环里的羰基碳（环上的 C，以双键连一个环外 O）。
    B 和羰基同时出现时只算 B（生成器不混用两种受体）。"""
    bs = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "B"]
    if bs:
        return bs
    out = []
    for a in mol.GetAtoms():
        if a.GetSymbol() != "C" or not a.IsInRing():
            continue
        for b in a.GetBonds():
            o = b.GetOtherAtom(a)
            if o.GetSymbol() == "O" and b.GetBondType() == Chem.BondType.DOUBLE and not o.IsInRing():
                out.append(a.GetIdx()); break
    return out


# ---------------------------------------------------------------------------
# 从排序结果读母核（给 assemble 当核、给 pipeline 当种子）
# ---------------------------------------------------------------------------
def read_core_table(path, gate_only=False, ids=None, new_only=False):
    """读 CSV/TSV（要有 id、smiles 两列），返回 [(id, smiles, row)]，保持文件里的顺序。
    gate_only  只要 orb_gate 为 True 的（score3 门槛）
    new_only   只要 new_core 为 True 的（以前没见过的母核）
    ids        逗号隔开的 id，只要这些"""
    import csv
    want = {x.strip() for x in ids.split(",")} if ids else None
    with open(path, newline="", encoding="utf-8") as f:
        dialect = "excel-tab" if path.endswith((".tsv", ".txt")) else "excel"
        out = []
        for r in csv.DictReader(f, dialect=dialect):
            if gate_only and str(r.get("orb_gate", "")).strip() != "True":
                continue
            if new_only and str(r.get("new_core", "")).strip() != "True":
                continue
            if want is not None and r["id"] not in want:
                continue
            if Chem.MolFromSmiles(r["smiles"]) is None:
                raise ValueError(f"{r['id']}: bad SMILES")
            out.append((r["id"], r["smiles"], r))
    return out
