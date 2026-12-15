#!/usr/bin/env python3
"""
稳定性粗估：环外 N–C / O–C / S–C / B–C 单键（比如 N-苯基的 N–C）的键解离能，GFN2-xTB。
依据：
  - Wang…Zhang, Duan, Sci. Adv. 2023, eadh1434：MR 发光体里最弱的是 C–N 键，且阴离子态最弱
    （t-DABNA 中性 3.88 eV，阴离子 1.72 eV）。
  - Meng…Qiao, Nat. Commun. 2023：BDE − E(T1) 与器件寿命相关（D–A 型 TADF）。
算法（每根环外杂原子键）：
  中性  BDE0 = E(A·) + E(B·) − E(AB)                 两个碎片都是双重态自由基，各自优化
  阴离子 BDE− = min[E(A⁻)+E(B·), E(A·)+E(B⁻)] − E(AB⁻)
  余量  margin = BDE0 − T1_ad（T1_ad 来自 xtb_screen.py）
没有环外杂原子键（N 都锁进咔唑环）的分子记为 locked。
用法：mr-gen bde top.csv bde.csv --nproc 4
"""
import argparse, csv, os, shutil, subprocess
from multiprocessing import Pool
from rdkit import Chem
from rdkit import RDLogger

from ..common import HARTREE as HART, embed_uff, total_energy, xtb_env
RDLogger.DisableLog("rdApp.*")

def xtb_opt(mol, d, tag, chrg=0, uhf=0):
    os.makedirs(d, exist_ok=True)
    mh = embed_uff(mol, seed=3)
    w = os.path.join(d, tag); os.makedirs(w, exist_ok=True)
    Chem.MolToXYZFile(mh, os.path.join(w, "in.xyz"))
    with open(os.path.join(w, "o.out"), "w") as f:
        subprocess.run(["xtb", "in.xyz", "--opt", "--gfn", "2", "--chrg", str(chrg), "--uhf", str(uhf)],
                       cwd=w, stdout=f, stderr=subprocess.STDOUT, env=xtb_env(), timeout=1200)
    return total_energy(os.path.join(w, "o.out"))

def frag_mols(mol, bidx):
    rw = Chem.RWMol(mol)
    b = mol.GetBondWithIdx(bidx); i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
    rw.RemoveBond(i, j)
    for k in (i, j):
        a = rw.GetAtomWithIdx(k); a.SetNoImplicit(True); a.SetNumRadicalElectrons(1)
    m = rw.GetMol(); Chem.SanitizeMol(m)
    frags = Chem.GetMolFrags(m, asMols=True, sanitizeFrags=True)
    return frags

def nel(m):
    mh = Chem.AddHs(m); return sum(a.GetAtomicNum() for a in mh.GetAtoms())

def one(args):
    rid, smi, t1, wd = args
    d = os.path.join(wd, rid); shutil.rmtree(d, ignore_errors=True)
    mol = Chem.MolFromSmiles(smi)
    out = dict(id=rid, smiles=smi)
    bonds = [b.GetIdx() for b in mol.GetBonds() if not b.IsInRing()
             and {b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()} & {"N", "O", "S", "B"}
             and "C" in {b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()}]
    # 对称等价的键只算一根
    rank = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    uniq = {}
    for bi in bonds:
        b = mol.GetBondWithIdx(bi); key = tuple(sorted((rank[b.GetBeginAtomIdx()], rank[b.GetEndAtomIdx()])))
        uniq.setdefault(key, bi)
    if not uniq:
        out.update(n_exo=0, BDE0="", BDEm="", margin="", weakest="locked"); return out
    try:
        E0 = xtb_opt(mol, d, "m0")
        Em = xtb_opt(mol, d, "mm", chrg=-1, uhf=(nel(mol) + 1) % 2)
        best0, bestm, wk = 99, 99, ""
        for n, bi in enumerate(uniq.values()):
            A, B = frag_mols(mol, bi)
            eA = xtb_opt(A, d, f"a{n}", uhf=1); eB = xtb_opt(B, d, f"b{n}", uhf=1)
            eAm = xtb_opt(A, d, f"am{n}", chrg=-1, uhf=0); eBm = xtb_opt(B, d, f"bm{n}", chrg=-1, uhf=0)
            b0 = (eA + eB - E0) * HART
            bm = (min(eAm + eB, eA + eBm) - Em) * HART
            b = mol.GetBondWithIdx(bi)
            lab = f"{b.GetBeginAtom().GetSymbol()}-{b.GetEndAtom().GetSymbol()}"
            if bm < bestm: bestm, wk = bm, lab
            best0 = min(best0, b0)
        out.update(n_exo=len(uniq), BDE0=round(best0, 2), BDEm=round(bestm, 2),
                   margin=round(best0 - float(t1), 2) if t1 not in ("", None) else "", weakest=wk)
    except Exception as e:
        out.update(weakest="error:" + type(e).__name__)
    finally:
        shutil.rmtree(d, ignore_errors=True)
    return out

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("inp"); ap.add_argument("out")
    ap.add_argument("--nproc", type=int, default=4); ap.add_argument("--workdir", default="/tmp/bderun")
    a = ap.parse_args(argv)
    rows = list(csv.DictReader(open(a.inp)))
    todo = [(r["id"], r["smiles"], r.get("T1_ad", ""), a.workdir) for r in rows]
    with Pool(a.nproc) as p, open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "smiles", "n_exo", "BDE0", "BDEm", "margin", "weakest"])
        w.writeheader()
        for r in p.imap_unordered(one, todo):
            w.writerow(r); f.flush()

if __name__ == "__main__":
    main()
