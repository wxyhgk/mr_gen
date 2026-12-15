"""规则三轮：受体可为 C=O、允许七元环、允许 B–N 直接成键（free-gen --acceptor / --hept / --bn）。"""
import shutil

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem

from mr_gen.common import acceptor_atoms
from mr_gen.coregen import free_gen, rank, rank2, xtb_screen

DIKTA = Chem.MolToSmiles(Chem.MolFromSmiles(rank2.KNOWN_CO["DiKTa"]))
HAS_XTB = shutil.which("xtb") and shutil.which("stda") and shutil.which("xtb4stda")


def _gen(tmp_path, name, *args):
    out = tmp_path / name
    free_gen.main(["--all", *args, "--out", str(out)])
    return pd.read_csv(out)


def _bonds(mol, a, b):
    """a–b 键的个数（按元素）。"""
    return sum(1 for bd in mol.GetBonds()
               if sorted((bd.GetBeginAtom().GetSymbol(), bd.GetEndAtom().GetSymbol())) == sorted((a, b)))


# ---------- 规则 1：C=O 受体 ----------
def test_co_acceptor_generates_dikta(tmp_path):
    d = _gen(tmp_path, "co.csv", "--nmax", "5", "--acceptor", "CO")
    assert set(d.acc) == {"CO"} and set(d.nA) == {1, 2}
    assert DIKTA in set(d.smiles)                                  # 没告诉它 DiKTa，自己生成出来
    row = d[d.smiles == DIKTA].iloc[0]
    assert row.MR_all == 1 and row.kind == "CO2N1"
    for s, n in zip(d.smiles, d.nA):
        m = Chem.MolFromSmiles(s)
        assert not any(a.GetSymbol() == "B" for a in m.GetAtoms())
        assert len(acceptor_atoms(m)) == n                         # 每个受体都是环上的 C=O
        # 羰基碳不挨着杂原子（没有酰胺、酯、1,2-二酮）
        for c in acceptor_atoms(m):
            ring_nb = [x for x in m.GetAtomWithIdx(c).GetNeighbors() if x.IsInRing()]
            assert all(x.GetSymbol() == "C" and x.GetIdx() not in acceptor_atoms(m) for x in ring_nb)


def test_co_mr_labels():
    r = rank2.mr_labels(rank2.KNOWN_CO["DiKTa"])
    assert r["MR_all"] == 1 and r["n_para"] == 2 and r["B_embedded"] == 0
    # 吖啶酮：N 和 C=O 只在一个环里对位，没有多重共振（R3 不满足）
    r = rank2.mr_labels("O=C1c2ccccc2N(c2ccccc2)c2ccccc12")
    assert r["R1_alt"] == 1 and r["R2_para"] == 1 and r["R3"] == 0 and r["MR_all"] == 0
    # 二苯甲酮式 D–A：羰基不在环里，不算受体
    assert rank2.mr_labels("O=C(c1ccccc1)c1ccc(N(c2ccccc2)c2ccccc2)cc1")["MR_all"] == 0


# ---------- 规则 2：七元环 ----------
def test_heptagon(tmp_path):
    d = _gen(tmp_path, "h.csv", "--nmax", "5", "--hept", "1")
    h = d[d.hept == 1]
    assert len(h) > 0 and (d.hept == 0).sum() == 205              # 不含七元环的部分和老全集一样（5 环以内 205 个）
    for s in h.smiles:
        m = Chem.MolFromSmiles(s)
        sizes = [len(r) for r in m.GetRingInfo().AtomRings()]
        assert sizes.count(7) == 1
        # 七元环里至少有一个杂原子位（插进去的那个顶点不在任何苯环里，按 G5 只能是杂原子）
        r7 = [r for r in m.GetRingInfo().AtomRings() if len(r) == 7][0]
        assert any(m.GetAtomWithIdx(i).GetSymbol() != "C" or i in acceptor_atoms(m) for i in r7)


def test_expansions_only_unshared_edges():
    S = free_gen.load_shapes(4)
    G0, r0 = S[4][0]
    for (i, (u, v)), in free_gen.expansions(G0, r0, 1):
        assert sum(1 for r in r0 if u in r and v in r) == 1
        G, hx, pt, hp = free_gen.make_graph(G0, r0, (), ((i, (u, v)),), with_hepts=True)
        assert len(hp) == 1 and len(hp[0]) == 7 and len(hx) == 3 and G.number_of_nodes() == G0.number_of_nodes() + 1


def test_plane_gate_heptagon():
    d = pd.DataFrame(dict(plane_rms=[0.3, 1.2, 1.2, 0.3], plane_rms_hex=[0.02, 0.02, 0.5, 0.5], n_hept=[0, 1, 1, 0]))
    assert list(rank.plane_ok(d)) == [True, True, False, True]
    assert list(rank.plane_ok(d.drop(columns=["n_hept"]))) == [True, False, False, True]   # 老结果照旧


def test_ring_plane_rms():
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccc2ccccc2c1"))
    X = np.array([[np.cos(i), np.sin(i), 0.0] for i in range(mol.GetNumAtoms())])
    skel = list(range(10))
    assert xtb_screen.ring_plane_rms(mol, X, skel) < 1e-9 and xtb_screen.n_hept(mol, skel) == 0


# ---------- 规则 3：B–N 直接成键 ----------
def test_bn_bonds(tmp_path):
    d0 = _gen(tmp_path, "b0.csv", "--nmax", "4")
    d1 = _gen(tmp_path, "b1.csv", "--nmax", "4", "--bn")
    assert set(d0.smiles) <= set(d1.smiles)
    for s in d0.smiles:
        assert _bonds(Chem.MolFromSmiles(s), "B", "N") == 0
    bn = d1[d1.BN > 0]
    assert len(bn) > 0
    for s, k in zip(bn.smiles, bn.BN):
        m = Chem.MolFromSmiles(s)
        assert _bonds(m, "B", "N") == k
        # 只放开 B–N：其它杂原子之间仍然不相连
        for a, b in [("B", "O"), ("B", "S"), ("N", "N"), ("N", "O"), ("N", "S"), ("O", "O"), ("O", "S"), ("S", "S")]:
            assert _bonds(m, a, b) == 0, (s, a, b)
    # 1,2-氮杂硼杂苯单元：B、N 相邻在同一个环里
    m = Chem.MolFromSmiles(bn.smiles.iloc[0])
    bnb = [b for b in m.GetBonds() if {b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()} == {"B", "N"}]
    assert all(b.IsInRing() for b in bnb)


# ---------- 三条一起：生成器打的 MR 标签和从 SMILES 算的一致 ----------
def test_labels_agree_all_rules(tmp_path):
    d = _gen(tmp_path, "all.csv", "--nmax", "4", "--acceptor", "both", "--hept", "1", "--bn", "--nproc", "2")
    assert set(d.acc) == {"B", "CO"} and d.hept.max() == 1 and d.BN.max() >= 1
    for _, row in d.iterrows():
        r = rank2.mr_labels(row.smiles)
        assert (r["R1_alt"], r["n_para"], r["R2_para"], r["R3"], r["MR_all"]) == \
               (row.R1_alt, row.n_para, row.R2_para, row.R3, row.MR_all), row.smiles


def test_default_output_has_no_new_columns(tmp_path):
    d = _gen(tmp_path, "def.csv", "--nmax", "4")
    assert not {"acc", "nA", "hept", "BN"} & set(d.columns) and d.id.str.startswith("F").all()


@pytest.mark.skipif(not HAS_XTB, reason="没装 xtb / sTDA（scripts/install_tools.sh）")
def test_xtb_screen_dikta(tmp_path):
    r = xtb_screen.one(("DiKTa", rank2.KNOWN_CO["DiKTa"], str(tmp_path), "", True, False, True))
    assert r["status"] == "ok" and r["f1"] > 0.1 and r["n_hept"] == 0 and r["n_skel"] == 21
    assert r["wL_A"] > 0.2 and r["wL_B"] == 0 and isinstance(r["OH_aff"], float)
