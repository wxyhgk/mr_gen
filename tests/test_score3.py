"""score3：轨道交替度门槛（A_alt、S_sep）+ 半峰宽上限。"""
import shutil

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem

from mr_gen.coregen import rank2, xtb_screen

HAS_XTB = shutil.which("xtb") and shutil.which("stda") and shutil.which("xtb4stda")


def _naphthalene_weights(D):
    """萘上给定每个原子的 Δ = wH − wL，拆成两个归一化的权重。"""
    D = np.asarray(D, float)
    wH = np.clip(D, 0, None) + 0.05; wL = np.clip(-D, 0, None) + 0.05
    return wH / wH.sum(), wL / wL.sum()


def test_orbital_alternation_signs():
    mol = Chem.MolFromSmiles("c1ccc2ccccc2c1")
    skel = list(range(mol.GetNumAtoms()))
    # 相邻原子一正一负：完全交替 → A = 1
    # 萘是二部图：按 BFS 层奇偶分两组
    dist = Chem.GetDistanceMatrix(mol)[0]
    alt = [0.1 if dist[i] % 2 == 0 else -0.1 for i in skel]
    wH, wL = _naphthalene_weights(alt)
    A, S = xtb_screen.orbital_alternation(mol, wH, wL, skel)
    assert A == pytest.approx(1.0) and S > 0.5
    # 一边环全是 HOMO、另一边全是 LUMO：成块分开 → A 偏负
    ring = Chem.GetSymmSSSR(mol)
    left = set(ring[0]) - set(ring[1])
    blk = [0.1 if i in left else (-0.1 if i not in ring[0] else 0.0) for i in skel]
    wH, wL = _naphthalene_weights(blk)
    A, S = xtb_screen.orbital_alternation(mol, wH, wL, skel)
    assert A < 0
    # 两个轨道一模一样：S = 0
    w = np.full(len(skel), 1 / len(skel))
    assert xtb_screen.orbital_alternation(mol, w, w, skel)[1] == pytest.approx(0.0)


def _fake_pool():
    smi = [rank2.KNOWN["DABNA-1"], rank2.KNOWN["DOBNA"], "c1ccc2ccccc2c1", "c1ccc(cc1)B(c1ccccc1)c1ccccc1"]
    return pd.DataFrame(dict(
        id=list("abcd"), smiles=smi, status="ok", lam=[100, 90, 80, 70], dEST=[0.5, 0.6, 0.4, 0.3],
        olap_HL=[0.6] * 4, f1=[0.3] * 4, d_HL=[1.4, 1.2, 0.5, 3.0], fwhm=[53, 40, 30, 200], OH_aff=[20, 32, 25, 38],
        A_alt=[0.94, 0.98, 0.2, 0.9], S_sep=[0.70, 0.65, 0.4, 0.8]))


def test_score3_gate_order():
    d = rank2.prepare(_fake_pool())
    assert list(d.sort_values("id").orb_gate) == [True, True, False, False]   # c：A、S 太小；d：fwhm 超上限
    assert list(d.sort_values("id").MR_orb) == [1, 1, 0, 1]                    # 轨道判定不管 fwhm
    o = rank2.ORDERS[rank2.GATED](d)
    assert set(o.id[:2]) == {"a", "b"}
    st = rank2.stats(d)
    assert int(st.n_gate.iloc[0]) == 2 and rank2.GATED in set(st.order)
    assert st[st.order == rank2.GATED].MRorb_top50.iloc[0] == pytest.approx(0.75)
    assert st[st.order == rank2.GATED].MRboth_top50.iloc[0] == pytest.approx(0.5)   # 三苯基硼轨道过、结构不过


def test_score3_absent_without_columns():
    d = rank2.prepare(_fake_pool().drop(columns=["A_alt", "S_sep"]))
    assert "orb_gate" not in d and rank2.GATED not in set(rank2.stats(d).order)


@pytest.mark.skipif(not HAS_XTB, reason="没装 xtb / sTDA（scripts/install_tools.sh）")
def test_xtb_screen_alternation_dabna(tmp_path):
    r = xtb_screen.one(("DABNA-1", rank2.KNOWN["DABNA-1"], str(tmp_path), "", False))
    assert r["status"] == "ok" and r["A_alt"] >= rank2.A_MIN and r["S_sep"] >= rank2.S_MIN
