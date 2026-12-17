"""P 当可选给体（free-gen --phos）。"""
import pandas as pd
from rdkit import Chem

from mr_gen.coregen import free_gen


def _gen(tmp_path, name, *args):
    out = tmp_path / name
    free_gen.main(["--all", "--nmax", "4", *args, "--out", str(out)])
    return pd.read_csv(out)


def test_phos_adds_p_and_keeps_old(tmp_path):
    b = _gen(tmp_path, "b.csv", "--hept", "1", "--bn")
    p = _gen(tmp_path, "p.csv", "--hept", "1", "--bn", "--phos")
    assert set(b.smiles) <= set(p.smiles)                      # 不加 P 的分子一个不少
    assert set(p[p.nP == 0].smiles) == set(b.smiles)           # 不含 P 的就是原来那些
    hasP = p[p.nP > 0]
    assert len(hasP) > 0 and hasP.kind.str.contains("P").all()
    for s in hasP.smiles:
        m = Chem.MolFromSmiles(s)
        for a in m.GetAtoms():
            if a.GetSymbol() == "P":
                assert a.GetDegree() == 3                       # 三价：三个环键，或两个环键 + 苯基
                assert all(n.GetSymbol() == "C" for n in a.GetNeighbors())   # 不和 B、N、O、S、P 直接相连
    assert (hasP.pent > 0).any()                                # 五元环里也能放（磷杂环戊二烯）


def test_phos_default_unchanged(tmp_path):
    p = _gen(tmp_path, "d.csv")
    assert "nP" not in p and not p.kind.str.contains("P").any()
