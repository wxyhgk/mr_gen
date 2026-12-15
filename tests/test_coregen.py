"""母核枚举：数目和文献/README 里的一致，并且自己找回 DABNA-1、DOBNA、OBN。"""
import csv

from rdkit import Chem

from mr_gen.coregen import coregen, coregen5, free_gen
from conftest import needs_baseline_rdkit, sha1

KNOWN = {
    "DABNA1": "c1ccc(cc1)N1c2ccccc2B2c3ccccc3N(c3ccccc3)c3cccc1c23",
    "DOBNA": "c1ccc2c(c1)Oc1cccc3c1B2c1ccccc1O3",
    "OBN": "c1ccc(cc1)N1c2ccccc2B2c3ccccc3Oc3cccc1c23",
}


def _rows(path):
    return list(csv.DictReader(open(path)))


def test_finds_known_cores(tmp_path):
    out = tmp_path / "c.csv"
    coregen.main(["--rings", "3-5", "--out", str(out)])
    smis = {r["smiles"] for r in _rows(out)}
    assert len(smis) == 6
    for name, s in KNOWN.items():
        assert Chem.CanonSmiles(s) in smis, name


def test_rings_3_6_with_cz(tmp_path):
    out = tmp_path / "c.csv"
    coregen.main(["--rings", "3-6", "--cz", "--out", str(out)])
    rows = _rows(out)
    assert len(rows) == 135
    assert all(r["mr_rule"] == "1" for r in rows)


@needs_baseline_rdkit
def test_coregen_identical_to_original(tmp_path):
    out = tmp_path / "c.csv"
    coregen.main(["--rings", "3-6", "--cz", "--out", str(out)])
    assert sha1(out) == "be4efa61f69eca3dbd991de614a3306153a03603"


def test_coregen5_7_rings(tmp_path):
    # docs/coregen_runs.md：7 环、1 个五元环的有 114 个，和消融全集里 MR + 五元环的 114 个逐个一致
    out = tmp_path / "c5.csv"
    coregen5.main(["--rings", "4-7", "--pent", "1", "--nb", "1", "--nx", "2-4", "--out", str(out)])
    rows = _rows(out)
    assert len(rows) == 114 and {r["rings"] for r in rows} == {"7"}


def test_free_gen_count(tmp_path):
    out = tmp_path / "f.csv"
    free_gen.main(["--count", "--rings", "5", "--pent", "1", "--out", str(out)])
    assert len(_rows(out)) == 58


def test_cz_variants():
    dabna = Chem.MolFromSmiles(KNOWN["DABNA1"])
    v = coregen.cz_variants(dabna)
    assert v and all(Chem.MolFromSmiles(s) is not None for s in v)
