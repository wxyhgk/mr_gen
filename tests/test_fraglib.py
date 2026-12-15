"""片段拼接：固定随机种子拼 40 个，和整理前一样；稳定性规则按文献表判。"""
import csv
import json

from rdkit import Chem

from mr_gen.fraglib import assemble, splice, stability
from conftest import needs_baseline_rdkit, sha1


def _run(tmp_path):
    out = tmp_path / "asm"
    assemble.main(["--n", "40", "--seed", "1", "--out", str(out), "--showcase", "0"])
    return out


def test_library_loads():
    lib = splice.load_library()
    assert {r: len(v) > 0 for r, v in lib.items()} == {r: True for r in splice.ROLES}


def test_seeded_assemble(tmp_path):
    out = _run(tmp_path)
    rows = list(csv.DictReader(open(out / "molecules.csv")))
    assert len(rows) == 40 and len({r["smiles"] for r in rows}) == 40
    for r in rows:
        ban, _, _ = stability.evaluate(Chem.MolFromSmiles(r["smiles"]))
        assert not ban


@needs_baseline_rdkit
def test_seeded_assemble_identical_to_original(tmp_path):
    out = _run(tmp_path)
    assert sha1(out / "molecules.csv") == "37147f7fa9efdeec3f1716ad89e92edf9267e726"
    st = json.load(open(out / "stats.json"))["stats"]
    assert st["attempts"] == 49 and st["kept"] == 40


def test_stability_rules():
    ev = lambda s: stability.evaluate(Chem.MolFromSmiles(s))
    assert ev("O=P(c1ccccc1)(c1ccccc1)c1ccccc1")[0]                       # 芳基氧膦：扔
    assert ev("CC1(C)c2ccccc2N(c2ccccc2)c2ccccc21")[0]                    # DMAC 型 C–N：扔
    assert ev("c1ccc(cc1)S(=O)(=O)c1ccccc1")[1] == -2.0                  # 砜：-2
    assert ev("Cc1ccccc1")[1] == -1.0                                    # 苄位 C–H：-1
    assert ev("CC(C)(C)c1ccccc1") == (False, 0.0, "")                    # tBu：不扣
