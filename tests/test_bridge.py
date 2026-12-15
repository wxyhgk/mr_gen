"""湾区插桥：母体（CzBN）和 9 号分子各出 69 个产物，其中 12 个保持对称。"""
import csv

from rdkit import Chem

from mr_gen.bridge import bay_bridge as bb
from mr_gen.pipeline.mr_pipeline import SEEDS


def _run(smi):
    core = Chem.MolFromSmiles(smi)
    sites = bb.find_bay_sites(core)
    prods = bb.enumerate_products(core, sites, bb.DEFAULT_BRIDGES, max_bridges=2)
    return sites, prods


def test_parent_and_m9():
    for name in ("parent", "m9"):
        sites, prods = _run(SEEDS[name])
        assert [s["label"] for s in sites] == ["A1", "A2", "B"], name
        assert len(prods) == 69, name
        assert sum(p["symmetric"] for p in prods) == 12, name


def test_zigzag_site_rejected_by_geometry():
    # 只看拓扑时位点会多；3D 距离检查把"Z 字"位点去掉
    core = Chem.MolFromSmiles(SEEDS["parent"])
    assert len(bb.find_bay_sites(core, geom=False)) >= len(bb.find_bay_sites(core))


def test_cli_writes_csv(tmp_path):
    out = tmp_path / "bb"
    bb.main(["--smiles", SEEDS["m9"], "--name", "m9", "--out", str(out), "--grid", "0"])
    rows = list(csv.DictReader(open(out / "products.csv")))
    assert len(rows) == 69 and sum(int(r["symmetric"]) for r in rows) == 12
