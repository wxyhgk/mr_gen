"""从排序结果表读母核：assemble 当核、pipeline 当种子。"""
import csv

from mr_gen.common import read_core_table
from mr_gen.fraglib import assemble
from mr_gen.pipeline import mr_pipeline

# 两个 run2k 里过门槛的新母核 + 一个没过门槛的，用来测筛选
ROWS = [
    dict(id="G19675", orb_gate="True", new_core="True",
         smiles="c1ccc(N2c3ccccc3B3c4ccccc4Oc4cc5ccc6ccccc6c5c2c43)cc1"),
    dict(id="G113873", orb_gate="True", new_core="True",
         smiles="c1ccc(B2c3cc4c(cc3N(c3ccccc3)c3cc5oc6ccccc6c5cc32)oc2ccccc24)cc1"),
    dict(id="X1", orb_gate="False", new_core="True",
         smiles="c1ccc(N2c3ccccc3B3c4ccccc4N(c4ccccc4)c4cccc2c43)cc1"),
]


def _table(tmp_path):
    p = tmp_path / "cores.csv"
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ROWS[0]))
        w.writeheader(); w.writerows(ROWS)
    return str(p)


def test_read_filters(tmp_path):
    p = _table(tmp_path)
    assert [c for c, _, _ in read_core_table(p)] == ["G19675", "G113873", "X1"]
    assert [c for c, _, _ in read_core_table(p, gate_only=True)] == ["G19675", "G113873"]
    assert [c for c, _, _ in read_core_table(p, ids="X1,G113873")] == ["G113873", "X1"]


def test_assemble_with_csv_cores(tmp_path):
    p = _table(tmp_path)
    out = tmp_path / "asm"
    assemble.main(["--core-csv", p, "--core-gate", "--core-only", "--n", "12", "--seed", "2",
                   "--steps", "1-2", "--weights", "bond=3,fuse=2,aza=1", "--out", str(out), "--showcase", "0"])
    rows = list(csv.DictReader(open(out / "molecules.csv")))
    assert len(rows) == 12 and {r["core"] for r in rows} <= {"G19675", "G113873"}


def test_pipeline_with_seed_csv(tmp_path):
    p = _table(tmp_path)
    out = tmp_path / "pl"
    mr_pipeline.main(["--seed-csv", p, "--seed-ids", "G113873", "--steps", "subst:n=1,per_mol=5,groups=tBu/F",
                      "--out", str(out), "--showcase", "0"])
    rows = list(csv.DictReader(open(out / "products.csv")))
    assert 0 < len(rows) <= 5 and all(r["seed"] == "G113873" for r in rows)
