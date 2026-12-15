"""规则串联：一个小流程，结果和整理前的脚本一样。"""
import csv

from mr_gen.pipeline import mr_pipeline as mp
from conftest import needs_baseline_rdkit, sha1

STEPS = "aza:n=0-1; bridge:n=1,bridges=CMe2/O; subst:n=0-1,per_mol=4"


def _run(tmp_path):
    out = tmp_path / "pl"
    mp.main(["--out", str(out), "--steps", STEPS, "--showcase", "0"])
    return out


def test_small_run_counts(tmp_path):
    out = _run(tmp_path)
    rows = list(csv.DictReader(open(out / "products.csv")))
    assert len(rows) == 352
    assert len({r["smiles"] for r in rows}) == 352


@needs_baseline_rdkit
def test_small_run_identical_to_original(tmp_path):
    out = _run(tmp_path)
    assert sha1(out / "products.csv") == "b8c723f87918e0b1f7ddbac474a26c15064fee73"


def test_parse_steps():
    steps = mp.parse_steps("benzo:n=1; bridge:n=1-2,bridges=spiroF/O; subst:groups=tBu/F")
    assert steps[0] == ("fuse", {"rings": ["benzo"], "n": (1, 1)})
    assert steps[1][1]["bridges"] == ["spiroF", "O"] and steps[1][1]["n"] == (1, 2)
    assert steps[2][1]["n"] == (0, 1)
