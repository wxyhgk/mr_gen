"""排序和挑第二轮：用一份造出来的 xtb 结果检查门槛和打分（不需要 xtb）。"""
import numpy as np
import pandas as pd

from mr_gen.coregen import rank, stage2_pick

META = [("c1ccc2c(c1)Oc1cccc3c1B2c1ccccc1O3", "B1O2"),
        ("c1ccc(N2c3ccccc3B3c4ccccc4Oc4cccc2c43)cc1", "B1N1O1"),
        ("c1ccc(N2c3ccccc3B3c4ccccc4N(c4ccccc4)c4cccc2c43)cc1", "B1N2")]


def _fake(tmp_path):
    rng = np.random.default_rng(0)
    rows = []
    for i in range(30):
        smi, kind = META[i % 3]
        rows.append(dict(id=f"c{i:03d}", smiles=smi, kind=kind, rings=5, cz=0))
    meta = pd.DataFrame(rows)
    n = len(meta)
    out = pd.DataFrame(dict(
        id=meta.id, smiles=meta.smiles, status="ok",
        f1=rng.uniform(0, .6, n), S1_amp=rng.uniform(.5, 1, n), core_H=rng.uniform(.85, 1, n),
        core_L=rng.uniform(.85, 1, n), B_pyr=rng.uniform(0, 8, n), d_HL=rng.uniform(.5, 4, n),
        plane_rms=rng.uniform(0, 1, n), lam=rng.uniform(50, 300, n), dEST=rng.uniform(.2, .8, n),
        olap_HL=rng.uniform(.1, .9, n), S1=rng.uniform(2.8, 3.8, n), gap=rng.uniform(3, 5, n)))
    mp, op = tmp_path / "meta.csv", tmp_path / "out.csv"
    meta.to_csv(mp, index=False); out.to_csv(op, index=False)
    return mp, op, out


def test_gate(tmp_path):
    _, _, d = _fake(tmp_path)
    g1, g = rank.gate(d, full=False), rank.gate(d, full=True)
    assert (g <= g1).all()                                  # 完整门槛更严
    manual = (d.f1 >= .1) & (d.S1_amp.abs() >= .8) & (d.core_H >= .9) & (d.core_L >= .9) & (d.B_pyr < 5) \
        & (d.d_HL <= 2.5) & (d.plane_rms <= .8)
    assert (g == manual).all()


def test_stage2_pick_runs(tmp_path):
    mp, op, d = _fake(tmp_path)
    o = tmp_path / "s2.csv"
    stage2_pick.main([str(op), str(mp), str(o), "--n", "5", "--cz-top", "3"])
    s2 = pd.read_csv(o)
    base = s2[~s2.id.str.contains("cz")]
    assert len(base) == min(5, int(rank.gate(d, full=False).sum()))
