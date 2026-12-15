"""新打分：半峰宽估计（vibronic）、从 SMILES 算 MR 标签、Pareto 分层、free-gen --r1-only。"""
import math

import numpy as np
import pandas as pd

from mr_gen.coregen import free_gen, rank2, vibronic


def test_low_mode_width_matches_formula():
    # 只有一个低频模：λ_low = 30 meV，ħω = 50 cm⁻¹ → σ_low² = S (ħω)² coth(ħω/2kT) ≈ 2 kT λ
    w = 50 / vibronic.AU2CM * vibronic.AU2MEV
    S = 30.0 / w
    r = vibronic.spectrum_fwhm([50.0], [S], T=300, sigma0=10.0)
    kT = vibronic.KB_MEV * 300
    sig = math.sqrt(S * w ** 2 / math.tanh(w / (2 * kT)) + 10.0 ** 2)
    assert abs(r["fwhm"] - vibronic.FWHM_GAUSS * sig) < 1.0
    assert abs(r["lam_low"] - 30.0) < 1e-6 and r["lam_high"] == 0


def test_high_mode_gives_progression_not_broadening():
    # 一个 1500 cm⁻¹ 的模，S = 0.1：主峰仍是 0–0 线，宽度 ≈ 本底 2.355 σ0
    r = vibronic.spectrum_fwhm([1500.0], [0.1], sigma0=10.0)
    assert abs(r["fwhm"] - vibronic.FWHM_GAUSS * 10.0) < 0.5 and abs(r["shift"]) < 1


def test_huang_rhys_single_mode():
    # 三原子弯曲分子 + 随机正定 Hessian：沿一个简正模位移，S 只落在这个模上，λ = ½ Δx·H·Δx
    rng = np.random.default_rng(0)
    X = np.array([[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]])
    sym = ["O", "H", "H"]
    A = rng.normal(size=(9, 9)); H = A @ A.T * 0.05
    m = np.array([vibronic.MASS[s] for s in sym]) * vibronic.AMU
    P = vibronic._tr_projector(X / vibronic.BOHR, m)
    m3 = np.repeat(m, 3)
    H = np.sqrt(np.outer(m3, m3)) * (P @ (H / np.sqrt(np.outer(m3, m3))) @ P)
    om, L = vibronic.normal_modes(H, X, sym)
    k = int(np.argmax(om))
    q = 0.3
    dx = q * L[:, k] / np.sqrt(m3)                       # Bohr
    nu, S, lam = vibronic.huang_rhys(H, X, X + (dx * vibronic.BOHR).reshape(3, 3), sym)
    assert abs(S[k] - 0.5 * om[k] * q ** 2) < 1e-4 * S[k]
    assert S.sum() - S[k] < 1e-4 * S[k]
    assert abs(lam.sum() - 0.5 * dx @ H @ dx * vibronic.AU2MEV) < 1e-4 * lam.sum()


def test_mr_labels_known():
    for k, s in rank2.KNOWN.items():
        r = rank2.mr_labels(s)
        assert r["MR_all"] == 1 and r["B_embedded"] == 1, k
    # 硼挂苯基、只有一个给体的 D–A 型：不满足 R3
    r = rank2.mr_labels("c1ccc(cc1)B1c2ccccc2Oc2ccccc12")
    assert r["B_embedded"] == 0 and r["R3"] == 0 and r["MR_all"] == 0


def test_labels_agree_with_free_gen(tmp_path):
    out = tmp_path / "f4.csv"
    free_gen.main(["--all", "--nmax", "4", "--out", str(out)])
    d = pd.read_csv(out)
    for _, row in d.iterrows():
        r = rank2.mr_labels(row.smiles)
        assert (r["R1_alt"], r["n_para"], r["R2_para"], r["R3"], r["MR_all"]) == \
               (row.R1_alt, row.n_para, row.R2_para, row.R3, row.MR_all), row.smiles
    r1 = tmp_path / "r1.csv"
    free_gen.main(["--all", "--nmax", "4", "--r1-only", "--out", str(r1)])
    e = pd.read_csv(r1)
    assert e.R1_alt.all() and set(e.smiles) == set(d[d.R1_alt == 1].smiles)


def test_pareto_layers():
    V = np.array([[1, 1], [2, 2], [1, 3], [3, 1], [3, 3]], float)
    assert list(rank2.pareto_layers(V)) == [1, 2, 2, 2, 3]


def test_read_gradient(tmp_path):
    p = tmp_path / "gradient"
    p.write_text("$grad\n  cycle =      1    SCF energy =   -10.0   |dE/xyz| =  0.01\n"
                 "  0.0 0.0 0.0  o\n  1.8 0.0 0.0  h\n"
                 "  1.0D-02  -2.0D-03   0.0D+00\n -1.0D-02   2.0D-03   0.0D+00\n$end\n")
    g = vibronic.read_gradient(p)
    assert g.shape == (2, 3) and g[0, 0] == 0.01 and g[1, 1] == 0.002


def test_vertical_gradient_matches_displacement():
    # 谐振势里：激发态力 g 在 S0 几何上 → λ = ½ gᵀ H⁺ g，和沿同一位移量的几何位移法一样
    rng = np.random.default_rng(1)
    X = np.array([[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]])
    sym = ["O", "H", "H"]
    m = np.array([vibronic.MASS[s] for s in sym]) * vibronic.AMU
    m3 = np.repeat(m, 3)
    P = vibronic._tr_projector(X / vibronic.BOHR, m)
    A = rng.normal(size=(9, 9)); Hmw = P @ (A @ A.T * 1e-5) @ P
    H = np.sqrt(np.outer(m3, m3)) * Hmw
    om, L = vibronic.normal_modes(H, X, sym)
    q = np.array([0.2, -0.1, 0.3])[: len(om)]
    dx = (L @ q) / np.sqrt(m3)                          # 激发态极小点相对 S0 的位移（Bohr）
    g_exc = -(H @ dx)                                   # 激发态 = S0 势平移后，在 S0 几何上的梯度
    _, S, lam = vibronic.huang_rhys_vg(H, X, g_exc.reshape(3, 3), np.zeros((3, 3)), sym)
    _, S2, lam2 = vibronic.huang_rhys(H, X, X + (dx * vibronic.BOHR).reshape(3, 3), sym)
    assert np.allclose(S, S2, rtol=1e-3) and abs(lam.sum() - lam2.sum()) < 1e-3 * lam.sum()


def test_rank2_prepare_and_stats():
    rng = np.random.default_rng(2)
    smis = [rank2.KNOWN["DOBNA"], rank2.KNOWN["DABNA-1"], "c1ccc(cc1)B1c2ccccc2Oc2ccccc12",
            "c1ccc(cc1)N(c1ccccc1)c1ccc(cc1)B1c2ccccc2Oc2ccccc12"]
    d = pd.DataFrame(dict(id=list("abcd"), smiles=smis, status="ok", vib_status="ok",
                          lam=[88, 100, 205, 192], dEST=[0.57, 0.56, 0.67, 0.44], olap_HL=[0.6, 0.57, 0.8, 0.2],
                          f1=[0.29, 0.44, 0.24, 0.78], d_HL=[1.2, 1.4, 0.05, 6.4], fwhm=[40, 53, 97, 134],
                          OH_aff=[32, 20, 36, 37]))
    p = rank2.prepare(d)
    assert len(p) == 4 and p.MR_all.sum() == 2
    assert set(p.sort_values("score_new").id.tolist()[:2]) == {"a", "b"}
    assert p.sort_values("score_old").id.iloc[0] == "d"      # 旧分数把长程 D–A 排第一
    st = rank2.stats(p, tops=(2,))
    assert st.loc[st.order.str.startswith("新分数（"), "MR_top2"].iloc[0] == 1.0
