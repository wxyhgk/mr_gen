"""
vibronic.py — 由 S0 的 Hessian 和 S0/T1 两个几何，估发射谱的半峰宽（FWHM）。

物理图像（位移谐振子 / Huang–Rhys 模型，"垂直梯度"做法）：
  发射是 S1 → S0。激发态用 GFN2-xTB 的 T1 代替（MR 分子的 S1、T1 都是 HOMO→LUMO，形状很像）。
  在 S0 平衡几何上做简正分析，得到每个振动模 k 的角频率 ω_k 和简正坐标；
  再在同一个几何上算激发态的力（T1 梯度减 S0 梯度），投影到简正坐标上 → g_k，于是
      激发态平衡位置沿该模挪了  ΔQ_k = g_k / ω_k²
      Huang–Rhys 因子           S_k = ω_k ΔQ_k² / 2 = g_k² / (2 ω_k³)    （原子单位，ħ = 1）
      该模的重组能              λ_k = S_k ħω_k   = g_k² / (2 ω_k²)
  为什么不用"T1 优化几何 − S0 几何"直接投影：苯基一扭，笛卡尔坐标的直线位移会被谐振势当成键伸缩，
  重组能能虚高好几倍（DABNA-1 上试过：376 meV 对直接算的 53 meV）。垂直梯度只用 S0 几何附近的信息，没有这个毛病。

谱形：
  高频模（ħω ≥ ω_cut，默认 200 cm⁻¹ ≈ 室温 kT）：在 0 K 下给出振动进程，
      出现 n 个量子的概率是泊松分布  P(n) = e^{-S} S^n / n!，位置往低能移 n·ħω。
  低频模（ħω < ω_cut）：室温下是"经典"的，只把每条线抹成高斯，方差
      σ_low² = Σ S_k (ħω_k)² coth(ħω_k / 2kT) ≈ 2 kT · λ_low
  再加一个固定的本底展宽 σ0（薄膜里的不均匀展宽，所有分子同一个值，默认 10 meV）。
  把所有高频模的泊松进程卷积起来，再用 σ = √(σ_low² + σ0²) 的高斯抹开，量主峰的半高全宽。

数值例子（低频那一项）：λ_low = 30 meV，kT = 25.85 meV（300 K）
  σ_low = √(2 × 25.85 × 30) = √1551 ≈ 39.4 meV
  只靠这一项 FWHM = 2√(2 ln 2) σ ≈ 2.355 × 39.4 ≈ 93 meV。
  所以同样的总重组能，堆在低频模（比如苯基扭转）上的，比堆在高频 C=C 伸缩上的宽得多。

限制：谐振近似，扭转这种软模会高估 S；不含溶剂/主体极化（长程电荷转移的那部分展宽另由 d_HL 管）。
"""
import math

import numpy as np

# 原子单位换算
AMU = 1822.888486        # 原子质量单位 → 电子质量
BOHR = 0.529177210903    # Å
AU2CM = 219474.6313705   # Hartree → cm⁻¹
AU2MEV = 27211.386       # Hartree → meV
KB_MEV = 0.08617333      # meV / K
FWHM_GAUSS = 2.0 * math.sqrt(2.0 * math.log(2.0))   # ≈ 2.3548

MASS = {"H": 1.00782503, "B": 11.0093054, "C": 12.0, "N": 14.0030740, "O": 15.9949146,
        "F": 18.9984032, "Si": 27.9769265, "P": 30.9737620, "S": 31.9720707, "Cl": 34.9688527,
        "Se": 79.9165218, "Br": 78.9183371}


def read_hessian(path):
    """读 xtb 写的 hessian 文件（$hessian 后面一串数，Hartree/Bohr²，3N×3N）。"""
    vals = []
    for line in open(path):
        if line.startswith("$"):
            continue
        vals += [float(x) for x in line.split()]
    n = int(round(math.sqrt(len(vals))))
    if n * n != len(vals):
        raise ValueError("hessian 文件长度不是平方数")
    H = np.array(vals).reshape(n, n)
    return 0.5 * (H + H.T)


def kabsch_align(X, Y, w):
    """把 Y 刚性地转到 X 上（权重 w，一般用质量）。返回转好的 Y。"""
    w = np.asarray(w, float) / np.sum(w)
    cx = (w[:, None] * X).sum(0); cy = (w[:, None] * Y).sum(0)
    A = (w[:, None] * (Y - cy)).T @ (X - cx)
    U, _, Vt = np.linalg.svd(A)
    d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1, 1, d])
    R = U @ D @ Vt
    return (Y - cy) @ R + cx


def _tr_projector(X, m):
    """平动、转动方向（质量加权坐标）构成的投影，用来从 Hessian 里去掉这 6 个零频。"""
    n = len(m)
    sq = np.sqrt(m)
    c = (m[:, None] * X).sum(0) / m.sum()
    R = X - c
    vecs = []
    for a in range(3):
        v = np.zeros((n, 3)); v[:, a] = sq; vecs.append(v.ravel())
    for a in range(3):
        e = np.zeros(3); e[a] = 1
        v = np.cross(e, R) * sq[:, None]; vecs.append(v.ravel())
    B = np.array(vecs).T
    Q, s, _ = np.linalg.svd(B, full_matrices=False)
    Q = Q[:, s > 1e-6 * s.max()]
    return np.eye(3 * n) - Q @ Q.T


def normal_modes(H, X_ang, symbols, min_cm=10.0):
    """返回 (ω, L)：ω 是角频率（Hartree），L 的列是质量加权坐标下的简正模。
    去掉平动/转动，丢掉 |ν| < min_cm 以及虚频（几何没完全收敛时会出现的小虚频）。"""
    m = np.array([MASS[s] for s in symbols]) * AMU
    X = np.asarray(X_ang) / BOHR
    m3 = np.repeat(m, 3)
    Hm = H / np.sqrt(np.outer(m3, m3))
    P = _tr_projector(X, m)
    Hm = P @ Hm @ P
    ev, L = np.linalg.eigh(Hm)
    keep = ev > (min_cm / AU2CM) ** 2
    return np.sqrt(ev[keep]), L[:, keep]


def huang_rhys(H, X0_ang, X1_ang, symbols, min_cm=10.0):
    """S0 的 Hessian H，S0 几何 X0，激发态（这里用 T1）几何 X1 → (ν cm⁻¹, S_k, λ_k meV)。"""
    m = np.array([MASS[s] for s in symbols])
    X0 = np.asarray(X0_ang, float); X1 = kabsch_align(X0, np.asarray(X1_ang, float), m)
    om, L = normal_modes(H, X0, symbols, min_cm)
    dx = (X1 - X0).ravel() / BOHR * np.sqrt(np.repeat(m * AMU, 3))
    dQ = L.T @ dx
    S = 0.5 * om * dQ ** 2
    return om * AU2CM, S, S * om * AU2MEV


def read_gradient(path):
    """读 xtb --grad 写的 gradient 文件，返回最后一组梯度（N×3，Hartree/Bohr）。"""
    L = [l for l in open(path).read().split("\n") if l.strip()]
    cyc = [i for i, l in enumerate(L) if "cycle" in l][-1]
    rows = []
    for l in L[cyc + 1:]:
        if l.startswith("$"):
            break
        rows.append(l.replace("D", "E").split())
    n = len(rows) // 2
    return np.array([[float(x) for x in r[:3]] for r in rows[n:2 * n]])


def huang_rhys_vg(H, X0_ang, grad_exc, grad_gs, symbols, min_cm=10.0):
    """垂直梯度法：S0 Hessian H、S0 几何 X0，S0 几何上激发态和基态的梯度 → (ν cm⁻¹, S_k, λ_k meV)。"""
    m = np.array([MASS[s] for s in symbols]) * AMU
    om, L = normal_modes(H, X0_ang, symbols, min_cm)
    g = (np.asarray(grad_exc) - np.asarray(grad_gs)).ravel() / np.sqrt(np.repeat(m, 3))
    gk = L.T @ g
    S = gk ** 2 / (2 * om ** 3)
    return om * AU2CM, S, S * om * AU2MEV


def spectrum_fwhm(nu_cm, S, T=300.0, cut_cm=200.0, sigma0=10.0, de=0.5, emax=1500.0):
    """由各模的频率和 Huang–Rhys 因子模拟发射谱（0–0 线在 0，往低能为正），量主峰半高全宽。
    返回 dict：fwhm（meV）、sigma_low（meV）、lam_low/lam_high（meV）、S_high（高频 S 之和）、
             shift（主峰离 0–0 线多远，meV）、grid/spec（谱，作图用）。"""
    nu_cm = np.asarray(nu_cm, float); S = np.asarray(S, float)
    w = nu_cm / AU2CM * AU2MEV       # ħω，meV
    kT = KB_MEV * T
    low = nu_cm < cut_cm
    lam_low = float((S[low] * w[low]).sum()); lam_high = float((S[~low] * w[~low]).sum())
    sig_low2 = float((S[low] * w[low] ** 2 / np.tanh(w[low] / (2 * kT))).sum()) if low.any() else 0.0
    sigma = math.sqrt(sig_low2 + sigma0 ** 2)
    n = int(emax / de) + 1
    spec = np.zeros(n); spec[0] = 1.0
    for wk, sk in zip(w[~low], S[~low]):
        if sk < 1e-5:
            continue
        nq = 0; p = math.exp(-sk); stick = np.zeros(n); tot = 0.0
        while nq * wk / de < n and tot < 0.99999:
            stick[int(round(nq * wk / de))] += p; tot += p
            nq += 1; p *= sk / nq
        spec = np.convolve(spec, stick)[:n]
    # 高斯展宽（先在两侧补零，免得 0–0 线那边被截掉）
    pad = int(6 * sigma / de) + 1
    x = np.arange(-pad, pad + 1) * de
    g = np.exp(-0.5 * (x / sigma) ** 2)
    full = np.convolve(np.concatenate([np.zeros(pad), spec]), g)[: n + 2 * pad]
    grid = (np.arange(len(full)) - 2 * pad) * de
    i = int(np.argmax(full)); half = full[i] / 2
    lo = i
    while lo > 0 and full[lo] > half:
        lo -= 1
    hi = i
    while hi < len(full) - 1 and full[hi] > half:
        hi += 1
    # 线性插值求两边半高点
    def cross(a, b):
        return grid[a] + (half - full[a]) * (grid[b] - grid[a]) / (full[b] - full[a])
    fwhm = cross(hi - 1, hi) - cross(lo, lo + 1)
    return dict(fwhm=float(fwhm), sigma_low=math.sqrt(sig_low2), lam_low=lam_low, lam_high=lam_high,
                S_high=float(S[~low].sum()), shift=float(grid[i]), grid=grid, spec=full)


def fwhm_nm(fwhm_mev, e_center_ev):
    """能量半峰宽换算成波长半峰宽（nm），λ = 1239.84 / E。"""
    e1 = e_center_ev - fwhm_mev / 2000.0; e2 = e_center_ev + fwhm_mev / 2000.0
    return 1239.84 / e1 - 1239.84 / e2
