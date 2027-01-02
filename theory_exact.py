#!/usr/bin/env python3
"""Exact analytical and high-precision quadrature theory for PC-11217.

Computes:
  1. Theorem 2: Exact rational moments of the local Clark gradient model for
     3D isotropic incompressible Gaussian velocity fields (SymPy + exact
     eigenvalue-angle distribution cos(3*phi) ~ Uniform[-1,1], S^2 ~ chi2_5/5).
  2. Exact Betchov identity check correcting Alexakis & Chibbaro (2020)
     arXiv:2004.14453 EnergyFlux.tex lines 285-300 (ratio 3 -> 1, Betchov 9 -> 3).
  3. Theorem 3: Exact 6-diagram 2-loop Gaussian-field variance <Pi_l^2>_G
     for Gaussian F-SFS, Sharp F-SFS, and Sharp P-SFS filters:
       - pure K41 spectrum E(k) = C_K eps^(2/3) k^(-5/3) (IR/UV convergence)
       - spectral-slope scan alpha in [1.0, 2.6]
       - finite-Re Pope spectrum matching arXiv:2004.14453 (Re=2000, 1024^3)
  4. Theorem 4: Exact 1-loop Kraichnan/EDQNM energy-flux calibration
     (reproducing Verma arXiv:2501.19367 Eq. (28) / Pouquet et al. 1975).
  5. Forensic Cauchy-Schwarz check (K >= S^2 + 1) on published DNS curves
     from arXiv:2004.14453 (Fig. 4: VARR_HD0.eps, SKEW_HD0.eps, FLAT_HD0.eps).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import sympy as sp


def gl01(n: int):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def seg_grid(a: float, b: float, n: int, log: bool = True):
    if b <= a or n <= 0:
        return np.array([], dtype=float), np.array([], dtype=float)
    xg, wg = gl01(n)
    if log:
        la, lb = math.log(a), math.log(b)
        p = np.exp(la + (lb - la) * xg)
        dp = p * (lb - la) * wg
    else:
        p = a + (b - a) * xg
        dp = (b - a) * wg
    return p, dp


def exact_clark_theorem():
    """Exact rational moments of Pi_Clark = l^2 [-Tr(S^3) + Tr(S Omega^2)]."""
    def Er(p: int) -> sp.Rational:
        m = p // 2
        num = sp.Integer(1)
        for j in range(m):
            num *= (5 + 2 * j)
        return sp.Rational(num, 5 ** m)

    # cos(3*phi) ~ Uniform[-1,1], independent of r^2 = S^2/J2 ~ chi2_5 / 5
    # Pi_S = -(r^3/sqrt(6)) cos(3*phi)
    # E[Pi_O^2|S] = r^2/18, E[Pi_O^3|S] = -Pi_S/27, E[Pi_O^4|S] = r^4/36
    e_S2 = sp.Rational(1, 6) * Er(6) * sp.Rational(1, 3)
    e_O2 = sp.Rational(1, 18) * Er(2)
    e_2 = sp.simplify(e_S2 + e_O2)

    e_S4 = sp.Rational(1, 36) * Er(12) * sp.Rational(1, 5)
    e_6S2O2 = 6 * sp.Rational(1, 18) * sp.Rational(1, 6) * Er(8) * sp.Rational(1, 3)
    e_4SO3 = 4 * (-sp.Rational(1, 27)) * sp.Rational(1, 6) * Er(6) * sp.Rational(1, 3)
    e_O4 = sp.Rational(1, 36) * Er(4)
    e_4 = sp.simplify(e_S4 + e_6S2O2 + e_4SO3 + e_O4)

    flat = sp.simplify(e_4 / e_2 ** 2)
    flat_S = sp.simplify(e_S4 / e_S2 ** 2)
    flat_O = sp.simplify(e_O4 / e_O2 ** 2)

    # Exact verification using full 8-variable Cartesian Gaussian expectation for 2nd moment
    s1, s2, s3, s4, s5, w1, w2, w3 = sp.symbols("s1 s2 s3 s4 s5 w1 w2 w3", real=True)
    sq2, sq6 = sp.sqrt(2), sp.sqrt(6)
    S = sp.Matrix([
        [s1 / sq2 + s2 / sq6, s3 / sq2, s4 / sq2],
        [s3 / sq2, -s1 / sq2 + s2 / sq6, s5 / sq2],
        [s4 / sq2, s5 / sq2, -2 * s2 / sq6],
    ])
    O = sp.Matrix([
        [0, w3 / sq2, -w2 / sq2],
        [-w3 / sq2, 0, w1 / sq2],
        [w2 / sq2, -w1 / sq2, 0],
    ])
    Pi_S_cart = sp.expand(-(S * S * S).trace())
    Pi_O_cart = sp.expand((S * O * O).trace())

    def gm(expr, syms, var):
        p = sp.Poly(sp.expand(expr), *syms)
        tot = sp.Rational(0)
        for mon, coeff in p.terms():
            if any(e % 2 for e in mon):
                continue
            f = sp.Rational(1)
            for e in mon:
                for k in range(1, e, 2):
                    f *= k
                f *= var ** (e // 2)
            tot += coeff * f
        return sp.simplify(tot)

    def gm_sw(expr):
        p = sp.Poly(sp.expand(expr), w1, w2, w3)
        res = 0
        for mon, coeff in p.terms():
            if any(e % 2 for e in mon):
                continue
            f = sp.Rational(1)
            for e in mon:
                for k in range(1, e, 2):
                    f *= k
                f *= sp.Rational(1, 3) ** (e // 2)
            res += coeff * f
        return gm(res, (s1, s2, s3, s4, s5), sp.Rational(1, 5))

    assert gm_sw(Pi_S_cart ** 2) == e_S2
    assert gm_sw(Pi_O_cart ** 2) == e_O2
    assert gm_sw(Pi_S_cart * Pi_O_cart) == 0

    # K41 value with G(k) = exp(-k^2 l^2 / 2), C_K = 1.6, eps = 1
    CK = 1.6
    gam23 = math.gamma(2.0 / 3.0)
    var_clark_k41 = float(e_2) * (0.5 * CK * gam23) ** 3

    return {
        "E_PiS2_over_J2_3": str(e_S2),
        "E_PiO2_over_J2_3": str(e_O2),
        "E_PiS_PiO_over_J2_3": "0",
        "E_Pi2_over_J2_3": str(e_2),
        "E_Pi2_over_J2_3_float": float(e_2),
        "E_PiS4_over_J2_6": str(e_S4),
        "E_6PiS2PiO2_over_J2_6": str(e_6S2O2),
        "E_4PiSPiO3_over_J2_6": str(e_4SO3),
        "E_PiO4_over_J2_6": str(e_O4),
        "E_Pi4_over_J2_6": str(e_4),
        "E_Pi4_over_J2_6_float": float(e_4),
        "flatness_clark_exact": str(flat),
        "flatness_clark_float": float(flat),
        "flatness_PiS_exact": str(flat_S),
        "flatness_PiS_float": float(flat_S),
        "flatness_PiO_exact": str(flat_O),
        "flatness_PiO_float": float(flat_O),
        "conditional_var_formula": "E[Pi_Clark^2 | S^2] / (l^4 J2^3) = (1/18) (S^2/J2) [1 + (S^2/J2)^2]",
        "k41_CK1p6_var_over_eps2": var_clark_k41,
        "gamma_2_3": gam23,
        "betchov_note": "Exact tau_ij = l^2 (d_m ub_i)(d_m ub_j) gives Pi = l^2[-Tr(S^3)+Tr(S Omega^2)] (ratio 1, not 3), and Betchov gives <-Tr(S^3)> = 3<Tr(S Omega^2)> (not 9).",
    }


def moments_gauss(a, b, l: float, ns: int = 32):
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    ab_min = np.abs(a - b)
    smax = np.minimum(a + b, 9.5 / l)
    active = smax > ab_min
    xs, ws = gl01(ns)
    span = np.where(active, smax - ab_min, 0.0)
    s = ab_min[..., None] + span[..., None] * xs
    inv_2ab = 0.5 / np.maximum(a * b, 1e-300)
    mu = (s * s - a[..., None] ** 2 - b[..., None] ** 2) * inv_2ab[..., None]
    wt = (span * inv_2ab)[..., None] * ws * s
    gs = np.where(active[..., None], np.exp(-0.5 * (l * s) ** 2), 0.0)
    gab = np.exp(-0.5 * l * l * (a * a + b * b))
    G0 = np.sum(wt * gs, axis=-1)
    G1 = np.sum(wt * mu * gs, axis=-1)
    G2 = np.sum(wt * (mu ** 2) * gs, axis=-1)
    G3 = np.sum(wt * (mu ** 3) * gs, axis=-1)
    H0 = np.sum(wt * (gs * gs), axis=-1)
    H2 = np.sum(wt * (mu ** 2) * (gs * gs), axis=-1)
    m1, m3 = G1, G3
    q0 = H0 - 2.0 * gab * G0 + gab * gab
    q2 = H2 - 2.0 * gab * G2 + gab * gab / 3.0
    small = (l * l * a * b < 0.15) & (l * l * (a * a + b * b) < 40.0)
    if np.any(small):
        xu, wu = np.polynomial.legendre.leggauss(20)
        wu = 0.5 * wu
        as_ = a[small]
        bs_ = b[small]
        gabs = gab[small]
        ks = gabs[:, None] * np.expm1(-l * l * (as_ * bs_)[:, None] * xu[None, :])
        m1[small] = np.sum(wu * xu * ks, axis=-1)
        m3[small] = np.sum(wu * (xu ** 3) * ks, axis=-1)
        q0[small] = np.sum(wu * ks * ks, axis=-1)
        q2[small] = np.sum(wu * (xu ** 2) * ks * ks, axis=-1)
    return m1, m3, q0, q2


def moments_sharp_pair(a, b, kc: float, mode: str):
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    gab = ((a < kc) & (b < kc)).astype(float)
    s_lo = np.abs(a - b)
    s_hi = np.minimum(a + b, kc)
    ok = s_hi > s_lo
    inv_2ab = 0.5 / np.maximum(a * b, 1e-300)
    mh = np.where(ok, np.clip((s_hi * s_hi - a * a - b * b) * inv_2ab, -1.0, 1.0), -1.0)
    h0 = np.where(ok, 0.5 * (mh + 1.0), 0.0)
    h1 = np.where(ok, 0.25 * (mh ** 2 - 1.0), 0.0)
    h2 = np.where(ok, (mh ** 3 + 1.0) / 6.0, 0.0)
    h3 = np.where(ok, (mh ** 4 - 1.0) / 8.0, 0.0)
    if mode == "sharp_f":
        # K_S = h - gab, K_S^2 = (1 - 2 gab) h + gab
        return h1, h3, (1.0 - 2.0 * gab) * h0 + gab, (1.0 - 2.0 * gab) * h2 + gab / 3.0
    # sharp_p: K_P = h * (1 - gab), K_P^2 = K_P
    m = 1.0 - gab
    return m * h1, m * h3, m * h0, m * h2


def _Q_reg1_sharp(p, q, kc: float):
    """Exact (13 Q0 + Q2)/15 for K_S = h - 1 on p < kc, q < kc (cancellation-free)."""
    ok = (p + q) > kc
    num = (kc - q) * (kc + q) - p * p
    mhi = np.where(ok, np.clip(num / np.maximum(2.0 * p * q, 1e-300), -1.0, 1.0), 1.0)
    return np.where(ok, (0.5 / 15.0) * (13.0 * (1.0 - mhi) + (1.0 - mhi ** 3) / 3.0), 0.0)


def _Q_gt_sharp(p, q, kc: float):
    """Exact (13 Q0 + Q2)/15 for K = 1[s < kc] with max(p,q) > kc (cancellation-free)."""
    d = np.abs(p - q)
    ok = d < kc
    one_plus_mh = np.where(ok, np.clip((kc - d) * (kc + d) / np.maximum(2.0 * p * q, 1e-300), 0.0, 2.0), 0.0)
    mh = one_plus_mh - 1.0
    q0 = 0.5 * one_plus_mh
    q2 = (mh ** 3 + 1.0) / 6.0
    return np.where(ok, (13.0 * q0 + q2) / 15.0, 0.0)


def exact_S12_sharp(spec_fn, kc: float, kmin: float, kmax: float, mode: str,
                    nt: int = 96, nw: int = 48) -> float:
    """Exact desingularized (p, q) quadrature using analytical angular moments.

    Eliminates BOTH the p ~ q >> kc thin-strip error AND the p ~ s ~ kc, q -> 0
    IR sweeping quadrature error using q = kc * t^3 and v = p - q.
    """
    total = 0.0
    xt, wt = gl01(nt)
    xw, ww = gl01(nw)
    # Region 1: p < kc, q < kc (sharp_f only; K_S^2 = 1 - h)
    if mode == "sharp_f" and kc > kmin:
        p_hi = min(kc, kmax)
        half = 0.5 * kc
        if p_hi > half:
            p_lo_a = max(kmin, kc - p_hi)
            if half > p_lo_a:
                t0, t1 = (p_lo_a / kc) ** (1.0 / 3.0), 0.5 ** (1.0 / 3.0)
                t = t0 + (t1 - t0) * xt
                dt = (t1 - t0) * wt
                p = kc * t ** 3
                dp = 3.0 * kc * t ** 2 * dt
                q_lo = np.maximum(kmin, kc - p[:, None])
                span = np.maximum(0.0, p_hi - q_lo)
                q = q_lo + span * xw[None, :]
                dq = span * ww[None, :]
                r1a = float(np.sum(dp * spec_fn(p) * np.sum(dq * spec_fn(q) * _Q_reg1_sharp(p[:, None], q, kc), axis=1)))
                total += 2.0 * r1a
            sp_c = p_hi - half
            p = half + sp_c * xt
            dp = sp_c * wt
            q = half + sp_c * xw
            dq = sp_c * ww
            total += float(np.sum(dp[:, None] * dq[None, :] * spec_fn(p[:, None]) * spec_fn(q[None, :]) * _Q_reg1_sharp(p[:, None], q[None, :], kc)))
    # Region 2: q < kc, p > kc (x2 symmetry for p < kc, q > kc)
    if kc > kmin and kmax > kc:
        t0, t1 = (kmin / kc) ** (1.0 / 3.0), 1.0
        t = t0 + (t1 - t0) * xt
        dt = (t1 - t0) * wt
        q = kc * t ** 3
        dq = 3.0 * kc * t ** 2 * dt
        p_hi = np.minimum(kmax, kc + q[:, None])
        span = np.maximum(0.0, p_hi - kc)
        p = kc + span * xw[None, :]
        dp = span * ww[None, :]
        r2 = float(np.sum(dq * spec_fn(q) * np.sum(dp * spec_fn(p) * _Q_gt_sharp(p, q[:, None], kc), axis=1)))
        total += 2.0 * r2
    # Region 3: p > kc, q > kc (x2 symmetry for q <= p; v = p - q in [0, min(kc, p - kc)])
    if kmax > kc:
        s0, s1 = math.log(max(1e-10 * kc, 1e-12)), math.log(kmax - kc)
        s = s0 + (s1 - s0) * xt
        ds = (s1 - s0) * wt
        ep = np.exp(s)
        p = kc + ep
        dp = ep * ds
        v_hi = np.minimum(kc, ep)
        v = v_hi[:, None] * xw[None, :]
        dv = v_hi[:, None] * ww[None, :]
        q = p[:, None] - v
        r3 = float(np.sum(dp * spec_fn(p) * np.sum(dv * spec_fn(q) * _Q_gt_sharp(p[:, None], q, kc), axis=1)))
        total += 2.0 * r3
    return total


def two_loop_var(kind: str, spec_fn, param: float, kmin: float, kmax: float,
                 n_low: int = 80, n_high: int = 100) -> dict:
    """Compute exact 6-diagram 2-loop Gaussian-field variance <Pi_l^2>_G.

    For Gaussian filter (param = l): smooth piecewise GL grid works to 6+ digits.
    For sharp filters (param = kc): exact (p, s, q) quadrature is used for I12,
    and split GL grids around kc are used for the smooth I34 and I56 cross-terms.
    """
    if kind == "gauss":
        l = param
        p1, d1 = seg_grid(max(kmin, 1e-5 / l), min(0.3 / l, kmax), n_low // 2, True)
        p2, d2 = seg_grid(max(0.3 / l, kmin), min(4.0 / l, kmax), n_low, False)
        p3, d3 = seg_grid(max(4.0 / l, kmin), min(kmax, 20.0 / l), n_high, True)
        p4, d4 = seg_grid(max(20.0 / l, kmin), kmax, max(20, n_high // 2), True)
        kgrid = np.concatenate([p1, p2, p3, p4])
        dk = np.concatenate([d1, d2, d3, d4])
        Gk = np.exp(-0.5 * (l * kgrid) ** 2)
        Ek = spec_fn(kgrid) * dk
        m1, m3, q0, q2 = moments_gauss(kgrid[:, None], kgrid[None, :], l=l)
        J2 = float(np.sum(kgrid ** 2 * Gk ** 2 * Ek))
        S12 = float(np.sum(Ek[:, None] * Ek[None, :] * (13.0 * q0 + q2) / 15.0))
        I12 = J2 * S12
    else:
        kc = param
        lo1, dlo1 = seg_grid(max(kmin, 1e-5 * kc), min(kc, kmax), n_low, True)
        hi1, dhi1 = seg_grid(max(kc, kmin), min(kmax, 10.0 * kc), n_high, True)
        hi2, dhi2 = seg_grid(max(10.0 * kc, kmin), kmax, max(30, n_high // 2), True)
        kgrid = np.concatenate([lo1, hi1, hi2])
        dk = np.concatenate([dlo1, dhi1, dhi2])
        Gk = (kgrid < kc).astype(float)
        Ek = spec_fn(kgrid) * dk
        m1, m3, _, _ = moments_sharp_pair(kgrid[:, None], kgrid[None, :], kc=kc, mode=kind)
        J2 = float(np.sum(kgrid ** 2 * Gk ** 2 * Ek))
        S12 = exact_S12_sharp(spec_fn, kc=kc, kmin=kmin, kmax=kmax, mode=kind)
        I12 = J2 * S12

    g1 = -0.5 * (m1 - m3)
    g2 = m1 + g1
    wG = kgrid * Gk * Ek
    A1 = wG @ g1
    A2 = wG @ g2
    I34 = float(np.sum(Ek * (6.0 * A1 * A1 + 2.0 * A1 * A2)))
    I56 = float(np.sum(Ek * (2.0 * A1 * A1 + 6.0 * A1 * A2)))
    return {"I12": I12, "I34": I34, "I56": I56, "total": I12 + I34 + I56, "J2": J2, "S12": S12}


def exact_edqnm_calibration():
    """Exact 1-loop Kraichnan/Orszag/Verma energy flux integral J (alpha = 5/3)."""
    xv, wv = gl01(140)
    xw, ww = gl01(140)
    J = 0.0
    for vi, dvi in zip(xv, wv):
        if vi < 1e-12:
            continue
        w0, w1 = 1.0 - vi, 1.0 + vi
        wi = w0 + (w1 - w0) * xw
        dwi = (w1 - w0) * ww
        x = (vi * vi + wi * wi - 1.0) / (2.0 * vi * wi)
        y = (1.0 + wi * wi - vi * vi) / (2.0 * wi)
        z = (1.0 + vi * vi - wi * wi) / (2.0 * vi)
        ker = (x * y + z ** 3) * (vi ** (-5.0 / 3.0) - vi * vi) * wi ** (-8.0 / 3.0) / (1.0 + vi ** (2.0 / 3.0) + wi ** (2.0 / 3.0))
        J += dvi * math.log(1.0 / vi) * float(np.sum(dwi * ker))
    cal = {}
    for ck in [1.4, 1.5, 1.6, 1.7]:
        mu0 = ck ** 2 * J
        lam0 = ck ** 1.5 * J / math.sqrt(0.75)
        cal[f"CK_{ck:.1f}"] = {"mu0_over_eps_1_3": mu0, "pouquet_lambda": lam0}
    return {"J_kraichnan_edqnm": J, "calibrations": cal}


def forensic_audit_2004():
    """Extracted EPS points from arXiv:2004.14453 Fig. 4 & Cauchy-Schwarz check."""
    # Exact values parsed from VARR_HD0.eps, SKEW_HD0.eps, FLAT_HD0.eps
    qs = [2, 4, 8, 16, 32, 64, 128, 256]
    var_s = [13.1149, 10.3260, 9.6592, 12.3348, 18.8159, 22.1989, 11.6282, 1.7688]
    var_g = [1.3648, 1.4210, 1.5878, 2.1293, 2.7510, 2.6299, 1.4035, 0.3702]
    skew_s = [0.1083, 0.5704, 0.7329, 1.0083, 1.0771, 1.3129, 1.9444, 3.5958]
    skew_g = [1.0688, 2.5141, 3.4804, 4.6348, 6.1720, 9.1840, 14.9186, 22.8812]
    kurt_s = [4.8620, 5.9217, 7.5914, 11.5982, 18.4495, 40.2207, 145.6764, 1061.0436]
    kurt_g_plot = [0.0631, 0.3325, 0.7629, 1.4643, 1.9545, 3.3289, 10.1014, 86.7352]
    rows = []
    for i, q in enumerate(qs):
        cs_lb = skew_g[i] ** 2 + 1.0
        ratio = var_s[i] / var_g[i]
        kurt_g_rec = kurt_g_plot[i] * ratio ** 2
        assert kurt_g_plot[i] < cs_lb
        assert kurt_g_rec > cs_lb
        rows.append({
            "q": q,
            "var_sharp": var_s[i],
            "var_gauss": var_g[i],
            "var_ratio_s_over_g": ratio,
            "skew_sharp": skew_s[i],
            "skew_gauss": skew_g[i],
            "kurt_sharp": kurt_s[i],
            "kurt_gauss_plotted": kurt_g_plot[i],
            "cauchy_schwarz_lb_gauss": cs_lb,
            "violation_factor": cs_lb / kurt_g_plot[i],
            "kurt_gauss_rescaled_by_var_ratio_sq": kurt_g_rec,
            "margin_above_cs_lb": kurt_g_rec / cs_lb,
        })
    return rows


def main():
    out_dir = Path(__file__).resolve().parent / "data"
    out_dir.mkdir(exist_ok=True)
    CK = 1.6

    clark = exact_clark_theorem()
    print("=== THEOREM 2: EXACT CLARK MODEL (GAUSSIAN FIELD) ===")
    print(f"  E[Pi_S^2]/J2^3 = {clark['E_PiS2_over_J2_3']}, E[Pi_O^2]/J2^3 = {clark['E_PiO2_over_J2_3']}, E[Pi^2]/J2^3 = {clark['E_Pi2_over_J2_3']} ({clark['E_Pi2_over_J2_3_float']:.6f})")
    print(f"  E[Pi^4]/J2^6   = {clark['E_Pi4_over_J2_6']} ({clark['E_Pi4_over_J2_6_float']:.6f})")
    print(f"  Exact Flatness = {clark['flatness_clark_exact']} ({clark['flatness_clark_float']:.6f})")
    print(f"  K41 (C_K=1.6)  = {clark['k41_CK1p6_var_over_eps2']:.6f} eps^2")

    k41 = lambda x: CK * x ** (-5.0 / 3.0)
    print("\n=== THEOREM 3: PURE K41 2-LOOP GAUSSIAN VARIANCE (C_K=1.6, eps=1) ===")
    conv = {}
    for lo, hi in [(1e-2, 1e2), (1e-3, 1e3), (1e-4, 1e4), (1e-5, 1e5)]:
        g = two_loop_var("gauss", k41, 1.0, lo, hi)
        sf = two_loop_var("sharp_f", k41, 1.0, lo, hi)
        sp_ = two_loop_var("sharp_p", k41, 1.0, lo, hi)
        key = f"{lo:.0e}_{hi:.0e}"
        conv[key] = {"gauss": g, "sharp_f": sf, "sharp_p": sp_,
                     "ratio_fsfs_over_gauss": sf["total"] / g["total"],
                     "ratio_psfs_over_gauss": sp_["total"] / g["total"]}
        print(f"  [{lo:.0e},{hi:.0e}]: G={g['total']:.6f} (I12={g['I12']:.5f} I34={g['I34']:.5f} I56={g['I56']:.5f}) "
              f"| Sf={sf['total']:.5f} (I12={sf['I12']:.5f} I34={sf['I34']:.5f} I56={sf['I56']:.5f}) "
              f"| Sp={sp_['total']:.5f} | Sf/G={sf['total']/g['total']:.2f} Sp/G={sp_['total']/g['total']:.2f}")

    print("\n=== SPECTRAL-SLOPE SCAN (E(k)=k^(-alpha), k in [1e-3, 1e3], l=kc=1) ===")
    slope_scan = []
    for alpha in [1.0, 1.3, 1.5, 5.0 / 3.0, 2.0, 2.3, 2.6]:
        spec_a = lambda x, a=alpha: x ** (-a)
        g = two_loop_var("gauss", spec_a, 1.0, 1e-3, 1e3, 60, 80)
        sf = two_loop_var("sharp_f", spec_a, 1.0, 1e-3, 1e3, 60, 80)
        sp_ = two_loop_var("sharp_p", spec_a, 1.0, 1e-3, 1e3, 60, 80)
        row = {"alpha": alpha, "G": g["total"], "Sf": sf["total"], "Sp": sp_["total"],
               "Sf_over_G": sf["total"] / g["total"], "Sp_over_G": sp_["total"] / g["total"]}
        slope_scan.append(row)
        print(f"  alpha={alpha:.3f}: G={g['total']:.5f} | Sf={sf['total']:.5f} | Sp={sp_['total']:.5f} | Sf/G={row['Sf_over_G']:.2f}")

    print("\n=== FINITE-Re POPE SPECTRUM vs ALEXAKIS-CHIBBARO (2004.14453, Re=2000) ===")
    eta = (5e-4 ** 3 / 1.0) ** 0.25
    pope = lambda x: CK * x ** (-5.0 / 3.0) * np.exp(-5.2 * ((x * eta) ** 4 + 0.40 ** 4) ** 0.25 + 5.2 * 0.40)
    ac_rows = forensic_audit_2004()
    finite_re = []
    for r in ac_rows:
        q = float(r["q"])
        g = two_loop_var("gauss", pope, 1.0 / q, 1.0, 341.0, 50, 70)
        sf = two_loop_var("sharp_f", pope, q, 1.0, 341.0, 50, 70)
        sp_ = two_loop_var("sharp_p", pope, q, 1.0, 341.0, 50, 70)
        rec = {
            "q": int(q), "q_eta": q * eta,
            "G_thy": g["total"], "Sf_thy": sf["total"], "Sp_thy": sp_["total"],
            "G_dns": r["var_gauss"], "Sf_dns": r["var_sharp"],
            "ratio_G_dns_over_thy": r["var_gauss"] / g["total"],
            "ratio_Sf_dns_over_thy": r["var_sharp"] / sf["total"],
            "Sf_over_G_thy": sf["total"] / g["total"],
            "Sf_over_G_dns": r["var_ratio_s_over_g"],
        }
        finite_re.append(rec)
        print(f"  q={int(q):3d} (q*eta={q*eta:.3f}): G={g['total']:.4f} (DNS={r['var_gauss']:.3f}, x{rec['ratio_G_dns_over_thy']:.2f}) "
              f"| Sf={sf['total']:.4f} (DNS={r['var_sharp']:.3f}, x{rec['ratio_Sf_dns_over_thy']:.2f}) "
              f"| Sp={sp_['total']:.4f} | Sf/G={rec['Sf_over_G_thy']:.2f} (DNS={r['var_ratio_s_over_g']:.2f})")

    print("\n=== MATCHED FINITE-BOX H1 (k in [1, 341], C_K=1.6) SHARP P-SFS ===")
    h1_box = {}
    for kc in [3, 5, 7, 9, 12, 20, 30, 40]:
        rp = two_loop_var("sharp_p", k41, float(kc), 1.0, 341.0, 80, 100)
        h1_box[str(kc)] = rp
        print(f"  kc={kc:2d}: Var_G^P={rp['total']:.5f} (I12={rp['I12']:.5f}, I34={rp['I34']:.5f}, I56={rp['I56']:.5f})")

    edqnm = exact_edqnm_calibration()
    print("\n=== THEOREM 4: EXACT 1-LOOP EDQNM FLUX CALIBRATION ===")
    print(f"  J_EDQNM = {edqnm['J_kraichnan_edqnm']:.6f}")
    for k, v in edqnm["calibrations"].items():
        print(f"  {k}: mu0/eps^(1/3) = {v['mu0_over_eps_1_3']:.5f}, Pouquet lambda = {v['pouquet_lambda']:.4f}")

    print("\n=== FORENSIC CAUCHY-SCHWARZ AUDIT (arXiv:2004.14453 Fig. 4 FLAT_HD0.eps) ===")
    for r in ac_rows:
        print(f"  q={r['q']:3d}: Kurt_g(plot)={r['kurt_gauss_plotted']:7.4f} < S_g^2+1={r['cauchy_schwarz_lb_gauss']:6.2f} "
              f"(viol {r['violation_factor']:4.1f}x) | rescaled*(Vs/Vg)^2={r['kurt_gauss_rescaled_by_var_ratio_sq']:7.2f} "
              f"({r['margin_above_cs_lb']:.2f}x above LB)")

    payload = {
        "CK": CK,
        "clark_theorem": clark,
        "k41_2loop_convergence": conv,
        "slope_scan_unit_CK": slope_scan,
        "finite_re_pope_vs_2004": finite_re,
        "h1_finite_box_psfs": h1_box,
        "edqnm_calibration": edqnm,
        "forensic_2004_fig4": ac_rows,
    }
    (out_dir / "theory_results.json").write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\nSaved {out_dir / 'theory_results.json'}")


if __name__ == "__main__":
    main()
