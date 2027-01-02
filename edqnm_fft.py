#!/usr/bin/env python3
"""3D FFT Gaussian-field verification and 1-loop EDQNM closure for PC-11217.

Evaluates:
  1. Direct 3D FFT ensemble verification of Theorem 3 (exact 2-loop Gaussian
     variance <Pi_l^2>_G) on a finite isotropic band E(k) = C_K k^(-5/3),
     comparing discrete-mode analytic sum vs ensemble FFT for Gaussian F-SFS,
     Sharp F-SFS, and Sharp P-SFS. Also measures exact kinematic flatness
     F_Pi^G, backscatter fraction P(Pi < 0), and conditional variance <Pi^2|S^2>_G.
  2. First-principles 1-loop Navier-Stokes EDQNM closure u = u^(0) + u^(1)
     using BOTH:
       (a) exact Markovianized triad damping theta_{kpq} = 1/(mu_k + mu_p + mu_q)
           via log-time Gauss-Legendre Laplace quadrature:
             u^(1)(k) = int_0^inf dt e^{-mu_k t} P[-(u^(t).grad) u^(t)]
       (b) single-leg damping 1/mu_k for closure-sensitivity comparison.
     Measures exact mean flux <Pi^(1)>, central 3rd moment <dPi^3>, and
     calibrated skewness S_Pi^(1) = (3 Cov(Pi0^2, Pi1) / <Pi0^2>^(3/2)) / <Pi1>
     for Gaussian F-SFS, Sharp F-SFS, and Sharp P-SFS across resolutions
     N=64 (R=48) and N=96 (R=20) and scales q in {4, 6, 8, 12}.

Supports deterministic multi-process execution across realizations (--workers).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np


def make_grid(N: int):
    k1d = np.fft.fftfreq(N, d=1.0 / N)
    kx, ky, kz = np.meshgrid(k1d, k1d, k1d, indexing="ij")
    k2 = kx * kx + ky * ky + kz * kz
    k = np.sqrt(k2)
    ks = np.maximum(k, 1e-30)
    khat = np.stack([kx / ks, ky / ks, kz / ks], axis=0)
    kvec = np.stack([kx, ky, kz], axis=0)
    return k, khat, kvec


def fft3(f):
    return np.fft.fftn(f) / f.size


def ifft3(fh):
    return np.real(np.fft.ifftn(fh * fh.size))


def project(vh, khat):
    kd = np.sum(khat * vh, axis=0)
    out = vh - khat * kd[None, ...]
    out[:, 0, 0, 0] = 0.0
    return out


def adv_proj(uh, khat, kvec, deal):
    N = uh.shape[1]
    u = np.stack([ifft3(uh[i]) for i in range(3)], axis=0)
    adv = np.zeros((3, N, N, N), dtype=float)
    for i in range(3):
        for j in range(3):
            adv[i] += u[j] * ifft3(1j * kvec[j] * uh[i])
    adv_h = np.stack([fft3(adv[i]) * deal for i in range(3)], axis=0)
    return project(-adv_h, khat)


def edqnm_u1_laplace(uh0, khat, kvec, deal, mu_k, n_quad: int = 10):
    """Exact Laplace quadrature for theta_{kpq} = 1/(mu_k + mu_p + mu_q)."""
    mu_min = float(np.min(mu_k[mu_k > 0]))
    mu_max = float(np.max(mu_k))
    t_lo = 0.015 / mu_max
    t_hi = 14.0 / mu_min
    x, w = np.polynomial.legendre.leggauss(n_quad)
    lu_lo, lu_hi = math.log(t_lo), math.log(t_hi)
    lu = 0.5 * (lu_hi + lu_lo) + 0.5 * (lu_hi - lu_lo) * x
    dlu = 0.5 * (lu_hi - lu_lo) * w
    acc = np.zeros_like(uh0)
    for lui, dlui in zip(lu, dlu):
        ti = math.exp(float(lui))
        dt = ti * float(dlui)
        decay = np.exp(-mu_k * ti)
        uht = uh0 * decay[None, ...]
        rhs = adv_proj(uht, khat, kvec, deal)
        acc += (dt * decay[None, ...]) * rhs
    return acc


def flux_pair(uh0, uh1, G, kvec, mode: str):
    """Compute Pi0 and exact directional derivative Pi1 = d/da Pi[u0 + a u1]|_{a=0}."""
    N = uh0.shape[1]
    u0 = np.stack([ifft3(uh0[i]) for i in range(3)], axis=0)
    u1 = np.stack([ifft3(uh1[i]) for i in range(3)], axis=0)
    ub0_h = uh0 * G[None, ...]
    ub1_h = uh1 * G[None, ...]
    ub0 = np.stack([ifft3(ub0_h[i]) for i in range(3)], axis=0)
    ub1 = np.stack([ifft3(ub1_h[i]) for i in range(3)], axis=0)
    Pi0 = np.zeros((N, N, N), dtype=float)
    Pi1 = np.zeros((N, N, N), dtype=float)
    S2 = np.zeros((N, N, N), dtype=float)
    for i in range(3):
        for j in range(i, 3):
            b0 = ub0[i] * ub0[j]
            b1 = ub0[i] * ub1[j] + ub1[i] * ub0[j]
            if mode == "psfs":
                t0 = ifft3(fft3(u0[i] * u0[j] - b0) * G)
                t1 = ifft3(fft3(u0[i] * u1[j] + u1[i] * u0[j] - b1) * G)
            else:
                t0 = ifft3(fft3(u0[i] * u0[j]) * G) - b0
                t1 = ifft3(fft3(u0[i] * u1[j] + u1[i] * u0[j]) * G) - b1
            s0 = 0.5 * (ifft3(1j * kvec[j] * ub0_h[i]) + ifft3(1j * kvec[i] * ub0_h[j]))
            s1 = 0.5 * (ifft3(1j * kvec[j] * ub1_h[i]) + ifft3(1j * kvec[i] * ub1_h[j]))
            w = 1.0 if i == j else 2.0
            Pi0 -= w * s0 * t0
            Pi1 -= w * (s1 * t0 + s0 * t1)
            S2 += w * s0 * s0
    return Pi0, Pi1, S2


def _worker_init(N: int, qs: list[float], CK: float, run_laplace: bool, n_quad: int, cond_bins: bool):
    global _CTX
    k, khat, kvec = make_grid(N)
    kmax = N // 3
    deal = (k <= kmax).astype(float)
    ks = np.maximum(k, 1e-30)
    Ek_m = np.where((k >= 1.0) & (k <= kmax), CK * ks ** (-5.0 / 3.0), 0.0) / (4.0 * np.pi * ks ** 2)
    Ek_m[0, 0, 0] = 0.0
    sqrt_Ek = np.sqrt(Ek_m)
    mu0 = CK ** 2 * 0.1903643467015671
    mu_k = np.where(k > 0, mu0 * ks ** (2.0 / 3.0), 1.0)
    filters = []
    for q in qs:
        filters.append((f"gauss_q{q:g}", np.exp(-0.5 * (k / q) ** 2), "fsfs", q))
        filters.append((f"sharp_f_q{q:g}", (k < q).astype(float), "fsfs", q))
        filters.append((f"sharp_p_q{q:g}", (k < q).astype(float), "psfs", q))
    edges = np.array([0.0, 0.3, 0.6, 1.0, 1.5, 2.2, 3.2, 5.0, 1e9])
    _CTX = (N, khat, kvec, deal, sqrt_Ek, mu_k, filters, run_laplace, n_quad, cond_bins, edges)


def _run_one(seed_r: int):
    N, khat, kvec, deal, sqrt_Ek, mu_k, filters, run_laplace, n_quad, cond_bins, edges = _CTX
    rng = np.random.default_rng(seed_r)
    w = np.stack([rng.normal(size=(N, N, N)) for _ in range(3)], axis=0)
    wh = np.fft.fftn(w, axes=(1, 2, 3)) / (N ** 1.5)
    uh0 = project(wh, khat) * sqrt_Ek[None, ...]
    u2 = float(np.sum(np.abs(uh0) ** 2))
    uh1_s1 = adv_proj(uh0, khat, kvec, deal) / mu_k[None, ...]
    uh1_lap = edqnm_u1_laplace(uh0, khat, kvec, deal, mu_k, n_quad=n_quad) if run_laplace else None
    out = {}
    for name, G, mode, _ in filters:
        p0, p1_s1, s2 = flux_pair(uh0, uh1_s1, G, kvec, mode)
        m2 = float(np.mean(p0 * p0))
        m1s = float(np.mean(p1_s1))
        rec = {
            "m1_g": float(np.mean(p0)),
            "m2_g": m2,
            "m4_g": float(np.mean(p0 ** 4)),
            "neg_g": float(np.mean(p0 < 0.0)),
            "m1_s1": m1s,
            "m3_s1": 3.0 * (float(np.mean(p0 * p0 * p1_s1)) - m2 * m1s),
        }
        if run_laplace:
            _, p1_l, _ = flux_pair(uh0, uh1_lap, G, kvec, mode)
            m1l = float(np.mean(p1_l))
            rec["m1_lap"] = m1l
            rec["m3_lap"] = 3.0 * (float(np.mean(p0 * p0 * p1_l)) - m2 * m1l)
        if cond_bins:
            s2n = s2 / max(float(np.mean(s2)), 1e-30)
            idx = np.clip(np.digitize(s2n.ravel(), edges) - 1, 0, len(edges) - 2)
            rec["cnt"] = np.bincount(idx, minlength=len(edges) - 1).tolist()
            rec["p2"] = np.bincount(idx, weights=(p0 * p0).ravel(), minlength=len(edges) - 1).tolist()
            rec["p1"] = np.bincount(idx, weights=p1_s1.ravel(), minlength=len(edges) - 1).tolist()
        out[name] = rec
    return u2, out


def run_ensemble(N: int, R: int, qs: list[float], seed: int, CK: float = 1.6,
                 run_laplace: bool = True, n_quad: int = 12, cond_bins: bool = False,
                 workers: int = 1):
    t0 = time.time()
    k, _, _ = make_grid(N)
    kmax = N // 3
    ks = np.maximum(k, 1e-30)
    Ek_m = np.where((k >= 1.0) & (k <= kmax), CK * ks ** (-5.0 / 3.0), 0.0) / (4.0 * np.pi * ks ** 2)
    Ek_m[0, 0, 0] = 0.0
    mu0 = CK ** 2 * 0.1903643467015671
    fnames = []
    for q in qs:
        fnames.append((f"gauss_q{q:g}", q))
        fnames.append((f"sharp_f_q{q:g}", q))
        fnames.append((f"sharp_p_q{q:g}", q))

    seeds = [seed + r * 10007 for r in range(R)]
    if workers > 1:
        with ProcessPoolExecutor(
            max_workers=workers,
            initializer=_worker_init,
            initargs=(N, qs, CK, run_laplace, n_quad, cond_bins),
        ) as ex:
            results = list(ex.map(_run_one, seeds))
    else:
        _worker_init(N, qs, CK, run_laplace, n_quad, cond_bins)
        results = [_run_one(s) for s in seeds]

    u2_list = [x[0] for x in results]
    edges = np.array([0.0, 0.3, 0.6, 1.0, 1.5, 2.2, 3.2, 5.0, 1e9])
    acc = {nm: {
        "m1_g": [], "m2_g": [], "m4_g": [], "neg_g": [],
        "m1_s1": [], "m3_s1": [], "m1_lap": [], "m3_lap": [],
    } for nm, _ in fnames}
    cond_cnt = {nm: np.zeros(len(edges) - 1) for nm, _ in fnames}
    cond_p2 = {nm: np.zeros(len(edges) - 1) for nm, _ in fnames}
    cond_p1 = {nm: np.zeros(len(edges) - 1) for nm, _ in fnames}
    for _, res_r in results:
        for nm, _ in fnames:
            rr = res_r[nm]
            for kk in ("m1_g", "m2_g", "m4_g", "neg_g", "m1_s1", "m3_s1"):
                acc[nm][kk].append(rr[kk])
            if run_laplace:
                acc[nm]["m1_lap"].append(rr["m1_lap"])
                acc[nm]["m3_lap"].append(rr["m3_lap"])
            if cond_bins:
                cond_cnt[nm] += np.array(rr["cnt"])
                cond_p2[nm] += np.array(rr["p2"])
                cond_p1[nm] += np.array(rr["p1"])

    dt = time.time() - t0
    out = {
        "N": N, "kmax": kmax, "R": R, "seed": seed, "CK": CK, "mu0": mu0,
        "n_quad_laplace": n_quad if run_laplace else 0,
        "u2_mean": float(np.mean(u2_list)), "u2_disc_expected": float(2.0 * np.sum(Ek_m)),
        "wall_s": round(dt, 2), "filters": {},
    }
    print(f"\n=== N={N}^3 (kmax={kmax}), R={R}, seed={seed}, workers={workers}, wall={dt:.1f}s, <u^2>={out['u2_mean']:.4f} (exp {out['u2_disc_expected']:.4f}) ===", flush=True)
    for name, q in fnames:
        d = acc[name]
        m2 = float(np.mean(d["m2_g"]))
        m2_se = float(np.std(d["m2_g"], ddof=1) / math.sqrt(R))
        m4 = float(np.mean(d["m4_g"]))
        flat = m4 / (m2 * m2)
        m1s = float(np.mean(d["m1_s1"]))
        m3s = float(np.mean(d["m3_s1"]))
        m3s_se = float(np.std(d["m3_s1"], ddof=1) / math.sqrt(R))
        sk_s1 = m3s / (m2 ** 1.5)
        sk_s1_cal = sk_s1 / m1s if abs(m1s) > 1e-9 else 0.0
        rec = {
            "q": q,
            "gauss_mean": float(np.mean(d["m1_g"])),
            "gauss_var": m2, "gauss_var_se": m2_se,
            "gauss_flat": flat,
            "gauss_backscatter_frac": float(np.mean(d["neg_g"])),
            "s1_mean_flux": m1s,
            "s1_dPi3": m3s, "s1_dPi3_se": m3s_se,
            "s1_skew_raw": sk_s1,
            "s1_skew_calibrated_eps1": sk_s1_cal,
        }
        line = (f"  {name:14s}: Var_G={m2:.5f}+/-{m2_se:.5f} Flat_G={flat:5.2f} P(<0)={rec['gauss_backscatter_frac']:.4f} "
                f"| s1: <Pi1>={m1s:+.4f} Sk_cal={sk_s1_cal:+.3f}")
        if run_laplace:
            m1l = float(np.mean(d["m1_lap"]))
            m3l = float(np.mean(d["m3_lap"]))
            m3l_se = float(np.std(d["m3_lap"], ddof=1) / math.sqrt(R))
            sk_l = m3l / (m2 ** 1.5)
            sk_l_cal = sk_l / m1l if abs(m1l) > 1e-9 else 0.0
            rec.update({
                "lap_mean_flux": m1l,
                "lap_dPi3": m3l, "lap_dPi3_se": m3l_se,
                "lap_skew_raw": sk_l,
                "lap_skew_calibrated_eps1": sk_l_cal,
            })
            line += f" | lap: <Pi1>={m1l:+.4f} Sk_raw={sk_l:+.3f} Sk_cal={sk_l_cal:+.3f}"
        if cond_bins:
            rec["cond_edges"] = edges.tolist()
            rec["cond_var_G"] = [float(cond_p2[name][i] / cond_cnt[name][i]) if cond_cnt[name][i] > 0 else None for i in range(len(edges) - 1)]
            rec["cond_mean_s1"] = [float(cond_p1[name][i] / cond_cnt[name][i]) if cond_cnt[name][i] > 0 else None for i in range(len(edges) - 1)]
            rec["cond_counts"] = [int(x) for x in cond_cnt[name]]
        out["filters"][name] = rec
        print(line, flush=True)
    return out


def verify_analytic_vs_discrete_fft(N: int = 64, q: float = 6.0):
    from theory_exact import two_loop_var
    kmax = float(N // 3)
    band = lambda x: np.where((x >= 1.0) & (x <= kmax), 1.6 * x ** (-5.0 / 3.0), 0.0)
    res = {}
    for nm, param in [("gauss", 1.0 / q), ("sharp_f", q), ("sharp_p", q)]:
        r = two_loop_var(nm, band, param, 1.0, kmax, 60, 80)
        res[nm] = r
        print(f"  ANALYTIC band [1,{int(kmax)}] {nm:8s} q={q:g}: total={r['total']:.5f} (I12={r['I12']:.5f}, I34={r['I34']:.5f}, I56={r['I56']:.5f})", flush=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=int(os.environ.get("EDQNM_WORKERS", "1")))
    args = ap.parse_args()
    out_dir = Path(__file__).resolve().parent / "data"
    out_dir.mkdir(exist_ok=True)
    print(f"=== ANALYTIC BENCHMARKS FOR FINITE FFT BANDS (workers={args.workers}) ===", flush=True)
    an64_4 = verify_analytic_vs_discrete_fft(64, 4.0)
    an64_6 = verify_analytic_vs_discrete_fft(64, 6.0)
    an64_8 = verify_analytic_vs_discrete_fft(64, 8.0)
    an96_6 = verify_analytic_vs_discrete_fft(96, 6.0)
    an96_8 = verify_analytic_vs_discrete_fft(96, 8.0)
    an96_12 = verify_analytic_vs_discrete_fft(96, 12.0)

    res64 = run_ensemble(N=64, R=48, qs=[4.0, 6.0, 8.0], seed=20270102, run_laplace=True, n_quad=12, cond_bins=True, workers=args.workers)
    res96 = run_ensemble(N=96, R=20, qs=[6.0, 8.0, 12.0], seed=20270103, run_laplace=True, n_quad=10, cond_bins=True, workers=args.workers)

    payload = {
        "analytic_benchmarks": {
            "N64_q4": an64_4, "N64_q6": an64_6, "N64_q8": an64_8,
            "N96_q6": an96_6, "N96_q8": an96_8, "N96_q12": an96_12,
        },
        "fft_edqnm_N64": res64,
        "fft_edqnm_N96": res96,
    }
    (out_dir / "edqnm_fft_results.json").write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\nSaved {out_dir / 'edqnm_fft_results.json'}", flush=True)


if __name__ == "__main__":
    main()
