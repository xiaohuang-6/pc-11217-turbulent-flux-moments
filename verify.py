#!/usr/bin/env python3
"""Pure-stdlib verification suite for PC-11217 partial-result package."""

import collections
import copy
import gzip
import hashlib
import json
import math
import os
import statistics
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
EXPECTED_ORIG_SOLVE_SHA256 = "098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_gz_content(path):
    h = hashlib.sha256()
    with gzip.open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gz_json(name):
    with gzip.open(os.path.join(DATA, name), "rt", encoding="utf-8") as f:
        return json.load(f)


def sem(xs):
    return statistics.stdev(xs) / math.sqrt(len(xs)) if len(xs) > 1 else 0.0


def skew_kurt(m1, m2, m3, m4):
    mu2 = m2 - m1 * m1
    if mu2 <= 0.0:
        return 0.0, 0.0
    mu3 = m3 - 3.0 * m1 * m2 + 2.0 * m1 ** 3
    mu4 = m4 - 4.0 * m1 * m3 + 6.0 * m1 ** 2 * m2 - 3.0 * m1 ** 4
    return mu3 / (mu2 ** 1.5), mu4 / (mu2 ** 2)


def chi2_5_over_5_moments():
    # E[(chi^2_5 / 5)^q] = prod_{m=0}^{q-1} (1 + 2m/5)
    vals = []
    prod = 1.0
    for q in range(1, 7):
        prod *= 1.0 + 2.0 * (q - 1) / 5.0
        vals.append(prod)
    sk = math.sqrt(8.0 / 5.0)
    ku = 3.0 + 12.0 / 5.0
    return vals, sk, ku


def check_data_manifest():
    mpath = os.path.join(DATA, "manifest.json")
    manifest = json.load(open(mpath, "r", encoding="utf-8"))
    for rel, meta in sorted(manifest["files"].items()):
        fp = os.path.join(DATA, rel)
        assert os.path.isfile(fp), f"Missing data file: {rel}"
        sz = os.path.getsize(fp)
        dig = sha256_file(fp)
        assert sz == meta["bytes"], f"Size mismatch for {rel}: {sz} != {meta['bytes']}"
        assert dig == meta["sha256"], f"SHA-256 mismatch for {rel}: {dig} != {meta['sha256']}"
    orig_cpp_sha = sha256_gz_content(os.path.join(DATA, "solve.cpp.gz"))
    assert orig_cpp_sha == EXPECTED_ORIG_SOLVE_SHA256, f"Unexpected solve.cpp SHA-256: {orig_cpp_sha}"
    with gzip.open(os.path.join(DATA, "solve_fixed.cpp.gz"), "rt", encoding="utf-8") as f:
        fixed_src = f.read()
    assert "inv_with_dc(uub, uu_mean[pid]" in fixed_src, "Missing k=0 DC restoration in solve_fixed.cpp.gz"
    assert "non-positive mean subfilter stress trace" in fixed_src, "Missing <tau_ii> > 0 guard in solve_fixed.cpp.gz"
    return len(manifest["files"]), orig_cpp_sha


def check_analytic_baselines(analytic):
    m, sk, ku = chi2_5_over_5_moments()
    expected = [1.0, 1.4, 2.52, 5.544, 14.4144, 43.2432]
    for q in range(6):
        assert abs(m[q] - expected[q]) < 1e-12, f"chi2_5/5 M{q+1} mismatch: {m[q]} vs {expected[q]}"
    assert abs(sk - math.sqrt(8.0 / 5.0)) < 1e-12
    assert abs(ku - 5.4) < 1e-12
    for q in range(6):
        assert abs(analytic["chi2_5_over_5_M1_to_M6"][q] - m[q]) < 1e-10
    assert abs(analytic["chi2_5_over_5_skew"] - sk) < 1e-10
    assert abs(analytic["chi2_5_over_5_kurt"] - ku) < 1e-10
    return m, sk, ku


def analyze_original_ensemble():
    groups = collections.defaultdict(list)
    total = 0
    for shard in range(4):
        d = load_gz_json(f"orig_results_{shard}.json.gz")
        assert d["problem"] == "PC-11217"
        assert d["task"] == shard
        assert d["failed"] == 0
        assert len(d["cases"]) == 128
        for c in d["cases"]:
            assert not c.get("failed", False)
            assert c["reached_target"] is True
            groups[(c["case"], c["n"])].append(c)
            total += 1
    assert total == 512, f"Expected 512 runs, got {total}"
    assert len(groups) == 16, f"Expected 16 (case, n) groups, got {len(groups)}"

    max_div = 0.0
    max_budg = 0.0
    out_groups = {}
    for (ci, n), cs in sorted(groups.items()):
        assert len(cs) == 32
        nu = cs[0]["nu"]
        kf = cs[0]["kf"]
        kmax = (n - 1) // 3
        rep_dv, rep_ekbin, rep_keta, rep_tail, rep_ReL, rep_Relam, rep_pi = [], [], [], [], [], [], []
        rkeys = sorted(int(k) for k in cs[0]["samples"][-1]["dissipation_ball_moments"].keys())
        rep_m = {r: [[] for _ in range(6)] for r in rkeys}
        for c in cs:
            ss = c["samples"]
            for s in ss:
                max_div = max(max_div, s["div_max"])
                max_budg = max(max_budg, abs(s["budget_error"]))
            s0 = [s for s in ss if s["t"] < 8.0][-1]
            s1 = ss[-1]
            dv = (s1["viscous"] - s0["viscous"]) / (s1["t"] - s0["t"])
            rep_dv.append(dv)
            ss8 = [s for s in ss if s["t"] >= 8.0]
            ekb_vals, tail_vals, rel_vals, relam_vals, pi_vals = [], [], [], [], []
            for s in ss8:
                euk = s["Eu_k"]
                k2e = [k * k * e for k, e in enumerate(euk)]
                ekb = 2.0 * nu * sum(k2e)
                ekb_vals.append(ekb)
                mx = max(k2e)
                tail_vals.append(k2e[kmax] / mx if mx > 0 else 0.0)
                Ek = s["Ek"]
                u_rms = math.sqrt(2.0 * Ek / 3.0)
                L_int = (3.0 * math.pi / (4.0 * Ek)) * sum(e / k for k, e in enumerate(euk) if k > 0)
                rel_vals.append(u_rms * L_int / nu)
                lam = math.sqrt(15.0 * nu * u_rms * u_rms / ekb)
                relam_vals.append(u_rms * lam / nu)
                pi_vals.append(s["Pi_below_forcing"])
            rep_ekbin.append(statistics.mean(ekb_vals))
            rep_keta.append((dv / (nu ** 3)) ** 0.25)
            rep_tail.append(statistics.mean(tail_vals))
            rep_ReL.append(statistics.mean(rel_vals))
            rep_Relam.append(statistics.mean(relam_vals))
            rep_pi.append(statistics.mean(pi_vals))
            for r in rkeys:
                rk = str(r)
                for q in range(6):
                    rep_m[r][q].append(statistics.mean(s["dissipation_ball_moments"][rk][q] for s in ss8))

        dv_mean = statistics.mean(rep_dv)
        ekb_mean = statistics.mean(rep_ekbin)
        keta_mean = statistics.mean(rep_keta)
        km_ke = kmax / keta_mean
        if km_ke >= 1.2:
            tier = "resolved"
        elif km_ke >= 1.0:
            tier = "marginal"
        else:
            tier = "under_resolved"

        ball = {}
        for r in rkeys:
            m1_ratio = statistics.mean(rep_m[r][0]) / dv_mean
            Mq_reps = [[rep_m[r][q][i] / (rep_m[r][0][i] ** (q + 1)) for i in range(32)] for q in range(6)]
            ball[str(r)] = {
                "m1_over_dvis_dt": m1_ratio,
                "M_mean": [statistics.mean(Mq_reps[q]) for q in range(6)],
                "M_sem": [sem(Mq_reps[q]) for q in range(6)],
            }
        out_groups[f"c{ci}_n{n}"] = {
            "case": ci, "n": n, "kf": kf, "nu": nu, "kmax": kmax,
            "keta": keta_mean, "kmax_over_keta": km_ke,
            "tail_k2E": statistics.mean(rep_tail),
            "tier": tier,
            "dvis_dt": dv_mean, "eps_bin": ekb_mean,
            "eps_bin_over_dvis_dt": ekb_mean / dv_mean,
            "Re_L": statistics.mean(rep_ReL),
            "Re_lambda": statistics.mean(rep_Relam),
            "Pi_below_forcing": statistics.mean(rep_pi),
            "ball": ball,
        }
    return {
        "total_runs": total,
        "max_div": max_div,
        "max_budget_error": max_budg,
        "groups": out_groups,
    }


def validate_original_audit(orig):
    assert orig["total_runs"] == 512
    assert orig["max_div"] <= 2.0e-15, f"orig max_div too high: {orig['max_div']}"
    assert orig["max_budget_error"] <= 7.0e-3, f"orig max_budget_error exceeded: {orig['max_budget_error']}"
    resolved = sorted(k for k, v in orig["groups"].items() if v["tier"] == "resolved")
    marginal = sorted(k for k, v in orig["groups"].items() if v["tier"] == "marginal")
    under = sorted(k for k, v in orig["groups"].items() if v["tier"] == "under_resolved")
    assert resolved == ["c0_n96", "c4_n96"], f"Unexpected resolved groups: {resolved}"
    assert marginal == ["c0_n72", "c1_n96", "c4_n72", "c5_n96"], f"Unexpected marginal groups: {marginal}"
    assert len(under) == 10
    for k, g in orig["groups"].items():
        for rk, bv in g["ball"].items():
            assert 0.99 <= bv["m1_over_dvis_dt"] <= 1.01, f"Bad first-moment norm {k} r={rk}: {bv['m1_over_dvis_dt']}"
        if g["kf"] == 3:
            assert g["Pi_below_forcing"] < 0.0, f"Expected upscale flux (<0) for kf=3 {k}"
    # Integer-shell rounding downward bias at nu=0.012
    assert orig["groups"]["c0_n96"]["eps_bin_over_dvis_dt"] < 0.97
    assert orig["groups"]["c4_n96"]["eps_bin_over_dvis_dt"] < 0.98
    # n=72 vs n=96 matched-scale convergence check at r72=2 -> r96_eq=8/3
    for ci, max_pct in [(0, 1.5), (4, 1.5), (3, -20.0), (7, -18.0)]:
        s72 = orig["groups"][f"c{ci}_n72"]["ball"]["2"]["M_mean"][3]
        s96_2 = orig["groups"][f"c{ci}_n96"]["ball"]["2"]["M_mean"][3]
        s96_4 = orig["groups"][f"c{ci}_n96"]["ball"]["4"]["M_mean"][3]
        w = math.log((8.0 / 3.0) / 2.0) / math.log(2.0)
        interp = math.exp((1.0 - w) * math.log(s96_2) + w * math.log(s96_4))
        pct = 100.0 * (s72 - interp) / interp
        if max_pct > 0:
            assert abs(pct) <= max_pct, f"Resolved case {ci} M4 n72/n96 diff too large: {pct:.2f}%"
        else:
            assert pct <= max_pct, f"Under-resolved case {ci} M4 n72/n96 drop too small: {pct:.2f}%"


def analyze_diff_and_rk3():
    oq = load_gz_json("orig_quick_n24.json.gz")["cases"][0]
    ffe = load_gz_json("diff_fe_n24.json.gz")
    frk = load_gz_json("diff_rk3_n24.json.gz")
    fe0 = load_gz_json("dth_fe_dt1_eps0.json.gz")["samples"][-1]
    r10 = load_gz_json("dth_rk3_dt1_eps0.json.gz")["samples"][-1]
    r20 = load_gz_json("dth_rk3_dt2_eps0.json.gz")["samples"][-1]
    fef = load_gz_json("dth_fe_dt1_forced.json.gz")["samples"][-1]
    rkf = load_gz_json("dth_rk3_dt1_forced.json.gz")["samples"][-1]
    min_diff_tau_tr = float("inf")
    max_diff_tau_err = 0.0
    for fn in [
        "diff_fe_n24.json.gz", "diff_rk3_n24.json.gz",
        "dth_fe_dt1_eps0.json.gz", "dth_rk3_dt1_eps0.json.gz",
        "dth_rk3_dt2_eps0.json.gz", "dth_fe_dt1_forced.json.gz",
        "dth_rk3_dt1_forced.json.gz",
    ]:
        dd = load_gz_json(fn)
        max_diff_tau_err = max(max_diff_tau_err, dd["max_parseval_tau_err"])
        for s in dd["samples"]:
            for wk, fv in s["flux"].items():
                min_diff_tau_tr = min(min_diff_tau_tr, fv["tau_tr"])
                terr = abs(fv["tau_tr"] - fv["tau_tr_spec"]) / max(fv["tau_tr_spec"], 1e-30)
                max_diff_tau_err = max(max_diff_tau_err, terr)
    return {
        "orig_n24_Ek": oq["samples"][-1]["Ek"],
        "orig_n24_budg": oq["samples"][-1]["budget_error"],
        "orig_n24_steps": oq["steps"],
        "fixFE_n24_Ek": ffe["samples"][-1]["Ek"],
        "fixFE_n24_budg": ffe["samples"][-1]["budget_error"],
        "fixFE_n24_steps": ffe["steps"],
        "fixRK3_n24_Ek": frk["samples"][-1]["Ek"],
        "fixRK3_n24_budg": frk["samples"][-1]["budget_error"],
        "n48_eps0_FE_dt1_budg": fe0["budget_error"],
        "n48_eps0_RK3_dt1_budg": r10["budget_error"],
        "n48_eps0_RK3_dt2_budg": r20["budget_error"],
        "n48_eps0_FE_over_RK3": abs(fe0["budget_error"] / r10["budget_error"]),
        "n48_eps0_RK3_dt_over_dt2": abs(r10["budget_error"] / r20["budget_error"]),
        "n48_forced_FE_dt1_budg": fef["budget_error"],
        "n48_forced_RK3_dt1_budg": rkf["budget_error"],
        "n48_forced_FE_over_RK3": abs(fef["budget_error"] / rkf["budget_error"]),
        "min_diff_tau_tr": min_diff_tau_tr,
        "max_diff_tau_err": max_diff_tau_err,
    }


def validate_diff_and_rk3(rk):
    assert rk["orig_n24_steps"] == rk["fixFE_n24_steps"] == 18
    assert abs(rk["orig_n24_Ek"] - rk["fixFE_n24_Ek"]) <= 1.0e-9
    assert abs(rk["orig_n24_budg"] - rk["fixFE_n24_budg"]) <= 1.0e-8
    assert abs(rk["orig_n24_budg"] / rk["fixRK3_n24_budg"]) > 50.0
    assert 7.0 <= rk["n48_eps0_RK3_dt_over_dt2"] <= 8.5, f"RK3 dt/dt2 failed: {rk['n48_eps0_RK3_dt_over_dt2']}"
    assert rk["n48_eps0_FE_over_RK3"] > 200.0
    assert rk["n48_forced_FE_over_RK3"] > 60.0
    assert rk["min_diff_tau_tr"] > 0.0, f"Non-positive diff tau_tr: {rk['min_diff_tau_tr']}"
    assert rk["max_diff_tau_err"] < 5e-10, f"diff tau Parseval err too high: {rk['max_diff_tau_err']}"


def parse_selftest():
    kv = {}
    with open(os.path.join(DATA, "selftest_output.txt"), "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            for tok in line.split():
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    kv[k] = v
    assert kv.get("SELFTEST_PASS") == "1"
    # Parse line-by-line for repeated 'ratio'
    lines = [l.strip() for l in open(os.path.join(DATA, "selftest_output.txt"), "r", encoding="utf-8")]
    euler_r = float(lines[0].split("ratio=")[1])
    rk3_r = float(lines[1].split("ratio=")[1])
    fe_r = float(lines[2].split("ratio=")[1])
    sdiff = float(lines[3].split("=")[1])
    assert 7.8 <= euler_r <= 8.2
    assert 7.8 <= rk3_r <= 8.2
    assert 1.8 <= fe_r <= 2.2
    assert sdiff == 0.0
    assert float(kv["max_herm_err"]) == 0.0
    assert float(kv["max_div_err"]) < 1e-15
    assert float(kv["max_parseval_eps_err"]) < 1e-13
    assert float(kv["max_parseval_flux_err"]) < 1e-13
    assert float(kv["max_parseval_tau_err"]) < 1e-13
    return {"euler_ratio": euler_r, "rk3_ratio": rk3_r, "fe_ratio": fe_r}


FIXED_FILES = [
    "res_n48_nu024_kf2",
    "res_n48_nu016_kf2",
    "res_n64_nu024_kf2",
    "res_n64_nu016_kf2",
    "res_n64_nu016_kf3",
    "res_n96_nu012_kf2",
]


def analyze_fixed_ensembles():
    out = {}
    for key in FIXED_FILES:
        d = load_gz_json(f"{key}.json.gz")
        assert d["failed"] == 0
        runs = d["runs"]
        n = d["n"]
        kmax = (n - 1) // 3
        max_herm = max(r["max_herm_err"] for r in runs)
        max_div = max(r["max_div_err"] for r in runs)
        max_peps = max(r["max_parseval_eps_err"] for r in runs)
        max_pflux = max(r["max_parseval_flux_err"] for r in runs)
        max_ptau = max(r["max_parseval_tau_err"] for r in runs)
        max_budg = max(max(abs(s["budget_error"]) for s in r["samples"]) for r in runs)
        max_m1_err = 0.0
        max_flux_pars_err = 0.0
        max_gflux_pars_err = 0.0
        max_tau_tr_rel_err = 0.0
        max_gtau_tr_rel_err = 0.0
        min_tau_tr = float("inf")
        min_gtau_tr = float("inf")
        for r in runs:
            for s in r["samples"]:
                for rk, bv in s["ball"].items():
                    max_m1_err = max(max_m1_err, abs(bv["m"][0] - s["eps_nu"]) / s["eps_nu"])
                for wk, fv in s["flux"].items():
                    den = max(s["eps_nu"], abs(fv["spec"]), 1e-30)
                    max_flux_pars_err = max(max_flux_pars_err, abs(fv["m"][0] - fv["spec"]) / den)
                    min_tau_tr = min(min_tau_tr, fv["tau_tr"])
                    tden = max(fv["tau_tr_spec"], 1e-30)
                    max_tau_tr_rel_err = max(max_tau_tr_rel_err, abs(fv["tau_tr"] - fv["tau_tr_spec"]) / tden)
                for wk, fg in s["flux_gauss"].items():
                    gden = max(s["eps_nu"], abs(fg["spec"]), 1e-30)
                    max_gflux_pars_err = max(max_gflux_pars_err, abs(fg["m"][0] - fg["spec"]) / gden)
                    min_gtau_tr = min(min_gtau_tr, fg["tau_tr"])
                    tden = max(fg["tau_tr_spec"], 1e-30)
                    max_gtau_tr_rel_err = max(max_gtau_tr_rel_err, abs(fg["tau_tr"] - fg["tau_tr_spec"]) / tden)

        keta = statistics.mean(statistics.mean(s["keta"] for s in r["samples"]) for r in runs)
        tail = statistics.mean(statistics.mean(s["tail_k2E"] for s in r["samples"]) for r in runs)
        ReL = statistics.mean(statistics.mean(s["Re_L"] for s in r["samples"]) for r in runs)
        Relam = statistics.mean(statistics.mean(s["Re_lambda"] for s in r["samples"]) for r in runs)
        eps_nu = statistics.mean(statistics.mean(s["eps_nu"] for s in r["samples"]) for r in runs)
        eps_bin = statistics.mean(statistics.mean(s["eps_nu_bin"] for s in r["samples"]) for r in runs)
        eta_sites = n / (2.0 * math.pi * keta)

        ball = {}
        ball_gauss = {}
        rep_dm, rep_gm = {}, {}
        for rad in d["radii"]:
            rk = str(rad)
            dm = [[statistics.mean(s["ball"][rk]["m"][q] for s in r["samples"]) for q in range(6)] for r in runs]
            gm = [[statistics.mean(s["ball_gauss"][rk]["m"][q] for s in r["samples"]) for q in range(6)] for r in runs]
            rep_dm[rad] = dm
            rep_gm[rad] = gm
            dM = [[m[q] / (m[0] ** (q + 1)) for q in range(6)] for m in dm]
            gM = [[m[q] / (m[0] ** (q + 1)) for q in range(6)] for m in gm]
            dsk = [skew_kurt(*m[:4]) for m in dm]
            gsk = [skew_kurt(*m[:4]) for m in gm]
            dp5 = [statistics.mean(s["ball"][rk]["p5"] for s in r["samples"]) for r in runs]
            dp10 = [statistics.mean(s["ball"][rk]["p10"] for s in r["samples"]) for r in runs]
            gp5 = [statistics.mean(s["ball_gauss"][rk]["p5"] for s in r["samples"]) for r in runs]
            ball[rk] = {
                "r_over_eta": rad / eta_sites,
                "M_mean": [statistics.mean(x[q] for x in dM) for q in range(6)],
                "M_sem": [sem([x[q] for x in dM]) for q in range(6)],
                "skew": statistics.mean(x[0] for x in dsk),
                "skew_sem": sem([x[0] for x in dsk]),
                "kurt": statistics.mean(x[1] for x in dsk),
                "kurt_sem": sem([x[1] for x in dsk]),
                "p_gt5": statistics.mean(dp5),
                "p_gt10": statistics.mean(dp10),
            }
            ball_gauss[rk] = {
                "r_over_eta": rad / eta_sites,
                "M_mean": [statistics.mean(x[q] for x in gM) for q in range(6)],
                "skew": statistics.mean(x[0] for x in gsk),
                "kurt": statistics.mean(x[1] for x in gsk),
                "p_gt5": statistics.mean(gp5),
            }

        slopes = {}
        pairs = [(2, 4), (4, 8)] + ([(8, 16)] if 16 in d["radii"] else [])
        for r1, r2 in pairs:
            dns_t, gau_t, ex_t, ex_s = [], [], [], []
            for q in range(1, 6):
                sd = [
                    math.log((rep_dm[r2][i][q] / (rep_dm[r2][i][0] ** (q + 1))) / (rep_dm[r1][i][q] / (rep_dm[r1][i][0] ** (q + 1)))) / math.log(r2 / r1)
                    for i in range(len(runs))
                ]
                sg = [
                    math.log((rep_gm[r2][i][q] / (rep_gm[r2][i][0] ** (q + 1))) / (rep_gm[r1][i][q] / (rep_gm[r1][i][0] ** (q + 1)))) / math.log(r2 / r1)
                    for i in range(len(runs))
                ]
                sx = [a - b for a, b in zip(sd, sg)]
                dns_t.append(statistics.mean(sd))
                gau_t.append(statistics.mean(sg))
                ex_t.append(statistics.mean(sx))
                ex_s.append(sem(sx))
            slopes[f"{r1}_to_{r2}"] = {
                "dns_tau2_to_6": dns_t,
                "gauss_tau2_to_6": gau_t,
                "excess_tau2_to_6": ex_t,
                "excess_sem": ex_s,
            }

        flux = {}
        flux_gauss = {}
        for w in d["widths"]:
            wk = str(w)
            dm = [[statistics.mean(s["flux"][wk]["m"][q] for s in r["samples"]) for q in range(6)] for r in runs]
            gm = [[statistics.mean(s["flux_gauss"][wk]["m"][q] for s in r["samples"]) for q in range(6)] for r in runs]
            dsk = [skew_kurt(*m[:4]) for m in dm]
            gsk = [skew_kurt(*m[:4]) for m in gm]
            dneg = [statistics.mean(s["flux"][wk]["p_neg"] for s in r["samples"]) for r in runs]
            gneg = [statistics.mean(s["flux_gauss"][wk]["p_neg"] for s in r["samples"]) for r in runs]
            dvar = [(m[1] - m[0] ** 2) / (m[0] ** 2) for m in dm]
            dttr = [statistics.mean(s["flux"][wk]["tau_tr"] for s in r["samples"]) for r in runs]
            dttrs = [statistics.mean(s["flux"][wk]["tau_tr_spec"] for s in r["samples"]) for r in runs]
            gttr = [statistics.mean(s["flux_gauss"][wk]["tau_tr"] for s in r["samples"]) for r in runs]
            gttrs = [statistics.mean(s["flux_gauss"][wk]["tau_tr_spec"] for s in r["samples"]) for r in runs]
            flux[wk] = {
                "l_over_eta": w / eta_sites,
                "mean_over_eps": statistics.mean(m[0] for m in dm) / eps_nu,
                "var_over_mean2": statistics.mean(dvar),
                "var_over_mean2_sem": sem(dvar),
                "skew": statistics.mean(x[0] for x in dsk),
                "skew_sem": sem([x[0] for x in dsk]),
                "kurt": statistics.mean(x[1] for x in dsk),
                "kurt_sem": sem([x[1] for x in dsk]),
                "p_neg": statistics.mean(dneg),
                "p_neg_sem": sem(dneg),
                "tau_tr_mean": statistics.mean(dttr),
                "tau_tr_spec_mean": statistics.mean(dttrs),
            }
            flux_gauss[wk] = {
                "l_over_eta": w / eta_sites,
                "mean_over_eps": statistics.mean(m[0] for m in gm) / eps_nu,
                "skew": statistics.mean(x[0] for x in gsk),
                "kurt": statistics.mean(x[1] for x in gsk),
                "p_neg": statistics.mean(gneg),
                "tau_tr_mean": statistics.mean(gttr),
                "tau_tr_spec_mean": statistics.mean(gttrs),
            }

        out[key] = {
            "n": n, "nu": d["nu"], "kf": d["kf"], "reps": len(runs),
            "kmax": kmax, "keta": keta, "kmax_over_keta": kmax / keta,
            "tail_k2E": tail, "eta_sites": eta_sites,
            "Re_L": ReL, "Re_lambda": Relam,
            "eps_nu": eps_nu, "eps_bin_over_eps_nu": eps_bin / eps_nu,
            "max_budget_error": max_budg,
            "max_herm_err": max_herm, "max_div_err": max_div,
            "max_parseval_eps_err": max_peps, "max_parseval_flux_err": max_pflux,
            "max_parseval_tau_err": max_ptau,
            "max_m1_rel_err": max_m1_err,
            "max_flux_parseval_rel_err": max_flux_pars_err,
            "max_flux_gauss_parseval_rel_err": max_gflux_pars_err,
            "min_tau_tr": min_tau_tr, "min_gauss_tau_tr": min_gtau_tr,
            "max_tau_tr_rel_err": max_tau_tr_rel_err,
            "max_gauss_tau_tr_rel_err": max_gtau_tr_rel_err,
            "ball": ball, "ball_gauss": ball_gauss, "slopes": slopes,
            "flux": flux, "flux_gauss": flux_gauss,
        }
    return out


def validate_fixed_ensembles(fixed, orig):
    for key, e in fixed.items():
        assert e["max_herm_err"] < 1e-13, f"{key} herm_err: {e['max_herm_err']}"
        assert e["max_div_err"] < 1e-13, f"{key} div_err: {e['max_div_err']}"
        assert e["max_parseval_eps_err"] < 1e-12, f"{key} parseval_eps_err: {e['max_parseval_eps_err']}"
        assert e["max_parseval_flux_err"] < 1e-12, f"{key} parseval_flux_err: {e['max_parseval_flux_err']}"
        assert e["max_parseval_tau_err"] < 1e-12, f"{key} parseval_tau_err: {e['max_parseval_tau_err']}"
        assert e["max_budget_error"] < 5e-4, f"{key} budget_error: {e['max_budget_error']}"
        assert e["max_m1_rel_err"] < 5e-10, f"{key} m1 norm err: {e['max_m1_rel_err']}"
        assert e["max_flux_parseval_rel_err"] < 5e-10, f"{key} flux parseval err: {e['max_flux_parseval_rel_err']}"
        assert e["max_flux_gauss_parseval_rel_err"] < 5e-10, f"{key} gauss flux parseval err: {e['max_flux_gauss_parseval_rel_err']}"
        assert e["min_tau_tr"] > 0.0, f"{key} non-positive <tau_ii>: {e['min_tau_tr']}"
        assert e["min_gauss_tau_tr"] > 0.0, f"{key} non-positive gauss <tau_ii>: {e['min_gauss_tau_tr']}"
        assert e["max_tau_tr_rel_err"] < 5e-10, f"{key} tau_tr Parseval err: {e['max_tau_tr_rel_err']}"
        assert e["max_gauss_tau_tr_rel_err"] < 5e-10, f"{key} gauss tau_tr Parseval err: {e['max_gauss_tau_tr_rel_err']}"
        expected_eta_sites = e["n"] / (2.0 * math.pi * e["keta"])
        assert abs(e["eta_sites"] - expected_eta_sites) < 1e-12, f"{key} eta_sites mismatch: {e['eta_sites']} vs {expected_eta_sites}"
        g0 = e["ball_gauss"]["0"]
        assert abs(g0["M_mean"][1] - 1.4) / 1.4 < 0.05, f"{key} gauss M2 drift: {g0['M_mean'][1]}"
        for wk, fg in e["flux_gauss"].items():
            assert abs(fg["mean_over_eps"]) < 0.03, f"{key} w={wk} gauss flux mean: {fg['mean_over_eps']}"
            assert abs(fg["skew"]) < 0.15, f"{key} w={wk} gauss flux skew: {fg['skew']}"
            assert 0.47 <= fg["p_neg"] <= 0.53, f"{key} w={wk} gauss p_neg: {fg['p_neg']}"

    # Monotonic Re_lambda growth across 4 DNS-resolved ensembles (kmax/keta >= 1.34)
    order = ["res_n64_nu016_kf3", "res_n64_nu024_kf2", "res_n64_nu016_kf2", "res_n96_nu012_kf2"]
    for a, b in zip(order, order[1:]):
        ea, eb = fixed[a], fixed[b]
        assert ea["Re_lambda"] < eb["Re_lambda"]
        assert ea["kmax_over_keta"] >= 1.34 and eb["kmax_over_keta"] >= 1.34
        assert ea["ball"]["0"]["M_mean"][1] < eb["ball"]["0"]["M_mean"][1], f"M2 non-monotonic {a}->{b}"
        assert ea["ball"]["0"]["M_mean"][3] < eb["ball"]["0"]["M_mean"][3], f"M4 non-monotonic {a}->{b}"
        assert ea["ball"]["0"]["skew"] < eb["ball"]["0"]["skew"], f"skew non-monotonic {a}->{b}"
        assert ea["ball"]["0"]["kurt"] < eb["ball"]["0"]["kurt"], f"kurt non-monotonic {a}->{b}"
        assert ea["ball"]["0"]["p_gt5"] < eb["ball"]["0"]["p_gt5"], f"p_gt5 non-monotonic {a}->{b}"

    # Direct n=96 nu=0.012 match vs original PC-11217 Case 0 n=96
    f96 = fixed["res_n96_nu012_kf2"]
    o96 = orig["groups"]["c0_n96"]
    for rk in ["1", "2", "4", "8", "16"]:
        rel = abs(f96["ball"][rk]["M_mean"][1] - o96["ball"][rk]["M_mean"][1]) / o96["ball"][rk]["M_mean"][1]
        assert rel < 0.015, f"n96 M2 mismatch at r={rk}: {rel:.4f}"

    # Gaussian-averaging fraction in naive slope 4->8 at n=96
    sl = f96["slopes"]["4_to_8"]
    frac_tau2_gauss = sl["gauss_tau2_to_6"][0] / sl["dns_tau2_to_6"][0]
    frac_tau4_gauss = sl["gauss_tau2_to_6"][2] / sl["dns_tau2_to_6"][2]
    assert frac_tau2_gauss > 0.45, f"Gaussian tau2 fraction unexpectedly small: {frac_tau2_gauss}"
    assert frac_tau4_gauss > 0.50, f"Gaussian tau4 fraction unexpectedly small: {frac_tau4_gauss}"

    # Under-resolution suppression: n=48 nu=0.016 (kmax/keta=0.955) vs n=64 nu=0.016 (1.345)
    u48 = fixed["res_n48_nu016_kf2"]
    r64 = fixed["res_n64_nu016_kf2"]
    assert u48["kmax_over_keta"] < 1.0 and r64["kmax_over_keta"] > 1.3
    drop_m4 = (u48["ball"]["0"]["M_mean"][3] - r64["ball"]["0"]["M_mean"][3]) / r64["ball"]["0"]["M_mean"][3]
    assert drop_m4 < -0.10, f"Expected >10% M4 suppression at n=48 under-resolved: {drop_m4:.4f}"


def check_summary_matches(summary, analytic, orig, rk, fixed):
    check_analytic_baselines(summary["analytic_baselines"])
    assert summary["original_ensemble"]["total_runs"] == orig["total_runs"]
    assert abs(summary["original_ensemble"]["max_budget_error"] - orig["max_budget_error"]) < 1e-9
    for k, og in orig["groups"].items():
        sg = summary["original_ensemble"]["groups"][k]
        assert sg["tier"] == og["tier"]
        assert abs(sg["kmax_over_keta"] - og["kmax_over_keta"]) < 1e-6
        assert abs(sg["eps_bin_over_dvis_dt"] - og["eps_bin_over_dvis_dt"]) < 1e-6
        for rk_s, bv in og["ball"].items():
            for q in range(6):
                assert abs(sg["ball"][rk_s]["M_mean"][q] - bv["M_mean"][q]) < 1e-5
    for k, v in rk.items():
        assert abs(summary["diff_and_rk3"][k] - v) < 1e-9
    for key, fe in fixed.items():
        se = summary["fixed_ensembles"][key]
        assert abs(se["Re_lambda"] - fe["Re_lambda"]) < 1e-5
        assert abs(se["kmax_over_keta"] - fe["kmax_over_keta"]) < 1e-5
        assert abs(se["eta_sites"] - fe["eta_sites"]) < 1e-6
        assert abs(se["max_budget_error"] - fe["max_budget_error"]) < 1e-9
        assert abs(se["min_tau_tr"] - fe["min_tau_tr"]) < 1e-9
        assert abs(se["min_gauss_tau_tr"] - fe["min_gauss_tau_tr"]) < 1e-9
        assert abs(se["max_parseval_tau_err"] - fe["max_parseval_tau_err"]) < 1e-12
        for rad_s, bv in fe["ball"].items():
            assert abs(se["ball"][rad_s]["r_over_eta"] - bv["r_over_eta"]) < 1e-5
            assert abs(se["ball_gauss"][rad_s]["r_over_eta"] - fe["ball_gauss"][rad_s]["r_over_eta"]) < 1e-5
            assert abs(se["ball"][rad_s]["M_mean"][1] - bv["M_mean"][1]) < 1e-5
            assert abs(se["ball"][rad_s]["M_mean"][3] - bv["M_mean"][3]) < 1e-4
            assert abs(se["ball"][rad_s]["kurt"] - bv["kurt"]) < 1e-4
        for s_k, sv in fe["slopes"].items():
            for q in range(5):
                assert abs(se["slopes"][s_k]["dns_tau2_to_6"][q] - sv["dns_tau2_to_6"][q]) < 1e-5
                assert abs(se["slopes"][s_k]["gauss_tau2_to_6"][q] - sv["gauss_tau2_to_6"][q]) < 1e-5
                assert abs(se["slopes"][s_k]["excess_tau2_to_6"][q] - sv["excess_tau2_to_6"][q]) < 1e-5
        for w_s, fv in fe["flux"].items():
            assert abs(se["flux"][w_s]["l_over_eta"] - fv["l_over_eta"]) < 1e-5
            assert abs(se["flux_gauss"][w_s]["l_over_eta"] - fe["flux_gauss"][w_s]["l_over_eta"]) < 1e-5
            assert abs(se["flux"][w_s]["mean_over_eps"] - fv["mean_over_eps"]) < 1e-5
            assert abs(se["flux"][w_s]["var_over_mean2"] - fv["var_over_mean2"]) < 1e-4
            assert abs(se["flux"][w_s]["skew"] - fv["skew"]) < 1e-4
            assert abs(se["flux"][w_s]["kurt"] - fv["kurt"]) < 1e-4
            assert abs(se["flux"][w_s]["p_neg"] - fv["p_neg"]) < 1e-5
            assert abs(se["flux"][w_s]["tau_tr_mean"] - fv["tau_tr_mean"]) < 1e-7
            assert abs(se["flux_gauss"][w_s]["kurt"] - fe["flux_gauss"][w_s]["kurt"]) < 1e-4
            assert abs(se["flux_gauss"][w_s]["tau_tr_mean"] - fe["flux_gauss"][w_s]["tau_tr_mean"]) < 1e-7


def run_tamper_tests(summary, orig, rk, fixed):
    tests = []

    def must_fail(name, fn):
        try:
            fn()
        except AssertionError:
            tests.append((name, "PASS"))
            return
        raise RuntimeError(f"Tamper test FAILED TO REJECT: {name}")

    # 1. Perturb chi^2_5/5 M2 baseline
    t1 = copy.deepcopy(summary["analytic_baselines"])
    t1["chi2_5_over_5_M1_to_M6"][1] = 1.50
    must_fail("tamper_chi2_5_M2", lambda: check_analytic_baselines(t1))

    # 2. Perturb original budget_error above threshold
    t2 = copy.deepcopy(orig)
    t2["max_budget_error"] = 0.015
    must_fail("tamper_orig_budget_error", lambda: validate_original_audit(t2))

    # 3. Misclassify under-resolved (3,96) as resolved
    t3 = copy.deepcopy(orig)
    t3["groups"]["c3_n96"]["tier"] = "resolved"
    must_fail("tamper_orig_resolution_tier", lambda: validate_original_audit(t3))

    # 4. Break RK3 dt->dt/2 convergence ratio
    t4 = copy.deepcopy(rk)
    t4["n48_eps0_RK3_dt_over_dt2"] = 2.0
    must_fail("tamper_rk3_dt_half_ratio", lambda: validate_diff_and_rk3(t4))

    # 5. Break exact first-moment normalization in resolved n=96
    t5 = copy.deepcopy(fixed)
    t5["res_n96_nu012_kf2"]["max_m1_rel_err"] = 0.05
    must_fail("tamper_n96_first_moment_norm", lambda: validate_fixed_ensembles(t5, orig))

    # 6. Break exact Parseval flux mean identity
    t6 = copy.deepcopy(fixed)
    t6["res_n96_nu012_kf2"]["max_flux_parseval_rel_err"] = 0.02
    must_fail("tamper_n96_flux_parseval", lambda: validate_fixed_ensembles(t6, orig))

    # 7. Break monotonic Re_lambda M4 scaling
    t7 = copy.deepcopy(fixed)
    t7["res_n96_nu012_kf2"]["ball"]["0"]["M_mean"][3] = 20.0
    must_fail("tamper_monotonic_Relambda_M4", lambda: validate_fixed_ensembles(t7, orig))

    # 8. Hide Gaussian ball-averaging contribution in n=96 4->8 slope
    t8 = copy.deepcopy(summary)
    t8["fixed_ensembles"]["res_n96_nu012_kf2"]["slopes"]["4_to_8"]["gauss_tau2_to_6"][0] = 0.0
    must_fail("tamper_summary_gauss_slope", lambda: check_summary_matches(t8, summary["analytic_baselines"], orig, rk, fixed))

    # 9. Break positive box-mean subfilter stress trace (<tau_ii> > 0, k=0 mode check)
    t9 = copy.deepcopy(fixed)
    t9["res_n96_nu012_kf2"]["min_tau_tr"] = -0.1
    must_fail("tamper_nonpositive_tau_trace", lambda: validate_fixed_ensembles(t9, orig))

    # 10. Break exact Parseval subfilter stress trace identity (wrong G_l(0))
    t10 = copy.deepcopy(fixed)
    t10["res_n96_nu012_kf2"]["max_tau_tr_rel_err"] = 0.05
    must_fail("tamper_tau_trace_parseval", lambda: validate_fixed_ensembles(t10, orig))

    return tests


def main():
    nfiles, orig_sha = check_data_manifest()
    print(f"[PASS] data/manifest.json verified ({nfiles} files); orig solve.cpp sha256={orig_sha}")

    summary = json.load(open(os.path.join(ROOT, "summary.json"), "r", encoding="utf-8"))
    m, sk, ku = check_analytic_baselines(summary["analytic_baselines"])
    print(f"[PASS] Analytic chi^2_5/5 baseline: M1..M6={[round(x,4) for x in m]}, skew={sk:.5f}, kurt={ku:.5f}")

    st = parse_selftest()
    print(f"[PASS] solve_fixed selftest: euler_ratio={st['euler_ratio']:.3f}, rk3_ratio={st['rk3_ratio']:.3f}, fe_ratio={st['fe_ratio']:.3f}")

    orig = analyze_original_ensemble()
    validate_original_audit(orig)
    print(f"[PASS] Original 512-run ensemble audit: max_div={orig['max_div']:.2e}, max|budg|={orig['max_budget_error']:.2e}, resolved=['c0_n96','c4_n96'], marginal=4, under_resolved=10")

    rk = analyze_diff_and_rk3()
    validate_diff_and_rk3(rk)
    print(f"[PASS] Differential & RK3 checks: |Ek_orig-Ek_fixFE|={abs(rk['orig_n24_Ek']-rk['fixFE_n24_Ek']):.2e}, n48_eps0 FE/RK3={rk['n48_eps0_FE_over_RK3']:.1f}x, dt/dt2={rk['n48_eps0_RK3_dt_over_dt2']:.3f}x, forced FE/RK3={rk['n48_forced_FE_over_RK3']:.1f}x")

    fixed = analyze_fixed_ensembles()
    validate_fixed_ensembles(fixed, orig)
    f96 = fixed["res_n96_nu012_kf2"]
    sl = f96["slopes"]["4_to_8"]
    print(f"[PASS] 44-run solve_fixed ensembles: n96 max|budg|={f96['max_budget_error']:.2e}, herm={f96['max_herm_err']:.1e}, div={f96['max_div_err']:.1e}, pars_eps={f96['max_parseval_eps_err']:.1e}, pars_flux={f96['max_parseval_flux_err']:.1e}, pars_tau={f96['max_parseval_tau_err']:.1e}, min<tau_ii>={f96['min_tau_tr']:.4f}")
    print(f"[PASS] n96 Re_lambda={f96['Re_lambda']:.1f} r=0: M2={f96['ball']['0']['M_mean'][1]:.3f}, M4={f96['ball']['0']['M_mean'][3]:.2f}, kurt={f96['ball']['0']['kurt']:.2f}; 4->8 tau2 raw={sl['dns_tau2_to_6'][0]:.3f} gauss={sl['gauss_tau2_to_6'][0]:.3f} excess={sl['excess_tau2_to_6'][0]:.3f}")
    print(f"[PASS] n96 Pi_l (w=2, l/eta={f96['flux']['2']['l_over_eta']:.2f}): <Pi>/eps={f96['flux']['2']['mean_over_eps']:.3f}, skew={f96['flux']['2']['skew']:.2f}, kurt={f96['flux']['2']['kurt']:.2f} (gauss={f96['flux_gauss']['2']['kurt']:.2f}), P(<0)={f96['flux']['2']['p_neg']:.3f}")
    print(f"[PASS] n96 Pi_l (w=16, l/eta={f96['flux']['16']['l_over_eta']:.2f}): <Pi>/eps={f96['flux']['16']['mean_over_eps']:.3f}, skew={f96['flux']['16']['skew']:.2f}, kurt={f96['flux']['16']['kurt']:.2f} (gauss={f96['flux_gauss']['16']['kurt']:.2f}), P(<0)={f96['flux']['16']['p_neg']:.3f}")

    check_summary_matches(summary, summary["analytic_baselines"], orig, rk, fixed)
    print("[PASS] summary.json cross-check matched raw data within tolerance")

    tamper = run_tamper_tests(summary, orig, rk, fixed)
    for tname, status in tamper:
        print(f"[PASS] tamper test {tname}: rejected ({status})")

    print(json.dumps({
        "verdict": "PASS",
        "problem": "PC-11217",
        "claim": "partial result",
        "original_runs": 512,
        "fixed_runs": 44,
        "tamper_tests_passed": len(tamper),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
