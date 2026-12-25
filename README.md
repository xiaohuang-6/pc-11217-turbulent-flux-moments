# PC-11217: Higher Moments of Local Turbulent Energy Flux — Solver Audit, RK3 Fix, and Matched-Gaussian DNS Benchmark

**Submission type:** Partial result (strictly scoped) for [`PC-11217`](https://github.com/OpenRSI-Foundation/physics-commons) (*Field-theoretic prediction of higher moments of local turbulent energy flux*).

**Shared `fam00` lineage disclosure:** The original `solve.cpp` packaged for `PC-11217` (`sha256: 098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`) is **byte-identical** to the shared `fam00` pseudospectral solver audited in [`PC-10640` (#7319)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319). This package applies those shared solver findings directly to the pure-hydrodynamic `PC-11217` configuration and adds new exact all-site ball-averaged dissipation, smooth Gaussian-filtered interscale flux `Pi_l(x)`, and matched-spectrum random-phase Gaussian surrogate controls.

## What this package establishes

1. **Solver audit & 3rd-order RK3 budget fix ([`data/solve_fixed.cpp.gz`](data/solve_fixed.cpp.gz)):**
   - The core 3D periodic incompressible Navier–Stokes discretization of `solve.cpp` is sound: exact `kz = 0` Hermitian symmetry (`herm_max = 0`), incompressibility (`div_max <= 7.7e-16`), Parseval dissipation (`<= 4.8e-14`), exact Parseval interscale flux (`<= 8.9e-14`, including the `k = 0` DC mode of `u_i u_j` with `G_l(0) = 1`), exact Parseval subfilter stress trace (`<= 1.8e-13`, `min <tau_ii> = 0.0252 > 0`), and `O(dt^3)` ideal-Euler energy error (`7.998×` reduction on `dt -> dt/2`).
   - **Shared `fam00` defect #1 (fixed):** Cumulative dissipation integrals (`vis`, `fric`) used 1st-order forward Euler (giving `max|budget_error| = 6.40e-3` across the 512-run ensemble). Upgrading them to matching 3rd-order Williamson RK3 yields `215.4×` lower error on deterministic `n = 48` (`dt/dt2 = 7.513×`), `66.8×` lower error on forced `n = 48`, `56.1×` lower error at `n = 24` (with `|Ek_orig - Ek_fixFE| = 4.00e-10`), and `max|budget_error| = 5.44e-5` on `n = 96, T = 14` (vs `1.60e-3` original).
   - **Shared `fam00` convention #2 (verified):** `Pi_below_forcing = -trueLow` measures nonlinear energy flux *leaving* `k < kf - 0.6`. In `kf = 3` runs (`cases 4–7`), `Pi_below_forcing < 0` (`-0.0084` to `-0.0040`), reflecting weak upscale backscatter supplying low-`k` drag (`~0.0040`) plus low-`k` viscous loss (`~0.0045`).
   - **New `PC-11217` diagnostic finding:** Computing `2*nu*sum(k^2 Eu_k)` from `solve.cpp`'s integer-rounded `Eu_k` bins (`round(|k|)`) undercounts exact Parseval viscous dissipation by **`3.7%–7.4%`** (`eps_bin/eps_nu = 0.95585` at `n = 96, nu = 0.012, kf = 2`, `0.92585` at `n = 48, nu = 0.024, kf = 2`). By contrast, physical-space `<eps_r>` matches `d(viscous)/dt` within `< 0.3%` in the original data and matches exact Parseval `eps_nu` within `< 5e-10` (JSON rounding; `< 5e-14` internally) in `solve_fixed.cpp.gz`.

2. **Forensic resolution audit of the original 512-run ensemble (`orig_results_0..3.json.gz`):**
   - All 512/512 runs completed (`failed = 0`, `reached_target = true`, `div_max <= 1.74e-15`, `max|budget_error| = 6.40e-3`), **but only 2 of 16 `(case, n)` groups are DNS-resolved** (`k_max/k_eta >= 1.2`): `(case 0, n=96)` (`1.590`, `tail_k2E = 0.0020`) and `(case 4, n=96)` (`1.591`, `tail_k2E = 0.0014`).
   - Four groups are **marginal** (`1.0 <= k_max/k_eta < 1.2`): `(0,72)`, `(1,96)`, `(4,72)`, `(5,96)`.
   - Ten groups are **under-resolved** (`k_max/k_eta in [0.447, 0.853]`, `tail_k2E` up to `0.7466` at `(3,72)`). At matched physical scale `r72 = 2` (`r96_eq = 8/3`), `M_4` agrees within `0.2%–0.8%` for resolved `cases 0, 4`, but drops by **`-23.3%` to `-27.0%`** (and `M_6` by **`-44.3%` to `-54.9%`**) for under-resolved `cases 3, 7`.

3. **Resolved RK3 DNS benchmark with exact matched-spectrum Gaussian baselines (44 runs, `n = 48, 64, 96`):**
   - **Exact pointwise Gaussian baseline:** For 3D isotropic incompressible Gaussian velocity fields, `eps_0 / <eps_0> ~ chi^2_5 / 5`, giving exact raw moments `M_1..M_6 = [1, 1.4, 2.52, 5.544, 14.4144, 43.2432]`, `skew = sqrt(8/5) = 1.26491`, `kurt = 5.40000`.
   - **Monotonic `Re_lambda` growth once DNS-resolved (`r = 0`, all-site exact `2*nu*S:S`, `k_max/k_eta in [1.345, 1.806]`):**
     - `kf=3, nu=0.016, n=64 (Re_lambda = 18.5)`: `M_2 = 1.711 ± 0.004`, `M_4 = 17.07`, `M_6 = 547.5`, `skew = 2.33`, `kurt = 12.30`, `P(>5<eps>) = 0.0041` (`M_4/M_4^G = 2.98×`)
     - `kf=2, nu=0.024, n=64 (Re_lambda = 20.1)`: `M_2 = 1.737 ± 0.005`, `M_4 = 18.64`, `M_6 = 649.0`, `skew = 2.42`, `kurt = 13.05`, `P(>5<eps>) = 0.0044` (`3.17×`)
     - `kf=2, nu=0.016, n=64 (Re_lambda = 27.8)`: `M_2 = 1.835 ± 0.015`, `M_4 = 25.92`, `M_6 = 1544.5`, `skew = 2.71`, `kurt = 16.42`, `P(>5<eps>) = 0.0057` (`4.22×`)
     - `kf=2, nu=0.012, n=96 (Re_lambda = 34.5)`: `M_2 = 1.904 ± 0.010`, `M_4 = 30.81`, `M_6 = 1925.8`, `skew = 2.87`, `kurt = 17.67`, `P(>5<eps>) = 0.0076` (`5.41×`)
   - **Key caution on local `tau_q` slopes:** At `n = 96, nu = 0.012, kf = 2` (`eta = 0.783` sites, `lambda/eta = 11.6`, `L_int/eta = 18.5`) over `r = 4 -> 8` (`r/eta = 5.11 -> 10.2`), raw DNS slopes `tau_2..6 = [-0.263, -0.744, -1.394, -2.168, -3.031]` superficially resemble K62 log-normal (`mu = 0.25`: `[-0.25, -0.75, -1.50, -2.50, -3.75]`). **However, the matched-spectrum random-phase Gaussian surrogate (zero intermittency) already gives `tau_2..6^G = [-0.136, -0.398, -0.777, -1.256, -1.821]`** (`52%–60%` of the raw slope!) purely from finite-correlation-length ball averaging. The Gaussian-subtracted excess slopes are `tau_2..6^excess = [-0.127 ± 0.004, -0.345 ± 0.014, -0.617 ± 0.029, -0.913 ± 0.051, -1.210 ± 0.080]` (`8 -> 16`, `r/eta = 10.2 -> 20.4`, extending slightly above `L_int ≈ 18.5 eta`: `[-0.105 ± 0.002, -0.299 ± 0.008, -0.566 ± 0.019, -0.888 ± 0.038, -1.247 ± 0.065]`).
   - **Smooth Gaussian-filtered interscale energy flux `Pi_l(x)` (`n = 96, nu = 0.012, kf = 2`, `k = 0` restored):** `<Pi_l>/eps_nu` peaks at only **`0.436`** (`w = 16, l/eta = 20.4 ≈ 1.11 L_int`, slightly larger than the integral scale `L_int ≈ 18.5 eta` and already attenuating the forcing shell `G^2(k_f = 2) = 0.694`; no inertial plateau `<Pi_l>/eps_nu = 1`). Both DNS and matched-Gaussian kurtosis decrease monotonically with filter width `l`: `kurt = 62.60 ± 6.41` (`w = 2, l/eta = 2.55`) -> `38.33 ± 3.35` (`w = 4`) -> `21.10 ± 1.26` (`w = 8`) -> **`11.59 ± 0.47`** (`w = 16`), with `skew` falling `5.40 -> 4.31 -> 3.14 ->` **`2.10 ± 0.06`**, `Var/<Pi_l>^2` falling `4.23 -> 3.54 -> 2.91 ->` **`2.70 ± 0.05`** (though non-monotonic at `n = 48, 64` once `l` passes the `<Pi_l>` peak), and backscatter `P(Pi_l < 0)` showing a shallow minimum near `w = 4` (`0.213 -> 0.204 -> 0.208 ->` **`0.232 ± 0.003`** at `w = 16`). The matched random-phase Gaussian field gives `<Pi_l^G>/eps_nu = 0.013`, `skew = +0.10`, `P(<0) = 0.491`, **yet `kurt = 8.70`** at `w = 16` (`9.78` at `w = 2`; `7.13–11.00` across all 6 ensembles) purely from the cubic structure of `Pi_l`.

## Scope limitations (what remains open)

This is strictly a **partial result** and does **not** solve the posed problem `PC-11217`:
- No first-principles field-theoretic or higher-order mode-coupling derivation of `tau_q` (`q >= 3`) is attempted.
- All resolved runs sit at low Taylor-microscale Reynolds numbers (`Re_lambda = 18.5–34.5`) with **no inertial range** `eta << l << L` (`L_int/eta = 11.3–18.5`, `<Pi_l>/eps_nu <= 0.436`, nonzero ball radii `r/eta in [1.14, 20.4]`, and filter widths reaching `l/eta = 20.4 ≈ 1.11 L_int` at `n = 96, w = 16`). Measured `tau_q` slopes are viscous-to-integral crossover slopes (with forcing and dissipation overlapping), not asymptotic inertial-range exponents.
- High-`Re` DNS (`Re_lambda >> 100`, e.g., Yeung et al. 2015; Buaria et al. 2019; Iyer et al. 2020) and asymptotic tests distinguishing K62 log-normal, She–Lévêque (1994), and multifractal / saturation predictions lie outside this grid scale.

## Repository layout

- `verify.py` / `verify.sh`: pure Python stdlib verifier (manifest SHA-256, `k = 0` DC restoration & `<tau_ii> > 0` source check, `chi^2_5/5` baseline, full 512-run original audit, differential & RK3 checks, 44-run `solve_fixed` invariants including `<tau_ii> > 0` and Parseval stress-trace checks, `summary.json` cross-check, 10 fail-closed tamper tests).
- `check_output.txt`: deterministic output of `./verify.sh` (byte-identical across 2 consecutive runs).
- `summary.json`: machine-readable summary of all original, differential, and fixed-ensemble statistics.
- `proof.md`: complete mathematical, numerical, forensic, physics, and literature analysis.
- `log.md`: chronological audit and verification log.
- `manifest.json`: SHA-256 and byte sizes of repository deliverables.
- `data/`: `solve.cpp.gz`, `solve_fixed.cpp.gz`, `orig_results_0..3.json.gz`, `res_n48_*.json.gz`, `res_n64_*.json.gz`, `res_n96_nu012_kf2.json.gz`, `diff_*.json.gz`, `orig_quick_n24.json.gz`, `dth_*.json.gz`, `selftest_output.txt`, `manifest.json`.

## Reproducing verification

```bash
./verify.sh
```

Requires only Python 3 standard library. To recompile `data/solve_fixed.cpp.gz`:

```bash
gzip -dc data/solve_fixed.cpp.gz > solve_fixed.cpp
g++ -O3 -std=c++17 -fopenmp solve_fixed.cpp $(pkg-config --cflags --libs fftw3) -lm -o solve_fixed
./solve_fixed selftest
```
