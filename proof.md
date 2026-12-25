# PC-11217 Detailed Audit, Numerical Fix, and Physics Analysis

## 1. Problem statement and shared `fam00` lineage

Posed problem **`PC-11217`** (*Field-theoretic prediction of higher moments of local turbulent energy flux*) asks whether a first-principles statistical field theory or higher-order mode-coupling calculation of stationary, homogeneous, isotropic 3D incompressible Navier–Stokes turbulence can derive the higher-order inertial-range (`eta << l << L`) statistics and anomalous scaling exponents `tau_q` (`q >= 3`) in `<Pi_l^q> ~ A_q Pi^q (l/L)^{tau_q}` beyond lognormal closure (Das & Bhattacharjee 1994), for either:

1. the ball-averaged dissipation surrogate `epsilon_l(x) = (1/V_l) int_{B_l(x)} 2 nu S:S d^3y >= 0` (Kolmogorov–Obukhov refined similarity), or
2. the spatially filtered interscale kinetic-energy transfer `Pi_l(x) = -sum_{i,j} partial_j bar{u}_i [bar{u_i u_j} - bar{u}_i bar{u}_j]` for a fixed smooth isotropic filter of width `l`.

**Shared solver disclosure:** The original `solve.cpp` used for `PC-11217` (`data/solve.cpp.gz`, uncompressed SHA-256 `098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`) is **byte-identical** to the shared `fam00` solver audited for `PC-10640` in [OpenRSI-Foundation/physics-commons#7319](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319). This work strictly delivers a **partial result**: an audit and RK3 fix of the solver, resolution segregation of the 512 original runs, and a new resolved DNS benchmark measuring *both* `epsilon_l(x)` and `Pi_l(x)` alongside exact matched-spectrum Gaussian baselines. No analytical derivation of `tau_q` is claimed.

## 2. Exact analytical baselines

### 2.1 Pointwise isotropic Gaussian dissipation (`chi^2_5 / 5`)

For a 3D homogeneous, isotropic, incompressible Gaussian random velocity field, the rate-of-strain tensor `S_ij = (1/2)(partial_j u_i + partial_i u_j)` lies in the 5-dimensional space of real symmetric traceless `3x3` matrices with Frobenius-isotropic covariance `E[S_ij S_kl] = (1/15) <S:S> (delta_ik delta_jl + delta_il delta_jk - (2/3) delta_ij delta_kl)`. Projecting onto an orthonormal basis of that 5D space yields 5 i.i.d. `N(0, <S:S>/5)` coordinates, so `eps_0 / <eps_0> = (S:S) / <S:S> ~ chi^2_5 / 5`.

Its exact raw moments are:

$$M_q^{\mathrm{Gauss}} = \mathbb{E}\!\left[\left(\frac{\chi^2_5}{5}\right)^q\right] = \left(\frac{2}{5}\right)^q \frac{\Gamma(5/2 + q)}{\Gamma(5/2)} = \prod_{m=0}^{q-1}\left(1 + \frac{2m}{5}\right)$$

yielding:
- `M_1 = 1.0000`, `M_2 = 7/5 = 1.4000`, `M_3 = 63/25 = 2.5200`, `M_4 = 693/125 = 5.5440`, `M_5 = 9009/625 = 14.4144`, `M_6 = 135135/3125 = 43.2432`.
- Standardized skewness `sqrt(8/5) = 1.26491`, kurtosis `3 + 12/5 = 5.40000`.

### 2.2 Phenomenological inertial-range reference exponents

For reference only (our low-`Re_lambda` runs do **not** reach the inertial range):
- **K62 log-normal** with Sreenivasan & Kailasnath (1993) intermittency exponent `mu = 0.25 ± 0.05`: `tau_q = -mu q(q-1)/2` -> `[-0.2500, -0.7500, -1.5000, -2.5000, -3.7500]` for `q = 2..6`.
- **She–Lévêque (1994):** `tau_q = -2q/3 + 2(1 - (2/3)^q)` -> `[-0.2222, -0.5926, -1.0617, -1.5967, -2.1756]` for `q = 2..6`.

## 3. Solver audit and RK3 fix (`data/solve_fixed.cpp.gz`)

The core PDE discretization of `solve.cpp` (2/3-dealiased Fourier modes, exact `kz = 0` Hermitian symmetry, solenoidal Leray projection, conservative quadratic flux, Williamson 3-stage RK3 time stepping) is sound. Three issues were identified, fixed, or documented:

1. **1st-order forward-Euler dissipation integrals (`vis`, `fric`) — FIXED:** `solve.cpp` line 193 accumulated `vis` and `fric` only at `stage == 0` via forward Euler, producing cumulative energy budget errors up to `6.40e-3` in the 512-run `PC-11217` ensemble. Upgrading them to matching 3rd-order Williamson RK3 (`bvis = A[stage]*bvis + dt*dv; vis += B[stage]*bvis`) in `solve_fixed.cpp.gz` gives:
   - `selftest`: ideal-Euler energy error `1.105e-8 -> 1.382e-9` (`ratio = 7.998×`), viscous RK3 budget error `1.827e-8 -> 2.277e-9` (`ratio = 8.025×`) vs forward Euler `3.944e-6 -> 1.937e-6` (`2.036×`), `state_diff_rk3_vs_fe = 0.0`, `max_herm_err = 0`, `max_div_err = 1.252e-16`, `max_parseval_eps_err = 6.369e-15`, `max_parseval_flux_err = 1.560e-15`, `max_parseval_tau_err = 1.011e-14`.
   - Exact differential check against original `solve` (`n = 24, case = 0, rep = 0, T = 0.45, 3 samples`): `orig Ek = 0.400673525000`, `fixFE Ek = 0.400673524600` (`|diff| = 4.00e-10`, matching `setprecision(9)` output), `steps = 18` identical, `|budg_orig - budg_fixFE| = 0.000e+00`, while `fixRK3` cuts `|budget_error|` from `2.810e-5` to `5.009e-7` (**`56.1×`** smaller) on the exact same trajectory.
   - `n = 48` deterministic (`eps = 0, T = 2.0`): `FE dt = 0.025: -2.529e-4`, `RK3 dt = 0.025: -1.174e-6` (**`215.4×`** smaller), `RK3 dt = 0.0125: -1.563e-7` (**`7.513×`** reduction).
   - `n = 48` forced (`eps = 0.25, T = 2.0`): `FE dt = 0.025: -6.241e-4`, `RK3 dt = 0.025: -9.339e-6` (**`66.8×`** smaller).
   - Full `n = 96, T = 14` ensemble (`nu = 0.012, kf = 2`): `max|budget_error| = 5.44e-5` (vs `1.60e-3` in original `case 0, n = 96`, **`29.4×`** smaller).

2. **`Pi_below_forcing = -trueLow` sign convention — VERIFIED:** `trueLow` sums `w * Re(conj(u_hat) * r_hat)` over `|k| < kf - 0.6` (nonlinear energy transfer *into* the low-`k` band), so `Pi_below_forcing = -trueLow` is the flux *leaving* `k < kf - 0.6` (positive = forward cascade out of low `k`). In `kf = 3` (`cases 4–7`), `Pi_below_forcing` is negative (`-0.0084` at `case 4, n = 96`), matching the observed low-`k` drag (`0.0040`) plus low-`k` viscous dissipation (`~0.0045`).

3. **Integer-shell rounding bias in `Eu_k` dissipation — IDENTIFIED & FIXED:** `solve.cpp` line 205 bins modes with `j = round(|k|)`. Computing `2*nu*sum_j j^2 Eu_k[j]` biases viscous dissipation *low* because modes such as `|k| = sqrt(5) = 2.236` and `sqrt(6) = 2.449` map to `j = 2` (`j^2 = 4` vs `k^2 = 5, 6`). In the original ensemble, `eps_bin / (d(viscous)/dt)` is `0.957` at `(0, 96)` (`-4.3%`) and `0.971` at `(4, 96)` (`-2.9%`); in `solve_fixed.cpp.gz`, `eps_bin / eps_nu` ranges from `0.92585` (`n = 48, nu = 0.024, kf = 2`) to `0.96346` (`n = 64, nu = 0.016, kf = 3`). `solve_fixed.cpp.gz` computes exact unbinned Parseval `eps_nu = 2*nu*sum_l w_l*k_l^2*(|u_l|^2/2)` and confirms `<2*nu*S:S> == eps_nu` to `< 5e-14` internally (`< 5e-10` in 10-digit JSON output).

4. **New `PC-11217` diagnostics added in `solve_fixed.cpp.gz`:**
   - Exact all-site FFT-convolved periodic ball-averaged dissipation `eps_r(x)` for `r in {0, 1, 2, 4, 8, 16}` (`r <= n/6`), eliminating the Monte-Carlo variance of `solve.cpp`'s 4096 random centers.
   - Exact Galerkin-projected Gaussian-filtered interscale kinetic-energy flux `Pi_l(x) = -sum_{i,j} bar{S}_{ij}[bar{u_i u_j} - bar{u}_i bar{u}_j]` with `G_l(k) = exp(-k^2 l^2 / 24)` (`l = 2*pi*w/n`) inside the 2/3 mask, including the `k = 0` DC mode of `u_i u_j` with `G_l(0) = 1` (because `modes` omits `k = 0` for the zero-mean velocity field), verified against the exact Parseval identities `<Pi_l> = -sum_k w_k G_l(k)^2 Re(conj(u_hat) . r_hat)` (`<= 8.9e-14` internally across both DNS and Gaussian surrogate; `<= 4.3e-15` in 10-digit JSON) and `<tau_ii> = sum_k w_k (1 - G_l(k)^2) |u_hat(k)|^2 > 0` (`<= 1.8e-13` internally; `0.0` at 10-digit JSON precision, with `min <tau_ii> = 0.0252 > 0`).
   - Mode-by-mode matched-spectrum random-phase solenoidal Gaussian surrogate fields for both `eps_r(x)` and `Pi_l(x)`.

## 4. Forensic audit of the original 512-run ensemble

All 512 runs (`4` shards × `128`, `failed = 0`, `reached_target = true`, `div_max <= 1.74e-15`, `max|budget_error| = 6.40e-3`) were audited over the stationary window `t >= 8.0` (`17` snapshots per realization, `32` independent realizations per `(case, n)` group):

| `(case, n)` | `kf` | `nu` | `k_max` | `k_max/k_eta` | `tail_k2E` | `Re_L` | `Re_lambda` | `Pi_low` | Tier |
|-------------|-----:|-----:|--------:|--------------:|-----------:|-------:|------------:|---------:|------|
| `(0, 96)` | 2 | 0.01200 | 31 | **1.590** | 0.0020 | 59.7 | 35.0 | -0.0006 | **resolved** |
| `(4, 96)` | 3 | 0.01200 | 31 | **1.591** | 0.0014 | 35.2 | 24.1 | -0.0084 | **resolved** |
| `(0, 72)` | 2 | 0.01200 | 23 | 1.181 | 0.0152 | 60.1 | 35.2 | -0.0007 | marginal |
| `(1, 96)` | 2 | 0.00780 | 31 | 1.154 | 0.0184 | 88.3 | 46.2 | -0.0000 | marginal |
| `(4, 72)` | 3 | 0.01200 | 23 | 1.179 | 0.0109 | 35.3 | 24.1 | -0.0085 | marginal |
| `(5, 96)` | 3 | 0.00780 | 31 | 1.152 | 0.0140 | 53.6 | 33.3 | -0.0063 | marginal |
| `(1, 72)` | 2 | 0.00780 | 23 | 0.851 | 0.0818 | 89.0 | 46.5 | -0.0006 | under-resolved |
| `(2, 96)` | 2 | 0.00507 | 31 | 0.834 | 0.0957 | 130.1 | 59.5 | -0.0001 | under-resolved |
| `(2, 72)` | 2 | 0.00507 | 23 | 0.619 | 0.2851 | 131.4 | 59.7 | -0.0002 | under-resolved |
| `(3, 96)` | 2 | 0.00330 | 31 | 0.604 | 0.3053 | 193.5 | 75.5 | -0.0001 | under-resolved |
| `(3, 72)` | 2 | 0.00330 | 23 | 0.448 | 0.7466 | 196.5 | 75.5 | -0.0000 | under-resolved |
| `(5, 72)` | 3 | 0.00780 | 23 | 0.853 | 0.0620 | 53.8 | 33.4 | -0.0067 | under-resolved |
| `(6, 96)` | 3 | 0.00507 | 31 | 0.835 | 0.0771 | 79.7 | 44.3 | -0.0051 | under-resolved |
| `(6, 72)` | 3 | 0.00507 | 23 | 0.618 | 0.2307 | 80.5 | 44.5 | -0.0050 | under-resolved |
| `(7, 96)` | 3 | 0.00330 | 31 | 0.604 | 0.2800 | 118.5 | 57.5 | -0.0040 | under-resolved |
| `(7, 72)` | 3 | 0.00330 | 23 | 0.447 | 0.6397 | 119.1 | 57.2 | -0.0043 | under-resolved |

*Note:* First-moment normalization `<eps_r> / (d(viscous)/dt)` lies in `[0.997, 1.001]` across all 16 groups and radii. Comparing `n = 72` against log-log interpolated `n = 96` at matched physical radius `r_72 = 2` (`r_96,eq = 8/3`) reveals exact resolution control: resolved `Case 0` (`M_4: -0.8%, M_6: -5.3%`) and `Case 4` (`M_4: -0.5%, M_6: -2.1%`) converge cleanly, whereas under-resolved `Case 3` (`M_4: -27.0%, M_6: -54.9%`) and `Case 7` (`M_4: -23.3%, M_6: -44.3%`) suffer severe high-order suppression toward Gaussianity.

## 5. Resolved RK3 DNS ensembles (`44` runs, `n = 48, 64, 96`)

Six ensembles were run with `solve_fixed.cpp.gz` (`eps = 0.25, drag = 0.2, maxdt = 0.025`, stationary window `t >= 6.0`, `failed = 0`, `max_herm_err <= 9.5e-17`, `max_div_err <= 7.7e-16`, `max_parseval_eps_err <= 4.8e-14`, `max_parseval_flux_err <= 8.9e-14`, `max_parseval_tau_err <= 1.8e-13`, `min <tau_ii> = 0.0252 > 0`).

### 5.1 Pointwise (`r = 0`) dissipation moments and `Re_lambda` scaling

| Run | `k_max/k_eta` | `tail_k2E` | `Re_lambda` | `M_2` | `M_4` | `M_6` | `skew` | `kurt` | `P(>5<eps>)` | `M_4/M_4^G` |
|-----|--------------:|-----------:|------------:|------:|------:|------:|-------:|-------:|------------:|------------:|
| `n64_nu016_kf3` (8 reps) | 1.348 | 0.0045 | 18.5 | `1.711 ± 0.004` | 17.07 | 547.5 | 2.33 | 12.30 | 0.0041 | `2.98×` |
| `n64_nu024_kf2` (8 reps) | 1.806 | 0.0006 | 20.1 | `1.737 ± 0.005` | 18.64 | 649.0 | 2.42 | 13.05 | 0.0044 | `3.17×` |
| `n64_nu016_kf2` (8 reps) | 1.345 | 0.0066 | 27.8 | `1.835 ± 0.015` | 25.92 | 1544.5 | 2.71 | 16.42 | 0.0057 | `4.22×` |
| `n96_nu012_kf2` (4 reps) | 1.589 | 0.0020 | 34.5 | `1.904 ± 0.010` | 30.81 | 1925.8 | 2.87 | 17.67 | 0.0076 | `5.41×` |
| `n48_nu024_kf2` (8 reps, conv. check) | 1.306 | 0.0068 | 19.9 | `1.717 ± 0.013` | 17.78 | 661.2 | 2.37 | 12.89 | 0.0040 | `3.14×` |
| `n48_nu016_kf2` (8 reps, under-res.) | 0.955 | 0.0424 | 27.8 | `1.788 ± 0.005` | 21.50 | 990.6 | 2.50 | 14.11 | 0.0051 | `3.65×` |
| Analytic `chi^2_5 / 5` | — | — | — | `1.400` | `5.544` | `43.24` | `1.265` | `5.400` | `~0.0001` | `1.00×` |

All four DNS-resolved ensembles (`k_max/k_eta >= 1.345`) exhibit strictly monotonic growth of `M_2, M_4, M_6, skew, kurt, P(>5<eps>), P(>10<eps>)` (reaching `2.6e-4` at `Re_lambda = 34.5`), and `M_4/M_4^G` with `Re_lambda`. Meanwhile, under-resolved `n48_nu016_kf2` (`k_max/k_eta = 0.955`) suppresses `M_4(r = 0)` by **`-17.1%`** and `M_6(r = 0)` by **`-35.9%`** relative to resolved `n64_nu016_kf2` (`k_max/k_eta = 1.345`), whereas resolved `n48_nu024_kf2` (`1.306`) agrees with `n64_nu024_kf2` (`1.806`) within `~1.2%` in `M_2` and `kurt`. On `n = 96, nu = 0.012, kf = 2`, exact all-site `M_2(r)` matches the original 4096-center `case 0, n = 96` values to `< 0.7%` across all `r in {1, 2, 4, 8, 16}`.

### 5.2 Separating finite-radius Gaussian averaging from dynamical intermittency (`tau_q`)

For `res_n96_nu012_kf2` (`Re_lambda = 34.5`, box length `L_box = 2*pi ≈ 122.6 eta`, grid spacing `dx = 2*pi/96 = 1.28 eta`, `eta = n/(2*pi*k_eta) = 0.783` sites, Taylor microscale `lambda/eta = 11.6`, integral scale `L_int = 0.947 ≈ 18.5 eta`):

| Interval (`r / eta`) | Quantity | `q = 2` | `q = 3` | `q = 4` | `q = 5` | `q = 6` |
|----------------------|----------|--------:|--------:|--------:|--------:|--------:|
| `4 -> 8` (`5.11 -> 10.2`) | Raw DNS `tau_q` | -0.263 | -0.744 | -1.394 | -2.168 | -3.031 |
| `4 -> 8` (`5.11 -> 10.2`) | Matched Gaussian `tau_q^G` | -0.136 | -0.398 | -0.777 | -1.256 | -1.821 |
| `4 -> 8` (`5.11 -> 10.2`) | **Excess `tau_q - tau_q^G`** | `-0.127 ± 0.004` | `-0.345 ± 0.014` | `-0.617 ± 0.029` | `-0.913 ± 0.051` | `-1.210 ± 0.080` |
| `8 -> 16` (`10.2 -> 20.4`) | Raw DNS `tau_q` | -0.159 | -0.461 | -0.892 | -1.432 | -2.064 |
| `8 -> 16` (`10.2 -> 20.4`) | Matched Gaussian `tau_q^G` | -0.054 | -0.162 | -0.325 | -0.544 | -0.817 |
| `8 -> 16` (`10.2 -> 20.4`) | **Excess `tau_q - tau_q^G`** | `-0.105 ± 0.002` | `-0.299 ± 0.008` | `-0.566 ± 0.019` | `-0.888 ± 0.038` | `-1.247 ± 0.065` |
| Ref. (inertial range) | K62 log-normal (`mu = 0.25`) | -0.250 | -0.750 | -1.500 | -2.500 | -3.750 |
| Ref. (inertial range) | She–Lévêque (1994) | -0.222 | -0.593 | -1.062 | -1.597 | -2.176 |

Thus, even across the viscous-to-Taylor crossover `r/eta = 5.11 -> 10.2` (approaching `lambda ≈ 11.6 eta`, while `L_int ≈ 18.5 eta`), **52%–60%** of the raw `4 -> 8` slope comes from finite-correlation-length ball averaging of a non-intermittent Gaussian field with the exact same spectrum (and **34%–40%** over `8 -> 16`, `r/eta = 10.2 -> 20.4`, which extends slightly past `L_int ≈ 18.5 eta`). Across all resolved runs, nonzero ball radii span `r/eta in [1.14, 20.4]` (with `L_int/eta = 11.3–18.5`), leaving no inertial separation `eta << r << L_int`. Fitting raw `4 -> 8` slopes directly against inertial-range `mu = 0.25` (Sreenivasan & Kailasnath 1993) would be a spurious coincidence. *(Revision note: `verify.py` previously computed `eta_sites = n/k_eta`, omitting the `2*pi` box length; this revision corrects it to `eta_sites = n/(2*pi*k_eta)`. All raw moments `M_q`, `tau_q`, `tau_q^G`, excess slopes, and flux statistics are unaffected.)*

### 5.3 Smooth Gaussian-filtered interscale kinetic-energy flux `Pi_l(x)`

For `res_n96_nu012_kf2` (`Re_lambda = 34.5`, `eta = 0.783` sites, `L_int = 0.947 ≈ 18.5 eta`, with the `k = 0` DC mode of `u_i u_j` restored at `G_l(0) = 1`):

| `w` (`l/eta`) | `<Pi_l>/eps_nu` | `Var/<Pi_l>^2` | `skew` | `kurt` | `P(Pi_l < 0)` | Gauss `<Pi>/eps` | Gauss `skew` | Gauss `kurt` | Gauss `P(<0)` | `<tau_ii>` |
|---------------|----------------:|---------------:|-------:|-------:|--------------:|-----------------:|-------------:|-------------:|--------------:|-----------:|
| `2` (`2.55`) | 0.071 | `4.23 ± 0.07` | `5.40 ± 0.22` | `62.60 ± 6.41` | `0.213 ± 0.001` | 0.001 | 0.03 | 9.78 | 0.496 | 0.0287 |
| `4` (`5.11`) | 0.207 | `3.54 ± 0.04` | `4.31 ± 0.16` | `38.33 ± 3.35` | `0.204 ± 0.002` | 0.002 | 0.05 | 9.70 | 0.496 | 0.1036 |
| `8` (`10.2`) | 0.408 | `2.91 ± 0.02` | `3.14 ± 0.09` | `21.10 ± 1.26` | `0.208 ± 0.002` | 0.007 | 0.08 | 9.38 | 0.494 | 0.3182 |
| `16` (`20.4`) | 0.436 | `2.70 ± 0.05` | `2.10 ± 0.06` | `11.59 ± 0.47` | `0.232 ± 0.003` | 0.013 | 0.10 | 8.70 | 0.491 | 0.7501 |

Four physical conclusions emerge (with `k = 0` properly included):
1. **Absence of an inertial plateau:** `<Pi_l>/eps_nu` peaks at `0.436` at `w = 16` (`l = 2*pi*16/96 = 1.047 ≈ 20.4 eta ≈ 1.11 L_int`, slightly larger than the integral scale `L_int ≈ 18.5 eta`, where `G_l^2(k_f = 2) = 0.694` and the half-power scale `k_half = sqrt(12 ln 2)/l = 2.75` already impinges on the forcing shell), well below `1.0`. Because forcing and viscous dissipation directly overlap across the narrow `L_int/eta ≈ 18.5` span, no inertial plateau forms at `Re_lambda = 34.5`.
2. **Monotonically decreasing kurtosis and cubic-Gaussian baseline:** Both DNS and matched-Gaussian kurtosis **decrease monotonically** with increasing filter width `l`. At `n = 96`, DNS `skew` falls from `5.40 ± 0.22` (`w = 2`) to `2.10 ± 0.06` (`w = 16`), and DNS `kurt` falls from `62.60 ± 6.41` (`w = 2, l/eta = 2.55`) to `38.33 ± 3.35` (`w = 4`), `21.10 ± 1.26` (`w = 8`), and `11.59 ± 0.47` (`w = 16, l/eta = 20.4`). Even with near-zero mean flux (`<Pi_l^G>/eps_nu <= 0.013`), small skewness (`|skew^G| <= 0.10`), and symmetric backscatter (`P^G(<0) = 0.491–0.496`), random-phase Gaussian fields produce a strong cubic-Gaussian baseline `kurt^G = 8.70–9.78` (`7.13–11.00` across all 6 ensembles), also decreasing with `l`. The dynamical intermittency excess `kurt - kurt^G` is therefore dramatic at viscous scales (`+52.8` at `w = 2`, `+28.6` at `w = 4`, `+11.7` at `w = 8`) and shrinks to `+2.89` at `w = 16` (`l/eta = 20.4 ≈ 1.11 L_int`).
3. **Non-monotonic backscatter fraction:** `P(Pi_l < 0)` is much lower than the Gaussian baseline (`0.491–0.496`) and exhibits a shallow minimum near `w = 4` (`l/eta = 5.11`): `0.213 ± 0.001` (`w = 2`) -> `0.204 ± 0.002` (`w = 4`) -> `0.208 ± 0.002` (`w = 8`) -> `0.232 ± 0.003` (`w = 16`) at `n = 96`. The same shallow minimum near `w = 4` holds across the other five ensembles (e.g., at `n = 64`: `0.211–0.227` at `w = 4`, rising to `0.289–0.392` at `w = 16` as `l` exceeds `L_int`).
4. **Scale trend of `Var(Pi_l)/<Pi_l>^2`:** At `n = 96`, `Var(Pi_l)/<Pi_l>^2` decreases monotonically over the four measured widths (`4.23 ± 0.07 -> 3.54 ± 0.04 -> 2.91 ± 0.02 -> 2.70 ± 0.05`, a `1.57×` drop), consistent qualitatively with decreasing normalized flux variance toward larger scales within the rising-`<Pi_l>` range (cf. Section 6.1 of Vela-Martín 2025, `10.1017/jfm.2025.10685`). Across the lower-`Re_lambda` ensembles where `w = 16` pushes further past `L_int` and `<Pi_l>` turns sharply down, however, `Var/<Pi_l>^2` is **not** globally monotonic: it reaches a minimum near `w = 4–8` and rises again at `w = 16` (`n = 64, nu = 0.024, kf = 2`: `3.64 -> 3.21 -> 2.92 -> 4.12`; `n = 64, nu = 0.016, kf = 2`: `3.97 -> 3.26 -> 2.87 -> 3.85`; `n = 64, nu = 0.016, kf = 3`: `3.56 -> 3.10 -> 3.30 -> 13.41`; `n = 48, nu = 0.024, kf = 2`: `3.60 -> 3.07 -> 3.12`).

*(Revision 2 note: In the earlier version of `solve_fixed.cpp.gz`, `modes` omitted `k = 0` and `flux_moments` reconstructed `bar{u_i u_j}` from `modes` only, omitting `<u_i u_j>` from the subfilter stress and adding a spurious zero-mean term `bar{S}_{ij}<u_i u_j>` to `Pi_l(x)`. That left `<Pi_l>`, the Parseval flux check, all trajectories, and all ball-dissipation statistics unchanged (`0.0` difference across all 44 runs), but swamped small-scale `Pi_l` and produced the earlier spurious `w = 2 -> 8` kurtosis rise, inflated `P(<0)` (`0.462` at `w = 2`), and steep `99.1 -> 2.9` variance drop. Restoring `k = 0` with `G_l(0) = 1` and verifying `<tau_ii> = sum_k w_k (1 - G_l(k)^2) |u_hat(k)|^2 > 0` eliminated the defect across all 44 runs and all 7 `diff`/`dth` runs; in `res_n48_nu024_kf2`, `w = 2` kurtosis rose from `6.00` to `37.71` and `P(<0)` fell from `0.432` to `0.232`, with kurtosis then decreasing to `22.98` at `w = 4` and `13.07` at `w = 8`.)*

## 6. Relation to verified literature

- **Field theory & mode coupling:** Verma (2025, `arXiv:2501.19367`) reviews nonequilibrium statistical field theory, energy fluxes, and intermittency in turbulence; Das & Bhattacharjee (1994, `10.1209/0295-5075/26/7/009`) studied two-point dissipation correlations in randomly stirred fluids using a lognormal approximation, which leaves higher-order `tau_q` (`q >= 3`) predictions open.
- **Coarse-grained flux & cascade locality:** Eyink (2005, `10.1016/j.physd.2005.05.018`) established deterministic smooth-filtering conditions for cascade locality; Vela-Martín (2025, `10.1017/jfm.2025.10685`, §6.1 / Fig. 8) benchmarked variance and kurtosis of subfilter kinetic-energy flux in isotropic DNS alongside the uncertainty cascade.
- **Intermittency exponents & extreme events:** Meneveau & Sreenivasan (1991, `10.1017/S0022112091001830`), Sreenivasan & Kailasnath (1993, `10.1063/1.858877`, `mu = 0.25 ± 0.05`), and She & Lévêque (1994, `10.1103/PhysRevLett.72.336`) define the canonical inertial-range multifractal and hierarchical benchmarks. High-`Re` DNS studies (Yeung, Zhai & Sreenivasan 2015, `10.1073/pnas.1517368112`; Buaria et al. 2019, `10.1088/1367-2630/ab0756`; Iyer, Sreenivasan & Yeung 2020, `10.1103/PhysRevFluids.5.054605`) demonstrate far stronger gradient intermittency and high-order transverse exponent saturation at `Re_lambda` orders of magnitude above the `18.5–34.5` regime accessible here.

## 7. References (all verified via search/abstract check)

1. M. K. Verma, "Turbulence: A Nonequilibrium Field Theory," *La Rivista del Nuovo Cimento* (2025), https://arxiv.org/abs/2501.19367.
2. A. Vela-Martín, "The uncertainty cascade in isotropic turbulence," *J. Fluid Mech.* **1021**, A8 (2025), https://doi.org/10.1017/jfm.2025.10685.
3. A. Das and J. K. Bhattacharjee, "Log normal intermittency and randomly stirred fluids," *EPL (Europhysics Letters)* **26**, 527–532 (1994), https://doi.org/10.1209/0295-5075/26/7/009.
4. Z.-S. She and E. Lévêque, "Universal scaling laws in fully developed turbulence," *Phys. Rev. Lett.* **72**, 336–339 (1994), https://doi.org/10.1103/PhysRevLett.72.336.
5. K. R. Sreenivasan and P. Kailasnath, "An update on the intermittency exponent in turbulence," *Phys. Fluids A* **5**, 512–514 (1993), https://doi.org/10.1063/1.858877.
6. C. Meneveau and K. R. Sreenivasan, "The multifractal nature of turbulent energy dissipation," *J. Fluid Mech.* **224**, 429–484 (1991), https://doi.org/10.1017/S0022112091001830.
7. G. L. Eyink, "Locality of turbulent cascades," *Physica D* **207**, 91–116 (2005), https://doi.org/10.1016/j.physd.2005.05.018.
8. P. K. Yeung, X. M. Zhai, and K. R. Sreenivasan, "Extreme events in computational turbulence," *PNAS* **112**, 12633–12638 (2015), https://doi.org/10.1073/pnas.1517368112.
9. D. Buaria, A. Pumir, E. Bodenschatz, and P. K. Yeung, "Extreme velocity gradients in turbulent flows," *New J. Phys.* **21**, 043004 (2019), https://doi.org/10.1088/1367-2630/ab0756.
10. K. P. Iyer, K. R. Sreenivasan, and P. K. Yeung, "Scaling exponents saturate in three-dimensional isotropic turbulence," *Phys. Rev. Fluids* **5**, 054605 (2020), https://doi.org/10.1103/PhysRevFluids.5.054605.
