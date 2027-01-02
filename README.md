# PC-11217: Gaussian-Field and 1-Loop EDQNM Moment Closures for Local Turbulent Energy Flux

This repository contains a self-contained analytical, quadrature, and 3D pseudospectral closure study addressing the partial-result milestone for **PC-11217** (*Field-theoretic prediction of higher moments of local turbulent energy flux*), comparing exact zero-free-parameter predictions against published high-Reynolds-number isotropic turbulence DNS data from Alexakis & Chibbaro (*arXiv:2004.14453*) and Buzzicotti et al. (*arXiv:1706.03219*).

## Key Results (Strictly Scoped Partial Result)

1. **Theorem 1 (Exact Scale-Invariance Null Result):** Any finite-order quasi-normal / 1-loop EDQNM closure evaluated on a scale-invariant Kolmogorov spectrum $E(k) = C_K \varepsilon^{2/3} k^{-5/3}$ yields $\tau_q^{\mathrm{QN}} = 0$ for all $q \ge 1$. Nonzero anomalous flux-moment exponents $\tau_q \neq 0$ require multi-loop resummations or non-Gaussian phase coherence beyond 1-loop perturbation theory.
2. **Theorem 2 (Exact Clark Gradient-Model Moments & Betchov Erratum):** For any 3D isotropic incompressible Gaussian velocity field, the exact Clark subfilter flux $\Pi_\ell^{\mathrm{Clark}} = \ell^2 [-\mathrm{Tr}(\bar S^3) + \mathrm{Tr}(\bar S \bar\Omega^2)]$ satisfies (with $J_2 = \langle \bar S_{ij}\bar S_{ij}\rangle$):
   - $\langle \Pi_S^2 \rangle / (\ell^4 J_2^3) = 7/50$, $\langle \Pi_\Omega^2 \rangle / (\ell^4 J_2^3) = 1/18$, $\langle \Pi_S \Pi_\Omega \rangle = 0$, $\langle \Pi_{\mathrm{Clark}}^2 \rangle / (\ell^4 J_2^3) = 44/225 \approx 0.195556$ (`0.248605 eps^2` for K41, $C_K = 1.6$).
   - $\langle \Pi_{\mathrm{Clark}}^4 \rangle / (\ell^8 J_2^6) = 30464/84375 \approx 0.361055$, exact flatness $F_\Pi^{\mathrm{Clark,G}} = 5712/605 \approx 9.441322$.
   - Exact conditional variance $\langle \Pi_{\mathrm{Clark}}^2 \mid S^2 \rangle / (\ell^4 J_2^3) = \frac{1}{18}(S^2/J_2)[1 + (S^2/J_2)^2]$.
   - Exact algebraic erratum in `arXiv:2004.14453` (`EnergyFlux.tex` lines 285-300, `\label{clark}` and the following unlabelled flux equation): the $\bar\Omega^2$ sign in the Clark stress is `-` (not `+`), the $\mathrm{Tr}(\bar S\bar\Omega^2)$ coefficient ratio in $\Pi_\ell^{\mathrm{Clark}}$ is `1` (not `3`), and Betchov's identity gives $\langle -\mathrm{Tr}(S^3)\rangle = 3\langle \mathrm{Tr}(S\Omega^2)\rangle$ (not `9`).
3. **Theorem 3 (Exact 6-Diagram 2-Loop Gaussian-Field Variance):** Exact isotropic 2-loop contraction of $\langle \Pi_\ell^2 \rangle_G$ for pure K41 ($C_K = 1.6$, $\varepsilon = 1$, desingularized $(p, q)$ quadrature on $k \in [10^{-5}, 10^5]$):
   - Gaussian F-SFS ($\hat G_q(k) = e^{-k^2/(2q^2)}$): $\langle \Pi_\ell^2 \rangle_G / \varepsilon^2 = 0.330350$.
   - Sharp F-SFS ($\tau = \overline{uu} - \bar u \bar u$): $\langle \Pi_\ell^2 \rangle_G / \varepsilon^2 = 7.84630$ (`23.75x` Gaussian; approaches `~8.016` as $k_{\min} \to 0$).
   - Sharp P-SFS ($\tau^P = \overline{uu} - \overline{\bar u \bar u}$): $\langle \Pi_\ell^2 \rangle_G / \varepsilon^2 = 3.21964$ (`9.75x` Gaussian; approaches `~3.304` as $k_{\min} \to 0$).
   - Explains the order-of-magnitude filter gap observed in DNS and isolates filter-dependent intermittency amplification $R_I = \mathrm{Var}_{\mathrm{DNS}} / \mathrm{Var}_G$: `5.74x-9.71x` (Gaussian F-SFS, `arXiv:2004.14453`), `2.64x-4.33x` (Sharp F-SFS, `arXiv:2004.14453`), and `2.61x-4.44x` (unshifted Sharp P-SFS central variance vs matched finite-box $[1, 341]$ spectrum, `arXiv:1706.03219` `H1`, $k_c \in [3, 20]$).
4. **Theorem 4 (1-Loop EDQNM Closure Calibration & 3D FFT Verification):** Exact Kraichnan/EDQNM integral $J = 0.190364$ ($C_K = 1.6 \Rightarrow \mu_0/\varepsilon^{1/3} = 0.48733$, Pouquet $\lambda = 0.4449$), paired with deterministic $N=64^3$ ($R=48$) and $N=96^3$ ($R=20$) 3D FFT ensembles evaluating both exact Laplace-quadrature triad damping $\theta_{kpq} = (\mu_k + \mu_p + \mu_q)^{-1}$ and single-leg damping $\mu_k^{-1}$.
5. **Forensic Cauchy-Schwarz Erratum (`arXiv:2004.14453` Fig. 4 `FLAT_HD0.eps`):** The published Gaussian-filter kurtosis violates the exact bound $K \ge S^2 + 1$ at all 8 wavenumbers $q = 2, 4, \dots, 256$ by factors of `6.0x-34.0x` (e.g. `0.0631` vs `2.14` at $q=2$). Rescaling by $(\mathrm{Var}_{\mathrm{sharp}}/\mathrm{Var}_{\mathrm{gauss}})^2$ restores feasibility (`2.15x-3.77x` above $S_g^2 + 1$) and aligns closely with the unshifted `arXiv:1706.03219` `H1` flatness curve.

## Explicit Scope Limit

This is a **partial result** and does **not** derive the anomalous inertial-range scaling exponents $\tau_q \neq 0$ for $q \ge 3$ from first principles.

## Reproduction

```sh
sh verify.sh
```

`verify.sh` recomputes Theorems 2-4, validates the archived 3D FFT + Laplace EDQNM JSON outputs, checks the forensic Cauchy-Schwarz and matched finite-box Buzzicotti H1 comparisons, executes a fresh deterministic $N=32^3$ FFT check, and passes `7/7` fail-closed tamper tests. Output matches `check_output.txt` byte-for-byte.

## Sources

- A. Alexakis and S. Chibbaro, *On the local energy flux of turbulent flows*, arXiv:2004.14453v1 (2020).
- M. Buzzicotti, M. Linkmann, H. Aluie, L. Biferale, J. Brasseur, and C. Meneveau, *Effect of filter type on the statistics of energy transfer between resolved and subfilter scales from a-priori analysis of direct numerical simulations of isotropic turbulence*, arXiv:1706.03219v3 (2017).
- M. K. Verma, *Turbulence: A Nonequilibrium Field Theory*, *La Rivista del Nuovo Cimento* (2025), arXiv:2501.19367v2 (citing A. Das and J. K. Bhattacharjee, *EPL* **26**, 527-532 (1994)).

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
