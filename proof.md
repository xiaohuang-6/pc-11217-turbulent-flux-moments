# Gaussian-Field and 1-Loop EDQNM Moment Closures for Local Turbulent Energy Flux (PC-11217)

## 1. Scope and Problem Statement

**PC-11217** (*Field-theoretic prediction of higher moments of local turbulent energy flux*) asks for a field-theoretic or mode-coupling prediction of higher moments $\langle \Pi_\ell^q \rangle$ ($q \ge 3$) and intermittency exponents $\tau_q$ of the local turbulent energy flux $\Pi_\ell(\mathbf{x})$ defined via $\langle \Pi_\ell^q \rangle = A_q \langle \Pi \rangle^q (\ell/L)^{\tau_q}$ (Verma, *arXiv:2501.19367v2*, Section "Field Theory for Intermittency", Eq. `eq:Pi_l`; citing Das & Bhattacharjee, *EPL* **26**, 527-532 (1994), who computed the two-point correlation $\langle \Pi(\mathbf{x})\Pi(\mathbf{x}+\mathbf{l})\rangle$ in mode-coupling theory).

This document presents a **strictly scoped partial result**:
- It derives **exact** zero-free-parameter predictions for the variance, flatness, conditional variance, and leading $O(\theta)$ 1-loop EDQNM skewness of $\Pi_\ell(\mathbf{x})$ across three standard filters (Gaussian F-SFS, Sharp F-SFS, and Sharp P-SFS).
- It compares these predictions directly against published high-Reynolds-number DNS data in Alexakis & Chibbaro (*arXiv:2004.14453v1*, $1024^3$, $\mathrm{Re} = 2000$) and Buzzicotti et al. (*arXiv:1706.03219v3*, data-set `H1`, $1024^3$, hyperviscous $\alpha = 2$).
- It establishes two reproducible errata in *arXiv:2004.14453v1*: (i) algebraic coefficient/sign errors in the Clark model and Betchov identity (`EnergyFlux.tex` lines 285-300), and (ii) a Cauchy-Schwarz violation $K < S^2 + 1$ in the plotted Gaussian-filter kurtosis (`FLAT_HD0.eps`, Fig. 4) at all 8 wavenumbers $q = 2, 4, \dots, 256$.
- **Explicit open gap:** This work does **not** derive the anomalous inertial-range exponents $\tau_q \neq 0$ for $q \ge 3$ from first principles.

## 2. Definitions and Filter Conventions

For an incompressible velocity field $\mathbf{u}(\mathbf{x})$ ($\nabla\cdot\mathbf{u} = 0$) in a triply periodic cube of side $2\pi$, a low-pass filter $\overline{f}_\ell(\mathbf{x}) = \sum_{\mathbf{k}} \hat G_\ell(k)\hat f(\mathbf{k}) e^{i\mathbf{k}\cdot\mathbf{x}}$ defines the resolved strain rate $\bar S_{ij} = \frac{1}{2}(\partial_j \bar u_i + \partial_i \bar u_j)$, rotation rate $\bar\Omega_{ij} = \frac{1}{2}(\partial_j \bar u_i - \partial_i \bar u_j)$, subfilter stress tensor, and pointwise subfilter energy flux:

$$\Pi_\ell(\mathbf{x}) = -\bar S_{ij}(\mathbf{x})\,\tau_{ij}(\mathbf{x}).$$

We treat three standard formulations:

1. **Gaussian F-SFS** (*arXiv:2004.14453v1*, `EnergyFlux.tex:224`, $\label{gauss}$; *arXiv:1706.03219v3*, `postprint.tex:458`):
   $$\hat G_q(k) = \exp\!\left(-\frac{k^2}{2q^2}\right), \qquad \ell = q^{-1} = \Delta = \frac{\pi}{k_c}, \qquad \tau_{ij} = \overline{u_i u_j} - \bar u_i \bar u_j.$$
2. **Sharp F-SFS** (*arXiv:2004.14453v1*, `EnergyFlux.tex:229-231`, $\label{sharp}$):
   $$\hat G_{k_c}(k) = \mathbf{1}[k < k_c], \qquad \tau_{ij} = \overline{u_i u_j} - \bar u_i \bar u_j.$$
   In Fourier space, the interaction kernel on a triad $\mathbf{s} = \mathbf{p} + \mathbf{q}$ is $K_S(\mathbf{s}; \mathbf{p}, \mathbf{q}) = \mathbf{1}[s < k_c] - \mathbf{1}[p < k_c]\mathbf{1}[q < k_c]$. Notice $K_S = -1$ when $p, q < k_c$ and $s \ge k_c$ (the high-$k$ Leonard component).
3. **Sharp P-SFS** (*arXiv:1706.03219v3*, `postprint.tex:515-535`, double-filtered projector):
   $$\hat G_{k_c}(k) = \mathbf{1}[k < k_c], \qquad \tau_{ij}^P = \overline{u_i u_j} - \overline{\bar u_i \bar u_j}.$$
   Its Fourier kernel is $K_P(\mathbf{s}; \mathbf{p}, \mathbf{q}) = \mathbf{1}[s < k_c]\bigl(1 - \mathbf{1}[p < k_c]\mathbf{1}[q < k_c]\bigr) \in \{0, 1\}$, satisfying $K_P^2 = K_P$.

For a 3D isotropic incompressible Gaussian velocity field with energy spectrum $E(k)$ (normalized so $\frac{1}{2}\langle |\mathbf{u}|^2\rangle = \int_0^\infty E(k)\,dk$), the two-point Fourier covariance is

$$\langle \hat u_i(\mathbf{k}) \hat u_j^*(\mathbf{k}') \rangle = \delta_{\mathbf{k},\mathbf{k}'} P_{ij}(\mathbf{k})\,\frac{E(k)}{4\pi k^2}, \qquad P_{ij}(\mathbf{k}) = \delta_{ij} - \frac{k_i k_j}{k^2},$$

and the mean squared filtered strain rate is $J_2 = \langle \bar S_{ij}\bar S_{ij}\rangle = \int_0^\infty k^2 \hat G_\ell^2(k)\,E(k)\,dk$ (since $\langle |\nabla\bar{\mathbf{u}}|^2\rangle = 2J_2$ and $\langle \bar S_{ij}\bar S_{ij}\rangle = \langle \bar\Omega_{ij}\bar\Omega_{ij}\rangle = J_2$).

## 3. Theorem 1: Scale-Invariance Null Result at Finite Perturbative Order

**Theorem 1.** Consider a scale-invariant isotropic energy spectrum $E(k) = C_K \varepsilon^{2/3} k^{-5/3}$ on $(0, \infty)$ with Markovianized eddy damping $\mu(k) = \mu_0 \varepsilon^{1/3} k^{2/3}$, and any filter kernel $\hat G_\ell(k) = \phi(k\ell)$ depending only on the dimensionless product $k\ell$. If all connected velocity cumulants are truncated at any finite order of the quasi-normal / 1-loop EDQNM expansion around the Gaussian state, and every resulting wavenumber integral converges in both the infrared ($k \to 0$) and ultraviolet ($k \to \infty$), then for every integer $q \ge 1$:

$$\langle \Pi_\ell^q \rangle^{\mathrm{QN}} = C_q^{\mathrm{QN}}\,\varepsilon^q, \qquad \tau_q^{\mathrm{QN}} = 0.$$

**Proof.** Rescale all wavevectors by $\tilde{\mathbf{k}} = \ell\mathbf{k}$, coordinates by $\tilde{\mathbf{x}} = \mathbf{x}/\ell$, and Fourier velocity modes by $\hat{\mathbf{u}}(\mathbf{k}) = \varepsilon^{1/3}\ell^{10/3}\tilde{\mathbf{u}}(\tilde{\mathbf{k}})$. Checking each building block:

1. **Gaussian covariance:** Using $\delta^3(\mathbf{k}-\mathbf{k}') = \ell^3\delta^3(\tilde{\mathbf{k}}-\tilde{\mathbf{k}}')$ and $E(k)/(4\pi k^2) = \varepsilon^{2/3}\ell^{11/3} C_K \tilde k^{-5/3}/(4\pi\tilde k^2)$, the rescaled covariance is $\langle \tilde u_i(\tilde{\mathbf{k}})\tilde u_j^*(\tilde{\mathbf{k}}')\rangle = \delta^3(\tilde{\mathbf{k}}-\tilde{\mathbf{k}}')P_{ij}(\tilde{\mathbf{k}})C_K \tilde k^{-5/3}/(4\pi\tilde k^2)$, completely independent of $\varepsilon$ and $\ell$.
2. **Real-space velocity and filter:** $\mathbf{u}(\mathbf{x}) = \int d^3\mathbf{k}\,e^{i\mathbf{k}\cdot\mathbf{x}}\hat{\mathbf{u}}(\mathbf{k}) = \varepsilon^{1/3}\ell^{1/3}\tilde{\mathbf{u}}(\tilde{\mathbf{x}})$, and $\hat G_\ell(k) = \phi(\tilde k)$ is independent of $\varepsilon$ and $\ell$.
3. **Markovianized Navier-Stokes vertex:** In $\hat{\mathbf{u}}^{(1)}(\mathbf{k}) = \int d^3\mathbf{p}\,\theta_{kpq}[-i\mathbf{k}\cdot\hat{\mathbf{u}}(\mathbf{q})]\mathcal{P}_{\mathbf{k}}\hat{\mathbf{u}}(\mathbf{p})$, we have $\theta_{kpq} = (\mu_k+\mu_p+\mu_q)^{-1} = \varepsilon^{-1/3}\ell^{2/3}\tilde\theta_{\tilde k\tilde p\tilde q}$, $d^3\mathbf{p} = \ell^{-3}d^3\tilde{\mathbf{p}}$, $\mathbf{k} = \ell^{-1}\tilde{\mathbf{k}}$, and $\hat{\mathbf{u}}\hat{\mathbf{u}} = \varepsilon^{2/3}\ell^{20/3}\tilde{\mathbf{u}}\tilde{\mathbf{u}}$. Their product scales as $\varepsilon^{1/3}\ell^{2/3-3-1+20/3} = \varepsilon^{1/3}\ell^{10/3}$, matching $\hat{\mathbf{u}}^{(0)}(\mathbf{k})$ identically. By induction, every higher-order tree/loop response $\hat{\mathbf{u}}^{(n)}(\mathbf{k})$ (and hence every finite-order connected cumulant) is strictly scale-covariant with the same prefactor $\varepsilon^{1/3}\ell^{10/3}$.
4. **Local flux insertion:** $\bar S_{ij}(\mathbf{x}) = \varepsilon^{1/3}\ell^{-2/3}\tilde S_{ij}(\tilde{\mathbf{x}})$ and $\tau_{ij}(\mathbf{x}) = \varepsilon^{2/3}\ell^{2/3}\tilde\tau_{ij}(\tilde{\mathbf{x}})$, so $\Pi_\ell(\mathbf{x}) = \varepsilon\,\tilde\Pi_1(\tilde{\mathbf{x}})$.

Because every diagram in the finite-order expansion is assumed IR- and UV-convergent, no integral cutoff $L$ or viscous cutoff $\eta$ enters. Therefore $\langle \Pi_\ell^q\rangle^{\mathrm{QN}} = \varepsilon^q \langle \tilde\Pi_1^q\rangle^{\mathrm{QN}} = C_q^{\mathrm{QN}}\varepsilon^q$ with $C_q^{\mathrm{QN}}$ independent of $\ell$, proving $\tau_q^{\mathrm{QN}} = 0$ identically. $\square$

**Consequence.** Nonzero anomalous exponents $\tau_q \neq 0$ cannot arise from 1-loop (or any finite-loop IR/UV-convergent) Gaussian/EDQNM expansion; they require genuine non-Gaussian scale-breaking (IR cutoff $L$ entering through multi-loop resummations, anomalous vertex/mass dimensions, or coherent-structure intermittency).

## 4. Theorem 2: Exact Clark Gradient-Model Moments and Betchov Erratum

### 4.1 Exact Clark Expansion and Erratum in arXiv:2004.14453v1

Write the filtered velocity gradient as $A_{im} = \partial_m \bar u_i = \bar S_{im} + \bar\Omega_{im}$, with $\bar S^T = \bar S$, $\bar\Omega^T = -\bar\Omega$, and $\mathrm{Tr}(A) = \mathrm{Tr}(\bar S) = 0$. The leading gradient (Clark) expansion of the Gaussian-filtered subfilter stress $\tau_{ij} = \ell^2 (\partial_m \bar u_i)(\partial_m \bar u_j) + O(\ell^4)$ satisfies (verified symbolically in `verify.py:check_betchov_identity()`):

$$\tau^{\mathrm{Clark}} = \ell^2 A A^T = \ell^2 (\bar S + \bar\Omega)(\bar S - \bar\Omega) = \ell^2\bigl(\bar S^2 - \bar\Omega^2 + \bar\Omega\bar S - \bar S\bar\Omega\bigr).$$

Taking the negative contraction with $\bar S$ (and using $\mathrm{Tr}(\bar S\bar\Omega\bar S) = \mathrm{Tr}(\bar S^2\bar\Omega) = 0$ by symmetry/antisymmetry) yields:

$$\Pi_\ell^{\mathrm{Clark}} = -\mathrm{Tr}(\bar S \tau^{\mathrm{Clark}}) = \ell^2\bigl[-\mathrm{Tr}(\bar S^3) + \mathrm{Tr}(\bar S\bar\Omega^2)\bigr] \equiv \ell^2(\Pi_S + \Pi_\Omega).$$

Furthermore, expanding $\mathrm{Tr}(A^3) = \mathrm{Tr}((\bar S + \bar\Omega)^3) = \mathrm{Tr}(\bar S^3) + 3\,\mathrm{Tr}(\bar S\bar\Omega^2)$ and applying homogeneity $\langle \mathrm{Tr}(A^3)\rangle = 0$ gives Betchov's exact identity:

$$\langle -\mathrm{Tr}(\bar S^3)\rangle = 3\,\langle \mathrm{Tr}(\bar S\bar\Omega^2)\rangle.$$

**Erratum in *arXiv:2004.14453v1* (`EnergyFlux.tex`, lines 285-300):**
- Lines 289-290 (`\label{clark}`) print $+\bar\Omega_\ell^2$ instead of $-\bar\Omega_\ell^2$.
- Line 297 prints $-\mathrm{Tr}(\bar S_\ell^3) + 3\,\mathrm{Tr}(\bar S_\ell\bar\Omega_\ell^2)$ instead of $-\mathrm{Tr}(\bar S_\ell^3) + \mathrm{Tr}(\bar S_\ell\bar\Omega_\ell^2)$ (factor of `3` on the vortex-stretching term; the exact coefficient ratio is `1`).
- Line 300 writes $\langle -\mathrm{Tr}(\bar S_\ell^3)\rangle = \langle 9\,\mathrm{Tr}(\bar S_\ell\bar\Omega_\ell^2)\rangle$ instead of $3\,\langle \mathrm{Tr}(\bar S_\ell\bar\Omega_\ell^2)\rangle$ (factor of `3` error).

### 4.2 Exact Rational Moments in an Isotropic Gaussian Field

**Theorem 2.** Let $\mathbf{u}$ be a 3D isotropic incompressible Gaussian field with filtered strain variance $J_2 = \langle \bar S_{ij}\bar S_{ij}\rangle$. Define $r^2 = \bar S_{ij}\bar S_{ij}/J_2$, $\Pi_S = -\mathrm{Tr}(\bar S^3)$, and $\Pi_\Omega = \mathrm{Tr}(\bar S\bar\Omega^2)$. Then:

1. $\Pi_S$ and $\Pi_\Omega$ are uncorrelated: $\langle \Pi_S \Pi_\Omega \rangle = 0$.
2. Exact second moments (normalized by $\ell^4 J_2^3$):
   $$\frac{\langle \Pi_S^2\rangle}{J_2^3} = \frac{7}{50}, \qquad \frac{\langle \Pi_\Omega^2\rangle}{J_2^3} = \frac{1}{18}, \qquad \frac{\langle (\Pi_\ell^{\mathrm{Clark}})^2\rangle}{\ell^4 J_2^3} = \frac{44}{225} \approx 0.195556.$$
3. Exact fourth moments (normalized by $\ell^8 J_2^6$):
   $$\frac{\langle \Pi_S^4\rangle}{J_2^6} = \frac{3003}{12500}, \quad \frac{\langle 6\Pi_S^2\Pi_\Omega^2\rangle}{J_2^6} = \frac{77}{750}, \quad \frac{\langle 4\Pi_S\Pi_\Omega^3\rangle}{J_2^6} = -\frac{14}{675}, \quad \frac{\langle \Pi_\Omega^4\rangle}{J_2^6} = \frac{7}{180},$$
   summing to
   $$\frac{\langle (\Pi_\ell^{\mathrm{Clark}})^4\rangle}{\ell^8 J_2^6} = \frac{30464}{84375} \approx 0.361055.$$
4. Exact flatnesses (kurtoses):
   $$F(\Pi_S) = \frac{429}{35} \approx 12.2571, \qquad F(\Pi_\Omega) = \frac{63}{5} = 12.6, \qquad F(\Pi_\ell^{\mathrm{Clark}}) = \frac{5712}{605} \approx 9.441322.$$
5. Exact conditional variance given local filtered strain magnitude $S^2 = \bar S_{ij}\bar S_{ij}$:
   $$\frac{\langle (\Pi_\ell^{\mathrm{Clark}})^2 \mid S^2\rangle}{\ell^4 J_2^3} = \frac{1}{18}\frac{S^2}{J_2}\left[1 + \left(\frac{S^2}{J_2}\right)^2\right].$$
6. For a pure K41 spectrum $E(k) = C_K \varepsilon^{2/3} k^{-5/3}$ with Gaussian filter $\hat G_\ell(k) = e^{-k^2\ell^2/2}$, $J_2 = \frac{1}{2} C_K \Gamma(2/3)\,\varepsilon^{2/3}\ell^{-4/3}$, so for $C_K = 1.6$:
   $$\langle (\Pi_\ell^{\mathrm{Clark}})^2\rangle = \frac{44}{225}\left(\frac{1}{2} C_K \Gamma(2/3)\right)^3 \varepsilon^2 \approx 0.248605\,\varepsilon^2.$$

**Proof.** In an orthonormal basis of the 5D traceless-symmetric tensor space and 3D antisymmetric tensor space, the isotropic Gaussian law makes $(s_1,\dots,s_5) \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, J_2/5)$ and $(w_1,w_2,w_3) \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, J_2/3)$ mutually independent. In principal axes of $\bar S$ with eigenvalues $\lambda_1 \ge \lambda_2 \ge \lambda_3$ ($\sum \lambda_a = 0$), write $\lambda_a = \sqrt{2/3}\,r J_2^{1/2}\cos(\phi + 2\pi(a-1)/3)$ with $r^2 \sim \chi^2_5 / 5$ independent of $\cos(3\phi) \sim \mathrm{Uniform}[-1,1]$. Then:
- $\Pi_S/J_2^{3/2} = -(r^3/\sqrt{6})\cos(3\phi)$, and $\mathbb{E}[r^{2m}] = \prod_{j=0}^{m-1}(5+2j)/5^m$ gives $\mathbb{E}[r^2]=1$, $\mathbb{E}[r^4]=7/5$, $\mathbb{E}[r^6]=63/25$, $\mathbb{E}[r^8]=693/125$, $\mathbb{E}[r^{12}]=135135/15625$.
- Writing $\Pi_\Omega/J_2^{3/2} = -\frac{1}{2}\sum_a \tilde\lambda_a \tilde w_a^2$ with $\tilde w_a \stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,1/3)$, Wick's theorem gives $\mathbb{E}[\Pi_\Omega \mid \bar S] = 0$, $\mathbb{E}[\Pi_\Omega^2 \mid \bar S] = r^2/18$, $\mathbb{E}[\Pi_\Omega^3 \mid \bar S] = -\Pi_S/(27 J_2^{3/2})$, and $\mathbb{E}[\Pi_\Omega^4 \mid \bar S] = r^4/36$.
- Averaging over $\cos(3\phi) \sim \mathrm{Uniform}[-1,1]$ ($\mathbb{E}[\cos^2(3\phi)]=1/3$, $\mathbb{E}[\cos^4(3\phi)]=1/5$) gives $\mathbb{E}[\Pi_S^2 \mid r^2] = \frac{1}{18} r^6$, hence item 5, and exact expectation over $r^2$ gives items 1-4. All 2nd moments are additionally cross-checked by direct 8-variable Cartesian Wick contraction in `theory_exact.py:exact_clark_theorem()`. $\square$

**Physical meaning of item 5:** Even in a completely structureless Gaussian field, $\langle \Pi^2 \mid S^2\rangle$ crosses over smoothly from $O(S^2)$ at small strain (dominated by vorticity stretching $\Pi_\Omega^2$) to $O(S^6)$ at large strain (dominated by pure strain $\Pi_S^2$), producing an exact baseline flatness of $9.44$ (far above the Gaussian value $3$).

## 5. Theorem 3: Exact 6-Diagram 2-Loop Gaussian-Field Variance

Writing $\Pi_\ell(\mathbf{x})$ in Fourier space for a general isotropic filter kernel $K(\mathbf{s}; \mathbf{p}, \mathbf{q}) = \hat G(s) - \hat G(p)\hat G(q)$ (F-SFS) or $K_P(\mathbf{s}; \mathbf{p}, \mathbf{q}) = \hat G(s)[1 - \hat G(p)\hat G(q)]$ (P-SFS), each realization of $\Pi_\ell(\mathbf{x})$ is cubic in $\mathbf{u}$:

$$\Pi_\ell(\mathbf{x}) = -i \sum_{\mathbf{p},\mathbf{q}} \hat G(|\mathbf{p}+\mathbf{q}|)\,K(\mathbf{p}+\mathbf{q};\mathbf{p},\mathbf{q})\,(\mathbf{p}+\mathbf{q})_j\,\hat u_i(\mathbf{p}+\mathbf{q})^*\,\hat u_i(\mathbf{p})\,\hat u_j(\mathbf{q})\,e^{i\dots}.$$

For a zero-mean isotropic Gaussian field, $\langle \Pi_\ell \rangle_G = 0$, and Wick's theorem decomposes the variance $\langle \Pi_\ell^2\rangle_G$ into exactly $3! = 6$ cross-vertex pairings of the two triads $(\mathbf{s}=\mathbf{p}+\mathbf{q})$ and $(\mathbf{s}'=\mathbf{p}'+\mathbf{q}')$, grouped into three symmetry classes (`theory_exact.py:two_loop_var()`):

$$\langle \Pi_\ell^2 \rangle_G = I_{12} + I_{34} + I_{56},$$

where, letting $\mu = \hat{\mathbf{p}}\cdot\hat{\mathbf{q}}$, $s = |\mathbf{p}+\mathbf{q}| = \sqrt{p^2 + q^2 + 2pq\mu}$, and defining the angular kernel moments

$$M_n(a,b) = \frac{1}{2}\int_{-1}^{1} \mu^n K(s;a,b)\,d\mu, \qquad Q_n(a,b) = \frac{1}{2}\int_{-1}^{1} \mu^n K(s;a,b)^2\,d\mu,$$

with $g_1 = -\frac{1}{2}(M_1 - M_3)$, $g_2 = M_1 + g_1$, $A_r(k) = \int k' \hat G(k') E(k') g_r(k,k')\,dk'$ ($r=1,2$), the exact contraction evaluates to:

- **Direct (strain-stress) pair $I_{12}$:**
  $$I_{12} = J_2 \iint E(a)E(b)\,\frac{13 Q_0(a,b) + Q_2(a,b)}{15}\,da\,db, \qquad J_2 = \int k^2 \hat G(k)^2 E(k)\,dk.$$
- **Cross-vertex pairs $I_{34}$ and $I_{56}$:**
  $$I_{34} = \int E(k)\bigl[6 A_1(k)^2 + 2 A_1(k) A_2(k)\bigr]\,dk, \qquad I_{56} = \int E(k)\bigl[2 A_1(k)^2 + 6 A_1(k) A_2(k)\bigr]\,dk.$$

For sharp filters, $I_{12}$ has both a thin ridge near $p \approx q \gg k_c$ ($s < k_c$) and an integrable IR sweeping corner near $p \sim s \sim k_c, q \to 0$ (where the active width in $p$ is $q$, giving integrand $\propto q E(q) \sim q^{1-\alpha}$). `theory_exact.py:exact_S12_sharp()` integrates directly over $(p, q)$ with cancellation-free analytical angular moments $Q_0, Q_2$ and desingularized variables $q = k_c t^3$ (and $p = k_c t^3$ in $p,q<k_c$) plus $v = p - q$ for $p,q>k_c$. For K41 ($\alpha = 5/3$), $q^{1-\alpha} = q^{-2/3}$ is integrable as $k_{\min} \to 0$ (mapped smoothly to $O(1)$ by $t^3$), whereas for $\alpha \ge 2$ the sharp-filter sweeping integral diverges as $k_{\min} \to 0$ ($\propto \ln(k_c/k_{\min})$ at $\alpha = 2$, $\propto k_{\min}^{2-\alpha}$ for $\alpha > 2$). In the Clark limit ($\ell k_{\max} \ll 1$), `verify.py:check_clark_limit_of_2loop()` confirms $I_{12} + I_{34} + I_{56}$ reproduces Theorem 2's exact rational $44/225$ (rel. error `4.42e-9` at $\ell k_0 = 0.01$).

### 5.1 Pure K41 Convergence ($C_K = 1.6, \varepsilon = 1$)

| Wavenumber range $[k_{\min}, k_{\max}]$ | Gaussian F-SFS ($I_{12} / I_{34} / I_{56}$) | Sharp F-SFS ($I_{12} / I_{34} / I_{56}$) | Sharp P-SFS ($I_{12} / I_{34} / I_{56}$) | $\mathrm{Sf}/\mathrm{G}$ | $\mathrm{Sp}/\mathrm{G}$ |
|---|---:|---:|---:|---:|---:|
| $[10^{-2}, 10^2]$ | `0.328378` (`0.47654 / -0.01297 / -0.13519`) | `6.22646` (`6.56319 / -0.01933 / -0.31740`) | `2.41430` (`2.49711 / -0.00650 / -0.07631`) | `18.96` | `7.35` |
| $[10^{-3}, 10^3]$ | `0.330259` (`0.47937 / -0.01305 / -0.13606`) | `7.19482` (`7.53416 / -0.01948 / -0.31986`) | `2.89438` (`2.97840 / -0.00657 / -0.07745`) | `21.79` | `8.76` |
| $[10^{-4}, 10^4]$ | `0.330346` (`0.47950 / -0.01305 / -0.13610`) | `7.64038` (`7.97970 / -0.01948 / -0.31985`) | `3.11706` (`3.20117 / -0.00658 / -0.07752`) | `23.13` | `9.44` |
| $[10^{-5}, 10^5]$ | **`0.330350`** (`0.47951 / -0.01305 / -0.13611`) | **`7.84630`** (`8.18546 / -0.01944 / -0.31972`) | **`3.21964`** (`3.30375 / -0.00659 / -0.07753`) | **`23.75`** | **`9.75`** |

As $k_{\min} \to 0$ and $k_{\max} \to \infty$ (checked at $[10^{-9}, 10^8]$), the sharp-filter values approach $\langle \Pi^2\rangle_G^{\mathrm{Sharp\,F}}/\varepsilon^2 \approx 8.016$ and $\langle \Pi^2\rangle_G^{\mathrm{Sharp\,P}}/\varepsilon^2 \approx 3.304$ (finite-IR convergence scales as $O((k_{\min}/k_c)^{1/3})$).

**Spectral-slope scan** ($E(k) = k^{-\alpha}$, fixed IR/UV cutoffs $k \in [10^{-3}, 10^3]$, $\ell = k_c = 1$): the Sharp-to-Gaussian variance ratio increases strictly monotonically with spectral steepness $\alpha$: `8.16` ($\alpha=1.0$), `12.65` ($1.3$), `16.90` ($1.5$), `21.79` ($5/3$), `38.87` ($2.0$), `69.53` ($2.3$), `110.41` ($2.6$). *Important cutoff disclosure:* for $\alpha \ge 2$, the sharp-filter values diverge as $k_{\min} \to 0$ (random-sweeping IR divergence), whereas the Gaussian-filter variance stays IR-finite for $\alpha < 3$.

### 5.2 Comparison Against Published High-Re DNS Data

#### Comparison A: Alexakis & Chibbaro (*arXiv:2004.14453v1*, $1024^3$, $\nu = 5\times 10^{-4}$, $\varepsilon = 1$, $k \in [1, 341]$)

Using the finite-Re Pope model spectrum $E(k) = C_K k^{-5/3}\exp[-5.2((k\eta)^4 + 0.40^4)^{1/4} + 5.2\cdot 0.40]$ ($\eta = \nu^{3/4}\varepsilon^{-1/4}$, $C_K = 1.6$):

| $q$ | $q\eta$ | $\mathrm{Var}_G^{\mathrm{Gauss}}$ | DNS Gauss | $R_I^{\mathrm{Gauss}}$ | $\mathrm{Var}_G^{\mathrm{Sharp\,F}}$ | DNS Sharp F | $R_I^{\mathrm{Sharp\,F}}$ | $\mathrm{Sf}/\mathrm{G}$ (thy) | $\mathrm{Sf}/\mathrm{G}$ (DNS) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `0.007` | `0.0996` | `1.365` | `13.71` | `0.8250` | `13.115` | `15.90` | `8.29` | `9.61` |
| `4` | `0.013` | `0.2092` | `1.421` | `6.79` | `2.3873` | `10.326` | `4.33` | `11.41` | `7.27` |
| `8` | `0.027` | `0.2767` | `1.588` | `5.74` | `3.6630` | `9.659` | `2.64` | `13.24` | `6.08` |
| `16` | `0.053` | `0.3076` | `2.129` | `6.92` | `4.6302` | `12.335` | `2.66` | `15.05` | `5.79` |
| `32` | `0.107` | `0.3143` | `2.751` | `8.75` | `5.3437` | `18.816` | `3.52` | `17.00` | `6.84` |
| `64` | `0.214` | `0.2708` | `2.630` | `9.71` | `5.5985` | `22.199` | `3.97` | `20.68` | `8.44` |
| `128` | `0.428` | `0.1341` | `1.403` | `10.47` | `3.4661` | `11.628` | `3.35` | `25.85` | `8.29` |
| `256` | `0.856` | `0.0274` | `0.370` | `13.53` | `0.3190` | `1.769` | `5.54` | `11.66` | `4.78` |

#### Comparison B: Buzzicotti et al. (*arXiv:1706.03219v3*, data-set `H1`, $1024^3$, hyperviscous $\alpha = 2$, $k \in [1, 341]$)

In `fig6a.pdf` and `fig7a.pdf` of *arXiv:1706.03219v3*, the caption (`postprint.tex:1051-1052, 1071-1072`) states that $\tilde\Pi^\Delta$ (F-SFS) and $\bar\Pi^\Delta + \bar\Pi^\Delta_L$ are vertically shifted for presentational clarity (coinciding at $k_c = 20$), whereas **$\bar\Pi^\Delta$ (Sharp P-SFS, open squares) is strictly unshifted**. Critically, `fig6a.pdf` plots the **uncentered** second moment $\langle (\bar\Pi^\Delta/\varepsilon)^2\rangle$, not the central variance $\mathrm{Var}(\bar\Pi^\Delta/\varepsilon) = \langle (\bar\Pi^\Delta/\varepsilon)^2\rangle - \langle \bar\Pi^\Delta/\varepsilon\rangle^2$. Because $\bar\Pi^\Delta$ is a sharp Galerkin projector with inertial-range mean flux $\langle \bar\Pi^\Delta\rangle/\varepsilon \approx 1$, the central DNS variance is $\langle (\bar\Pi^\Delta/\varepsilon)^2\rangle - 1$ (while for a Gaussian field $\langle \bar\Pi^\Delta\rangle_G = 0$, so $\mathrm{Var}_G^P = \langle (\bar\Pi^\Delta/\varepsilon)^2\rangle_G$). Moreover, at low $k_c \in [3, 20]$ in a periodic box ($k_{\min} = 1, k_{\max} = 341$), finite-box IR truncation substantially lowers $\mathrm{Var}_G^P$ below the infinite-domain limit `3.304` by $O((k_{\min}/k_c)^{1/3})$. Comparing against the **matched finite-box** pure-K41 prediction $\mathrm{Var}_G^P(k_c; [1, 341])$ ($C_K = 1.6, \varepsilon = 1$; note `fig1a.pdf` of `H1` indicates $C_K \approx 1.45\text{--}1.6$ in the inertial range):

| $k_c = \pi/\Delta$ | $\mathrm{Var}_G^P([1,341])$ | DNS $\langle (\bar\Pi^\Delta/\varepsilon)^2\rangle$ | DNS $\mathrm{Var}(\bar\Pi^\Delta/\varepsilon)$ | $R_I^{\mathrm{cent}} = \mathrm{Var}_{\mathrm{DNS}}/\mathrm{Var}_G^P$ | $R_I^{\mathrm{unc}}$ | DNS Skew (`fig7a`) | DNS Flat (`fig7b`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `0.5623` | `3.495` | `2.495` | `4.44` | `6.22` | `2.028` | `6.495` |
| `5` | `0.9260` | `4.433` | `3.433` | `3.71` | `4.79` | `2.195` | `9.431` |
| `7` | `1.1579` | `4.540` | `3.540` | `3.06` | `3.92` | `2.231` | `9.259` |
| `9` | `1.3220` | `4.645` | `3.645` | `2.76` | `3.51` | `2.366` | `10.392` |
| `12` | `1.4981` | `4.903` | `3.903` | `2.61` | `3.27` | `2.641` | `15.041` |
| `20` | `1.7781` | `5.723` | `4.723` | `2.66` | `3.22` | `3.038` | `21.407` |
| `30` | `1.9711` | `7.559` | `6.559` | `3.33` (bottleneck) | `3.83` | `3.279` | `29.466` |
| `40` | `2.0936` | `10.047` | `9.047` | `4.32` (bottleneck) | `4.80` | `3.332` | `42.788` |

**Central finding:** Using matched finite-box spectra and central variances throughout, the zero-free-parameter 2-loop Gaussian baseline accounts for **`23%-38%`** of the inertial-range Sharp P-SFS central variance in `H1` ($k_c \in [3, 20]$, $R_I^{\mathrm{cent}} \in [2.61, 4.44]$), **`25%-38%`** of Sharp F-SFS variance (`arXiv:2004.14453`, $q \in [4, 64]$, $R_I \in [2.64, 4.33]$), and **`10%-17%`** of Gaussian F-SFS variance (`arXiv:2004.14453`, $q \in [4, 64]$, $R_I \in [5.74, 9.71]$). Both sharp projectors therefore exhibit nearly identical intermittency amplification (`~2.6x-4.4x`), while the spatially local Gaussian filter exhibits ~2x-3x stronger non-Gaussian amplification (`~5.7x-9.7x`) and the published ~10x-20x sharp-vs-Gaussian variance gap is largely kinematic (`23.75x` pure K41 F-SFS; `9.75x` P-SFS on $[10^{-5}, 10^5]$).

*Caveat on `Spectrum.eps`:* Digitization of the 8 filter-scale markers in `arXiv:2004.14453v1` Fig. 1 (`Spectrum.eps`) gives $2\nu\int k^2 E(k)\,dk \approx 2.04$ (a factor of $\sim 2$ above $\varepsilon = 1$, consistent with a factor-2 plotting convention $\sum|\hat u|^2$ vs $\frac{1}{2}\sum|\hat u|^2$). We therefore use the standard K41 value $C_K = 1.6$ with $\varepsilon = 1$ explicitly stated in `EnergyFlux.tex:324-325`.

## 6. Theorem 4: 1-Loop EDQNM Closure Calibration and 3D FFT Verification

### 6.1 Exact 1-Loop Energy-Flux Calibration

In 1-loop Markovianized EDQNM closure on $E(k) = C_K \varepsilon^{2/3} k^{-5/3}$ with eddy damping $\mu(k) = \mu_0 \varepsilon^{1/3} k^{2/3}$, equating the exact spectral energy flux across cutoff $k_c$ to $\varepsilon$ yields $\mu_0 / \varepsilon^{1/3} = C_K^2 J_{\mathrm{EDQNM}}$ and Pouquet parameter $\lambda = C_K^{3/2} J_{\mathrm{EDQNM}} / \sqrt{3/4}$, where

$$J_{\mathrm{EDQNM}} = \int_0^1 \ln\!\left(\frac{1}{v}\right) dv \int_{1-v}^{1+v} dw\,\frac{(xy + z^3)(v^{-5/3} - v^2) w^{-8/3}}{1 + v^{2/3} + w^{2/3}} = 0.190364,$$

with triangle cosines $x = (v^2+w^2-1)/(2vw)$, $y = (1+w^2-v^2)/(2w)$, $z = (1+v^2-w^2)/(2v)$ (`theory_exact.py:exact_edqnm_calibration()`). Exact values:

| $C_K$ | $\mu_0/\varepsilon^{1/3}$ | Pouquet $\lambda$ |
|---:|---:|---:|
| `1.4` | `0.37311` | `0.3641` |
| `1.5` | `0.42832` | `0.4038` |
| `1.6` | `0.48733` | `0.4449` |
| `1.7` | `0.55015` | `0.4872` |

### 6.2 Leading $O(\theta)$ 1-Loop Flux Skewness via Exact Laplace Quadrature

Perturbing the Gaussian field $\mathbf{u}^{(0)}$ by the exact first-order Markovianized Navier-Stokes response $\mathbf{u} = \mathbf{u}^{(0)} + a\,\mathbf{u}^{(1)}$, where

$$\hat{\mathbf{u}}^{(1)}(\mathbf{k}) = \int_0^\infty dt\,e^{-\mu_k t}\,\mathcal{P}_{\mathbf{k}}\!\left[-\widehat{(\mathbf{u}^{(t)}\cdot\nabla)\mathbf{u}^{(t)}}(\mathbf{k})\right], \qquad \hat{\mathbf{u}}^{(t)}(\mathbf{p}) = e^{-\mu_p t}\hat{\mathbf{u}}^{(0)}(\mathbf{p}),$$

reproduces the exact triad relaxation factor $\theta_{kpq} = (\mu_k + \mu_p + \mu_q)^{-1}$ on every interacting triad. Expanding $\Pi[\mathbf{u}^{(0)} + a\mathbf{u}^{(1)}] = \Pi_0 + a\Pi_1 + O(a^2)$, parity gives $\langle \Pi_0\rangle = \langle \Pi_0^3\rangle = 0$, while at exact leading $O(\theta)$ (calibrated by $a = \varepsilon/\langle \Pi_1\rangle$):

$$\langle \Pi \rangle = a\langle \Pi_1 \rangle = \varepsilon, \qquad \langle (\Pi - \langle \Pi\rangle)^3 \rangle = 3a\,\mathrm{Cov}(\Pi_0^2, \Pi_1) + O(a^3), \qquad S_\Pi^{(1)} = \frac{3a\,\mathrm{Cov}(\Pi_0^2, \Pi_1)}{\langle \Pi_0^2\rangle^{3/2}}.$$

*Perturbation-order disclosure:* This captures the exact $O(\theta)$ triad-phase-coherence contribution to the odd flux moments (and exact mean flux calibration), while connected 4-point and 5-point cumulants enter at $O(\theta^2)$ and are not included here. We also evaluate single-leg damping $\theta_{kpq}^{\mathrm{s1}} = \mu_k^{-1}$ to quantify closure-damping sensitivity.

#### 6.3 3D FFT Verification and Exact Laplace-Quadrature EDQNM Ensemble Results

`edqnm_fft.py` evaluates both Theorem 3 (Gaussian-field variance $\mathrm{Var}_G$, flatness $F_\Pi^G$, backscatter fraction $P(\Pi_0 < 0)$, and conditional variance $\langle \Pi_0^2 \mid S^2\rangle_G$) and Theorem 4 (exact 10- to 12-point log-time Gauss-Legendre Laplace quadrature for $\theta_{kpq} = (\mu_k+\mu_p+\mu_q)^{-1}$, labeled `lap`, alongside single-leg damping $\mu_k^{-1}$, labeled `s1`) on deterministic 3D periodic grids with band-limited spectrum $E(k) = C_K k^{-5/3}$ ($C_K = 1.6$, $k \in [1, N/3]$):

| Grid / $R$ / seed | Filter & $q$ | $\mathrm{Var}_G^{\mathrm{FFT}}$ | Cont. $[1, k_{\max}]$ | $F_\Pi^G$ | $P(\Pi_0<0)$ | `s1` $\langle \Pi_1\rangle$ | `s1` $S_\Pi^{(1)}$ | `lap` $\langle \Pi_1\rangle$ | `lap` $S_\Pi^{(1)}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $64^3$, $R=48$, `20270102` | Gauss `q=4` | `0.2435 +/- 0.0074` | `0.2090` | `8.41` | `0.5026` | `+1.641` | `+9.210` | `+0.679` | `+9.368` |
| $64^3$, $R=48$, `20270102` | Sharp F `q=4` | `2.8908 +/- 0.0991` | `2.3870` | `5.68` | `0.5010` | `+1.954` | `+1.380` | `+0.809` | `+1.409` |
| $64^3$, $R=48$, `20270102` | Sharp P `q=4` | `0.9267 +/- 0.0308` | `0.7670` | `5.04` | `0.5004` | `+1.954` | `+1.840` | `+0.809` | `+1.834` |
| $64^3$, $R=48$, `20270102` | Gauss `q=6` | `0.2759 +/- 0.0053` | `0.2526` | `8.49` | `0.5012` | `+1.737` | `+9.127` | `+0.727` | `+9.277` |
| $64^3$, $R=48$, `20270102` | Sharp F `q=6` | `3.6139 +/- 0.0780` | `3.1733` | `5.29` | `0.5009` | `+1.880` | `+1.142` | `+0.790` | `+1.182` |
| $64^3$, $R=48$, `20270102` | Sharp P `q=6` | `1.2350 +/- 0.0277` | `1.0522` | `4.88` | `0.4994` | `+1.880` | `+1.670` | `+0.790` | `+1.682` |
| $64^3$, $R=48$, `20270102` | Gauss `q=8` | `0.2861 +/- 0.0040` | `0.2692` | `8.55` | `0.5012` | `+1.693` | `+9.349` | `+0.716` | `+9.484` |
| $64^3$, $R=48$, `20270102` | Sharp F `q=8` | `4.0319 +/- 0.0665` | `3.6583` | `5.22` | `0.5008` | `+1.815` | `+1.169` | `+0.771` | `+1.207` |
| $64^3$, $R=48$, `20270102` | Sharp P `q=8` | `1.3979 +/- 0.0254` | `1.2419` | `4.86` | `0.5010` | `+1.815` | `+1.511` | `+0.771` | `+1.519` |
| $96^3$, $R=20$, `20270103` | Gauss `q=6` | `0.2683 +/- 0.0056` | `0.2540` | `8.13` | `0.5006` | `+1.809` | `+8.334` | `+0.755` | `+8.551` |
| $96^3$, $R=20$, `20270103` | Sharp F `q=6` | `3.5753 +/- 0.0973` | `3.1742` | `5.25` | `0.4989` | `+1.961` | `+1.211` | `+0.822` | `+1.242` |
| $96^3$, $R=20$, `20270103` | Sharp P `q=6` | `1.2104 +/- 0.0365` | `1.0531` | `4.97` | `0.4984` | `+1.961` | `+1.631` | `+0.822` | `+1.643` |
| $96^3$, $R=20$, `20270103` | Gauss `q=8` | `0.2862 +/- 0.0045` | `0.2759` | `8.48` | `0.5004` | `+1.845` | `+8.606` | `+0.774` | `+8.803` |
| $96^3$, $R=20$, `20270103` | Sharp F `q=8` | `3.9855 +/- 0.0886` | `3.6622` | `5.28` | `0.4998` | `+2.018` | `+1.202` | `+0.846` | `+1.233` |
| $96^3$, $R=20$, `20270103` | Sharp P `q=8` | `1.3923 +/- 0.0345` | `1.2458` | `4.93` | `0.4999` | `+2.018` | `+1.522` | `+0.846` | `+1.545` |
| $96^3$, $R=20$, `20270103` | Gauss `q=12` | `0.2981 +/- 0.0034` | `0.2911` | `8.77` | `0.5000` | `+1.767` | `+9.202` | `+0.748` | `+9.360` |
| $96^3$, $R=20$, `20270103` | Sharp F `q=12` | `4.5676 +/- 0.0825` | `4.2580` | `5.19` | `0.5000` | `+1.878` | `+1.150` | `+0.794` | `+1.181` |
| $96^3$, $R=20$, `20270103` | Sharp P `q=12` | `1.6249 +/- 0.0321` | `1.4940` | `4.84` | `0.4998` | `+1.878` | `+1.428` | `+0.794` | `+1.436` |

Key verified diagnostics from the $N=64^3$ and $N=96^3$ ensembles:

1. **Convergence to continuum 2-loop theory (Theorem 3):** The modest positive offset relative to the continuum $[1, k_{\max}]$ integral (`+16.5%` at $N=64, q=4$ shrinking monotonically to **`+2.4%`** at $N=96, q=12$ for Gaussian F-SFS) arises quantitatively from discrete integer-lattice mode density at the lower band boundary $k \in [1, 2)$ (26 modes: 6 at $k=1$, 12 at $\sqrt{2}$, 8 at $\sqrt{3}$, giving discrete band energy `1.329` vs continuum `0.888`, so discrete-to-continuum $J_2$ ratio drops from `1.076` at $q=4$ to `1.016` at $q=12$ for Gaussian and `1.039` to `1.007` for Sharp).
2. **Exact Clark flatness approach (Theorem 2):** Gaussian F-SFS kinematic flatness climbs monotonically with $q/k_1$ toward Theorem 2's exact asymptotic value $5712/605 \approx 9.441$ (`8.13 -> 8.48 -> 8.77` on $N=96^3$), while $P(\Pi_0 < 0) \in [0.4984, 0.5026]$ confirms exact Gaussian parity.
3. **1-loop EDQNM skewness and damping invariance:** Calibrated skewness $S_\Pi^{(1)}$ is strictly positive across every filter and resolution, agrees to **`< 3%`** between exact Laplace triad damping (`lap`) and single-leg damping (`s1`) despite a `2.4x` shift in $\langle \Pi_1\rangle$ (`+0.79` vs `+1.88`), stays approximately scale-invariant across $q$ (consistent with Theorem 1, $\tau_q^{\mathrm{QN}} = 0$), and reproduces the published DNS filter hierarchy:
   - Gaussian F-SFS: $S_\Pi^{(1)} \approx +8.55\text{ to }+9.48$ (vs `arXiv:2004.14453v1` $+2.51$ at $q=4$, $+6.17$ at $q=32$, $+9.18$ at $q=64$).
   - Sharp F-SFS: $S_\Pi^{(1)} \approx +1.18\text{ to }+1.41$ (vs `arXiv:2004.14453v1` $+0.57$ at $q=4$, $+1.08$ at $q=32$, $+1.31$ at $q=64$).
   - Sharp P-SFS: $S_\Pi^{(1)} \approx +1.44\text{ to }+1.83$ (vs unshifted `arXiv:1706.03219v3` `H1` $+2.03$ at $k_c=3$, $+2.64$ at $k_c=12$, $+3.04$ at $k_c=20$).
4. **Conditional variance growth with strain ($N=96^3$, `gauss_q12`):** Across normalized strain bins $S^2/\langle S^2\rangle \in [0, 0.3, 0.6, 1.0, 1.5, 2.2, 3.2, 5.0, \infty)$, $\langle \Pi_0^2 \mid S^2\rangle$ surges 501-fold (`0.0246 -> 0.0610 -> 0.1305 -> 0.2797 -> 0.6293 -> 1.5265 -> 4.0575 -> 12.3491`), and conditional mean flux $\langle \Pi_1^{\mathrm{s1}} \mid S^2\rangle$ turns from negative weak-strain backscatter (`-0.360`) to strongly positive high-strain forward transfer (`+25.633`), confirming Theorem 2's kinematic origin of strain-flux correlation.

## 7. Forensic Cauchy-Schwarz Audit of arXiv:2004.14453v1 Fig. 4 (`FLAT_HD0.eps`)

For any random variable $X$ with finite fourth moment, mean $\mu$, variance $\sigma^2 > 0$, skewness $S = \mathbb{E}[(X-\mu)^3]/\sigma^3$, and kurtosis $K = \mathbb{E}[(X-\mu)^4]/\sigma^4$, the Cauchy-Schwarz (Pearson) inequality requires

$$K \ge S^2 + 1.$$

Digitizing the exact PostScript coordinates of `VARR_HD0.eps`, `SKEW_HD0.eps`, and `FLAT_HD0.eps` from *arXiv:2004.14453v1* Fig. 4 shows that the plotted **Gaussian-filter kurtosis violates $K \ge S^2 + 1$ at all 8 wavenumbers $q = 2, 4, \dots, 256$** by factors of **`6.0x` to `34.0x`**:

| $q$ | $\mathrm{Var}_{\mathrm{sharp}}$ | $\mathrm{Var}_{\mathrm{gauss}}$ | $S_{\mathrm{gauss}}$ | $K_{\mathrm{gauss}}^{\mathrm{plot}}$ | Lower bound $S_g^2 + 1$ | Violation factor | $K_g^{\mathrm{plot}} \cdot (\mathrm{Var}_s/\mathrm{Var}_g)^2$ | Ratio to LB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `13.1149` | `1.3648` | `1.0688` | `0.0631` | `2.14` | `34.0x` | `5.83` | `2.72x` |
| `4` | `10.3260` | `1.4210` | `2.5141` | `0.3325` | `7.32` | `22.0x` | `17.56` | `2.40x` |
| `8` | `9.6592` | `1.5878` | `3.4804` | `0.7629` | `13.11` | `17.2x` | `28.23` | `2.15x` |
| `16` | `12.3348` | `2.1293` | `4.6348` | `1.4643` | `22.48` | `15.4x` | `49.14` | `2.19x` |
| `32` | `18.8159` | `2.7510` | `6.1720` | `1.9545` | `39.09` | `20.0x` | `91.43` | `2.34x` |
| `64` | `22.1989` | `2.6299` | `9.1840` | `3.3289` | `85.35` | `25.6x` | `237.18` | `2.78x` |
| `128` | `11.6282` | `1.4035` | `14.9186` | `10.1014` | `223.56` | `22.1x` | `693.40` | `3.10x` |
| `256` | `1.7688` | `0.3702` | `22.8812` | `86.7352` | `524.55` | `6.0x` | `1980.07` | `3.77x` |

Multiplying $K_{\mathrm{gauss}}^{\mathrm{plot}}$ by $(\mathrm{Var}_{\mathrm{sharp}}/\mathrm{Var}_{\mathrm{gauss}})^2$ is consistent with a plotting bug in which the Gaussian fourth central moment $\langle (\Pi_g - \langle \Pi_g\rangle)^4\rangle$ was divided by $\mathrm{Var}_{\mathrm{sharp}}^2$ instead of $\mathrm{Var}_{\mathrm{gauss}}^2$: it restores feasibility (`2.15x-3.77x` above $S_g^2 + 1$) at every wavenumber and matches the unshifted `arXiv:1706.03219v3` `H1` F-SFS flatness curve (`7.63` at $k_c=3$, `18.76` at $k_c=12$, `30.27` at $k_c=20$, `91.59` at $k_c=50$, `232.16` at $k_c=92.6$, `599.39` at $k_c=150.4$) within the inertial/crossover range.

## 8. Explicit Limitations and Open Questions

1. No derivation of nonzero anomalous inertial-range exponents $\tau_q \neq 0$ ($q \ge 3$) is obtained (ruled out at any finite convergent QN/EDQNM order by Theorem 1).
2. The $O(\theta)$ EDQNM skewness calculation omits $O(\theta^2)$ connected 4-point and 5-point cumulants, which also shift $\langle \Pi^2\rangle$ beyond the pure Gaussian value $\langle \Pi_0^2\rangle_G$.
3. The Pope-spectrum comparison against `arXiv:2004.14453v1` uses the standard $C_K = 1.6$ normalization ($\varepsilon = 1$); finite-box forcing geometry ($k_f = 1$) and hyperviscous bottleneck effects in `H1` ($\alpha = 2$) cause deviations at the largest and smallest $q$.
4. The `FLAT_HD0.eps` rescaling diagnosis is inferred solely from Cauchy-Schwarz violation and quantitative agreement with `arXiv:1706.03219v3`; the original DNS post-processing script is not publicly released.

## 9. Verification

Run `sh verify.sh`. It executes `verify.py` (9 fail-closed checks covering Theorems 2-4, `arXiv:2004.14453v1`, matched finite-box centered `arXiv:1706.03219v3` `H1`, archived $N=64^3/96^3$ ensembles, and a fresh deterministic $N=32^3$ FFT check) and `tamper_test.py` (7/7 adversarial mutations rejected). Two consecutive runs produce byte-identical `check_output.txt`.

## 10. References

1. A. Alexakis and S. Chibbaro, *On the local energy flux of turbulent flows*, arXiv:2004.14453v1 (2020).
2. M. Buzzicotti, M. Linkmann, H. Aluie, L. Biferale, J. Brasseur, and C. Meneveau, *Effect of filter type on the statistics of energy transfer between resolved and subfilter scales from a-priori analysis of direct numerical simulations of isotropic turbulence*, arXiv:1706.03219v3 (2017).
3. M. K. Verma, *Turbulence: A Nonequilibrium Field Theory*, *La Rivista del Nuovo Cimento* (2025), arXiv:2501.19367v2.
4. A. Das and J. K. Bhattacharjee, *Log normal intermittency and randomly stirred fluids*, *EPL* **26**, 527-532 (1994), doi:10.1209/0295-5075/26/7/009 (as cited in *arXiv:2501.19367v2*).
