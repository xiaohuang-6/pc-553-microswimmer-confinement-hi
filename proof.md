# PC-553 Technical Report: Forensic Audit, Exact 2D Darcy–Brinkman Fix, and Doubly Periodic Ewald Benchmark

## 1. Scope, Claim, and Revision Summary

This is a **partial result** for **PC-553** (*How does confinement change hydrodynamic suppression of microswimmer phase separation?*). It does **not** solve the full 3D finite-thickness slit problem with no-slip parallel walls at $z = \pm H/2$, rotlet dipoles, or full many-body Active Fast Stokesian Dynamics at $N \gg 10^3$. Instead, it provides:

1. A complete forensic audit and bit-exact parity verification (`max|diff| = 0.0`) of the archived 512-run `swimmers()` ensemble (`data/solve.cpp.gz`, SHA-256 `844b69baa81f6a707de54bc25825542b94b672729d0acffe6511abea0b08ea67`), proving that its apparent pusher phase separation ($S(k_{\min})/N$ up to $0.344$ even for spheres) is a numerical artifact caused by specific bugs in `solve.cpp`.
2. An exact, incompressible 2D Darcy–Brinkman microswimmer solver (`data/solve_fixed.cpp.gz`, rev1 SHA-256 `5aa772b532621b06`; rev2 SHA-256 `a63aee707691cd59`) bridging strong Hele-Shaw confinement ($\lambda = H/\sqrt{12} \ll L$) to unconfined 2D Stokes flow ($\lambda \gg L$), with a steady-state multi-time-origin orientational autocorrelation (`C(tau)`) estimator for $D_r^{\text{eff}}$ (rev1) and **exact doubly periodic 2D Darcy–Brinkman Ewald summation (`exact_db_ewald`) plus a pure Gaussian-smoothed Fourier sum (`exact_db_fourier`)** (rev2).
3. 794 controlled simulations across five datasets: the 548 rev1 runs (`suite1_ablation.json`: 216, `suite2_confinement.json`: 216, `suite2_sphere_8seed.json`: 40, `suite3_mips.json`: 76; legacy $L/2$-cutoff runs retained intact for audit and dry-ABP baselines) plus **246 fresh rev2 periodic Ewald and pure Fourier runs** (`periodic_ewald.json`), all deterministically verified via pure Python 3 stdlib `./verify.sh`.

### Revision-2 Changes (`pc-intake:revision-2`)
All three `L/2`-cutoff issues identified in `pc-intake:revision-2` were recomputed using **exact doubly periodic 2D Darcy–Brinkman Ewald summation** (`data/ewald_checks.json`, `data/periodic_ewald.json`), corroborated by a pure Gaussian-smoothed Fourier sum ($\sigma = 0.5$, zero real-space clamping):
- **Point 1 — WITHDRAWN weak-confinement $S(k_{\min}) > S_{\text{dry}}$ claim:** The rev1 statement that weakly confined hydrodynamics ($\lambda = 9, 100$) raises $S(k_{\min})$ above dry ABP for spheres at $\phi = 0.47$ ($1.67\text{--}2.28$ and $1.65\text{--}2.34$ vs dry $1.59$) was an artifact of truncating the slowly decaying $1/R$ stresslet at $L/2$. Under exact periodic Ewald (8 fresh seeds), **every** sphere condition lies strictly **below** dry ABP ($1.491$, rev1 $1.593$): $\lambda = 9$ spans $0.391\text{--}0.987$, $\lambda = 100$ spans $0.465\text{--}1.000$, and periodic potential dipole alone ($p = 0$) gives $0.806$ (pure Fourier $\sigma = 0.5$ at $p = +1$: $0.523$ at $\lambda = 9$, $0.530$ at $\lambda = 100$). The matching `verify.py` assertion has been removed and inverted to verify all periodic runs lie below dry.
- **Point 2 — WITHDRAWN $S(k_{\min})$ minimum at $\lambda = 1$ for spheres ($p = +1, \phi = 0.47$):** The cutoff minimum ($0.534$ 4-seed, $0.556$ 8-seed rising to $2.26$ at $\lambda = 100$) does not survive periodic hydrodynamics. Exact periodic Ewald gives $S(k_{\min}) = [0.688, 0.426, 0.436, 0.391, 0.465]$ across $\lambda = \{1/3, 1, 3, 9, 100\}$ — flat around $0.39\text{--}0.47$ for $\lambda \ge 1$ with no minimum at $\lambda = 1$ and no rise toward weak confinement. Meanwhile, $D_r^{\text{eff}}$ remains strictly monotonic ($D_{r,\text{mo}}^{\text{eff}} = [0.055, 0.303, 0.454, 0.487, 0.491]$, `dr_eff_1e` $= [0.054, 0.312, 0.477, 0.515, 0.519]$).
- **Point 3 — Recomputed Suite 3 $\lambda = 9$ (and $\lambda = 100$) suppression factors and updated Limitation 2:** The legacy cutoff $\lambda = 9$ values ($S = 1.34$ pusher, $1.32$ puller, $\approx 2\times$ suppression) are explicitly marked **cutoff-dependent and not quantitative**. Under exact periodic Ewald ($N = 120, \phi = 0.55, k = 100, \text{Pe} = 100$, 4 seeds vs `dry_abp_N120` $= 2.69$), $\lambda = 9$ yields $S = 0.260$ (**$10.32\times$** suppression, $p = +1$) and $0.265$ (**$10.14\times$** suppression, $p = -1$), and $\lambda = 100$ yields $0.248$ ($10.84\times$) and $0.244$ ($11.01\times$), corroborated by pure Gaussian Fourier ($\sigma = 0.5$ at $\lambda = 9$: $0.304, 0.258$). Rotational rates stay high ($D_{r,\text{mo}}^{\text{eff}} = 0.5634, 0.5788$ at $\lambda = 9$, $57.0\times$ and $58.6\times$ dry). Limitation 2 (Section 5) now explicitly names the **$1/R$ stresslet at large $\lambda$** as the dominant source of cutoff error (quantified at $R = 4.5, L = 11.56$: $0.0605$ at $\lambda = 9$ and $0.0713$ at $\lambda = 100$, which are $20.2\times$ and $23.9\times$ larger than the $1/R^2$ potential-dipole error $0.00299$).

### Revision-1 Changes (Retained for Audit)
- **Withdrawn in rev1:** The v1 claim of a Brinkman resonance peak in $D_r^{\text{eff}}$ at $\lambda = 1$ ($0.2197$) was caused by the flawed single-origin `ac(t) > 0.1` fit and is withdrawn; $D_r^{\text{eff}}$ rises strictly monotonically with $\lambda$ under both rev1 cutoff and rev2 periodic Ewald estimators.
- **Recomputed in rev1:** All $D_r^{\text{eff}}$ values use the steady-state multi-time-origin orientational ACF estimator (old single-origin statistic retained only as `dr_eff_legacy`).
- **Backward compatibility:** Adding `exact_db_ewald` and `exact_db_fourier` in rev2 left every existing `exact_db` code path untouched; re-running `checks` under `solve_fixed_rev2` reproduced `DBTable` relative errors `4.04467417736608e-11` ($B$) and `2.22547183978175e-10` ($B'$), `hele_shaw_rel_err` $= 2.64697796016969\times 10^{-16}$, and `hele_shaw_omega_over_E` $= 3.30872245021211\times 10^{-16}$ identically to rev1.

---

## 2. Archived 512-Run Ensemble Audit (`solve.cpp`, `swimmers()`)

### 2.1 Parity and Coverage
All 4 archived shards (`results_0.json`–`results_3.json`, `pc=553`, `128` replicas each, `512` total, `0` NaN/Inf, `180` trace frames spanning $t \in [0.01, 179.01]$) were audited and summarized in `data/archive_audit.json`. Recompiling `solve.cpp` and executing seed `553000000000` (`shard=0`, `idx=0`, $N=80$, $18{,}000$ steps) reproduces the archived trajectory **bit-exactly** (`max_abs_diff = 0.0`).

Parameter coverage is strictly 2D (`d = 2` hardcoded for `pc == 553`):
- $N \in \{80, 160\}$, $\phi \in \{0.20, 0.29, 0.38, 0.47\}$, `aspect` $\alpha \in \{1, 2, 3, 4\}$, `stresslet` $p \in \{-0.5, 0.0, +0.5, +1.0\}$, `screen` $\lambda \in \{1/3, 1, 3, 9\}$.
- Because $2 \times 4 \times 4 \times 4 \times 4 = 512$, **there are 512 unique parameter points and zero replicate realizations per point**.

### 2.2 Archive Anomaly Signatures
Averaging late-time frames ($t \in [119.01, 179.01]$) across the archive reveals unphysical behavior:
- At $\lambda = 1/3$ and $1$: $S(k_{\min})$ is nearly flat across stresslets ($\lambda = 1/3$: $2.44, 2.76, 2.32, 2.43$ for $p = -0.5, 0, +0.5, +1.0$) because $\exp(-R/\lambda)$ kills hydrodynamics entirely.
- At $\lambda = 9$: **pushers collapse** ($S = 8.21$ at $p=+0.5$, $16.47$ at $p=+1.0$, with $S(160)/S(80) = 2.0394$ and max $S/N = 0.344$ at $\phi = 0.20, \alpha = 2, N = 160, p = +1.0$), while neutral ($S = 1.7480$) and puller ($S = 2.6660$) runs stay disordered.
- **Even spherical swimmers ($\alpha = 1$)** show huge pusher collapse at $\lambda = 9$ ($S = 14.28$ at $p=+0.5$, $13.26$ at $p=+1.0$, vs $1.37$ at $p=0$ and $1.19$ at $p=-0.5$), and $S$ *decreases* monotonically with density ($\phi = 0.20 \to 0.47$: $6.73 \to 1.96$).
- **Neutral spheres ($\alpha=1, p=0$)** exhibit excess polar order $p_{\text{late}} / \sqrt{\pi/(4N)} = 1.703\times$ ($N=80$) and $1.632\times$ ($N=160$).
- **Initial rotational spike:** Bare rotational diffusion is $D_r = 0.04/2 = 0.02$, so $\langle \mathbf{u}(0)\cdot\mathbf{u}(0.01)\rangle = e^{-0.02 \times 0.01} = 0.999800$. In the archive, `ac(0.01)` averages $0.999468$ and drops as low as $0.998205$ ($9\times$ faster decay on step 0) due to randomly overlapping initial positions.
- **High-aspect jamming:** At $\alpha = 4, \phi = 0.47, p = 0$, $S(k_{\min}) = 0.0555$ ($\lambda = 1/3$) and $0.1330$ ($\lambda = 9$), far below the ideal-gas value $1.0$, indicating a jammed/hyperuniform solid.

### 2.3 Nine Concrete Defects in `solve.cpp` (`swimmers()`)

1. **Compressible stresslet ($\nabla \cdot \mathbf{v} \neq 0$, lines 68–70):** `v_S = s * p * (d b^2 - 1) r_hat` with `s = exp(-R/screen)/(1 + R^2)` has `v_theta = 0`. In 2D, $\nabla \cdot \mathbf{v} = \frac{1}{R}\partial_R(R v_r) = p \cos(2\theta)\left[\frac{1}{R} - \frac{1}{\lambda} - \frac{2R}{1+R^2}\right] s(R)$. At $R = 3, \theta = 0$, $\nabla\cdot\mathbf{v}/(v/R) = -0.8 - 3/\lambda$ equals **$-9.80$** ($\lambda=1/3$), **$-3.80$** ($\lambda=1$), **$-1.80$** ($\lambda=3$), and **$-1.13$** ($\lambda=9$), creating artificial fluid sinks at pusher poles and sources at pusher equators.
2. **Exponentially killed Hele-Shaw far field (line 68):** In a quasi-2D slit of thickness $H$ bounded by no-slip walls (Liron & Mochon 1976; Brotto et al. 2013), incompressibility prevents exponential screening of the total velocity field. Only **vorticity** decays exponentially on the Brinkman length $\lambda = H/\sqrt{12}$, while mass conservation enforces an **algebraic $1/R^2$ 2D potential dipole** and an **algebraic $1/R^3$ irrotational force dipole (stresslet)**. Multiplying by `exp(-R/screen)` erases all hydrodynamics at $\lambda = 1/3, 1$.
3. **Missing vorticity term and spurious `s*strength*b*c*r` torque (lines 76–77):** The exact 2D Stokes stresslet vorticity is $\omega_z = (2p/R^2) b (\mathbf{u}_j \times \hat{\mathbf{r}})$, yielding $\frac{1}{2}\omega_z \hat{\mathbf{z}}\times \mathbf{u}_i \propto b(c\hat{\mathbf{r}} - a\mathbf{u}_j)/R^2$. `solve.cpp` omits the $-ab\mathbf{u}_j$ term entirely and applies $+s\,p\,b\,c\,\hat{\mathbf{r}}$ even when $\alpha = 1$ (spheres, Bretherton parameter $B = (\alpha^2-1)/(\alpha^2+1) = 0$). For pushers ($p > 0$), this torque forces isotropic spheres into global nematic order ($Q = 0.74\text{--}0.83$) and equatorial collapse.
4. **`abs(strength)` sign symmetrization (line 74):** `K = relax*(F + abs(strength)*s)*c` applies identical nematic alignment to pushers ($p > 0$) and pullers ($p < 0$), erasing the physical sign reversal of the strain tensor $\mathbf{E}$ between extensile and contractile swimmers (Saintillan & Shelley 2008; Lauga & Powers 2009).
5. **Spurious steric torque on spheres (lines 76–77):** `-0.45*F*a*r` lacks a `relax` or $(\alpha - 1)$ prefactor, so circular disks (`aspect=1`, `contact=1`) receive tangential aligning torques during every collision, generating $1.63\times$–$1.70\times$ excess polar order for neutral spheres.
6. **Potential-dipole dimensionality mismatch (lines 72–73):** `-.12*s/(1+R)` decays as $1/R^3$ (3D scaling inside a 2D run) and is exponentially cut off, rather than scaling algebraically as $1/R^2$ in 2D / Hele-Shaw.
7. **Unrescaled box size `L` for elongated particles (lines 49, 66):** `contact = 1 + 0.15*(aspect-1)*(a^2+b^2)` increases mean contact distance to $c_{\text{mean}} = 1.45$ ($c_{\max} = 1.90$) at $\alpha = 4$ while keeping $L = \sqrt{(\pi/4) N / \phi}$. Nominal $\phi = 0.47$ becomes $\phi_{\text{eff}} \approx 0.68$ (linear) to $0.99$ (quadratic), jamming the system to $S = 0.0555$.
8. **Cutoff truncation, asymmetric grid, overlapping IC, unwrapped coordinates:** At $\lambda = 9$, $L/2 \in [5.78, 12.53]$ across all 8 $(N,\phi)$ boxes, so `exp(-L/(2*9))` $= 0.248$–$0.526$ is abruptly truncated at the minimum-image cutoff. The stresslet grid $\{-0.5, 0, +0.5, +1.0\}$ lacks a $-1.0$ puller control, positions start uniformly overlapping, positions are never wrapped into $[0, L)^2$, and each parameter point has only one realization.
9. **Physical gap vs PC-553 statement:** `solve.cpp` simulates strictly 2D periodic disks with no slit walls, no 3D bridge, no rotlet dipoles, no collision-induced force dipoles (Zhou & Brady 2026), and ultra-soft repulsion ($k = 12$, stall separation $1 - v_0/k = 0.917$) at small $N = 80, 160$, which cannot sustain genuine dry-ABP MIPS even without hydrodynamics.

---

## 3. Exact 2D Darcy–Brinkman Formulation, Periodic Ewald Splitting, and $D_r^{\text{eff}}$ Estimator

Depth-averaging the Stokes equation between parallel no-slip plates at $z = \pm H/2$ (Poiseuille profile $w(z) = \frac{3}{2}[1 - (2z/H)^2]$) yields the 2D Darcy–Brinkman equation:
$$-\frac{12\mu}{H^2}\bar{\mathbf{v}} + \mu \nabla_{\perp}^2 \bar{\mathbf{v}} - \nabla_{\perp} p + \frac{\mathbf{F}}{H}\delta(\mathbf{r}) = 0, \qquad \nabla_{\perp}\cdot\bar{\mathbf{v}} = 0.$$
Setting $\kappa = \sqrt{12}/H = 1/\lambda$ and Fourier transforming gives $\hat{v}_i(\mathbf{k}) = [\mu H(k^2+\kappa^2)]^{-1}(\delta_{ij} - \hat{k}_i\hat{k}_j)F_j$. Using $\mathcal{F}^{-1}[(k^2+\kappa^2)^{-1}] = K_0(\kappa R)/(2\pi)$ and $\mathcal{F}^{-1}[k^{-2}] = -\ln R/(2\pi)$ yields the exact 2D Darcy–Brinkman Stokeslet ($q = R/\lambda$):
$$G^{\text{DB}}_{ij}(\mathbf{r}) = \frac{1}{2\pi\mu H}\left[A(q)\delta_{ij} + B(q)\hat{r}_i\hat{r}_j\right],$$
$$A(q) = K_0(q) + \frac{K_1(q)}{q} - \frac{1}{q^2}, \qquad B(q) = \frac{2}{q^2} - \frac{2K_1(q)}{q} - K_0(q).$$
Differentiating $v_i = -p\,(\mathbf{u}\cdot\nabla)(G^{\text{DB}}_{ij}u_j)$ gives the exact force-dipole (stresslet) velocity (normalized to match the 2D Stokes amplitude $p(2b^2-1)\hat{\mathbf{r}}/(2R)$ as $q \to 0$):
$$v_i = p\left[F_1(q)\,b\,u_i + \left(F_2(q)\,b^2 + F_3(q)\right)\hat{r}_i\right], \qquad b = \mathbf{u}\cdot\hat{\mathbf{r}},$$
with $H_B(q) = B(q)/q$, $F_1 = B'/\lambda$, $F_2 = (2H_B - B')/\lambda$, and $F_3 = -H_B/\lambda$. Exact analytic differentiation gives the vorticity $\omega_z = \partial_x v_y - \partial_y v_x$ and symmetric strain tensor $E_{mn} = \frac{1}{2}(\partial_n v_m + \partial_m v_n)$ entering Faxén–Jeffery rotation:
$$\dot{\mathbf{u}}_i = \frac{1}{2}\omega_z(\hat{\mathbf{z}}\times\mathbf{u}_i) + \frac{\alpha^2-1}{\alpha^2+1}(\mathbf{I} - \mathbf{u}_i\mathbf{u}_i)\mathbf{E}\mathbf{u}_i.$$
Its two asymptotic limits are exact:
- **Unconfined 2D Stokes ($q \ll 1$, $R \ll \lambda$):** $B \to 1/2$, $B' \to 0$, giving $\mathbf{v} \to \frac{p}{2R}(2b^2-1)\hat{\mathbf{r}}$ and $\omega_z \to \frac{2p}{R^2}b(\mathbf{u}\times\hat{\mathbf{r}})$.
- **Quasi-2D Hele-Shaw ($q \gg 1$, $R \gg \lambda$):** $K_0, K_1 \sim e^{-q}$, $B \to 2/q^2$, giving $\mathbf{v} \to \frac{2p\lambda^2}{R^3}[(4b^2-1)\hat{\mathbf{r}} - 2b\mathbf{u}]$ and $\omega_z \to 0$ (algebraic $1/R^3$ irrotational quadrupole, unscreened!).

We add the unscreened 2D potential source dipole $\mathbf{v}_{\text{pd}} = p_{\text{pd}}(2b\hat{\mathbf{r}} - \mathbf{u})/R_s^2$ (divergence-free, irrotational; Jeffery strain included for $\alpha > 1$), area-matched box length $L = \sqrt{(\pi/4) N (1 + 0.15(\alpha-1))/\phi}$, hydrodynamic core $R_s = \max(R, 1)$, steric alignment torque strictly gated by $B = (\alpha^2-1)/(\alpha^2+1)$ (zero for spheres), exact angle-preserving Euler–Maruyama updates on $S^1$, and an optional pair-midpoint collision-induced pusher dipole ($\mathbf{p}_{\text{coll}} = \alpha_c R F \hat{\mathbf{r}} > 0$).

### 3.1 Exact Doubly Periodic 2D Darcy–Brinkman Ewald Summation (rev2)
On a doubly periodic box $[0, L)^2$ with wavevectors $\mathbf{k} = (2\pi/L)(m_x, m_y)$, $\mathbf{k} \neq \mathbf{0}$, truncating the $1/R$ stresslet at $L/2$ produces severe finite-box artifacts at large $\lambda$ (Section 4.2–4.3). We eliminate the cutoff using the exact pole-free Ewald decomposition ($\alpha = 1/(4\eta^2)$, $\kappa = 1/\lambda$):
$$\frac{1}{k^2+\kappa^2} = \underbrace{\left[\frac{e^{-(k^2+\kappa^2)\alpha}}{k^2+\kappa^2} + \frac{1-e^{-\kappa^2\alpha}}{\kappa^2}e^{-k^2\alpha}\right]}_{\hat{W}_F(k),\text{ Fourier}} + \underbrace{\left[\frac{1-e^{-(k^2+\kappa^2)\alpha}}{k^2+\kappa^2} - \frac{1-e^{-\kappa^2\alpha}}{\kappa^2}e^{-k^2\alpha}\right]}_{\hat{W}_R(k),\text{ real-space}}.$$
Because $\hat{W}_R(k)$ vanishes at both $k^2 = 0$ and $k^2 = -\kappa^2$, it is an **entire** function of $k^2$ whose real-space radial kernel decays strictly as $e^{-\eta^2 R^2}$ for every $\lambda \in (0, \infty)$:
$$B_{\text{real}}(R) = \int_0^\alpha dt\, e^{-\kappa^2 t}\left[f_s(R,\alpha) - f_s(R,t)\right], \qquad f_s(R,s) = \left(\frac{2}{R^2} + \frac{1}{2s}\right)e^{-R^2/(4s)}.$$
For the 2D potential dipole, $\delta_{il} - \hat{k}_i\hat{k}_l$ splits identically with $e^{-k^2\alpha}$, giving the divergence-free real-space remainder $\mathbf{v}_{\text{pd,real}} = p_{\text{pd}} e^{-\eta^2 R^2}\left[(2b\hat{\mathbf{r}} - \mathbf{u})/R^2 - 2\eta^2(\mathbf{u} - b\hat{\mathbf{r}})\right]$. In Fourier space, summing over the half-plane $\mathcal{K}_+$ ($\eta = 8/L$, $k_{\text{cut}}^2\alpha = 24$, $244$ modes) is $O(N N_k)$ with exact cancellation of self-velocity and potential-dipole curl (`pd` contributes symmetric strain only to elongated particles). In `exact_db_ewald`, real-space pairs clamp $R_s = \max(R, 1)$ while Fourier pairs use exact positions; to verify independence from short-range regularization, we also run a **pure Gaussian-smoothed Fourier sum (`exact_db_fourier`, $\sigma = 0.5$)** with zero real-space clamping.

### 3.2 Steady-State Multi-Time-Origin $D_r^{\text{eff}}$ Estimator (rev1)
We store steady-state unit orientations $\mathbf{u}_i(t)$ every $\Delta \tau = 0.1$ after burn-in ($t \ge T/2$; $\ge 900$ frames per run) and compute $C(\tau) = \langle \mathbf{u}_i(t_0)\cdot \mathbf{u}_i(t_0 + \tau)\rangle_{i,\,t_0}$ on lags $\Delta \tau = 0.1$ ($\tau \le 10$), $0.2$ ($10 < \tau \le 20$), and $0.5$ ($20 < \tau \le \min(40, T/4)$). We report `dr_eff` ($D_{r,\text{mo}}^{\text{eff}}$, log-linear OLS slope through the origin stopping strictly at the first crossing $C(\tau) \le e^{-1}$ or $\tau_{\max} = 40$), `dr_eff_1e` ($1/\tau_e$ from log-linear interpolation at the first crossing, `null` if uncrossed), `dr_eff_short` ($0 < \tau \le 0.5$), `dr_eff_r2`, and `dr_eff_legacy` (v1 audit only). Across all non-rotational-HI sphere controls, `dr_eff` recovers bare $D_r$ within $1\text{--}4\%$ ($0.0190\text{--}0.0208$ vs $0.0200$; $0.0099\text{--}0.0102$ vs $0.0100$).

### 3.3 Solver Verification Checks (`data/pde_checks.json` & `data/ewald_checks.json`)
**Free-space Darcy–Brinkman (`pde_checks.json`, identical across rev1 and rev2):**
- `DBTable` (`NT = 2048`, $q \in [0.04, 40]$): max relative error $4.04\times 10^{-11}$ ($B$) and $2.23\times 10^{-10}$ ($B'$).
- Incompressibility ($\lambda \in \{1/3, 1, 3, 9, 100\}$): $\max|\nabla\cdot\mathbf{v}_{\text{DB}}| = 1.60\times 10^{-16}$; central FD gradient error $9.94\times 10^{-9}$.
- Hele-Shaw limit ($\lambda = 0.5, \mathbf{r}=(20,15)$): relative velocity error $2.65\times 10^{-16}$, $\omega_z / \|\mathbf{E}\| = 3.31\times 10^{-16}$.
- 2D Stokes limit ($\lambda = 1000, \mathbf{r}=(1.3,0.7)$): velocity err $4.09\times 10^{-6}$, vorticity err $5.45\times 10^{-7}$.
- 2D potential dipole: $|\nabla\cdot\mathbf{v}_{\text{pd}}| = 5.55\times 10^{-11}$, $|\nabla\times\mathbf{v}_{\text{pd}}| = 1.39\times 10^{-11}$.
- Deterministic 2-swimmer Euler convergence: ratios $[2.0558, 2.1127, 2.2509]$ vs exact first-order $[2.0526, 2.1111, 2.2500]$.

**Doubly periodic Ewald (`ewald_checks.json`, rev2, $L = 11.56$, $244$ half-plane modes):**
- `EwaldSystem` radial table (`NT = 1024`): max relative error $1.65\times 10^{-7}$ ($B_{\text{real}}$), $1.42\times 10^{-7}$ ($B'_{\text{real}}$).
- $\eta$-independence ($\eta = 8/L$ vs $11/L$ across all 5 $\lambda$): $\max \Delta v/v = 2.03\times 10^{-9}$, $\max \Delta E/E = 1.51\times 10^{-6}$.
- Incompressibility & periodicity: $\max|\nabla\cdot\mathbf{v}| = 1.67\times 10^{-16}$; $(\pm L)$ shift error $\le 3.41\times 10^{-14}$; FD errors $\le 2.67\times 10^{-7}$ ($\omega_z$) and $1.11\times 10^{-7}$ ($\mathbf{E}$).
- Periodic 2D potential dipole alone: $|\nabla\cdot\mathbf{v}_{\text{pd}}| = 6.94\times 10^{-18}$, $|\nabla\times\mathbf{v}_{\text{pd}}| = 1.76\times 10^{-12}$.
- Free-space convergence at $\lambda = 9$: relative error decays $[0.0205, 0.00319, 0.000283]$ for $L = [20, 40, 80]$.
- Deterministic 2-swimmer periodic Ewald $O(\Delta t)$ ratios: $[2.0652, 2.1175, 2.2534]$ vs exact $[2.0526, 2.1111, 2.2500]$.
- **Cutoff-vs-Ewald single-pair error at $R = 4.5, L = 11.56$:** The $L/2$-cutoff error of the $1/R^2$ potential dipole is $0.00299$, whereas the cutoff error of the stresslet grows across $\lambda = \{1/3, 1, 3, 9, 100\}$ as $[0.00115, 0.0100, 0.0386, 0.0605, 0.0713]$ ($24\%\text{--}42\%$ relative error). At $\lambda = 9$ and $\lambda = 100$, the **$1/R$ stresslet error is $20.2\times$ and $23.9\times$ larger than the $1/R^2$ potential-dipole error**.

---

## 4. Controlled Simulation Results (rev2)

### 4.1 Suite 1 — Single-Bug Ablation (`N=80, phi=0.20, lam=9.0, T=180, 6 seeds`, `suite1_ablation.json` + Ewald check in `periodic_ewald.json`)
- **Spheres ($\alpha = 1, p = +1.0$):** `orig` produces artificial global nematic order $Q = 0.762$ and density collapse $S = 9.72\;[8.72, 10.84]$ (`dr_eff_r2 = 0.786`). Dropping the missing-vorticity `b*c*r` torque (`drop_torq`) collapses $S$ by **$7.49\times$** ($9.72 \to 1.30$) and $Q$ by **$7.29\times$** ($0.762 \to 0.105$).
- **Pullers ($\alpha = 2, p = -0.5$):** Fixing only `abs(strength)` (`fix_abs`) collapses $S$ by **$6.01\times$** ($6.57 \to 1.09$) and $Q$ by **$8.20\times$** ($0.350 \to 0.043$).
- **Pushers ($\alpha = 2, p = +1.0$):** Switching to `exact_db` collapses $S$ by **$16.23\times$** ($26.98\;[26.59, 27.42] \to 1.66$) and $Q$ by **$8.46\times$** ($0.980 \to 0.116$).
- **Rotational HI suppression ($\alpha = 1, \phi = 0.20, \lambda = 9$, cutoff vs Ewald):** Relative to neutral $p=0$ (cutoff `dr_eff` $= 0.0197$, $D_{\text{eff}}/D_0 = 0.5909$; Ewald `dr_eff` $= 0.0208, S = 0.93$, $D_{\text{eff}}/D_0 = 0.5691$):
  - $p = +1.0$: cutoff `dr_eff` $= 0.2812$ ($14.26\times$, `1/e`: $0.2871$, $D_{\text{eff}}/D_0 = 0.0894$, $6.61\times$ drop, $S = 2.04$); **periodic Ewald** `dr_eff` $= 0.2599$ ($12.5\times$, `1/e`: $0.2640$, $D_{\text{eff}}/D_0 = 0.0846$, $6.73\times$ drop, **$S = 0.64$**).
  - $p = -1.0$: cutoff `dr_eff` $= 0.3286$ ($16.66\times$, `1/e`: $0.3454$, $D_{\text{eff}}/D_0 = 0.0594$, $9.94\times$ drop, $S = 1.74$); **periodic Ewald** `dr_eff` $= 0.3313$ ($15.9\times$, `1/e`: $0.3513$, $D_{\text{eff}}/D_0 = 0.0603$, $9.44\times$ drop, **$S = 1.36$**).
- **Passive control (`v0=0, Dt=0.02, asp=1`):** $S = 0.63$, $Q = 0.101$ (isotropic $0.099$), `dr_eff` $= 0.0195$.

### 4.2 Suite 2 — Darcy–Brinkman Confinement Sweep (`N=80, phi=0.47, T=180`, Periodic Ewald vs Legacy Cutoff)
All three `pc-intake:revision-2` sphere findings are resolved using `data/periodic_ewald.json` (`8` fresh seeds per `st = ±1` and `dry`, `6` seeds for `st = ±0.5` at $\lambda = 9, 100$, `8` seeds for `st = 0`):

1. **WITHDRAWN weak-confinement $S(k_{\min}) > S_{\text{dry}}$ claim (spheres, $\alpha = 1, \phi = 0.47$):** In the legacy $L/2$-cutoff runs, truncating the $1/R$ stresslet artificially inflated $S(k_{\min})$ to $1.67\text{--}2.28$ ($\lambda = 9$) and $1.65\text{--}2.34$ ($\lambda = 100$) vs dry $1.59$. Under **exact periodic Ewald**, **every single stresslet and neutral `pd` condition sits strictly below dry ABP ($1.491 \pm 0.449$, rev1 $1.593$):**
   - `pd`-only ($p = 0$, periodic): $S = 0.806 \pm 0.149$ (`dr_eff` $= 0.0198$).
   - $\lambda = 9$: $S = 0.557$ ($p=-1$), $0.987$ ($p=-0.5$), $0.472$ ($p=+0.5$), $0.391$ ($p=+1$) — range **$0.39\text{--}0.99$**.
   - $\lambda = 100$: $S = 0.597$ ($p=-1$), $1.000$ ($p=-0.5$), $0.487$ ($p=+0.5$), $0.465$ ($p=+1$) — range **$0.47\text{--}1.00$**.
   - Pure Gaussian Fourier sensitivity check ($\sigma = 0.5$, 4 seeds, zero real-space clamping): $p = +1$ gives $S = 0.523$ ($\lambda = 9$) and $0.530$ ($\lambda = 100$).
   (Compare with the independent review Fourier check: $0.49$ and $0.59$ at $\lambda = 9$, $0.43$ and $0.64$ at $\lambda = 100$, vs dry $1.64$.)

2. **WITHDRAWN $S(k_{\min})$ minimum at $\lambda = 1$ (spheres, $\alpha = 1, \phi = 0.47, p = +1.0$):** Under periodic Ewald, there is **no minimum at $\lambda = 1$ and no rise toward weak confinement**; $S(k_{\min})$ drops from Hele-Shaw ($\lambda = 1/3$) onto a flat plateau ($0.39\text{--}0.47$) across $\lambda \ge 1$, while $D_r^{\text{eff}}$ rises **strictly monotonically**:

| $\lambda$ | $S(k_{\min})$ Cutoff (4/8-seed, *artifact*) | $S(k_{\min})$ **Ewald** (8-seed, std) | `dr_eff` **Ewald** (std) | `dr_eff_1e` **Ewald** | `dr_eff_short` **Ewald** | $R^2$ | $S(k_{\min})$ **Ewald** ($p=-1$) | `dr_eff` **Ewald** ($p=-1$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1/3$ | $0.628$ / $0.642$ | $0.688\;(0.121)$ | $0.0553$ | $0.0542$ | $0.0345$ | $0.997$ | $1.447\;(0.152)$ | $0.0711$ |
| $1$ | $0.534$ / $0.556$ | $0.426\;(0.036)$ | $0.3027$ | $0.3115$ | $0.1637$ | $0.989$ | $0.993\;(0.175)$ | $0.3633$ |
| $3$ | $0.990$ / $1.041$ | $0.436\;(0.065)$ | $0.4542$ | $0.4772$ | $0.2675$ | $0.978$ | $0.599\;(0.075)$ | $0.4983$ |
| $9$ | $1.774$ / $1.902$ | $0.391\;(0.060)$ | $0.4867$ | $0.5147$ | $0.2927$ | $0.976$ | $0.557\;(0.066)$ | $0.5319$ |
| $100$ | $2.301$ / $2.259$ | $0.465\;(0.058)$ | $0.4906$ | $0.5194$ | $0.2955$ | $0.975$ | $0.597\;(0.075)$ | $0.5292$ |

   (Compare with the independent review periodic check for $p = +1$: $S \approx 0.51, 0.49, 0.49, 0.43$ at $\lambda = 1, 3, 9, 100$.) Periodic Ewald time-step convergence (`ewald_dt_conv`, $\alpha = 1, \lambda = 9, p = +1$, `dt = 0.01` vs `0.005`, 4 seeds): `dr_eff` $= 0.4797$ vs $0.4874$ ($1.6\%$), `dr_eff_1e` $= 0.5072$ vs $0.5203$ ($2.6\%$), `dr_eff_short` $= 0.2894$ vs $0.2893$ ($0.03\%$).

3. **Elongated swimmers ($\alpha = 2, \phi = 0.47$, 4 seeds) survive periodic Ewald qualitatively:**
   - **Confinement stabilizes puller nematic order:** For $p = -0.5$, periodic Ewald yields $Q = [0.652, 0.223, 0.181, 0.191, 0.170]$ across $\lambda = \{1/3, 1, 3, 9, 100\}$ (**$3.84\times$ drop** from $\lambda = 1/3$ to $100$, with a minor $0.181 \to 0.191$ fluctuation at 4 seeds between $\lambda = 3$ and $9$; legacy cutoff: $0.695 \to 0.210 \to 0.165 \to 0.140 \to 0.131$, $5.32\times$), while $D_{\text{eff}}/D_0$ drops **$11.01\times$** ($0.5677 \to 0.0516$; legacy cutoff: $15.54\times$).
   - **Puller/pusher asymmetry collapses upon unconfinement:** At strong confinement ($\lambda = 1/3$), Ewald pullers retain **$2.30\times$** ($|p|=0.5$: $0.652$ vs $0.284$) and **$3.35\times$** ($|p|=1.0$: $0.512$ vs $0.153$) higher $Q$ than pushers (legacy cutoff: $2.50\times, 2.48\times$), dropping at $\lambda = 100$ to $1.39\times$ ($0.170$ vs $0.122$) and $1.26\times$ ($0.146$ vs $0.116$).
   - Legacy cutoff `dt_conv` ($\alpha=2$, retained for audit): HS $p = -0.5$ $Q = 0.680$ vs $0.688$; $\lambda = 9$ `dr_eff` $= 0.1985$ vs $0.1976$ ($p = -0.5$) and $0.2684$ vs $0.2690$ ($p = +0.5$).

### 4.3 Suite 3 — Stiff-Repulsion MIPS Baseline & Periodic Ewald Suppression (`phi=0.55, k=100, Pe=100, dt=0.005`)
Using stiff harmonic repulsion ($k = 100, v_0 = 1, D_r = 0.01$) and perturbed-lattice ICs (`suite3_mips.json` dry baselines + `periodic_ewald.json` HI):
- **Passive equilibrium (`N=160, v0=0, Dt=1.0`):** $S = 0.124$, $\text{Fano} = 0.257$, `dr_eff` $= 0.0100$.
- **Dry ABP finite-size scaling (`N=80, 120, 160, 256`):** $S = [1.65, 2.69, 4.23, 7.38]$ (**$59.3\times$** passive at $N = 256$, `dr_eff` $= 0.0098\text{--}0.0102$). Dry dynamics have no HI and are unaffected by the cutoff.
- **Periodic Ewald HI suppression vs legacy cutoff-dependent factors (`N=120`, vs `dry_abp_N120` $= 2.69$, `dr_eff` $= 0.0099$):**

| Condition (`N=120`) | $S$ Legacy Cutoff (*cutoff-dep.*) | $S$ **Periodic Ewald** (4-seed, std) | **Ewald Suppression** | `dr_eff` **Ewald** (`1/e`) | $D_r^{\text{eff}} / D_{r,\text{dry}}$ |
|---|---:|---:|---:|---:|---:|
| `hi_neutral_pd` ($\lambda=9$, PD only) | $1.17$ ($2.29\times$) | $0.812\;(0.231)$ | **$3.31\times$** | $0.0099$ (—) | $1.00\times$ |
| `hi_pusher_lam033` ($\lambda=1/3$) | $0.52$ ($5.15\times$) | $0.503\;(0.137)$ | **$5.34\times$** | $0.0628\;(0.0634)$ | $6.35\times$ |
| `hi_pusher_lam9` ($\lambda=9$) | $1.34$ (*$2.01\times$, cutoff-dep.*) | **$0.260\;(0.020)$** | **$10.32\times$** | $0.5634\;(0.6090)$ | **$57.0\times$** |
| `hi_pusher_lam100` ($\lambda=100$) | — | **$0.248\;(0.021)$** | **$10.84\times$** | $0.5715\;(0.6176)$ | **$57.8\times$** |
| `hi_puller_lam033` ($\lambda=1/3$) | $1.36$ ($1.97\times$) | $1.100\;(0.113)$ | **$2.44\times$** | $0.0816\;(0.0822)$ | $8.26\times$ |
| `hi_puller_lam9` ($\lambda=9$) | $1.32$ (*$2.03\times$, cutoff-dep.*) | **$0.265\;(0.048)$** | **$10.14\times$** | $0.5788\;(0.6383)$ | **$58.6\times$** |
| `hi_puller_lam100` ($\lambda=100$) | — | **$0.244\;(0.024)$** | **$11.01\times$** | $0.5901\;(0.6487)$ | **$59.7\times$** |

  Pure Gaussian Fourier ($\sigma = 0.5$, 4 seeds) at $\lambda = 9$ confirms these numbers: $S = 0.304 \pm 0.022$ (pusher) and $0.258 \pm 0.027$ (puller), closely matching both exact Ewald ($0.260, 0.265$) and the independent review periodic check ($\approx 0.28, 0.32$). Thus, hydrodynamic suppression at $\lambda = 9$ is **much stronger** ($\approx 10\times$) than the legacy cutoff's $\approx 2\times$.
- **Honest negative/diagnostic finding on pair-midpoint collision-induced dipoles ($\alpha_c = 0.3$):** Adding a far-field-only pair-midpoint pusher dipole $\mathbf{p}_{\text{coll}} = \alpha_c \min(FR, 5)\hat{\mathbf{r}}$ *without* lubrication resistance or self-mobility reduction still produces an over-strong equatorial inflow loop even under exact periodic Ewald: `ewald_coll_lam9_a03_N120` gives $S = 4.48 \pm 1.97$ (down from legacy cutoff $7.45$, still above dry $2.69$; $\text{Fano} = 1.125$, `coll_rate` $= 1.454$, $D_{\text{eff}}/D_0 = 0.0132$). Enabling rotational HI (`rot0 -> rot1`) lowers $S$ from $11.45$ to $4.48$ and boosts `dr_eff` **$7.72\times$** ($0.0099 \to 0.0766$, `1/e`: $0.0863$). Notably, `ewald_coll_lam033_a03_N120` gives $S = 4.29 \pm 1.82$ (legacy cutoff $3.56$), so the legacy cutoff's $2.10\times$ Hele-Shaw damping of `coll_dip` does **not** hold under periodic Ewald and is withdrawn as cutoff-dependent. Reproducing Zhou & Brady (2026)'s collision-dipole MIPS destruction requires full many-body resistance/lubrication and periodic self-mobility coupling, not a pair-midpoint far-field surrogate.

---

## 5. Limitations (Why This Is a Partial Result)

1. Strictly quasi-2D depth-averaged Darcy–Brinkman hydrodynamics; does not include 3D finite-slit parallel-plate walls ($z = \pm H/2$), wall-collision dipoles, or rotlet dipoles (Wu-Zhang, Fedosov, and Gompper 2024; Zhou & Brady 2026).
2. **Legacy $L/2$-cutoff error vs rev2 periodic Ewald:** The retained legacy rev1 datasets (`suite1_ablation.json`, `suite2_confinement.json`, `suite2_sphere_8seed.json`, and the HI rows of `suite3_mips.json`) use a minimum-image spherical cutoff at $L/2$ without 2D periodic summation. The dominant error source at large $\lambda$ is the **long-range $1/R$ stresslet** (quantified at $R = 4.5, L = 11.56$ in `ewald_checks.json`: $0.0605$ at $\lambda = 9$ and $0.0713$ at $\lambda = 100$, i.e., $20.2\times$ and $23.9\times$ larger than the $1/R^2$ potential-dipole error $0.00299$), in addition to the algebraic $1/R^2$ potential-dipole and $1/R^3$ Hele-Shaw stresslet tails. All rev2 quantitative claims at $\lambda = 9, 100$ and the Suite 2 sphere sweep instead rely on `data/periodic_ewald.json` (exact 2D periodic Ewald summation), where cutoff truncation is eliminated.
3. No near-field lubrication resistance or many-body mobility matrix (hence the pair-midpoint collision-dipole inflow caveat above, and mild core-model sensitivity between clamped $R_s = \max(R, 1)$ Ewald and Gaussian $\sigma = 0.5$ Fourier `dr_eff`).
4. System sizes $N \le 256$ ($N = 80, 120$ for periodic Ewald) probe incipient finite-size MIPS clustering and nematic suppression, not asymptotic binodal/spinodal coexistence curves.

---

## 6. Verified Sources

- Matas-Navarro, R., Golestanian, R., Liverpool, T. B., & Fielding, S. M. (2014). *Hydrodynamic suppression of phase separation in active suspensions.* Phys. Rev. E **90**, 032304. https://arxiv.org/abs/1210.5464 | https://doi.org/10.1103/PhysRevE.90.032304
- Wu-Zhang, B., Fedosov, D. A., & Gompper, G. (2024). *Collective behavior of squirmers in thin films.* Soft Matter **20**, 5687–5702. https://arxiv.org/abs/2401.09913 | https://doi.org/10.1039/d4sm00075g
- Zhou, T., & Brady, J. F. (2026). *Hydrodynamic interactions destroy motility-induced phase separation in active suspensions.* Phys. Rev. Lett. **136**, 088301. https://arxiv.org/abs/2509.25616 | https://doi.org/10.1103/jhhk-j5g9
- Elgeti, J., Winkler, R. G., & Gompper, G. (2015). *Physics of microswimmers — single particle motion and collective behavior.* Rep. Prog. Phys. **78**, 056601. https://arxiv.org/abs/1412.2692 | https://doi.org/10.1088/0034-4885/78/5/056601
- Theers, M., Westphal, E., Qi, K., & Winkler, R. G. (2018). *Clustering of microswimmers: Interplay of shape and hydrodynamics.* Soft Matter **14**, 8590–8603. https://arxiv.org/abs/1807.01211 | https://doi.org/10.1039/c8sm01390j
- Brotto, T., Caussin, J.-B., Lauga, E., & Bartolo, D. (2013). *Hydrodynamics of confined active fluids.* Phys. Rev. Lett. **110**, 038101. https://arxiv.org/abs/1208.6448 | https://doi.org/10.1103/PhysRevLett.110.038101
- Liron, N., & Mochon, S. (1976). *Stokes flow for a stokeslet between two parallel flat plates.* J. Eng. Math. https://doi.org/10.1007/BF01535565
- Zöttl, A., & Stark, H. (2014). *Hydrodynamics determines collective motion and phase behavior of active colloids.* Phys. Rev. Lett. **112**, 118101. https://doi.org/10.1103/PhysRevLett.112.118101
- Blaschke, J., Maurer, M., Menon, K., Zöttl, A., & Stark, H. (2016). *Phase separation and coexistence of hydrodynamically interacting microswimmers.* Soft Matter **12**, 9821–9831. https://doi.org/10.1039/c6sm02042a
- Yoshinaga, N., & Liverpool, T. B. (2017). *Hydrodynamic interactions in dense active suspensions: From polar order to dynamical clusters.* Phys. Rev. E **96**, 020603. https://doi.org/10.1103/PhysRevE.96.020603
- Yoshinaga, N., & Liverpool, T. B. (2018). *From hydrodynamic lubrication to many-body interactions in dense suspensions of active swimmers.* Eur. Phys. J. E. https://doi.org/10.1140/epje/i2018-11683-x
- Saintillan, D., & Shelley, M. J. (2008). *Instabilities and pattern formation in active particle suspensions: Kinetic theory and continuum simulations.* Phys. Rev. Lett. **100**, 178103. https://doi.org/10.1103/PhysRevLett.100.178103
- Lauga, E., & Powers, T. R. (2009). *The hydrodynamics of swimming microorganisms.* Rep. Prog. Phys. **72**, 096601. https://doi.org/10.1088/0034-4885/72/9/096601
- Lushi, E., Wioland, H., & Goldstein, R. E. (2014). *Fluid flows created by swimming bacteria drive self-organization in confined suspensions.* Proc. Natl. Acad. Sci. USA. https://doi.org/10.1073/pnas.1405698111
- Mathijssen, A. J. T. M., Doostmohammadi, A., Yeomans, J. M., & Shendruk, T. N. (2016). *Hydrodynamics of micro-swimmers in films.* J. Fluid Mech. **806**, 35–70. https://doi.org/10.1017/jfm.2016.479
