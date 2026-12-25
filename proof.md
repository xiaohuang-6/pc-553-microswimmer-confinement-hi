# PC-553 Technical Report: Forensic Audit, Exact 2D Darcy–Brinkman Fix, and Confinement-Dependent Hydrodynamic Suppression

## 1. Scope and Claim

This is a **partial result** for **PC-553** (*How does confinement change hydrodynamic suppression of microswimmer phase separation?*). It does **not** solve the full 3D finite-thickness slit problem with no-slip parallel walls at $z = \pm H/2$, rotlet dipoles, or full many-body Active Fast Stokesian Dynamics at $N \gg 10^3$. Instead, it provides:

1. A complete forensic audit and bit-exact parity verification (`max|diff| = 0.0`) of the archived 512-run `swimmers()` ensemble (`data/solve.cpp.gz`, SHA-256 `844b69baa81f6a707de54bc25825542b94b672729d0acffe6511abea0b08ea67`), proving that its apparent pusher phase separation ($S(k_{\min})/N$ up to $0.344$ even for spheres) is a numerical artifact caused by specific bugs in `solve.cpp`.
2. An exact, incompressible 2D Darcy–Brinkman microswimmer solver (`data/solve_fixed.cpp.gz`, SHA-256 `90b5d0b23f886832`) bridging strong Hele-Shaw confinement ($\lambda = H/\sqrt{12} \ll L$) to unconfined 2D Stokes flow ($\lambda \gg L$), verified analytically and numerically to machine/truncation precision.
3. 508 controlled simulations across three suites (single-bug ablation, confinement sweep + $\Delta t$-halving, and stiff-repulsion MIPS baseline + finite-size scaling + intrinsic HI + collision-dipole diagnostic), deterministically verified via pure Python 3 stdlib `./verify.sh`.

---

## 2. Archived 512-Run Ensemble Audit (`solve.cpp`, `swimmers()`)

### 2.1 Parity and Coverage
All 4 archived shards (`results_0.json`–`results_3.json`, `pc=553`, `128` replicas each, `512` total, `0` NaN/Inf, `180` trace frames spanning $t \in [0.01, 179.01]$) were audited and summarized in `data/archive_audit.json`. Recompiling `solve.cpp` and executing seed `553000000000` (`shard=0`, `idx=0`, $N=80$, $18{,}000$ steps) reproduces the archived trajectory **bit-exactly** (`max_abs_diff = 0.0`).

Parameter coverage is strictly 2D (`d = 2` hardcoded for `pc == 553`):
- $N \in \{80, 160\}$, $\phi \in \{0.20, 0.29, 0.38, 0.47\}$, `aspect` $\alpha \in \{1, 2, 3, 4\}$, `stresslet` $p \in \{-0.5, 0.0, +0.5, +1.0\}$, `screen` $\lambda \in \{1/3, 1, 3, 9\}$.
- Because $2 \times 4 \times 4 \times 4 \times 4 = 512$, **there are 512 unique parameter points and zero replicate realizations per point**.

### 2.2 Archive Anomaly Signatures
Averaging late-time frames ($t \in [119.01, 179.01]$) across the archive immediately reveals unphysical behavior:
- At $\lambda = 1/3$ and $1$: $S(k_{\min})$ is nearly flat across stresslets ($\lambda = 1/3$: $2.44, 2.76, 2.32, 2.43$ for $p = -0.5, 0, +0.5, +1.0$) because $\exp(-R/\lambda)$ kills hydrodynamics entirely.
- At $\lambda = 9$: **pushers collapse** ($S = 8.21$ at $p=+0.5$, $16.47$ at $p=+1.0$, with $S(160)/S(80) = 2.0394$ and max $S/N = 0.344$ at $\phi = 0.20, \alpha = 2, N = 160, p = +1.0$), while neutral ($S = 1.7480$) and puller ($S = 2.6660$) runs stay disordered.
- **Even spherical swimmers ($\alpha = 1$)** show huge pusher collapse at $\lambda = 9$ ($S = 14.28$ at $p=+0.5$, $13.26$ at $p=+1.0$, vs $1.37$ at $p=0$ and $1.19$ at $p=-0.5$), and `S` *decreases* monotonically with density ($\phi = 0.20 \to 0.47$: $6.73 \to 1.96$).
- **Neutral spheres ($\alpha=1, p=0$)** exhibit excess polar order $p_{\text{late}} / \sqrt{\pi/(4N)} = 1.703\times$ ($N=80$) and $1.632\times$ ($N=160$).
- **Initial rotational spike:** Bare rotational diffusion is $D_r = 0.04/2 = 0.02$, so $\langle \mathbf{u}(0)\cdot\mathbf{u}(0.01)\rangle = e^{-0.02 \times 0.01} = 0.999800$. In the archive, `ac(0.01)` averages $0.999468$ and drops as low as $0.998205$ ($9\times$ faster decay on step 0) due to randomly overlapping initial positions.
- **High-aspect jamming:** At $\alpha = 4, \phi = 0.47, p = 0$, $S(k_{\min}) = 0.0555$ ($\lambda = 1/3$) and $0.1330$ ($\lambda = 9$), far below the ideal-gas value $1.0$, indicating a jammed/hyperuniform solid.

### 2.3 Nine Concrete Defects in `solve.cpp` (`swimmers()`)

1. **Compressible stresslet ($\nabla \cdot \mathbf{v} \neq 0$, lines 68–70):** `v_S = s * p * (d b^2 - 1) r_hat` with `s = exp(-R/screen)/(1 + R^2)` has `v_theta = 0`. In 2D, $\nabla \cdot \mathbf{v} = \frac{1}{R}\partial_R(R v_r) = p \cos(2\theta)\left[\frac{1}{R} - \frac{1}{\lambda} - \frac{2R}{1+R^2}\right] s(R)$. At $R = 3, \theta = 0$, the normalized divergence $\nabla\cdot\mathbf{v}/(v/R) = -0.8 - 3/\lambda$ equals **$-9.80$** ($\lambda=1/3$), **$-3.80$** ($\lambda=1$), **$-1.80$** ($\lambda=3$), and **$-1.13$** ($\lambda=9$), creating artificial fluid sinks at pusher poles and sources at pusher equators.
2. **Exponentially killed Hele-Shaw far field (line 68):** In a quasi-2D slit of thickness $H$ bounded by no-slip walls (Liron & Mochon 1976; Brotto et al. 2013), incompressibility prevents exponential screening of the total velocity field. Only **vorticity** decays exponentially on the Brinkman length $\lambda = H/\sqrt{12}$, while mass conservation enforces an **algebraic $1/R^2$ 2D potential dipole** and an **algebraic $1/R^3$ irrotational force dipole (stresslet)**. Multiplying by `exp(-R/screen)` erases all hydrodynamics at $\lambda = 1/3, 1$.
3. **Missing vorticity term and spurious `s*strength*b*c*r` torque (lines 76–77):** The exact 2D Stokes stresslet vorticity is $\omega_z = (2p/R^2) b (\mathbf{u}_j \times \hat{\mathbf{r}})$, yielding $\frac{1}{2}\omega_z \hat{\mathbf{z}}\times \mathbf{u}_i \propto b(c\hat{\mathbf{r}} - a\mathbf{u}_j)/R^2$. `solve.cpp` omits the $-ab\mathbf{u}_j$ term entirely and applies $+s\,p\,b\,c\,\hat{\mathbf{r}}$ even when $\alpha = 1$ (spheres, Bretherton parameter $B = (\alpha^2-1)/(\alpha^2+1) = 0$). For pushers ($p > 0$), this torque forces isotropic spheres into global nematic order ($Q = 0.738$–$0.825$) and equatorial collapse.
4. **`abs(strength)` sign symmetrization (line 74):** `K = relax*(F + abs(strength)*s)*c` applies identical nematic alignment to pushers ($p > 0$) and pullers ($p < 0$), erasing the physical sign reversal of the strain tensor $\mathbf{E}$ between extensile and contractile swimmers (Saintillan & Shelley 2008; Lauga & Powers 2009).
5. **Spurious steric torque on spheres (lines 76–77):** `-0.45*F*a*r` lacks a `relax` or $(\alpha - 1)$ prefactor, so perfectly circular disks (`aspect=1`, `contact=1`) receive tangential aligning torques during every collision, generating $1.63\times$–$1.70\times$ excess polar order for neutral spheres.
6. **Potential-dipole dimensionality mismatch (lines 72–73):** `-.12*s/(1+R)` decays as $1/R^3$ (3D scaling inside a 2D run) and is exponentially cut off, rather than scaling algebraically as $1/R^2$ in 2D / Hele-Shaw.
7. **Unrescaled box size `L` for elongated particles (lines 49, 66):** `contact = 1 + 0.15*(aspect-1)*(a^2+b^2)` increases mean contact distance to $c_{\text{mean}} = 1.45$ ($c_{\max} = 1.90$) at $\alpha = 4$ while keeping $L = \sqrt{(\pi/4) N / \phi}$. Nominal $\phi = 0.47$ becomes $\phi_{\text{eff}} \approx 0.68$ (linear) to $0.99$ (quadratic), jamming the system to $S = 0.0555$.
8. **Cutoff truncation, asymmetric grid, overlapping IC, unwrapped coordinates:** At $\lambda = 9$, $L/2 \in [5.78, 12.53]$ across all 8 $(N,\phi)$ boxes, so `exp(-L/(2*9))` $= 0.248$–$0.526$ is abruptly truncated at the minimum-image cutoff. The stresslet grid $\{-0.5, 0, +0.5, +1.0\}$ lacks a $-1.0$ puller control, positions start uniformly overlapping, positions are never wrapped into $[0, L)^2$, and each parameter point has only one realization.
9. **Physical gap vs PC-553 statement:** `solve.cpp` simulates strictly 2D periodic disks with no slit walls, no 3D bridge, no rotlet dipoles, no collision-induced force dipoles (Zhou & Brady 2026), and ultra-soft repulsion ($k = 12$, stall separation $1 - v_0/k = 0.917$) at small $N = 80, 160$, which cannot sustain genuine dry-ABP MIPS even without hydrodynamics.

---

## 3. Exact 2D Darcy–Brinkman Formulation (`solve_fixed.cpp.gz`)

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

We add the unscreened 2D potential source dipole $\mathbf{v}_{\text{pd}} = p_{\text{pd}}(2b\hat{\mathbf{r}} - \mathbf{u})/R_s^2$ (divergence-free, irrotational; Jeffery strain included for $\alpha > 1$), area-matched box length $L = \sqrt{(\pi/4) N (1 + 0.15(\alpha-1))/\phi}$, hydrodynamic core $R_s = \max(R, 1)$, steric alignment torque strictly gated by $B = (\alpha^2-1)/(\alpha^2+1)$ (zero for spheres), exact angle-preserving Euler–Maruyama updates on $S^1$, and an optional pair-midpoint collision-induced pusher dipole ($\mathbf{p}_{\text{coll}} = \alpha_c R F \hat{\mathbf{r}} > 0$ from overdamped Stokes reaction balance).

### 3.1 Verification Checks (`data/pde_checks.json`)
- Cubic-Hermite lookup table `DBTable` (`NT = 2048`, $q \in [0.04, 40]$, exact series below $0.04$ and algebraic limit above $40$): max relative error vs `std::cyl_bessel_k` is $4.04\times 10^{-11}$ ($B$) and $1.98\times 10^{-10}$ ($B'$).
- Incompressibility across $\lambda \in \{1/3, 1, 3, 9, 100\}$: $\max|\nabla\cdot\mathbf{v}_{\text{DB}}| = 1.60\times 10^{-16}$.
- Analytic vs central finite-difference ($\epsilon = 10^{-6}$) vorticity and strain: max error $1.01\times 10^{-8}$.
- Hele-Shaw asymptotic limit ($\lambda = 0.5, \mathbf{r}=(20,15)$): relative velocity error $2.65\times 10^{-16}$, $\omega_z / \|\mathbf{E}\| = 0$.
- 2D Stokes limit ($\lambda = 1000, \mathbf{r}=(1.3,0.7)$): velocity relative error $4.09\times 10^{-6}$, vorticity relative error $5.45\times 10^{-7}$ (consistent with $O((R/\lambda)^2 \ln(R/\lambda))$ finite-$\lambda$ term).
- 2D potential dipole: $|\nabla\cdot\mathbf{v}_{\text{pd}}| = 1.39\times 10^{-11}$, $|\nabla\times\mathbf{v}_{\text{pd}}| = 1.39\times 10^{-11}$.
- Deterministic 2-swimmer Euler convergence ($\Delta t = 0.02, 0.01, 0.005, 0.0025$ vs $\Delta t_{\text{ref}} = 0.0005$): error ratios $2.0558, 2.1127, 2.2509$ vs exact first-order reference-corrected ratios $2.0526, 2.1111, 2.2500$ ($<0.2\%$ deviation).

---

## 4. Controlled Simulation Results

### 4.1 Suite 1 — Single-Bug Ablation (`N=80, phi=0.20, lam=9.0, T=180, 6 seeds`, `data/suite1_ablation.json`, 216 runs)
- **Spheres ($\alpha = 1, p = +1.0$):** `orig` produces artificial global nematic order $Q = 0.738\;[0.682, 0.793]$ and density collapse $S = 8.34\;[6.49, 9.78]$. Fixing only the steric torque (`fix_steric`) leaves $S = 9.77, Q = 0.683$. Dropping the missing-vorticity `b*c*r` torque (`drop_torq`) collapses $S$ by **$7.43\times$** ($8.34 \to 1.12$) and $Q$ by **$7.06\times$** ($0.738 \to 0.105$).
- **Pullers ($\alpha = 2, p = -0.5$):** `orig` gives $S = 5.64, Q = 0.345$. Fixing only `abs(strength)` (`fix_abs`) collapses $S$ by **$5.75\times$** ($5.64 \to 0.98$) and $Q$ by **$8.54\times$** ($0.345 \to 0.040$).
- **Pushers ($\alpha = 2, p = +1.0$):** `orig` gives $S = 25.43\;[23.93, 26.74], Q = 0.976, \text{Fano} = 2.96$. Switching to `exact_db` collapses $S$ by **$14.26\times$** ($25.43 \to 1.78$) and $Q$ by **$8.44\times$** ($0.976 \to 0.116$).
- **Rotational HI suppression mechanism (`exact_db, asp=1`):** Relative to neutral $p=0$ ($D_r^{\text{eff}} = 0.0213, D_{\text{eff}}/D_0 = 0.590$), exact Stokesian vorticity boosts $D_r^{\text{eff}}$ to $0.1514$ (**$7.12\times$**) at $p=+1.0$ and $0.1228$ (**$5.77\times$**) at $p=-1.0$, suppressing $D_{\text{eff}}/D_0$ to $0.089$ (**$6.64\times$ drop**) and $0.061$ (**$9.67\times$ drop**), directly echoing Matas-Navarro et al. (2014) and Zhou & Brady (2026).
- **Passive control (`v0=0, Dt=0.02, asp=1`):** $S = 0.63\;[0.28, 1.21]$, $Q = 0.101$ (isotropic $\sqrt{\pi/(4\times 80)} = 0.099$), $D_r^{\text{eff}} = 0.0219$.

### 4.2 Suite 2 — Exact Darcy–Brinkman Confinement Sweep (`N=80, phi=0.47, T=180, 4 seeds`, `data/suite2_confinement.json`, 216 runs)
At $\phi = 0.47$, elongated swimmers ($\alpha = 2$) exhibit strong steric nematic order in `passive` ($Q = 0.890$), `dry_abp` ($Q = 0.808$), and `neutral_pd` ($Q = 0.733$). Opening confinement from Hele-Shaw ($\lambda = 1/3, H = 1.15$) to unconfined 2D Stokes ($\lambda = 100, H = 346$) yields three crisp results:

1. **Confinement stabilizes puller nematic order:** For $\alpha = 2, p = -0.5$, $Q$ decays **strictly monotonically** across $\lambda = \{1/3, 1, 3, 9, 100\}$: $0.640 \to 0.239 \to 0.157 \to 0.137 \to 0.133$ (**$4.83\times$ drop**), while $D_{\text{eff}}/D_0$ falls **$13.42\times$** ($0.620 \to 0.046$).
2. **Puller/pusher asymmetry vanishes upon unconfinement:** At strong confinement ($\lambda = 1/3$), pullers retain **$2.07\times$** higher nematic order than pushers at $|p|=0.5$ ($0.640$ vs $0.310$) and **$2.29\times$** higher at $|p|=1.0$ ($0.407$ vs $0.178$). At $\lambda = 100$, both collapse to the isotropic fluid ($Q = 0.117$ vs $0.137$).
3. **Brinkman vorticity-screening resonance at $\lambda \approx \sigma = 1.0$:** For spheres ($\alpha=1, p=+1.0$), $D_r^{\text{eff}}$ peaks sharply at $\lambda = 1.0$ ($0.2197$, **$11.0\times$ bare $D_r$**) and $S(k_{\min})$ hits its minimum ($0.495$, vs $0.60$ at $\lambda=1/3$ and $2.06$ at $\lambda=100$).
4. **Time-step convergence (`dt = 0.01` vs `0.005`, $\alpha=2$):** At $\lambda = 1/3, p=-0.5$, $Q = 0.689$ vs $0.688$ ($0.1\%$); at $\lambda = 9, p=-0.5$, $D_r^{\text{eff}} = 0.1472$ vs $0.1458$ ($1.0\%$); at $\lambda = 9, p=+0.5$, $D_r^{\text{eff}} = 0.1476$ vs $0.1508$ and $D_{\text{eff}}/D_0 = 0.064$ vs $0.064$.

### 4.3 Suite 3 — Stiff-Repulsion MIPS Baseline & Collision-Dipole Diagnostic (`phi=0.55, k=100, Pe=100, dt=0.005`, `data/suite3_mips.json`, 76 runs)
Using stiff harmonic repulsion ($k = 100$, $v_0 = 1$, $D_r = 0.01$) and perturbed-lattice ICs:
- **Passive equilibrium (`N=160, v0=0, Dt=1.0`):** $S = 0.116$, $\text{Fano} = 0.25$ (compressible-suppressed fluid).
- **Dry ABP finite-size scaling (`N=80, 120, 160, 256`, `T=300` except `N=120 T=200`):** $S$ increases monotonically $[1.57, 2.30, 3.55, 8.52]$ ($S/N = [0.020, 0.019, 0.022, 0.033]$), reaching **$73.7\times$** passive equilibrium at $N = 256$ ($\text{Fano} = 1.07$, $\text{lo}=0.14, \text{hi}=0.28, \phi_{\max}=1.06$).
- **Intrinsic HI suppression (`N=120, T=200`):** Every exact Darcy–Brinkman HI run suppresses $S$ strictly below `dry_abp_N120` ($S = 2.30, \text{Fano}=0.79, D_r^{\text{eff}}=0.0099$):
  - `hi_neutral_pd` (unscreened $1/R^2$ potential dipole only): $S = 1.15$ ($2.0\times$ suppression), $\text{Fano}=0.50$, $D_r^{\text{eff}}=0.0094$.
  - `hi_pusher_lam033`: $S = 0.57$ ($4.0\times$ suppression), $D_r^{\text{eff}}=0.0550$.
  - `hi_pusher_lam9`: $S = 1.36$ ($1.7\times$ suppression), $D_r^{\text{eff}}=0.0714$.
  - `hi_puller_lam033`: $S = 1.52$, $D_r^{\text{eff}}=0.0776$.
  - `hi_puller_lam9`: $S = 1.43$, $D_r^{\text{eff}}=0.1011$ ($10.2\times$ bare).
- **Honest negative/diagnostic finding on pair-midpoint collision-induced dipoles ($\alpha_c = 0.3$):** Adding a far-field-only pair-midpoint pusher dipole $\mathbf{p}_{\text{coll}} = \alpha_c \min(FR, 5)\hat{\mathbf{r}}$ *without* lubrication resistance, self-mobility reduction, or periodic Ewald backflow produces an over-strong equatorial inflow positive-feedback loop: `coll_dip_lam9_a03_N120` rises to $S = 8.92$ ($\text{Fano}=1.64$, overlap $0.0196$ vs $0.0101$, collision rate $1.55$ vs $1.03$, $D_{\text{eff}}/D_0 = 0.009$). Turning on rotational HI (`rot0 -> rot1`) still raises $D_r^{\text{eff}}$ **$7.03\times$** ($0.0094 \to 0.0663$) and reduces $S$ ($10.16 \to 8.92$), and Hele-Shaw confinement ($\lambda = 1/3$) reduces $S$ **$2.35\times$** ($8.92 \to 3.79$). Thus, resolving the Zhou & Brady (2026) collision-dipole MIPS destruction mechanism requires full many-body resistance/lubrication and periodic Ewald backflow, not a pair-midpoint far-field surrogate.

---

## 5. Limitations (Why This Is a Partial Result)

1. Strictly quasi-2D depth-averaged Darcy–Brinkman hydrodynamics; does not include 3D finite-slit parallel-plate walls ($z = \pm H/2$), wall-collision dipoles, or rotlet dipoles (Wu-Zhang, Fedosov, and Gompper 2024; Zhou & Brady 2026).
2. Minimum-image spherical cutoff at $L/2$ without 2D periodic Ewald summation of the algebraic $1/R^2$ potential dipole and $1/R^3$ Hele-Shaw stresslet tails.
3. No near-field lubrication resistance or many-body mobility matrix (hence the pair-midpoint collision-dipole inflow caveat above).
4. System sizes $N \le 256$ probe incipient finite-size MIPS clustering and nematic suppression, not asymptotic binodal/spinodal coexistence curves.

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
