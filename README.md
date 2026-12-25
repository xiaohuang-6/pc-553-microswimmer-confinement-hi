# PC-553 — Hydrodynamic Confinement Audit, Exact 2D Darcy–Brinkman Solver, and Periodic Ewald Benchmark

**Problem:** PC-553 — *How does confinement change hydrodynamic suppression of microswimmer phase separation?*
**Claim:** `partial result` (forensic audit of the 512-run archived `swimmers()` ensemble, bug-fix reversal proving the archived pusher collapse is a numerical artifact, exact 2D Darcy–Brinkman solver with doubly periodic Ewald summation, and confinement benchmarks revised after `pc-intake:revision-1` and `pc-intake:revision-2`).

This repository does **not** settle the full 3D finite-slit spheroidal-squirmer problem posed by PC-553 (no 3D parallel-plate walls `z = ±H/2`, no rotlet dipoles, no full many-body lubrication/Active Fast Stokesian Dynamics at `N >> 10^3`). It strictly delivers:

1. **Line-by-line audit & bit-exact parity (`0.0`)** of the 512-run archived `solve.cpp` (`swimmers()`, SHA-256 `844b69baa81f6a707de54bc25825542b94b672729d0acffe6511abea0b08ea67`) ensemble, identifying **9 concrete physical/numerical defects** (compressible stresslet `div/(v/R) = -9.80` to `-1.13`, exponentially killed Hele-Shaw far field, missing vorticity & spurious `s*strength*b*c*r` torque driving spheres to `Q = 0.738–0.825`, `|strength|` sign-symmetrization, spurious `-0.45*F*a*r` steric torque on spheres, 3D potential-dipole decay in 2D, unrescaled box size `L` jamming `aspect=4, phi=0.47` to `S(k_min) = 0.0555`, abrupt `L/2 < screen=9` cutoff truncation with zero replicates per parameter point, and `k = 12` ultra-soft repulsion incapable of hosting genuine dry-ABP MIPS).
2. **Exact 2D Darcy–Brinkman solver (`data/solve_fixed.cpp.gz`, rev2 SHA-256 `a63aee707691cd59`)** bridging strong Hele-Shaw confinement (`lam = H/sqrt(12) << L`, algebraic `1/R^3` irrotational stresslet and unscreened `1/R^2` 2D potential dipole) to unconfined 2D Stokes (`lam >> L`, `1/R` stresslet with `O(1/R^2)` vorticity), with exact Faxén vorticity, Bretherton–Jeffery strain alignment, angular `S^1` Euler–Maruyama integration, area-matched box sizing, stiff-repulsion MIPS baseline (`k = 100, Pe = 100`), a pair-midpoint collision-induced pusher-dipole diagnostic, a **steady-state multi-time-origin orientational autocorrelation (`C(tau)`) estimator** (added in rev1), and **exact doubly periodic 2D Darcy–Brinkman Ewald summation (`exact_db_ewald`) plus pure Gaussian-smoothed Fourier sum (`exact_db_fourier`)** (added in rev2 to eliminate `L/2` cutoff truncation of the `1/R` stresslet and `1/R^2` potential dipole).
3. **794 controlled simulation runs** (`548` rev1 audit/ablation/legacy-cutoff runs retained for side-by-side transparency + `246` fresh rev2 exact doubly periodic Ewald and pure Gaussian Fourier runs in `data/periodic_ewald.json`), verified deterministically by pure Python 3 stdlib `./verify.sh`.

## Revision-2 Corrections (`pc-intake:revision-2`)

All three `L/2`-cutoff issues identified in `pc-intake:revision-2` were recomputed with **exact doubly periodic 2D Darcy–Brinkman Ewald summation** (`244` half-plane Fourier modes, `max|div| = 1.67e-16`, `per_err = 3.41e-14`, `eta`-independence `dv <= 2.03e-9`, `PD curl = 1.76e-12`) and cross-checked with a **pure Gaussian-smoothed Fourier sum** (`sigma = 0.5`, zero real-space clamping):

1. **Withdrawn claim — weakly confined HI (`lam = 9, 100`) raising `S(k_min)` above dry ABP for spheres at `phi = 0.47`:** That rev1 result (`1.67–2.28` at `lam = 9`, `1.65–2.34` at `lam = 100` vs dry `1.59`) was an artifact of cutting the `1/R` stresslet off at `L/2`. Under exact periodic Ewald summation (`8` fresh seeds), **every** sphere run lies strictly **below** dry ABP (`1.49`, rev1 `1.59`): `lam = 9` gives `S(k_min) = 0.39–0.99` (`st = +1`: `0.391`, `st = -1`: `0.557`, `st = +0.5`: `0.472`, `st = -0.5`: `0.987`), `lam = 100` gives `0.47–1.00` (`st = +1`: `0.465`, `st = -1`: `0.597`, `st = +0.5`: `0.487`, `st = -0.5`: `1.000`), and periodic `pd`-only (`st = 0`) gives `0.806` (pure Fourier `sigma = 0.5`, `st = +1`: `0.523` at `lam = 9`, `0.530` at `lam = 100`).
2. **Withdrawn claim — `S(k_min)` minimum at `lam = 1` for spheres (`st = +1, phi = 0.47`):** That cutoff-kernel feature (`0.534` 4-seed, `0.556` 8-seed rising to `2.26` at `lam = 100`) does **not** survive periodic hydrodynamics. Under exact periodic Ewald (`8` fresh seeds across `lam = [1/3, 1, 3, 9, 100]`), `S(k_min) = [0.688, 0.426, 0.436, 0.391, 0.465]` — flat around `0.39–0.47` for `lam >= 1`, with **no minimum at `lam = 1` and no rise toward weak confinement**. Meanwhile, `Dr_eff` remains strictly monotonic (`dr_mo = [0.055, 0.303, 0.454, 0.487, 0.491]`, `dr_1e = [0.054, 0.312, 0.477, 0.515, 0.519]`).
3. **Recomputed Suite 3 `lam = 9` (and `lam = 100`) suppression factors (`N = 120, phi = 0.55, k = 100, Pe = 100`):** The legacy cutoff `lam = 9` values (`pusher 1.34`, `puller 1.32`, `~2×` suppression) are **cutoff-dependent and not quantitative**. Under exact periodic Ewald (`4` seeds each, vs `dry_abp_N120 = 2.69`), `S(k_min)` drops to `0.260` (**`10.32×`** suppression, `st = +1`) and `0.265` (**`10.14×`** suppression, `st = -1`) at `lam = 9`, and `0.248` (`10.84×`) and `0.244` (`11.01×`) at `lam = 100` (pure Fourier `sigma = 0.5` at `lam = 9`: `0.304` and `0.258`). Rotational rates stay consistent (`dr_mo = 0.5634` and `0.5788` at `lam = 9`, `57.0×` and `58.6×` dry). Strong confinement (`lam = 1/3`) shifts little (`pusher 0.503`, `puller 1.100`). For the collision-dipole diagnostic (`a_c = 0.3`), Ewald gives `S = 4.48` at `lam = 9` (`rot0 = 11.45`, `dr_mo: 0.0099 -> 0.0766`, `7.72×`) and `4.29` at `lam = 1/3`, so the legacy cutoff `2.10×` Hele-Shaw damping of `coll_dip` is also marked cutoff-dependent; `coll_dip` still exceeds dry ABP (`2.69`) without lubrication/self-mobility reduction.

## Prior Revision-1 Correction (Retained)

- **Withdrawn in rev1 — `Dr_eff` Brinkman resonance at `lam = 1`:** The v1 `Dr_eff` peak (`0.2197`) at `lam = 1` was an artifact of the flawed single-origin `ac(t) > 0.1` fit. The corrected steady-state multi-time-origin ACF estimator shows strictly monotonic `Dr_eff` across `lam = [1/3, 1, 3, 9, 100]` in both the rev1 cutoff 8-seed check (`dr_1e = [0.057, 0.309, 0.483, 0.542, 0.564]`) and the rev2 exact periodic Ewald 8-seed check (`dr_1e = [0.054, 0.312, 0.477, 0.515, 0.519]`).

## Key Results Summary (rev2)

| Finding | Archived `solve.cpp` / Legacy Cutoff | Controlled Result (rev2) |
|---|---|---|
| Stresslet incompressibility `max\|div\|` | `-9.80` to `-1.13` (`div/(v/R)` at `R=3`) | Free-space DB: `1.60e-16`; Periodic Ewald: `1.67e-16` (`per_err = 3.41e-14`) |
| `L/2` cutoff error at `R=4.5, L=11.56` | Unquantified | `1/R^2` PD: `0.00299` vs `1/R` stresslet: `0.0605` (`lam=9`, `20.2×`), `0.0713` (`lam=100`, `23.9×`) |
| Hele-Shaw `1/R^3` irrotational limit (`R >> lam`) | Exponentially killed (`exp(-R/lam)`) | `rel_err = 2.65e-16`, `omega/\|E\| = 3.31e-16` |
| Spheres (`asp=1, phi=0.20, st=+1, scr=9`) | `S = 9.72`, `Q = 0.762` | `drop_torq`: `S = 1.30` (`7.49×` drop), `Q = 0.105` (`7.29×` drop) |
| Puller `\|strength\|` bug (`asp=2, st=-0.5, scr=9`) | `S = 6.57`, `Q = 0.350` | `fix_abs`: `S = 1.09` (`6.01×` drop), `Q = 0.043` (`8.20×` drop) |
| Pushers (`asp=2, phi=0.20, st=+1, scr=9`) | `S = 26.98`, `Q = 0.980` | `exact_db`: `S = 1.66` (`16.23×` drop), `Q = 0.116` (`8.46×` drop) |
| Exact DB rotational suppression (`asp=1, phi=0.20, lam=9`) | Distorted by nematic plateau (`R^2=0.79`) | Cutoff `dr_mo`: `p=0`: `0.0197`, `st=+1`: `0.2812` (`14.26×`), `st=-1`: `0.3286` (`16.66×`); **Ewald** `dr_mo`: `p=0`: `0.0208` (`S=0.93`), `st=+1`: `0.2599` (`S=0.64`), `st=-1`: `0.3313` (`S=1.36`) |
| Confinement sweep (`asp=2, phi=0.47, st=-0.5`) | Cutoff `Q`: `0.695 -> 0.131` (`5.32×`), HS asym `2.50×/2.48×` | **Ewald** `Q`: `[0.652, 0.223, 0.181, 0.191, 0.170]` (`3.84×` drop, `Deff` drop `11.01×`); HS asym `2.30×` (`\|s\|=0.5`), `3.35×` (`\|s\|=1.0`); `lam=100`: `1.39×`, `1.26×` |
| Sphere `S(k_min)` & `Dr_eff` vs `lam` (`asp=1, phi=0.47, st=+1`) | Cutoff `S=[0.628, 0.534, 0.990, 1.774, 2.301]` (artifact!) | **Ewald (8 seeds):** `S=[0.688, 0.426, 0.436, 0.391, 0.465]` (**no `lam=1` min, withdrawn**); `dr_mo=[0.055, 0.303, 0.454, 0.487, 0.491]`, `dr_1e=[0.054, 0.312, 0.477, 0.515, 0.519]` |
| Weakly confined sphere `S(k_min)` vs dry (`phi=0.47`) | Cutoff `1.67–2.28` / `1.65–2.34` vs dry `1.59` (**withdrawn**) | **Ewald (below dry!):** `dry=1.49` vs `pd0=0.81`, `lam=9`: `0.39–0.99`, `lam=100`: `0.47–1.00`; Fourier `sig=0.5` (`st=+1`): `0.52`/`0.53` |
| Periodic `dt_conv` (`asp=1, lam=9, st=+1`) | — | Ewald `dt=0.01` vs `0.005`: `dr_mo = 0.4797` vs `0.4874` (`dr_1e = 0.5072` vs `0.5203`) |
| Genuine dry-ABP baseline (`phi=0.55, k=100, Pe=100`) | Absent (`k=12` too soft) | `passive S=0.124`; dry FSS `N=80..256`: `S=[1.65, 2.69, 4.23, 7.38]` (`59.3×` passive) |
| Intrinsic HI suppression (`N=120, phi=0.55, k=100, Pe=100`) | Legacy cutoff `lam=9`: `pu=1.34, pl=1.32` (**cutoff-dependent**) | **Ewald:** `dry=2.69` vs `neutral_pd=0.81`, `pu(0.33/9/100)=0.50/0.26/0.25` (**`10.32×`** at `lam=9`), `pl(0.33/9/100)=1.10/0.26/0.24` (**`10.14×`** at `lam=9`); Fourier `sig=0.5` `lam=9`: `0.30/0.26` |
| Collision-dipole diagnostic (`N=120, a_c=0.3`) | Cutoff: `lam=9` `S=7.45`, `lam=1/3` `S=3.56` (cutoff-dependent) | **Ewald:** `lam=9` `S=4.48` (`rot0=11.45`, `dr_mo: 0.0099 -> 0.0766`, `7.72×`), `lam=1/3` `S=4.29` (still `> dry=2.69` without lubrication) |

See [proof.md](proof.md) for the complete derivation (including the exact 2D Darcy–Brinkman Ewald splitting), line-by-line bug audit, cutoff-vs-Ewald tables, honest caveats, and verified literature list.

## Repository Contents

- `README.md` — this overview
- `proof.md` — full technical report, free-space & doubly periodic Ewald Darcy–Brinkman derivations, bug catalog, and rev2 results
- `log.md` — chronological work log (including rev1 and rev2)
- `verify.py`, `verify.sh` — pure Python 3 stdlib deterministic verifier (`PYTHONDONTWRITEBYTECODE=1`)
- `check_output.txt` — exact stdout of `./verify.sh` (byte-identical across two consecutive runs)
- `manifest.json` — SHA-256 and byte sizes of all 10 files in `data/`
- `summary.json` — machine-readable verifier metrics
- `data/solve.cpp.gz` — archived original `PC-553` solver source (`gzip -9 -n`)
- `data/solve_fixed.cpp.gz` — fixed exact 2D Darcy–Brinkman solver source with rev1 multi-time-origin ACF and rev2 exact periodic Ewald & pure Fourier modes (`gzip -9 -n`, rev2 SHA-256 `a63aee707691cd59`)
- `data/archive_audit.json` — exact per-replica summary of all 512 archived trajectories and bootstrap CIs
- `data/pde_checks.json` — free-space `DBTable`, incompressibility, asymptotic limits, potential dipole, and deterministic `O(dt)` checks
- `data/ewald_checks.json` — periodic `EwaldSystem` table accuracy, `eta`-independence, incompressibility, periodicity, PD zero-curl, free-space convergence, `O(dt)`, and `R=4.5` cutoff-error dominance checks
- `data/suite1_ablation.json` — 216-run single-bug ablation and passive control dataset (legacy cutoff, retained for audit)
- `data/suite2_confinement.json` — 216-run legacy cutoff Darcy–Brinkman confinement sweep and `dt`-halving control dataset (retained for audit)
- `data/suite2_sphere_8seed.json` — 40-run legacy cutoff 8-seed sphere sweep (`Dr_eff` monotonicity audit)
- `data/suite3_mips.json` — 76-run stiff-repulsion dry-ABP MIPS baseline, FSS, and legacy cutoff HI reference dataset
- `data/periodic_ewald.json` — 246-run rev2 exact doubly periodic Ewald + pure Gaussian Fourier sensitivity dataset (`ewald_s2_dry`, `ewald_s2_sph`, `ewald_s2_asp2`, `ewald_dt_conv`, `ewald_s3`, `fourier_check`, `ewald_s1`)

## Reproduction

```bash
./verify.sh
```

To recompile and reproduce the C++17 solver checks or periodic Ewald suite from the pinned source:

```bash
mkdir -p build
gzip -dc data/solve_fixed.cpp.gz > build/solve_fixed.cpp
g++ -O3 -std=c++17 -fopenmp build/solve_fixed.cpp -o build/solve_fixed
./build/solve_fixed checks build
./build/solve_fixed ewald_checks build
./build/solve_fixed ewald build
```
