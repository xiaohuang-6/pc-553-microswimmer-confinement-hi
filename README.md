# PC-553 — Hydrodynamic Confinement Audit and Exact 2D Darcy–Brinkman Benchmark

**Problem:** PC-553 — *How does confinement change hydrodynamic suppression of microswimmer phase separation?*
**Claim:** `partial result` (forensic audit of the 512-run archived `swimmers()` ensemble, bug-fix reversal proving the archived pusher collapse is a numerical artifact, and an exact 2D Darcy–Brinkman confinement benchmark bridging quasi-2D Hele-Shaw to unconfined 2D Stokes, revised after `pc-intake:revision-1`).

This repository does **not** settle the full 3D finite-slit spheroidal-squirmer problem posed by PC-553 (no 3D parallel-plate walls `z = ±H/2`, no rotlet dipoles, no full many-body lubrication/Active Fast Stokesian Dynamics at `N >> 10^3`). It strictly delivers:

1. **Line-by-line audit & bit-exact parity (`0.0`)** of the 512-run archived `solve.cpp` (`swimmers()`, SHA-256 `844b69baa81f6a707de54bc25825542b94b672729d0acffe6511abea0b08ea67`) ensemble, identifying **9 concrete physical/numerical defects** (compressible stresslet `div/(v/R) = -9.80` to `-1.13`, exponentially killed Hele-Shaw far field, missing vorticity & spurious `s*strength*b*c*r` torque driving spheres to `Q = 0.738–0.825`, `|strength|` sign-symmetrization, spurious `-0.45*F*a*r` steric torque on spheres, 3D potential-dipole decay in 2D, unrescaled box size `L` jamming `aspect=4, phi=0.47` to `S(k_min) = 0.0555`, abrupt `L/2 < screen=9` cutoff truncation with zero replicates per parameter point, and `k = 12` ultra-soft repulsion incapable of hosting genuine dry-ABP MIPS).
2. **Exact 2D Darcy–Brinkman solver (`data/solve_fixed.cpp.gz`, SHA-256 `5aa772b532621b06`)** bridging strong Hele-Shaw confinement (`lam = H/sqrt(12) << L`, algebraic `1/R^3` irrotational stresslet and unscreened `1/R^2` 2D potential dipole) to unconfined 2D Stokes (`lam >> L`, `1/R` stresslet with `O(1/R^2)` vorticity), with exact Faxén vorticity, Bretherton–Jeffery strain alignment, angular `S^1` Euler–Maruyama integration, area-matched box sizing, stiff-repulsion MIPS baseline (`k = 100, Pe = 100`), an explicit pair-midpoint collision-induced pusher-dipole diagnostic, and (rev1) a **steady-state multi-time-origin orientational autocorrelation (`C(tau)`) estimator** reporting `dr_eff` (log-linear OLS up to first `1/e` crossing or `tau_max = 40`), `dr_eff_1e` (interpolated `1/e` crossing rate), `dr_eff_short`, `dr_eff_r2`, and `dr_eff_legacy` (retained solely for auditability against v1).
3. **548 controlled simulation runs** (`216` single-bug ablation/passive runs, `216` confinement-gap sweep + `dt`-halving runs, `40` independent 8-seed sphere `Dr_eff` monotonicity checks, and `76` stiff-repulsion `phi = 0.55, Pe = 100` MIPS + finite-size scaling + HI + collision-dipole diagnostic runs), verified deterministically by pure Python 3 stdlib `./verify.sh`.

## Revision-1 Corrections (`pc-intake:revision-1`)

1. **Withdrawn claim — `Dr_eff` Brinkman resonance at `lam = 1`:** The v1 `Dr_eff` peak (`0.2197`) at `lam = 1` was an artifact of the flawed single-origin `ac(t) > 0.1` fit up to `t = 40` (noisy late-time spikes biased fast rates low and produced huge seed variance). With the corrected steady-state multi-time-origin ACF estimator, `Dr_eff` for spheres (`asp = 1, phi = 0.47, st = +1.0`) rises **strictly monotonically** across `lam = [1/3, 1, 3, 9, 100]` (`8` fresh seeds: `dr_1e = [0.057, 0.309, 0.483, 0.542, 0.564]`, `dr_mo = [0.056, 0.301, 0.460, 0.512, 0.531]`, std `0.004–0.009`), with **no peak at `lam = 1`**. Only the **minimum of `S(k_min)` at `lam = 1`** (`0.534` in 4-seed Suite 2; `0.556` in 8-seed fresh check) reproduces and is retained.
2. **Recomputed `Dr_eff` values & ratios for rotational-HI runs:** Old biased figures (`7.12×`, `5.77×`, `0.151`, `10.2×`, `7.03×`, and v1 `dt_conv` `Dr_eff`) are replaced throughout using the multi-origin estimator (see table below and [proof.md](proof.md) Section 4).
3. **Scoped HI-suppression statement:** Weakly confined 2D Darcy–Brinkman HI **raises `S(k_min)` above the dry-ABP value for spheres in Suite 2** (`phi = 0.47`: rev1 `dry = 1.59` vs `1.67–2.28` at `lam = 9` and `1.65–2.34` at `lam = 100`; v1 `dry = 1.47` vs `1.62–1.98` at `lam = 9` and `1.71–2.36` at `lam = 100`; fresh 8-seed `st = +1`: `1.90` at `lam = 9`, `2.26` at `lam = 100`). The statement that all exact-DB HI runs lie below the dry baseline holds strictly for **Suite 3 (`N = 120, phi = 0.55, k = 100, Pe = 100, lam = 1/3` and `9`)** and strong/moderate confinement (`lam = 1/3, 1, 3`) at `phi = 0.47` — not weakly confined HI in general.

## Key Results (rev1, Self-Consistent Regeneration from Pinned `solve_fixed.cpp.gz`)

| Finding | Archived `solve.cpp` | Fixed / Controlled Result (rev1) |
|---|---|---|
| Stresslet incompressibility `div/(v/R)` (`R = 3`) | `-9.80` (`lam=1/3`), `-1.13` (`lam=9`) | `max\|div_DB\| = 1.60e-16` (`lam = 1/3..100`) |
| Hele-Shaw `1/R^3` irrotational limit (`R >> lam`) | Exponentially killed (`exp(-R/lam)`) | `rel_err = 2.65e-16`, `omega/\|E\| = 3.31e-16` |
| Spheres (`aspect=1, phi=0.20, st=+1.0, scr=9`) | `S = 9.72`, `Q = 0.762` | `drop_torq`: `S = 1.30` (`7.49×` drop), `Q = 0.105` (`7.29×` drop) |
| Puller `\|strength\|` bug (`aspect=2, st=-0.5, scr=9`) | `S = 6.57`, `Q = 0.350` | `fix_abs`: `S = 1.09` (`6.01×` drop), `Q = 0.043` (`8.20×` drop) |
| Pushers (`aspect=2, phi=0.20, st=+1.0, scr=9`) | `S = 26.98`, `Q = 0.980` | `exact_db`: `S = 1.66` (`16.23×` drop), `Q = 0.116` (`8.46×` drop) |
| Exact DB rotational suppression (`asp=1, phi=0.20`, multi-origin ACF) | `Dr_eff` distorted by nematic plateau (`0.0112`, `R^2=0.79`) | `p=0`: `0.0197`; `st=+1`: `0.2812` (`1/e`: `0.2871`, `14.26×`), `Deff/D0` drops `6.61×`; `st=-1`: `0.3286` (`1/e`: `0.3454`, `16.66×`), `Deff/D0` drops `9.94×` |
| Confinement sweep (`asp=2, phi=0.47, st=-0.5`) | Not modeled (no Darcy–Brinkman) | `Q`: `0.695 -> 0.210 -> 0.165 -> 0.140 -> 0.131` (`5.32×` drop), `Deff/D0` drops `15.54×` |
| Sphere `Dr_eff` vs `lam` (`asp=1, phi=0.47, st=+1.0`, 8 fresh seeds) | Absent | **No `lam=1` `Dr_eff` peak (withdrawn):** `dr_1e = [0.057, 0.309, 0.483, 0.542, 0.564]`; `S(k_min)` still minimizes at `lam = 1.0` (`0.534` 4-seed, `0.556` 8-seed) |
| Weakly confined sphere `S(k_min)` vs dry (`phi=0.47`) | Not comparable | **Above dry:** `dry = 1.59` vs `lam = 9` (`1.67–2.28`) and `lam = 100` (`1.65–2.34`) |
| Suite 2 `dt_conv` (`asp=2, lam=9`, `dt=0.01` vs `0.005`) | — | `st=-0.5`: `dr_mo = 0.1985` vs `0.1976`; `st=+0.5`: `dr_mo = 0.2684` vs `0.2690`; HS `st=-0.5`: `Q = 0.680` vs `0.688` |
| Genuine dry-ABP baseline (`phi=0.55, k=100, Pe=100`) | Absent (`k=12` too soft) | `passive S=0.124`; dry FSS `N=80..256`: `S=[1.65, 2.69, 4.23, 7.38]` (`59.3×` passive) |
| Intrinsic HI suppression (`N=120, phi=0.55, lam=1/3,9` only) | Inverted (pushers collapse) | `dry=2.69` vs `neutral_pd=1.17`, `pusher(0.33/9)=0.52/1.34`, `puller(0.33/9)=1.36/1.32`; `lam=9` `dr_mo`: `pu=0.5809` (`58.8×`), `pl=0.6003` (`60.8×`) |
| Collision-dipole diagnostic (`lam=9, a_c=0.3, N=120`) | Absent | `S=7.45` (`rot0=10.59`, `dr_mo`: `0.0100 -> 0.0866`, `8.69×`, `1/e=0.1014`), `lam=1/3` `S=3.56` |

See [proof.md](proof.md) for the complete derivation, line-by-line bug audit, revised multi-origin `Dr_eff` analysis (including short-time curvature `dr_eff_short` and `dr_eff_r2`), honest weak-confinement and collision-dipole caveats, and verified literature list.

## Repository Contents

- `README.md` — this overview
- `proof.md` — full technical report, analytical Darcy–Brinkman derivation, bug catalog, and revised physics results
- `log.md` — chronological work log (including rev1)
- `verify.py`, `verify.sh` — pure Python 3 stdlib deterministic verifier (`PYTHONDONTWRITEBYTECODE=1`)
- `check_output.txt` — exact stdout of `./verify.sh` (byte-identical across two consecutive runs)
- `manifest.json` — SHA-256 and byte sizes of all 8 files in `data/`
- `summary.json` — machine-readable verifier metrics
- `data/solve.cpp.gz` — archived original `PC-553` solver source (compressed with `gzip -9 -n`)
- `data/solve_fixed.cpp.gz` — fixed exact 2D Darcy–Brinkman solver source with multi-time-origin ACF estimator (compressed with `gzip -9 -n`)
- `data/archive_audit.json` — exact per-replica summary of all 512 archived trajectories and bootstrap CIs
- `data/pde_checks.json` — `DBTable`, incompressibility, asymptotic limit, potential-dipole, and deterministic `O(dt)` checks
- `data/suite1_ablation.json` — 216-run single-bug ablation and passive control dataset
- `data/suite2_confinement.json` — 216-run Darcy–Brinkman confinement sweep and `dt`-halving control dataset
- `data/suite2_sphere_8seed.json` — 40-run independent 8-seed sphere sweep (`asp=1, phi=0.47, st=+1.0`) confirming monotonic `Dr_eff` and `S(k_min)` minimum at `lam = 1.0`
- `data/suite3_mips.json` — 76-run stiff-repulsion MIPS, finite-size scaling, HI, and collision-dipole diagnostic dataset

## Reproduction

```bash
./verify.sh
```

To recompile and reproduce the C++17 solver checks or suites from the pinned fixed source:

```bash
mkdir -p build
gzip -dc data/solve_fixed.cpp.gz > build/solve_fixed.cpp
g++ -O3 -std=c++17 -fopenmp build/solve_fixed.cpp -o build/solve_fixed
./build/solve_fixed checks build
./build/solve_fixed sphere_8seed build
```
