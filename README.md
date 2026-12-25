# PC-553 — Hydrodynamic Confinement Audit and Exact 2D Darcy–Brinkman Benchmark

**Problem:** PC-553 — *How does confinement change hydrodynamic suppression of microswimmer phase separation?*
**Claim:** `partial result` (forensic audit of the 512-run archived `swimmers()` ensemble, bug-fix reversal proving the archived pusher collapse is a numerical artifact, and a new exact 2D Darcy–Brinkman confinement benchmark bridging quasi-2D Hele-Shaw to unconfined 2D Stokes).

This repository does **not** settle the full 3D finite-slit spheroidal-squirmer problem posed by PC-553 (no 3D parallel-plate walls `z = ±H/2`, no rotlet dipoles, no full many-body lubrication/Active Fast Stokesian Dynamics at `N >> 10^3`). It strictly delivers:

1. **Line-by-line audit & bit-exact parity (`0.0`)** of the 512-run archived `solve.cpp` (`swimmers()`, SHA-256 `844b69baa81f6a707de54bc25825542b94b672729d0acffe6511abea0b08ea67`) ensemble, identifying **9 concrete physical/numerical defects** (compressible stresslet `div/(v/R) = -9.80` to `-1.13`, exponentially killed Hele-Shaw far field, missing vorticity & spurious `s*strength*b*c*r` torque driving spheres to `Q = 0.738–0.825`, `|strength|` sign-symmetrization, spurious `-0.45*F*a*r` steric torque on spheres, 3D potential-dipole decay in 2D, unrescaled box size `L` jamming `aspect=4, phi=0.47` to `S(k_min) = 0.0555`, abrupt `L/2 < screen=9` cutoff truncation with zero replicates per parameter point, and `k = 12` ultra-soft repulsion incapable of hosting genuine dry-ABP MIPS).
2. **Exact 2D Darcy–Brinkman solver (`data/solve_fixed.cpp.gz`, SHA-256 `90b5d0b23f886832`)** bridging strong Hele-Shaw confinement (`lam = H/sqrt(12) << L`, algebraic `1/R^3` irrotational stresslet and unscreened `1/R^2` 2D potential dipole) to unconfined 2D Stokes (`lam >> L`, `1/R` stresslet with `O(1/R^2)` vorticity), with exact Faxén vorticity, Bretherton–Jeffery strain alignment, angular `S^1` Euler–Maruyama integration, area-matched box sizing, stiff-repulsion MIPS baseline (`k = 100, Pe = 100`), and an explicit pair-midpoint collision-induced pusher-dipole diagnostic.
3. **508 new controlled simulation runs** (`216` single-bug ablation/passive runs, `216` confinement-gap sweep + `dt`-halving runs, `76` stiff-repulsion `phi = 0.55, Pe = 100` MIPS + finite-size scaling + HI + collision-dipole diagnostic runs), verified deterministically by pure Python 3 stdlib `./verify.sh`.

## Key Results

| Finding | Archived `solve.cpp` | Fixed / Controlled Result |
|---|---|---|
| Stresslet incompressibility `div/(v/R)` (`R = 3`) | `-9.80` (`lam=1/3`), `-1.13` (`lam=9`) | `max\|div_DB\| = 1.60e-16` (`lam = 1/3..100`) |
| Hele-Shaw `1/R^3` irrotational limit (`R >> lam`) | Exponentially killed (`exp(-R/lam)`) | `rel_err = 2.65e-16`, `omega/\|E\| = 0` |
| Spheres (`aspect=1, phi=0.20, st=+1.0, scr=9`) | `S = 8.34`, `Q = 0.738` | `drop_torq`: `S = 1.12` (`7.43×` drop), `Q = 0.105` (`7.06×` drop) |
| Puller `\|strength\|` bug (`aspect=2, st=-0.5, scr=9`) | `S = 5.64`, `Q = 0.345` | `fix_abs`: `S = 0.98` (`5.75×` drop), `Q = 0.040` (`8.54×` drop) |
| Pushers (`aspect=2, phi=0.20, st=+1.0, scr=9`) | `S = 25.43`, `Q = 0.976` | `exact_db`: `S = 1.78` (`14.26×` drop), `Q = 0.116` (`8.44×` drop) |
| Exact DB rotational suppression (`asp=1, phi=0.20`) | `Dr_eff = 0.0226–0.0318` | `Dr_eff = 0.1514` (`7.12×` boost at `st=+1`), `Deff/D0` drops `6.64×` |
| Confinement sweep (`asp=2, phi=0.47, st=-0.5`) | Not modeled (no Darcy–Brinkman) | `Q`: `0.640 -> 0.239 -> 0.157 -> 0.137 -> 0.133` (`4.83×` drop), `Deff/D0` drops `13.42×` |
| Brinkman resonance (`asp=1, phi=0.47, st=+1.0`) | Absent | `Dr_eff` peaks at `0.2197` (`11.0×` bare) and `S` minimizes at `0.495` for `lam = 1.0` |
| Genuine dry-ABP baseline (`phi=0.55, k=100, Pe=100`) | Absent (`k=12` too soft) | `passive S=0.116`; dry FSS `N=80..256`: `S=[1.57, 2.30, 3.55, 8.52]` (`73.7×` passive) |
| Intrinsic HI suppression (`N=120, phi=0.55`) | Inverted (pushers collapse) | `dry=2.30` vs `neutral_pd=1.15`, `pusher(0.33/9)=0.57/1.36`, `puller(0.33/9)=1.52/1.43` |

See [proof.md](proof.md) for the complete derivation, line-by-line bug audit, statistical tables with 95% bootstrap CIs, honest collision-dipole diagnostic caveat, and verified literature list.

## Repository Contents

- `README.md` — this overview
- `proof.md` — full technical report, analytical Darcy–Brinkman derivation, bug catalog, and physics results
- `log.md` — chronological work log
- `verify.py`, `verify.sh` — pure Python 3 stdlib deterministic verifier (`PYTHONDONTWRITEBYTECODE=1`)
- `check_output.txt` — exact stdout of `./verify.sh` (byte-identical across two consecutive runs)
- `manifest.json` — SHA-256 and byte sizes of all 7 files in `data/`
- `summary.json` — machine-readable verifier metrics
- `data/solve.cpp.gz` — archived original `PC-553` solver source (compressed with `gzip -9 -n`)
- `data/solve_fixed.cpp.gz` — fixed exact 2D Darcy–Brinkman solver source (compressed with `gzip -9 -n`)
- `data/archive_audit.json` — exact per-replica summary of all 512 archived trajectories and bootstrap CIs
- `data/pde_checks.json` — `DBTable`, incompressibility, asymptotic limit, potential-dipole, and deterministic `O(dt)` checks
- `data/suite1_ablation.json` — 216-run single-bug ablation and passive control dataset
- `data/suite2_confinement.json` — 216-run Darcy–Brinkman confinement sweep and `dt`-halving control dataset
- `data/suite3_mips.json` — 76-run stiff-repulsion MIPS, finite-size scaling, HI, and collision-dipole diagnostic dataset

## Reproduction

```bash
./verify.sh
```

To recompile and reproduce the C++17 solver PDE checks from the archived fixed source:

```bash
mkdir -p build
gzip -dc data/solve_fixed.cpp.gz > build/solve_fixed.cpp
g++ -O3 -std=c++17 -fopenmp build/solve_fixed.cpp -o build/solve_fixed
./build/solve_fixed checks build
```
