#!/usr/bin/env python3
"""Pure Python 3 stdlib independent verifier for PC-553 (revision-2)."""
import gzip
import hashlib
import json
import math
import pathlib
import random
import statistics

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def boot_ci(vals, seed=553, nboot=2000):
    rng = random.Random(seed)
    n = len(vals)
    m = sum(vals) / n
    bs = sorted(sum(vals[rng.randrange(n)] for _ in range(n)) / n for _ in range(nboot))
    return m, bs[int(0.025 * nboot)], bs[int(0.975 * nboot) - 1]


def require(cond: bool, msg: str):
    if not cond:
        raise AssertionError(msg)


def verify_manifest():
    mpath = ROOT / "manifest.json"
    require(mpath.is_file(), "Missing manifest.json")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    files = manifest["files"]
    require(len(files) == 10, f"Expected 10 data files in manifest, got {len(files)}")
    for name, meta in sorted(files.items()):
        fp = DATA / name
        require(fp.is_file(), f"Missing data file: {name}")
        raw = fp.read_bytes()
        require(len(raw) == meta["bytes"], f"Size mismatch in {name}: {len(raw)} != {meta['bytes']}")
        got = sha256_bytes(raw)
        require(got == meta["sha256"], f"SHA-256 mismatch in {name}: {got} != {meta['sha256']}")
    return len(files)


def verify_sources():
    orig_raw = gzip.decompress((DATA / "solve.cpp.gz").read_bytes())
    orig_sha = sha256_bytes(orig_raw)
    require(
        orig_sha == "844b69baa81f6a707de54bc25825542b94b672729d0acffe6511abea0b08ea67",
        f"Original solve.cpp SHA-256 mismatch: {orig_sha}",
    )
    orig_txt = orig_raw.decode("utf-8")
    for snippet in (
        "double screen=pc==553?pow(3.,sh-1)",
        "double s=exp(-R/screen)/(1+R*R);",
        "double K=relax*(F+abs(strength)*s)*c;",
        "du[i]=add(du[i],r,s*strength*b*c-.45*F*a);",
        "vel[i]=add(vel[i],add(u[j],r,-d*b),-.12*s/(1+R));",
    ):
        require(snippet in orig_txt, f"Missing expected bug snippet in solve.cpp: {snippet}")

    fix_raw = gzip.decompress((DATA / "solve_fixed.cpp.gz").read_bytes())
    fix_txt = fix_raw.decode("utf-8")
    for snippet in (
        "struct DBTable",
        "cyl_bessel_k",
        "eval_db_stresslet_grad",
        "alpha_coll",
        "Exact angular Euler-Maruyama on S^1",
        "Multi-time-origin steady-state orientational autocorrelation",
        "dr_eff_1e",
        "dr_eff_legacy",
        "sphere_8seed",
        "struct EwaldSystem",
        "exact_db_ewald",
        "exact_db_fourier",
        "ewald_checks",
        "periodic_ewald.json",
    ):
        require(snippet in fix_txt, f"Missing expected fix snippet in solve_fixed.cpp: {snippet}")
    return orig_sha[:16], sha256_bytes(fix_raw)[:16]


def verify_archive():
    arch = json.loads((DATA / "archive_audit.json").read_text(encoding="utf-8"))
    require(arch["n_shards"] == 4, "Expected 4 shards")
    require(arch["n_replicas"] == 512, "Expected 512 replicas")
    require(arch["nan_inf_count"] == 0, "Expected zero NaN/Inf")
    require(arch["unique_param_points"] == 512, "Expected 512 unique param points")
    require(arch["parity_max_abs_diff"] == 0.0, "Expected bit-exact parity")
    reps = arch["replicas"]
    require(len(reps) == 512, "Expected 512 replica rows")
    for r in reps:
        for k in ("ac_001", "ac_50", "ac_end", "sk_early", "sk_mid", "sk_late", "sk_over_N", "p_late"):
            require(math.isfinite(r[k]), f"Non-finite {k} in archive replica {r['seed']}")
        require(abs(r["sk_over_N"] - r["sk_late"] / r["N"]) < 1e-4, "sk_over_N mismatch")
    bare_ac = math.exp(-0.02 * 0.01)
    require(abs(arch["ac_001_expected_bare"] - bare_ac) < 1e-7, "Bare ac_001 mismatch")
    min_ac0 = min(r["ac_001"] for r in reps)
    mean_ac0 = statistics.mean(r["ac_001"] for r in reps)
    require(abs(min_ac0 - arch["ac_001_stats"]["min"]) < 1e-6, "min ac_001 mismatch")
    require(abs(mean_ac0 - arch["ac_001_stats"]["mean"]) < 1e-6, "mean ac_001 mismatch")
    s9_p1 = statistics.mean(r["sk_late"] for r in reps if abs(r["screen"] - 9.0) < 0.01 and r["stresslet"] == 1.0)
    s9_m05 = statistics.mean(r["sk_late"] for r in reps if abs(r["screen"] - 9.0) < 0.01 and r["stresslet"] == -0.5)
    s9_0 = statistics.mean(r["sk_late"] for r in reps if abs(r["screen"] - 9.0) < 0.01 and r["stresslet"] == 0.0)
    s03_p1 = statistics.mean(r["sk_late"] for r in reps if abs(r["screen"] - 0.333333) < 0.01 and r["stresslet"] == 1.0)
    require(abs(s9_p1 - arch["by_screen_stresslet_sk_late"]["scr=9.000_s=+1.0"]["mean"]) < 1e-4, "scr=9 s=+1 mismatch")
    sph_p_ratio_80 = statistics.mean(
        r["p_late"] / math.sqrt(math.pi / (4.0 * r["N"]))
        for r in reps if r["aspect"] == 1 and r["stresslet"] == 0.0 and r["N"] == 80
    )
    sph_p_ratio_160 = statistics.mean(
        r["p_late"] / math.sqrt(math.pi / (4.0 * r["N"]))
        for r in reps if r["aspect"] == 1 and r["stresslet"] == 0.0 and r["N"] == 160
    )
    jam_033 = statistics.mean(
        r["sk_late"] for r in reps
        if r["aspect"] == 4 and abs(r["phi"] - 0.47) < 0.01 and r["stresslet"] == 0.0 and abs(r["screen"] - 0.333333) < 0.01
    )
    jam_9 = statistics.mean(
        r["sk_late"] for r in reps
        if r["aspect"] == 4 and abs(r["phi"] - 0.47) < 0.01 and r["stresslet"] == 0.0 and abs(r["screen"] - 9.0) < 0.01
    )
    require(jam_033 < 0.2 and jam_9 < 0.2, "Expected asp=4 phi=0.47 s=0 jamming S < 0.2")
    fss_9 = arch["by_screen_N_fss"]["scr=9.000"]["ratio_160_over_80"]
    return {
        "n_replicas": 512,
        "unique_param_points": 512,
        "ac_001_min": min_ac0,
        "ac_001_mean": mean_ac0,
        "ac_001_bare": bare_ac,
        "scr033_s1_sk": s03_p1,
        "scr9_s0_sk": s9_0,
        "scr9_sm05_sk": s9_m05,
        "scr9_sp1_sk": s9_p1,
        "scr9_fss_ratio": fss_9,
        "sph_neutral_p_ratio_80": sph_p_ratio_80,
        "sph_neutral_p_ratio_160": sph_p_ratio_160,
        "jam_asp4_phi47_scr033": jam_033,
        "jam_asp4_phi47_scr9": jam_9,
        "max_sk_over_N": max(r["sk_over_N"] for r in reps),
    }


def verify_pde():
    p = json.loads((DATA / "pde_checks.json").read_text(encoding="utf-8"))
    require(p["db_table_max_rel_err_B"] < 1e-10, "DBTable B accuracy failure")
    require(p["db_table_max_rel_err_Bp"] < 1e-9, "DBTable Bp accuracy failure")
    checks = p["db_stresslet_checks"]
    require(len(checks) == 5, "Expected 5 lambda checks")
    max_div = 0.0
    max_err_fd = 0.0
    for c in checks:
        max_div = max(max_div, abs(c["div_db"]))
        max_err_fd = max(max_err_fd, c["err_om_fd"], c["err_E_fd"])
        analytic_orig = -0.8 - 3.0 / c["lam"]
        require(abs(c["orig_div_norm_R3"] - analytic_orig) < 1e-6, f"orig_div_norm mismatch at lam={c['lam']}")
    require(max_div < 1e-15, f"DB divergence too large: {max_div}")
    require(max_err_fd < 1e-7, f"DB FD gradient mismatch: {max_err_fd}")
    require(p["hele_shaw_rel_err"] < 1e-14, "Hele-Shaw limit error")
    require(p["hele_shaw_omega_over_E"] < 1e-14, "Hele-Shaw vorticity non-zero")
    require(p["stokes_2d_rel_err"] < 1e-5, "2D Stokes limit error")
    require(p["stokes_2d_omega_rel_err"] < 1e-5, "2D Stokes vorticity error")
    require(abs(p["pd_2d_div_fd"]) < 1e-9 and abs(p["pd_2d_curl_fd"]) < 1e-9, "2D PD div/curl error")
    dc = p["det_dt_conv"]
    for got, exp in (
        (dc["ratio_02_01"], (0.02 - 0.0005) / (0.01 - 0.0005)),
        (dc["ratio_01_005"], (0.01 - 0.0005) / (0.005 - 0.0005)),
        (dc["ratio_005_0025"], (0.005 - 0.0005) / (0.0025 - 0.0005)),
    ):
        require(abs(got - exp) / exp < 0.01, f"O(dt) ratio {got} vs {exp}")
    return {
        "db_B_err": p["db_table_max_rel_err_B"],
        "db_Bp_err": p["db_table_max_rel_err_Bp"],
        "max_div_db": max_div,
        "max_err_fd": max_err_fd,
        "hs_rel_err": p["hele_shaw_rel_err"],
        "hs_om_over_E": p["hele_shaw_omega_over_E"],
        "stokes_2d_err": p["stokes_2d_rel_err"],
        "stokes_2d_om_err": p["stokes_2d_omega_rel_err"],
        "orig_div_norm_lam033": checks[0]["orig_div_norm_R3"],
        "orig_div_norm_lam9": checks[3]["orig_div_norm_R3"],
        "dt_ratios": [dc["ratio_02_01"], dc["ratio_01_005"], dc["ratio_005_0025"]],
    }


def verify_ewald_checks():
    e = json.loads((DATA / "ewald_checks.json").read_text(encoding="utf-8"))
    rows = e["ewald_checks"]
    require(len(rows) == 5, "Expected 5 Ewald lambda checks")
    max_div = max(abs(c["div"]) for c in rows)
    max_per = max(c["per_err"] for c in rows)
    max_tb = max(c["table_err_B"] for c in rows)
    max_tbp = max(c["table_err_Bp"] for c in rows)
    max_eta_dv = max(c["eta_dv"] for c in rows)
    max_eta_dE = max(c["eta_dE"] for c in rows)
    max_om_fd = max(c["err_om_fd"] for c in rows)
    max_E_fd = max(c["err_E_fd"] for c in rows)
    require(max_div < 1e-15, f"Ewald divergence too large: {max_div}")
    require(max_per < 1e-12, f"Ewald periodicity error too large: {max_per}")
    require(max_tb < 1e-6 and max_tbp < 1e-6, "EwaldTable accuracy failure")
    require(max_eta_dv < 1e-8 and max_eta_dE < 1e-5, "Ewald eta-invariance failure")
    require(max_om_fd < 1e-6 and max_E_fd < 1e-6, "Ewald FD gradient mismatch")
    require(abs(e["pd_div"]) < 1e-15 and abs(e["pd_curl"]) < 1e-10, "Ewald PD div/curl error")
    fsc = e["free_space_conv_lam9"]
    require(len(fsc) == 3 and fsc[0]["rel_err"] > fsc[1]["rel_err"] > fsc[2]["rel_err"], "Free-space conv failed")
    require(fsc[2]["rel_err"] < 1e-3, f"L=80 free-space error too large: {fsc[2]['rel_err']}")
    dc = e["ewald_det_dt_conv"]
    for got, exp in (
        (dc["ratio_02_01"], (0.02 - 0.0005) / (0.01 - 0.0005)),
        (dc["ratio_01_005"], (0.01 - 0.0005) / (0.005 - 0.0005)),
        (dc["ratio_005_0025"], (0.005 - 0.0005) / (0.0025 - 0.0005)),
    ):
        require(abs(got - exp) / exp < 0.01, f"Ewald O(dt) ratio {got} vs {exp}")
    # Quantitative check for Limitation 2: 1/R stresslet cutoff error dominates 1/R^2 PD error at large lam
    pd_abs = e["cutoff_vs_ewald_pd_abs_R45"]
    st9_abs = rows[3]["cutoff_vs_ewald_stresslet_abs_R45"]
    st100_abs = rows[4]["cutoff_vs_ewald_stresslet_abs_R45"]
    require(st9_abs > 15.0 * pd_abs and st100_abs > 20.0 * pd_abs, "Expected 1/R stresslet to dominate cutoff error")
    return {
        "n_modes": rows[0]["n_modes"],
        "table_err_B": max_tb,
        "table_err_Bp": max_tbp,
        "max_eta_dv": max_eta_dv,
        "max_eta_dE": max_eta_dE,
        "max_div": max_div,
        "max_per_err": max_per,
        "max_err_om_fd": max_om_fd,
        "max_err_E_fd": max_E_fd,
        "pd_div": e["pd_div"],
        "pd_curl": e["pd_curl"],
        "free_conv_L80": fsc[2]["rel_err"],
        "dt_ratios": [dc["ratio_02_01"], dc["ratio_01_005"], dc["ratio_005_0025"]],
        "cut_err_pd_R45": pd_abs,
        "cut_err_st9_R45": st9_abs,
        "cut_err_st100_R45": st100_abs,
        "st9_over_pd_cut_err": st9_abs / pd_abs,
        "st100_over_pd_cut_err": st100_abs / pd_abs,
    }


def load_rows(fname, expected_n):
    rows = json.loads((DATA / fname).read_text(encoding="utf-8"))
    require(len(rows) == expected_n, f"{fname}: expected {expected_n} rows, got {len(rows)}")
    for r in rows:
        for k in (
            "sk_late", "p_late", "Q_late", "fano_late", "dr_eff", "dr_eff_short",
            "dr_eff_r2", "dr_eff_legacy", "Deff_over_D0", "mean_overlap", "coll_rate",
        ):
            require(math.isfinite(r[k]), f"{fname}: non-finite {k}")
        require(r["n_ac_frames"] >= 900, f"{fname}: expected >=900 steady-state ACF frames, got {r['n_ac_frames']}")
        require(r["tau_e_crossed"] in (0, 1), f"{fname}: invalid tau_e_crossed")
        if r["tau_e_crossed"] == 1:
            require(r["dr_eff_1e"] is not None and math.isfinite(r["dr_eff_1e"]) and r["dr_eff_1e"] > 0.0,
                    f"{fname}: invalid dr_eff_1e when tau_e_crossed=1")
        else:
            require(r["dr_eff_1e"] is None, f"{fname}: expected null dr_eff_1e when tau_e_crossed=0")
    return rows


def gmean(rows, **flt):
    sub = [r for r in rows if all((abs(r[k] - v) < 1e-4 if isinstance(v, float) else r[k] == v) for k, v in flt.items())]
    require(len(sub) > 0, f"Empty filter: {flt}")
    out = {
        k: statistics.mean(r[k] for r in sub)
        for k in (
            "sk_late", "sk_over_N", "p_late", "Q_late", "fano_late", "lo_frac", "hi_frac",
            "dr_eff", "dr_eff_short", "dr_eff_r2", "dr_eff_legacy", "Deff_over_D0", "mean_overlap", "coll_rate",
        )
    }
    d1e = [r["dr_eff_1e"] for r in sub if r["dr_eff_1e"] is not None]
    out["dr_eff_1e"] = statistics.mean(d1e) if len(d1e) == len(sub) else None
    return out, sub


def verify_suite1():
    rows = load_rows("suite1_ablation.json", 216)
    o1_p1, _ = gmean(rows, label="orig_asp1", aspect=1.0, stresslet=1.0)
    dt1_p1, _ = gmean(rows, label="drop_torq_asp1", aspect=1.0, stresslet=1.0)
    o2_m05, _ = gmean(rows, label="orig_asp2", aspect=2.0, stresslet=-0.5)
    fa2_m05, _ = gmean(rows, label="fix_abs_asp2", aspect=2.0, stresslet=-0.5)
    o2_p1, _ = gmean(rows, label="orig_asp2", aspect=2.0, stresslet=1.0)
    db2_p1, _ = gmean(rows, label="exact_db_asp2", aspect=2.0, stresslet=1.0)
    db1_0, _ = gmean(rows, label="exact_db_asp1", aspect=1.0, stresslet=0.0)
    db1_p1, _ = gmean(rows, label="exact_db_asp1", aspect=1.0, stresslet=1.0)
    db1_m1, _ = gmean(rows, label="exact_db_asp1", aspect=1.0, stresslet=-1.0)
    pas1, _ = gmean(rows, label="passive_phi20", aspect=1.0)
    drop_s_asp1 = o1_p1["sk_late"] / dt1_p1["sk_late"]
    drop_q_asp1 = o1_p1["Q_late"] / dt1_p1["Q_late"]
    drop_q_abs = o2_m05["Q_late"] / fa2_m05["Q_late"]
    drop_s_abs = o2_m05["sk_late"] / fa2_m05["sk_late"]
    drop_s_asp2 = o2_p1["sk_late"] / db2_p1["sk_late"]
    drop_q_asp2 = o2_p1["Q_late"] / db2_p1["Q_late"]
    dr_boost_p1 = db1_p1["dr_eff"] / db1_0["dr_eff"]
    dr_boost_m1 = db1_m1["dr_eff"] / db1_0["dr_eff"]
    deff_drop_p1 = db1_0["Deff_over_D0"] / db1_p1["Deff_over_D0"]
    require(drop_s_asp1 > 5.0 and drop_q_asp1 > 5.0, "asp1 spurious torque reversal failed")
    require(drop_q_abs > 5.0 and drop_s_abs > 3.0, "fix_abs reversal failed")
    require(drop_s_asp2 > 10.0 and drop_q_asp2 > 7.0, "asp2 exact_DB reversal failed")
    require(abs(db1_0["dr_eff"] - 0.02) < 0.002, f"Neutral sphere dr_eff mismatch: {db1_0['dr_eff']}")
    require(abs(pas1["dr_eff"] - 0.02) < 0.002, f"Passive sphere dr_eff mismatch: {pas1['dr_eff']}")
    require(db1_p1["dr_eff_1e"] is not None and db1_m1["dr_eff_1e"] is not None, "Expected 1/e crossing for asp=1 |st|=1")
    require(dr_boost_p1 > 10.0 and dr_boost_m1 > 12.0 and deff_drop_p1 > 4.0, "DB rotational suppression failed")
    require(0.24 < db1_p1["dr_eff"] < 0.34, f"Unexpected Suite 1 pusher sphere dr_eff: {db1_p1['dr_eff']}")
    require(pas1["sk_late"] < 1.0 and abs(pas1["Q_late"] - math.sqrt(math.pi / (4.0 * 80))) < 0.03, "passive_phi20 check failed")
    _, sub_o2 = gmean(rows, label="orig_asp2", aspect=2.0, stresslet=1.0)
    m, lo, hi = boot_ci([r["sk_late"] for r in sub_o2])
    return {
        "n_runs": 216,
        "o1_p1_S": o1_p1["sk_late"], "o1_p1_Q": o1_p1["Q_late"],
        "dt1_p1_S": dt1_p1["sk_late"], "dt1_p1_Q": dt1_p1["Q_late"],
        "drop_s_asp1": drop_s_asp1, "drop_q_asp1": drop_q_asp1,
        "o2_m05_S": o2_m05["sk_late"], "o2_m05_Q": o2_m05["Q_late"],
        "fa2_m05_S": fa2_m05["sk_late"], "fa2_m05_Q": fa2_m05["Q_late"],
        "drop_s_abs": drop_s_abs, "drop_q_abs": drop_q_abs,
        "o2_p1_S": m, "o2_p1_ci": [lo, hi], "o2_p1_Q": o2_p1["Q_late"],
        "db2_p1_S": db2_p1["sk_late"], "db2_p1_Q": db2_p1["Q_late"],
        "drop_s_asp2": drop_s_asp2, "drop_q_asp2": drop_q_asp2,
        "db1_0_Dr": db1_0["dr_eff"], "db1_p1_Dr": db1_p1["dr_eff"], "db1_m1_Dr": db1_m1["dr_eff"],
        "db1_p1_Dr_1e": db1_p1["dr_eff_1e"], "db1_m1_Dr_1e": db1_m1["dr_eff_1e"],
        "dr_boost_p1": dr_boost_p1, "dr_boost_m1": dr_boost_m1,
        "db1_0_Deff": db1_0["Deff_over_D0"], "db1_p1_Deff": db1_p1["Deff_over_D0"],
        "deff_drop_p1": deff_drop_p1,
        "pas1_S": pas1["sk_late"], "pas1_Q": pas1["Q_late"],
    }


def verify_suite2():
    """Verify legacy L/2-cutoff Suite 2 datasets (retained for audit comparison; weak-conf S claims withdrawn in rev2)."""
    rows = load_rows("suite2_confinement.json", 216)
    rows8 = load_rows("suite2_sphere_8seed.json", 40)
    lams = [1.0 / 3.0, 1.0, 3.0, 9.0, 100.0]
    q_m05 = [gmean(rows, suite="confinement", aspect=2.0, label="exact_db", screen=lm, stresslet=-0.5)[0]["Q_late"] for lm in lams]
    for i in range(4):
        require(q_m05[i] > q_m05[i + 1], f"Non-monotonic puller Q across lam: {q_m05}")
    require(q_m05[0] / q_m05[-1] > 4.0, "Expected >4x puller Q drop from Hele-Shaw to 2D Stokes")
    de_m05 = [gmean(rows, suite="confinement", aspect=2.0, label="exact_db", screen=lm, stresslet=-0.5)[0]["Deff_over_D0"] for lm in lams]
    q_p05_hs = gmean(rows, suite="confinement", aspect=2.0, label="exact_db", screen=1.0 / 3.0, stresslet=0.5)[0]["Q_late"]
    q_m1_hs = gmean(rows, suite="confinement", aspect=2.0, label="exact_db", screen=1.0 / 3.0, stresslet=-1.0)[0]["Q_late"]
    q_p1_hs = gmean(rows, suite="confinement", aspect=2.0, label="exact_db", screen=1.0 / 3.0, stresslet=1.0)[0]["Q_late"]
    q_m1_2d = gmean(rows, suite="confinement", aspect=2.0, label="exact_db", screen=100.0, stresslet=-1.0)[0]["Q_late"]
    q_p1_2d = gmean(rows, suite="confinement", aspect=2.0, label="exact_db", screen=100.0, stresslet=1.0)[0]["Q_late"]
    require(q_m05[0] / q_p05_hs > 1.8 and q_m1_hs / q_p1_hs > 2.0, "Expected strong Hele-Shaw puller/pusher Q asymmetry")
    require(abs(q_m1_2d - q_p1_2d) < 0.03, "Expected puller/pusher Q symmetry at lam=100")

    # Spheres (asp=1, st=+1): Dr_eff remains strictly monotonic (no lam=1 peak).
    # Cutoff-based S(k_min) minimum at lam=1 and weak-confinement S > dry assertions were WITHDRAWN in rev2
    # because they were artifacts of truncating the 1/R stresslet at L/2 (see verify_periodic_ewald()).
    dr_a1_p1 = [gmean(rows, suite="confinement", aspect=1.0, label="exact_db", screen=lm, stresslet=1.0)[0]["dr_eff"] for lm in lams]
    dr1e_a1_p1 = [gmean(rows, suite="confinement", aspect=1.0, label="exact_db", screen=lm, stresslet=1.0)[0]["dr_eff_1e"] for lm in lams]
    dr8 = [gmean(rows8, suite="sphere_8seed", aspect=1.0, label="exact_db", screen=lm, stresslet=1.0)[0]["dr_eff"] for lm in lams]
    dr8_1e = [gmean(rows8, suite="sphere_8seed", aspect=1.0, label="exact_db", screen=lm, stresslet=1.0)[0]["dr_eff_1e"] for lm in lams]
    for i in range(4):
        require(dr8[i] < dr8[i + 1], f"8-seed dr_eff not strictly monotonic: {dr8}")
        require(dr8_1e[i] < dr8_1e[i + 1], f"8-seed dr_eff_1e not strictly monotonic: {dr8_1e}")
        require(dr_a1_p1[i] < dr_a1_p1[i + 1], f"Suite 2 4-seed dr_eff not monotonic: {dr_a1_p1}")
    require(dr8[1] < dr8[-1] and dr_a1_p1[1] < dr_a1_p1[-1], "Dr_eff must not peak at lam=1.0")

    # dt convergence checks using corrected multi-origin estimator
    dt1_m05, _ = gmean(rows, suite="dt_conv", screen=1.0 / 3.0, stresslet=-0.5, label="dt_0.01")
    dt2_m05, _ = gmean(rows, suite="dt_conv", screen=1.0 / 3.0, stresslet=-0.5, label="dt_0.005")
    dt1_9m, _ = gmean(rows, suite="dt_conv", screen=9.0, stresslet=-0.5, label="dt_0.01")
    dt2_9m, _ = gmean(rows, suite="dt_conv", screen=9.0, stresslet=-0.5, label="dt_0.005")
    dt1_9p, _ = gmean(rows, suite="dt_conv", screen=9.0, stresslet=0.5, label="dt_0.01")
    dt2_9p, _ = gmean(rows, suite="dt_conv", screen=9.0, stresslet=0.5, label="dt_0.005")
    require(abs(dt1_m05["Q_late"] - dt2_m05["Q_late"]) < 0.02, "dt_conv Hele-Shaw Q mismatch")
    require(abs(dt1_9m["dr_eff"] - dt2_9m["dr_eff"]) < 0.01, "dt_conv lam=9 st=-0.5 dr_eff mismatch")
    require(abs(dt1_9p["dr_eff"] - dt2_9p["dr_eff"]) < 0.01, "dt_conv lam=9 st=+0.5 dr_eff mismatch")
    require(abs(dt1_9m["dr_eff_1e"] - dt2_9m["dr_eff_1e"]) < 0.01, "dt_conv lam=9 st=-0.5 dr_eff_1e mismatch")
    require(abs(dt1_9p["dr_eff_1e"] - dt2_9p["dr_eff_1e"]) < 0.01, "dt_conv lam=9 st=+0.5 dr_eff_1e mismatch")
    return {
        "n_runs": 216,
        "n_runs_8seed": 40,
        "q_m05_lams": q_m05,
        "q_m05_ratio": q_m05[0] / q_m05[-1],
        "de_m05_ratio": de_m05[0] / de_m05[-1],
        "hs_asym_05": q_m05[0] / q_p05_hs,
        "hs_asym_10": q_m1_hs / q_p1_hs,
        "dr_a1_p1_lams": dr_a1_p1,
        "dr1e_a1_p1_lams": dr1e_a1_p1,
        "dr8_lams": dr8,
        "dr8_1e_lams": dr8_1e,
        "dt_hs_Q": [dt1_m05["Q_late"], dt2_m05["Q_late"]],
        "dt_9_m05_Dr": [dt1_9m["dr_eff"], dt2_9m["dr_eff"]],
        "dt_9_p05_Dr": [dt1_9p["dr_eff"], dt2_9p["dr_eff"]],
        "dt_9_m05_Dr_1e": [dt1_9m["dr_eff_1e"], dt2_9m["dr_eff_1e"]],
        "dt_9_p05_Dr_1e": [dt1_9p["dr_eff_1e"], dt2_9p["dr_eff_1e"]],
    }


def verify_suite3():
    """Verify legacy Suite 3 dry-ABP baseline and cutoff-kernel HI reference (lam=9 factors superseded by Ewald)."""
    rows = load_rows("suite3_mips.json", 76)
    pas, _ = gmean(rows, label="passive_N160")
    d80, _ = gmean(rows, label="dry_abp_N80")
    d120, _ = gmean(rows, label="dry_abp_N120")
    d160, _ = gmean(rows, label="dry_abp_N160")
    d256, _ = gmean(rows, label="dry_abp_N256")
    hi_n, _ = gmean(rows, label="hi_neutral_pd_N120")
    hi_pu033, _ = gmean(rows, label="hi_pusher_lam033_N120")
    hi_pu9, _ = gmean(rows, label="hi_pusher_lam9_N120")
    hi_pl033, _ = gmean(rows, label="hi_puller_lam033_N120")
    hi_pl9, _ = gmean(rows, label="hi_puller_lam9_N120")
    cd033, _ = gmean(rows, label="coll_dip_lam033_a03_N120")
    cd9, _ = gmean(rows, label="coll_dip_lam9_a03_N120")
    cd9_r0, _ = gmean(rows, label="coll_dip_lam9_rot0_N120")
    require(pas["sk_late"] < 0.2 and pas["fano_late"] < 0.4, "passive_N160 check failed")
    require(d256["sk_late"] > d160["sk_late"] > d120["sk_late"] > d80["sk_late"], "dry ABP FSS failed")
    require(d256["sk_late"] / pas["sk_late"] > 50.0, "Expected >50x dry ABP over passive")
    for name, g in (
        ("hi_neutral_pd", hi_n),
        ("hi_pusher_lam033", hi_pu033),
        ("hi_pusher_lam9", hi_pu9),
        ("hi_puller_lam033", hi_pl033),
        ("hi_puller_lam9", hi_pl9),
    ):
        require(g["sk_late"] < d120["sk_late"], f"{name} did not suppress S below dry ABP")
    for name, g in (
        ("passive_N160", pas),
        ("dry_abp_N120", d120),
        ("hi_neutral_pd", hi_n),
        ("coll_dip_lam9_rot0", cd9_r0),
    ):
        require(abs(g["dr_eff"] - 0.01) < 0.0015, f"{name} dr_eff != 0.01: {g['dr_eff']}")
    require(hi_pl9["dr_eff"] / d120["dr_eff"] > 50.0, "Expected >50x Dr_eff boost for hi_puller_lam9_N120")
    require(hi_pu9["dr_eff"] / d120["dr_eff"] > 50.0, "Expected >50x Dr_eff boost for hi_pusher_lam9_N120")
    require(cd9["sk_late"] > d120["sk_late"] and cd9["Deff_over_D0"] < d120["Deff_over_D0"], "Expected coll_dip diagnostic inflow enhancement")
    require(cd9["dr_eff"] / cd9_r0["dr_eff"] > 6.0 and cd9["sk_late"] < cd9_r0["sk_late"], "Expected rot HI to raise Dr_eff and lower S in coll_dip")
    return {
        "n_runs": 76,
        "passive_S": pas["sk_late"],
        "dry_S_fss": [d80["sk_late"], d120["sk_late"], d160["sk_late"], d256["sk_late"]],
        "dry256_over_pas": d256["sk_late"] / pas["sk_late"],
        "dry120_Dr": d120["dr_eff"],
        "hi_neutral_S_cut": hi_n["sk_late"],
        "hi_pu033_S_cut": hi_pu033["sk_late"],
        "hi_pu9_S_cut": hi_pu9["sk_late"],
        "hi_pl033_S_cut": hi_pl033["sk_late"],
        "hi_pl9_S_cut": hi_pl9["sk_late"],
        "hi_pu033_Dr_cut": hi_pu033["dr_eff"],
        "hi_pu9_Dr_cut": hi_pu9["dr_eff"],
        "hi_pu9_Dr_1e_cut": hi_pu9["dr_eff_1e"],
        "hi_pl033_Dr_cut": hi_pl033["dr_eff"],
        "hi_pl9_Dr_cut": hi_pl9["dr_eff"],
        "hi_pl9_Dr_1e_cut": hi_pl9["dr_eff_1e"],
        "cd033_S_cut": cd033["sk_late"],
        "cd9_S_cut": cd9["sk_late"],
        "cd9_rot0_S_cut": cd9_r0["sk_late"],
        "cd9_Dr_cut": cd9["dr_eff"],
        "cd9_rot0_Dr_cut": cd9_r0["dr_eff"],
    }


def verify_periodic_ewald(d120_s, d120_dr):
    rows = load_rows("periodic_ewald.json", 246)
    lams = [1.0 / 3.0, 1.0, 3.0, 9.0, 100.0]

    # Point 1 (rev2): ALL weakly confined periodic Ewald sphere runs (lam=9, 100, all 4 stresslets + neutral PD)
    # sit strictly BELOW dry ABP at phi=0.47!
    dry_e, _ = gmean(rows, suite="ewald_s2_dry", label="dry_abp_asp1")
    s_l9 = [
        gmean(rows, suite="ewald_s2_sph", label=lbl, screen=9.0)[0]["sk_late"]
        for lbl in ("ewald_sph_m1", "ewald_sph_m05", "ewald_sph_p05", "ewald_sph_p1")
    ]
    s_l100 = [
        gmean(rows, suite="ewald_s2_sph", label=lbl, screen=100.0)[0]["sk_late"]
        for lbl in ("ewald_sph_m1", "ewald_sph_m05", "ewald_sph_p05", "ewald_sph_p1")
    ]
    s_pd0, _ = gmean(rows, suite="ewald_s2_sph", label="ewald_sph_0", screen=9.0)
    require(all(x < dry_e["sk_late"] for x in s_l9), f"Expected periodic lam=9 sphere S < dry ({dry_e['sk_late']}): {s_l9}")
    require(all(x < dry_e["sk_late"] for x in s_l100), f"Expected periodic lam=100 sphere S < dry ({dry_e['sk_late']}): {s_l100}")
    require(s_pd0["sk_late"] < dry_e["sk_late"], f"Expected periodic neutral PD S < dry: {s_pd0['sk_late']}")
    require(abs(s_pd0["dr_eff"] - 0.02) < 0.002, f"Periodic neutral PD dr_eff mismatch: {s_pd0['dr_eff']}")
    require(abs(dry_e["dr_eff"] - 0.02) < 0.002, f"Ewald suite dry dr_eff mismatch: {dry_e['dr_eff']}")

    # Point 2 (rev2): NO lam=1 S(k_min) minimum and NO rise toward weak confinement for spheres (st=+1, phi=0.47)!
    s_p1 = [gmean(rows, suite="ewald_s2_sph", label="ewald_sph_p1", screen=lm)[0]["sk_late"] for lm in lams]
    dr_p1 = [gmean(rows, suite="ewald_s2_sph", label="ewald_sph_p1", screen=lm)[0]["dr_eff"] for lm in lams]
    dr1e_p1 = [gmean(rows, suite="ewald_s2_sph", label="ewald_sph_p1", screen=lm)[0]["dr_eff_1e"] for lm in lams]
    s_m1 = [gmean(rows, suite="ewald_s2_sph", label="ewald_sph_m1", screen=lm)[0]["sk_late"] for lm in lams]
    dr_m1 = [gmean(rows, suite="ewald_s2_sph", label="ewald_sph_m1", screen=lm)[0]["dr_eff"] for lm in lams]
    require(s_p1[3] < s_p1[1] and max(s_p1[3], s_p1[4]) < s_p1[1] + 0.05, f"Unexpected rise at weak confinement: {s_p1}")
    require(all(s_p1[k] < s_p1[0] for k in range(1, 5)), f"Expected lam>=1 below Hele-Shaw lam=1/3: {s_p1}")
    for i in range(4):
        require(dr_p1[i] < dr_p1[i + 1], f"Periodic Ewald dr_eff not strictly monotonic: {dr_p1}")
        require(dr1e_p1[i] < dr1e_p1[i + 1], f"Periodic Ewald dr_eff_1e not strictly monotonic: {dr1e_p1}")

    # Suite 2 periodic dt_conv (asp=1, lam=9, st=+1)
    ed1, _ = gmean(rows, suite="ewald_dt_conv", label="ewald_dt_0.01")
    ed2, _ = gmean(rows, suite="ewald_dt_conv", label="ewald_dt_0.005")
    require(abs(ed1["dr_eff"] - ed2["dr_eff"]) < 0.02, f"Periodic dt_conv dr_eff mismatch: {ed1['dr_eff']} vs {ed2['dr_eff']}")
    require(abs(ed1["dr_eff_1e"] - ed2["dr_eff_1e"]) < 0.02, f"Periodic dt_conv dr_eff_1e mismatch")

    # Suite 2 elongated (asp=2) survival check under periodic Ewald
    eq_m05 = [gmean(rows, suite="ewald_s2_asp2", label="ewald_asp2_m05", screen=lm)[0]["Q_late"] for lm in lams]
    ede_m05 = [gmean(rows, suite="ewald_s2_asp2", label="ewald_asp2_m05", screen=lm)[0]["Deff_over_D0"] for lm in lams]
    eq_p05_hs = gmean(rows, suite="ewald_s2_asp2", label="ewald_asp2_p05", screen=1.0 / 3.0)[0]["Q_late"]
    eq_p05_2d = gmean(rows, suite="ewald_s2_asp2", label="ewald_asp2_p05", screen=100.0)[0]["Q_late"]
    eq_m1_hs = gmean(rows, suite="ewald_s2_asp2", label="ewald_asp2_m1", screen=1.0 / 3.0)[0]["Q_late"]
    eq_p1_hs = gmean(rows, suite="ewald_s2_asp2", label="ewald_asp2_p1", screen=1.0 / 3.0)[0]["Q_late"]
    eq_m1_2d = gmean(rows, suite="ewald_s2_asp2", label="ewald_asp2_m1", screen=100.0)[0]["Q_late"]
    eq_p1_2d = gmean(rows, suite="ewald_s2_asp2", label="ewald_asp2_p1", screen=100.0)[0]["Q_late"]
    require(eq_m05[0] / eq_m05[-1] > 3.0 and ede_m05[0] / ede_m05[-1] > 8.0, "Periodic asp=2 puller decay failed")
    require(eq_m05[0] / eq_p05_hs > 2.0 and eq_m1_hs / eq_p1_hs > 2.5, "Periodic Hele-Shaw puller/pusher asym failed")
    require(eq_m05[-1] / eq_p05_2d < 1.6 and eq_m1_2d / eq_p1_2d < 1.5, "Periodic lam=100 asym reduction failed")

    # Point 3 (rev2): Suite 3 periodic Ewald (N=120, phi=0.55, k=100, Pe=100)
    en, _ = gmean(rows, suite="ewald_s3", label="ewald_hi_neutral_pd_N120")
    epu033, _ = gmean(rows, suite="ewald_s3", label="ewald_hi_pusher_lam033_N120")
    epu9, _ = gmean(rows, suite="ewald_s3", label="ewald_hi_pusher_lam9_N120")
    epu100, _ = gmean(rows, suite="ewald_s3", label="ewald_hi_pusher_lam100_N120")
    epl033, _ = gmean(rows, suite="ewald_s3", label="ewald_hi_puller_lam033_N120")
    epl9, _ = gmean(rows, suite="ewald_s3", label="ewald_hi_puller_lam9_N120")
    epl100, _ = gmean(rows, suite="ewald_s3", label="ewald_hi_puller_lam100_N120")
    ecd033, _ = gmean(rows, suite="ewald_s3", label="ewald_coll_lam033_a03_N120")
    ecd9, _ = gmean(rows, suite="ewald_s3", label="ewald_coll_lam9_a03_N120")
    ecd9r, _ = gmean(rows, suite="ewald_s3", label="ewald_coll_lam9_rot0_N120")
    require(d120_s / epu9["sk_late"] > 8.0 and d120_s / epl9["sk_late"] > 8.0, "Expected >8x periodic lam=9 suppression")
    require(d120_s / epu100["sk_late"] > 9.0 and d120_s / epl100["sk_late"] > 9.0, "Expected >9x periodic lam=100 suppression")
    require(epu9["dr_eff"] / d120_dr > 50.0 and epl9["dr_eff"] / d120_dr > 50.0, "Expected >50x periodic Dr_eff boost")
    require(abs(en["dr_eff"] - 0.01) < 0.0015 and abs(ecd9r["dr_eff"] - 0.01) < 0.0015, "Periodic Suite 3 bare Dr != 0.01")
    require(ecd9["sk_late"] > d120_s and ecd9["sk_late"] < ecd9r["sk_late"], "Periodic coll_dip diagnostic check failed")
    require(ecd9["dr_eff"] / ecd9r["dr_eff"] > 6.0, "Periodic coll_dip rot HI boost failed")

    # Pure Gaussian Fourier sensitivity check (sigma=0.5, zero real-space clamping)
    fs2_9, _ = gmean(rows, suite="fourier_check", label="fourier_s2_sph_p1_lam9")
    fs2_100, _ = gmean(rows, suite="fourier_check", label="fourier_s2_sph_p1_lam100")
    fs3_pu9, _ = gmean(rows, suite="fourier_check", label="fourier_s3_pusher_lam9")
    fs3_pl9, _ = gmean(rows, suite="fourier_check", label="fourier_s3_puller_lam9")
    require(fs2_9["sk_late"] < 0.7 and fs2_100["sk_late"] < 0.7, "Fourier sensitivity s2 check failed")
    require(fs3_pu9["sk_late"] < 0.45 and fs3_pl9["sk_late"] < 0.45, "Fourier sensitivity s3 check failed")

    # Suite 1 quick periodic check (N=80, phi=0.20, lam=9, asp=1)
    s1_0, _ = gmean(rows, suite="ewald_s1", label="ewald_s1_sph_0")
    s1_p1, _ = gmean(rows, suite="ewald_s1", label="ewald_s1_sph_p1")
    s1_m1, _ = gmean(rows, suite="ewald_s1", label="ewald_s1_sph_m1")
    require(s1_p1["dr_eff"] / s1_0["dr_eff"] > 10.0 and s1_m1["dr_eff"] / s1_0["dr_eff"] > 12.0, "Periodic s1 Dr boost failed")

    return {
        "n_runs": 246,
        "s2_dry_S": dry_e["sk_late"],
        "s2_pd0_S": s_pd0["sk_late"],
        "s2_lam9_S_range": [min(s_l9), max(s_l9)],
        "s2_lam100_S_range": [min(s_l100), max(s_l100)],
        "s2_p1_S_lams": s_p1,
        "s2_p1_dr_lams": dr_p1,
        "s2_p1_dr1e_lams": dr1e_p1,
        "s2_m1_S_lams": s_m1,
        "s2_m1_dr_lams": dr_m1,
        "s2_dt_conv_dr": [ed1["dr_eff"], ed2["dr_eff"]],
        "s2_dt_conv_dr1e": [ed1["dr_eff_1e"], ed2["dr_eff_1e"]],
        "s2_asp2_m05_Q_lams": eq_m05,
        "s2_asp2_m05_Q_ratio": eq_m05[0] / eq_m05[-1],
        "s2_asp2_m05_Deff_ratio": ede_m05[0] / ede_m05[-1],
        "s2_asp2_hs_asym_05": eq_m05[0] / eq_p05_hs,
        "s2_asp2_hs_asym_10": eq_m1_hs / eq_p1_hs,
        "s2_asp2_lam100_ratio_05": eq_m05[-1] / eq_p05_2d,
        "s2_asp2_lam100_ratio_10": eq_m1_2d / eq_p1_2d,
        "s3_neutral_S": en["sk_late"],
        "s3_pu033_S": epu033["sk_late"],
        "s3_pu9_S": epu9["sk_late"],
        "s3_pu100_S": epu100["sk_late"],
        "s3_pl033_S": epl033["sk_late"],
        "s3_pl9_S": epl9["sk_late"],
        "s3_pl100_S": epl100["sk_late"],
        "s3_pu9_supp": d120_s / epu9["sk_late"],
        "s3_pl9_supp": d120_s / epl9["sk_late"],
        "s3_pu100_supp": d120_s / epu100["sk_late"],
        "s3_pl100_supp": d120_s / epl100["sk_late"],
        "s3_pu033_dr": epu033["dr_eff"],
        "s3_pu9_dr": epu9["dr_eff"],
        "s3_pu9_dr1e": epu9["dr_eff_1e"],
        "s3_pu9_dr_ratio": epu9["dr_eff"] / d120_dr,
        "s3_pu100_dr": epu100["dr_eff"],
        "s3_pl033_dr": epl033["dr_eff"],
        "s3_pl9_dr": epl9["dr_eff"],
        "s3_pl9_dr1e": epl9["dr_eff_1e"],
        "s3_pl9_dr_ratio": epl9["dr_eff"] / d120_dr,
        "s3_pl100_dr": epl100["dr_eff"],
        "s3_coll033_S": ecd033["sk_late"],
        "s3_coll9_S": ecd9["sk_late"],
        "s3_coll9_rot0_S": ecd9r["sk_late"],
        "s3_coll9_dr": ecd9["dr_eff"],
        "s3_coll9_dr1e": ecd9["dr_eff_1e"],
        "s3_coll9_rot0_dr": ecd9r["dr_eff"],
        "s3_coll9_dr_ratio": ecd9["dr_eff"] / ecd9r["dr_eff"],
        "fourier_s2_p1_9_S": fs2_9["sk_late"],
        "fourier_s2_p1_100_S": fs2_100["sk_late"],
        "fourier_s3_pu9_S": fs3_pu9["sk_late"],
        "fourier_s3_pl9_S": fs3_pl9["sk_late"],
        "s1_0_S": s1_0["sk_late"], "s1_p1_S": s1_p1["sk_late"], "s1_m1_S": s1_m1["sk_late"],
        "s1_0_dr": s1_0["dr_eff"], "s1_p1_dr": s1_p1["dr_eff"], "s1_m1_dr": s1_m1["dr_eff"],
        "s1_p1_dr1e": s1_p1["dr_eff_1e"], "s1_m1_dr1e": s1_m1["dr_eff_1e"],
    }


def main():
    n_files = verify_manifest()
    orig_h, fix_h = verify_sources()
    arch = verify_archive()
    pde = verify_pde()
    ewc = verify_ewald_checks()
    s1 = verify_suite1()
    s2 = verify_suite2()
    s3 = verify_suite3()
    ew = verify_periodic_ewald(s3["dry_S_fss"][1], s3["dry120_Dr"])

    computed = {
        "manifest_files": n_files,
        "solve_cpp_sha256_16": orig_h,
        "solve_fixed_cpp_sha256_16": fix_h,
        "archive": arch,
        "pde": pde,
        "ewald_checks": ewc,
        "suite1": s1,
        "suite2": s2,
        "suite3": s3,
        "periodic_ewald": ew,
    }
    saved = json.loads((ROOT / "summary.json").read_text(encoding="utf-8"))
    require(
        json.dumps(saved, sort_keys=True) == json.dumps(computed, sort_keys=True),
        "Recomputed summary.json mismatch",
    )

    print("PC-553 INDEPENDENT VERIFIER (rev2): PASS")
    print(f"Manifest files verified: {n_files}/10 | solve.cpp={orig_h} | solve_fixed.cpp={fix_h}")
    print(
        f"Archive audit: {arch['n_replicas']} replicas, {arch['unique_param_points']} unique parameter points, "
        f"ac(0.01) min={arch['ac_001_min']:.6f} mean={arch['ac_001_mean']:.6f} (bare={arch['ac_001_bare']:.6f})"
    )
    print(
        f"Archive scr=9 S(k_min): s=+1.0 {arch['scr9_sp1_sk']:.4f}, s=-0.5 {arch['scr9_sm05_sk']:.4f}, "
        f"s=0.0 {arch['scr9_s0_sk']:.4f} | scr=0.33 s=+1.0 {arch['scr033_s1_sk']:.4f} | "
        f"S(160)/S(80)={arch['scr9_fss_ratio']:.4f}"
    )
    print(
        f"Archive bugs: neutral sphere p/sqrt(pi/4N) N=80 {arch['sph_neutral_p_ratio_80']:.3f}x "
        f"N=160 {arch['sph_neutral_p_ratio_160']:.3f}x | asp=4 phi=0.47 s=0 jam S={arch['jam_asp4_phi47_scr033']:.4f} (scr=0.33), "
        f"{arch['jam_asp4_phi47_scr9']:.4f} (scr=9)"
    )
    print(
        f"PDE checks (free-space DB): DBTable B={pde['db_B_err']:.2e} Bp={pde['db_Bp_err']:.2e} | "
        f"max|div_DB|={pde['max_div_db']:.2e} | max_FD_err={pde['max_err_fd']:.2e} | "
        f"Hele-Shaw err={pde['hs_rel_err']:.2e} omega/E={pde['hs_om_over_E']:.2e}"
    )
    print(
        f"Ewald checks (periodic DB, {ewc['n_modes']} modes): table B={ewc['table_err_B']:.2e} Bp={ewc['table_err_Bp']:.2e} | "
        f"eta dv={ewc['max_eta_dv']:.2e} dE={ewc['max_eta_dE']:.2e} | max|div|={ewc['max_div']:.2e} per_err={ewc['max_per_err']:.2e} | "
        f"PD curl={ewc['pd_curl']:.2e} | det O(dt)={[round(x,4) for x in ewc['dt_ratios']]}"
    )
    print(
        f"Cutoff error at R=4.5 (L=11.56): 1/R^2 PD={ewc['cut_err_pd_R45']:.5f} vs "
        f"1/R stresslet lam=9 {ewc['cut_err_st9_R45']:.4f} ({ewc['st9_over_pd_cut_err']:.1f}x PD), "
        f"lam=100 {ewc['cut_err_st100_R45']:.4f} ({ewc['st100_over_pd_cut_err']:.1f}x PD)"
    )
    print(
        f"Suite 1 ablation ({s1['n_runs']} runs, legacy cutoff): asp=1 st=+1 S {s1['o1_p1_S']:.2f}->{s1['dt1_p1_S']:.2f} ({s1['drop_s_asp1']:.2f}x), "
        f"Q {s1['o1_p1_Q']:.3f}->{s1['dt1_p1_Q']:.3f} ({s1['drop_q_asp1']:.2f}x) | "
        f"asp=2 st=-0.5 Q {s1['o2_m05_Q']:.3f}->{s1['fa2_m05_Q']:.3f} ({s1['drop_q_abs']:.2f}x) | "
        f"asp=2 st=+1 S {s1['o2_p1_S']:.2f}->{s1['db2_p1_S']:.2f} ({s1['drop_s_asp2']:.2f}x)"
    )
    print(
        f"Suite 1 asp=1 DB Dr_mo(1/e): cutoff p=0 {s1['db1_0_Dr']:.4f}, st=+1 {s1['db1_p1_Dr']:.4f} ({s1['dr_boost_p1']:.2f}x), "
        f"st=-1 {s1['db1_m1_Dr']:.4f} ({s1['dr_boost_m1']:.2f}x) | "
        f"Ewald p=0 {ew['s1_0_dr']:.4f} (S={ew['s1_0_S']:.2f}), st=+1 {ew['s1_p1_dr']:.4f} (S={ew['s1_p1_S']:.2f}), "
        f"st=-1 {ew['s1_m1_dr']:.4f} (S={ew['s1_m1_S']:.2f})"
    )
    print(
        f"Suite 2 periodic Ewald ({ew['n_runs']} total Ewald+Fourier runs): asp=1 phi=0.47 ALL < dry={ew['s2_dry_S']:.2f} "
        f"(pd0={ew['s2_pd0_S']:.2f}, lam=9 {ew['s2_lam9_S_range'][0]:.2f}-{ew['s2_lam9_S_range'][1]:.2f}, "
        f"lam=100 {ew['s2_lam100_S_range'][0]:.2f}-{ew['s2_lam100_S_range'][1]:.2f}; Fourier sig=0.5: {ew['fourier_s2_p1_9_S']:.2f}/{ew['fourier_s2_p1_100_S']:.2f})"
    )
    print(
        f"Suite 2 sphere st=+1 Ewald (no lam=1 S min, monotonic Dr): S={[round(x,3) for x in ew['s2_p1_S_lams']]} | "
        f"dr_mo={[round(x,3) for x in ew['s2_p1_dr_lams']]} | dr_1e={[round(x,3) for x in ew['s2_p1_dr1e_lams']]} | "
        f"dt_conv dr_mo={ew['s2_dt_conv_dr'][0]:.4f} vs {ew['s2_dt_conv_dr'][1]:.4f}"
    )
    print(
        f"Suite 2 asp=2 periodic Ewald: st=-0.5 Q={[round(x,3) for x in ew['s2_asp2_m05_Q_lams']]} "
        f"({ew['s2_asp2_m05_Q_ratio']:.2f}x drop, Deff {ew['s2_asp2_m05_Deff_ratio']:.2f}x) | "
        f"HS Q asym={ew['s2_asp2_hs_asym_05']:.2f}x (|s|=0.5), {ew['s2_asp2_hs_asym_10']:.2f}x (|s|=1.0) | "
        f"lam=100={ew['s2_asp2_lam100_ratio_05']:.2f}x, {ew['s2_asp2_lam100_ratio_10']:.2f}x"
    )
    print(
        f"Suite 3 MIPS ({s3['n_runs']} runs): passive S={s3['passive_S']:.3f} | dry FSS N=80..256 "
        f"S={[round(x,2) for x in s3['dry_S_fss']]} ({s3['dry256_over_pas']:.1f}x passive)"
    )
    print(
        f"Suite 3 periodic Ewald (N=120, phi=0.55): dry={s3['dry_S_fss'][1]:.2f} vs neutral_pd={ew['s3_neutral_S']:.2f}, "
        f"pusher(0.33/9/100)={ew['s3_pu033_S']:.2f}/{ew['s3_pu9_S']:.2f}/{ew['s3_pu100_S']:.2f} ({ew['s3_pu9_supp']:.2f}x at lam=9), "
        f"puller(0.33/9/100)={ew['s3_pl033_S']:.2f}/{ew['s3_pl9_S']:.2f}/{ew['s3_pl100_S']:.2f} ({ew['s3_pl9_supp']:.2f}x at lam=9) | "
        f"Fourier sig=0.5 lam=9: pu={ew['fourier_s3_pu9_S']:.2f}, pl={ew['fourier_s3_pl9_S']:.2f} | "
        f"legacy cutoff-dependent lam=9: pu={s3['hi_pu9_S_cut']:.2f}, pl={s3['hi_pl9_S_cut']:.2f}"
    )
    print(
        f"Suite 3 periodic Ewald lam=9 Dr_mo(1/e): pu={ew['s3_pu9_dr']:.4f}({ew['s3_pu9_dr1e']:.4f}, {ew['s3_pu9_dr_ratio']:.1f}x), "
        f"pl={ew['s3_pl9_dr']:.4f}({ew['s3_pl9_dr1e']:.4f}, {ew['s3_pl9_dr_ratio']:.1f}x) | "
        f"coll_dip Ewald lam=9 S={ew['s3_coll9_S']:.2f} (rot0={ew['s3_coll9_rot0_S']:.2f}, Dr {ew['s3_coll9_rot0_dr']:.4f}->{ew['s3_coll9_dr']:.4f}, {ew['s3_coll9_dr_ratio']:.2f}x), "
        f"lam=0.33 S={ew['s3_coll033_S']:.2f}"
    )
    print("STATUS: PASS")


if __name__ == "__main__":
    main()
