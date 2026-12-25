#!/usr/bin/env python3
"""Pure Python 3 stdlib independent verifier for PC-553."""
import gzip
import hashlib
import json
import math
import pathlib
import random
import statistics
import sys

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
    require(len(files) == 7, f"Expected 7 data files in manifest, got {len(files)}")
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
    # Recompute key archive stats
    bare_ac = math.exp(-0.02 * 0.01)
    require(abs(arch["ac_001_expected_bare"] - bare_ac) < 1e-7, "Bare ac_001 mismatch")
    min_ac0 = min(r["ac_001"] for r in reps)
    mean_ac0 = statistics.mean(r["ac_001"] for r in reps)
    require(abs(min_ac0 - arch["ac_001_stats"]["min"]) < 1e-6, "min ac_001 mismatch")
    require(abs(mean_ac0 - arch["ac_001_stats"]["mean"]) < 1e-6, "mean ac_001 mismatch")
    # Verify exact screening x stresslet means
    s9_p1 = statistics.mean(r["sk_late"] for r in reps if abs(r["screen"] - 9.0) < 0.01 and r["stresslet"] == 1.0)
    s9_m05 = statistics.mean(r["sk_late"] for r in reps if abs(r["screen"] - 9.0) < 0.01 and r["stresslet"] == -0.5)
    s9_0 = statistics.mean(r["sk_late"] for r in reps if abs(r["screen"] - 9.0) < 0.01 and r["stresslet"] == 0.0)
    s03_p1 = statistics.mean(r["sk_late"] for r in reps if abs(r["screen"] - 0.333333) < 0.01 and r["stresslet"] == 1.0)
    require(abs(s9_p1 - arch["by_screen_stresslet_sk_late"]["scr=9.000_s=+1.0"]["mean"]) < 1e-4, "scr=9 s=+1 mismatch")
    # Sphere neutral excess polarization and asp=4 jamming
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


def load_rows(fname, expected_n):
    rows = json.loads((DATA / fname).read_text(encoding="utf-8"))
    require(len(rows) == expected_n, f"{fname}: expected {expected_n} rows, got {len(rows)}")
    for r in rows:
        for k in ("sk_late", "p_late", "Q_late", "fano_late", "dr_eff", "Deff_over_D0", "mean_overlap", "coll_rate"):
            require(math.isfinite(r[k]), f"{fname}: non-finite {k}")
    return rows


def gmean(rows, **flt):
    sub = [r for r in rows if all((abs(r[k] - v) < 1e-4 if isinstance(v, float) else r[k] == v) for k, v in flt.items())]
    require(len(sub) > 0, f"Empty filter: {flt}")
    return {
        k: statistics.mean(r[k] for r in sub)
        for k in ("sk_late", "sk_over_N", "p_late", "Q_late", "fano_late", "lo_frac", "hi_frac", "dr_eff", "Deff_over_D0", "mean_overlap", "coll_rate")
    }, sub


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
    require(dr_boost_p1 > 4.0 and dr_boost_m1 > 4.0 and deff_drop_p1 > 3.0, "DB rotational suppression failed")
    require(pas1["sk_late"] < 1.0 and abs(pas1["Q_late"] - math.sqrt(math.pi / (4.0 * 80))) < 0.03, "passive_phi20 check failed")
    # Deterministic bootstrap check for orig_asp2 st=+1.0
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
        "dr_boost_p1": dr_boost_p1, "dr_boost_m1": dr_boost_m1,
        "db1_0_Deff": db1_0["Deff_over_D0"], "db1_p1_Deff": db1_p1["Deff_over_D0"],
        "deff_drop_p1": deff_drop_p1,
        "pas1_S": pas1["sk_late"], "pas1_Q": pas1["Q_late"],
    }


def verify_suite2():
    rows = load_rows("suite2_confinement.json", 216)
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
    dr_a1_p1 = [gmean(rows, suite="confinement", aspect=1.0, label="exact_db", screen=lm, stresslet=1.0)[0]["dr_eff"] for lm in lams]
    s_a1_p1 = [gmean(rows, suite="confinement", aspect=1.0, label="exact_db", screen=lm, stresslet=1.0)[0]["sk_late"] for lm in lams]
    require(dr_a1_p1[1] == max(dr_a1_p1) and dr_a1_p1[1] / 0.02 > 8.0, "Expected Dr_eff resonance peak at lam=1.0")
    require(s_a1_p1[1] == min(s_a1_p1), "Expected S(k_min) dip at lam=1.0")
    # dt convergence checks
    dt1_m05, _ = gmean(rows, suite="dt_conv", screen=1.0 / 3.0, stresslet=-0.5, label="dt_0.01")
    dt2_m05, _ = gmean(rows, suite="dt_conv", screen=1.0 / 3.0, stresslet=-0.5, label="dt_0.005")
    dt1_9, _ = gmean(rows, suite="dt_conv", screen=9.0, stresslet=-0.5, label="dt_0.01")
    dt2_9, _ = gmean(rows, suite="dt_conv", screen=9.0, stresslet=-0.5, label="dt_0.005")
    require(abs(dt1_m05["Q_late"] - dt2_m05["Q_late"]) < 0.02, "dt_conv Hele-Shaw Q mismatch")
    require(abs(dt1_9["dr_eff"] - dt2_9["dr_eff"]) < 0.01, "dt_conv lam=9 Dr_eff mismatch")
    return {
        "n_runs": 216,
        "q_m05_lams": q_m05,
        "q_m05_ratio": q_m05[0] / q_m05[-1],
        "de_m05_ratio": de_m05[0] / de_m05[-1],
        "hs_asym_05": q_m05[0] / q_p05_hs,
        "hs_asym_10": q_m1_hs / q_p1_hs,
        "dr_peak_lam1": dr_a1_p1[1],
        "s_min_lam1": s_a1_p1[1],
        "dt_hs_Q": [dt1_m05["Q_late"], dt2_m05["Q_late"]],
        "dt_9_Dr": [dt1_9["dr_eff"], dt2_9["dr_eff"]],
    }


def verify_suite3():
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
    require(cd9["sk_late"] > d120["sk_late"] and cd9["Deff_over_D0"] < d120["Deff_over_D0"], "Expected coll_dip diagnostic inflow enhancement")
    require(cd9["dr_eff"] / cd9_r0["dr_eff"] > 5.0 and cd9["sk_late"] < cd9_r0["sk_late"], "Expected rot HI to raise Dr_eff and lower S in coll_dip")
    require(cd9["sk_late"] / cd033["sk_late"] > 2.0, "Expected Hele-Shaw damping of coll_dip")
    return {
        "n_runs": 76,
        "passive_S": pas["sk_late"],
        "dry_S_fss": [d80["sk_late"], d120["sk_late"], d160["sk_late"], d256["sk_late"]],
        "dry256_over_pas": d256["sk_late"] / pas["sk_late"],
        "hi_neutral_S": hi_n["sk_late"],
        "hi_pu033_S": hi_pu033["sk_late"],
        "hi_pu9_S": hi_pu9["sk_late"],
        "hi_pl033_S": hi_pl033["sk_late"],
        "hi_pl9_S": hi_pl9["sk_late"],
        "cd033_S": cd033["sk_late"],
        "cd9_S": cd9["sk_late"],
        "cd9_rot0_S": cd9_r0["sk_late"],
        "cd9_dr_ratio": cd9["dr_eff"] / cd9_r0["dr_eff"],
    }


def main():
    n_files = verify_manifest()
    orig_h, fix_h = verify_sources()
    arch = verify_archive()
    pde = verify_pde()
    s1 = verify_suite1()
    s2 = verify_suite2()
    s3 = verify_suite3()

    saved = json.loads((ROOT / "summary.json").read_text(encoding="utf-8"))
    computed = {
        "manifest_files": n_files,
        "solve_cpp_sha256_16": orig_h,
        "solve_fixed_cpp_sha256_16": fix_h,
        "archive": arch,
        "pde": pde,
        "suite1": s1,
        "suite2": s2,
        "suite3": s3,
    }
    require(
        json.dumps(saved, sort_keys=True) == json.dumps(computed, sort_keys=True),
        "Recomputed summary.json mismatch",
    )

    print("PC-553 INDEPENDENT VERIFIER: PASS")
    print(f"Manifest files verified: {n_files}/7 | solve.cpp={orig_h} | solve_fixed.cpp={fix_h}")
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
        f"PDE checks: DBTable B={pde['db_B_err']:.2e} Bp={pde['db_Bp_err']:.2e} | "
        f"max|div_DB|={pde['max_div_db']:.2e} | max_FD_err={pde['max_err_fd']:.2e} | "
        f"Hele-Shaw err={pde['hs_rel_err']:.2e} omega/E={pde['hs_om_over_E']:.2e}"
    )
    print(
        f"Orig div/(v/R) at R=3: lam=0.33 {pde['orig_div_norm_lam033']:.4f}, lam=9 {pde['orig_div_norm_lam9']:.4f} | "
        f"2D Stokes err={pde['stokes_2d_err']:.2e} | det O(dt) ratios={[round(x,4) for x in pde['dt_ratios']]}"
    )
    print(
        f"Suite 1 ablation ({s1['n_runs']} runs): asp=1 st=+1 S {s1['o1_p1_S']:.2f}->{s1['dt1_p1_S']:.2f} ({s1['drop_s_asp1']:.2f}x), "
        f"Q {s1['o1_p1_Q']:.3f}->{s1['dt1_p1_Q']:.3f} ({s1['drop_q_asp1']:.2f}x)"
    )
    print(
        f"Suite 1 fix_abs/DB: asp=2 st=-0.5 Q {s1['o2_m05_Q']:.3f}->{s1['fa2_m05_Q']:.3f} ({s1['drop_q_abs']:.2f}x) | "
        f"asp=2 st=+1 S {s1['o2_p1_S']:.2f}->{s1['db2_p1_S']:.2f} ({s1['drop_s_asp2']:.2f}x) | "
        f"DB asp=1 Dr boost st=+1 {s1['dr_boost_p1']:.2f}x, st=-1 {s1['dr_boost_m1']:.2f}x, Deff drop {s1['deff_drop_p1']:.2f}x"
    )
    print(
        f"Suite 2 confinement ({s2['n_runs']} runs): asp=2 st=-0.5 Q {[round(x,3) for x in s2['q_m05_lams']]} ({s2['q_m05_ratio']:.2f}x drop), "
        f"Deff drop {s2['de_m05_ratio']:.2f}x | Hele-Shaw puller/pusher Q asym={s2['hs_asym_05']:.2f}x (|s|=0.5), {s2['hs_asym_10']:.2f}x (|s|=1.0)"
    )
    print(
        f"Suite 2 resonance & dt: asp=1 st=+1 Dr_eff peak={s2['dr_peak_lam1']:.4f} & S_min={s2['s_min_lam1']:.3f} at lam=1.0 | "
        f"dt_conv Q={round(s2['dt_hs_Q'][0],3)} vs {round(s2['dt_hs_Q'][1],3)}, Dr={round(s2['dt_9_Dr'][0],4)} vs {round(s2['dt_9_Dr'][1],4)}"
    )
    print(
        f"Suite 3 MIPS ({s3['n_runs']} runs): passive S={s3['passive_S']:.3f} | dry FSS N=80..256 "
        f"S={[round(x,2) for x in s3['dry_S_fss']]} ({s3['dry256_over_pas']:.1f}x passive)"
    )
    print(
        f"Suite 3 HI suppression (N=120): dry={s3['dry_S_fss'][1]:.2f} vs neutral_pd={s3['hi_neutral_S']:.2f}, "
        f"pusher(0.33/9)={s3['hi_pu033_S']:.2f}/{s3['hi_pu9_S']:.2f}, puller(0.33/9)={s3['hi_pl033_S']:.2f}/{s3['hi_pl9_S']:.2f}"
    )
    print(
        f"Suite 3 coll_dip diagnostic: lam=9 S={s3['cd9_S']:.2f} (rot0={s3['cd9_rot0_S']:.2f}, Dr ratio={s3['cd9_dr_ratio']:.2f}x), "
        f"lam=0.33 S={s3['cd033_S']:.2f}"
    )
    print("STATUS: PASS")


if __name__ == "__main__":
    main()
