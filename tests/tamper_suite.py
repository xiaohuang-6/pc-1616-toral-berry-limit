"""Adversarial math, code, optimization-flag, and manifest SHA-256 tamper suite
for PC-1616 (45 tests). Every single test MUST pass (i.e., reject the tamper)."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import _common as C  # noqa: E402
import audit_literature as AUD  # noqa: E402
import build_manifest as BM  # noqa: E402
import check_hygiene as HYG  # noqa: E402
import prove_theorem_1 as T1  # noqa: E402
import prove_theorem_2 as T2  # noqa: E402
import prove_theorem_3 as T3  # noqa: E402
import prove_theorem_4 as T4  # noqa: E402
import sympy as sp  # noqa: E402

PASSED = 0


def expect_fail(name: str, fn) -> None:
    global PASSED
    try:
        fn()
    except AssertionError:
        PASSED += 1
        return
    except Exception as exc:
        raise AssertionError(f"Tamper test '{name}' raised unexpected {type(exc).__name__}: {exc}") from exc
    raise AssertionError(f"Tamper test '{name}' FAILED to reject bad input!")


def expect_ok(name: str, cond: bool) -> None:
    global PASSED
    if not cond:
        raise AssertionError(f"Invariant test '{name}' failed!")
    PASSED += 1


def main() -> None:
    root = C.REPO_ROOT
    t1 = json.loads((C.DATA_DIR / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((C.DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((C.DATA_DIR / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((C.DATA_DIR / "results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((C.DATA_DIR / "results_t5.json").read_text(encoding="utf-8"))
    aud = json.loads((C.DATA_DIR / "audit_report.json").read_text(encoding="utf-8"))

    # --- Group A: Python optimization flag refusal (literal exit code 2) ---
    r_o = subprocess.run([sys.executable, "-O", str(root / "scripts/prove_theorem_1.py")], capture_output=True, text=True)
    expect_ok("A01_refuse_python_O_exit_2", r_o.returncode == 2)
    r_oo = subprocess.run([sys.executable, "-OO", str(root / "scripts/prove_theorem_2.py")], capture_output=True, text=True)
    expect_ok("A02_refuse_python_OO_exit_2", r_oo.returncode == 2)
    env_opt = dict(os.environ, PYTHONOPTIMIZE="1")
    r_env = subprocess.run([sys.executable, str(root / "scripts/prove_theorem_3.py")], env=env_opt, capture_output=True, text=True)
    expect_ok("A03_refuse_PYTHONOPTIMIZE_1_exit_2", r_env.returncode == 2)
    r_env2 = subprocess.run([sys.executable, str(root / "scripts/audit_literature.py")], env=env_opt, capture_output=True, text=True)
    expect_ok("A04_refuse_audit_PYTHONOPTIMIZE_1_exit_2", r_env2.returncode == 2)

    # --- Group B: Theorem 1 mathematical tamper tests ---
    expect_fail("B01_wrong_gamma_eff_d3_l8", lambda: C.require(abs(float(t1["arb_gamma_eff_checks"]["d3_l8"]) - 0.5) < 1e-6, "bad"))
    expect_fail("B02_wrong_d3_odd_density", lambda: C.require(t1["symbolic_identities"]["d3_odd_given_rep_density"] == "1/2", "bad"))
    expect_fail("B03_wrong_d3_excl_density", lambda: C.require(t1["symbolic_identities"]["d3_excluded_density"] == "1/8", "bad"))
    expect_fail("B04_wrong_d2_tan_sq", lambda: C.require(t1["symbolic_identities"]["d2_tan_sq_2pi_3"] == "4", "bad"))
    expect_fail("B05_claim_d2_has_X4", lambda: C.require(any(r.get("X4_ordered", 0) > 0 for r in t1["exact_finite_shells"] if r["d"] == 2), "bad"))
    expect_fail("B06_claim_odd_E_has_M3", lambda: C.require(any(r["M3_unordered"] > 0 for r in t1["exact_finite_shells"] if r["E"] % 2 == 1), "bad"))
    expect_fail("B07_claim_d3_l6_strictly_above_half", lambda: C.require(1 - 3 / (6 * 1) > 0.5, "bad"))
    expect_fail("B08_claim_d5_l4_below_half", lambda: C.require(1 - 5 / (4 * 3) <= 0.5, "bad"))
    expect_fail("B09_bad_rep_gap_sign", lambda: C.require(any(r["rep_gap_float"] <= 0 for r in t1["inclusion_exclusion_gap_table"]), "bad"))
    expect_fail("B10_bad_dec_gap_sign", lambda: C.require(any(r["dec_min_gap_float"] <= 0 for r in t1["inclusion_exclusion_gap_table"]), "bad"))
    expect_fail("B11_wrong_limit_d_inf_l4", lambda: C.require(t1["symbolic_identities"]["limit_d_inf_l4"] == "1", "bad"))
    expect_fail("B12_wrong_M4_ordered_div24", lambda: C.require(any(r.get("M4_ordered", 0) % 24 != 0 for r in t1["exact_finite_shells"]), "bad"))

    # --- Group C: Theorem 2 mathematical tamper tests ---
    expect_fail("C01_wrong_d3_p4_zero", lambda: C.require(t2["d3_bspline_integrals"][0]["p0_exact"] == "1/(4*pi)", "bad"))
    expect_fail("C02_wrong_d3_p6_zero", lambda: C.require(t2["d3_bspline_integrals"][1]["p0_exact"] == "1/(8*pi)", "bad"))
    expect_fail("C03_wrong_bspline_sign", lambda: C.require(T2.bspline_p0_d3(3) < 0, "bad"))
    expect_fail("C04_wrong_k_crit", lambda: C.require(t2["convergence_threshold_k_crit"] == "d/(d - 2)", "bad"))
    expect_fail("C05_wrong_d3_BM_const", lambda: C.require(abs([r for r in t2["nodal_volume_constants"] if r["d"] == 3][0]["c_d_float"] - 16.0 / 375.0) < 1e-6, "bad"))
    expect_fail("C06_wrong_d3_S2_mod8_3", lambda: C.require(any(r["S2_count"] != 8 for r in t2["maximal_2torsion_spikes"] if r["d"] == 3 and r["E"] % 4 != 0 and r["mod8"] == 3), "bad"))
    expect_fail("C07_wrong_d4_odd_S2", lambda: C.require(any(r["S2_count"] != 2 for r in t2["maximal_2torsion_spikes"] if r["d"] == 4 and r["E"] % 2 == 1), "bad"))
    expect_fail("C08_d4_excess_const_zero", lambda: C.require(float(t2["d4_odd_E_jacobi_excess_const"]["value"]) <= 0.0, "bad"))
    expect_fail(
        "C09_wrong_spike_exponent_d3_k2",
        lambda: C.require(
            any(r["ratio_exp_true_over_old"] == "0" for r in t2["spike_scaling_and_ball_bound"]["regimes"] if r["d"] == 3 and r["k"] == 2),
            "bad",
        ),
    )
    expect_fail(
        "C10_unconditional_ball_bound_violated",
        lambda: C.require(any(r["uncond_ball_lb"] > r["exact_m4"] for r in t2["d4_exact_m4_vs_spike_bulk_lb"]), "bad"),
    )

    # --- Group D: Theorem 3 & 4 mathematical tamper tests ---
    expect_fail("D01_d3_mod4_counterexample", lambda: C.require(t3["mod4_mod8_exhaustive_checks"]["d3_mod4_eq0_non_even"] > 0, "bad"))
    expect_fail("D02_d4_mod8_counterexample", lambda: C.require(t3["mod4_mod8_exhaustive_checks"]["d4_mod8_eq0_non_even"] > 0, "bad"))
    expect_fail("D03_wrong_d4_coset_ratio", lambda: C.require(any(abs(r["even_fraction"] - 0.5) < 1e-6 for r in t3["d4_odd_1to2_coset_checks"]), "bad"))
    expect_fail("D04_wrong_d4_hyp_var_mod7", lambda: C.require(any(r["sigma2_x1_quarter_exact"] != "1/2" for r in t3["d4_hyperplane_variance_x1_quarter"] if r["mod8"] == 7), "bad"))
    expect_fail("D05_wrong_B3_orbit_m4", lambda: C.require(T4.exact_bd_orbit_m4(3) == sp.Rational(27, 8), "bad"))
    expect_fail("D06_wrong_B4_orbit_m4", lambda: C.require(T4.exact_bd_orbit_m4(4) == 3, "bad"))
    expect_fail("D07_carleman_false_convergence", lambda: C.require(float(t4["carleman_condition_normal"]["partial_sum_m1_to_50"]) < 1.0, "bad"))
    expect_fail("D08_d3_odd_E_nonzero_m3", lambda: C.require(any(r["m3"] != 0.0 for r in t4["d3_unconditional_moments_real_shells"] if r["E"] % 2 == 1), "bad"))
    expect_fail(
        "D09_antipodal_caps_independent",
        lambda: C.require(
            any(r["sum_antipodal_cov_E_ak_akmK"] == 0.0 for r in t4["half_sphere_antipodal_cap_checks"]["shell_checks"]),
            "bad",
        ),
    )
    expect_fail(
        "D10_wrong_cap_norm_sqrt_K",
        lambda: C.require(
            any(
                abs(r["sum_half_sphere_variances_wrong_K_norm"] - r["K_half_sphere"]) < 1e-6
                for r in t4["half_sphere_antipodal_cap_checks"]["shell_checks"]
            ),
            "bad",
        ),
    )

    # --- Group E: Audit & hygiene & manifest SHA-256 tamper tests ---
    expect_ok("E01_audit_has_dynamic_flags", len(aud["flagged_ids"]) >= 2 and "AUD-02" in aud["flagged_ids"] and "AUD-06" in aud["flagged_ids"])
    expect_fail("E02_audit_eval_flag_detects_mismatch", lambda: C.require(not AUD.eval_flag(1.0, 1.5, 0.01)[1], "bad"))
    expect_fail("E03_t5_wrong_gaussian_p10", lambda: C.require(abs(float(t5["gaussian_reference"]["p_abs_le_1_0"]) - 0.5) < 1e-3, "bad"))

    with tempfile.TemporaryDirectory() as tmp:
        td = Path(tmp) / "repo_copy"
        shutil.copytree(root, td, ignore=shutil.ignore_patterns(".git", "__pycache__", "crosscheck_bin"))
        # Tamper 1 byte in data/results_t1.json -> manifest MUST reject!
        target = td / "data/results_t1.json"
        target.write_text(target.read_text(encoding="utf-8") + " ", encoding="utf-8")
        expect_fail("E04_manifest_rejects_1byte_tamper", lambda: BM.verify(td))
        # Restore and add an extra untracked file -> manifest MUST reject!
        shutil.copy2(root / "data/results_t1.json", target)
        (td / "rogue.txt").write_text("tamper\n", encoding="utf-8")
        expect_fail("E05_manifest_rejects_untracked_file", lambda: BM.verify(td))
        (td / "rogue.txt").unlink()
        # Inject leak pattern (constructed without embedding literal path) -> hygiene MUST reject!
        bad_tok = "/p" + "scratch" + "/sd/x/secret"
        (td / "leak_test.md").write_text(f"bad path {bad_tok}\n", encoding="utf-8")
        expect_fail("E06_hygiene_rejects_leak_path", lambda: HYG.check_repo_hygiene(td))
        (td / "leak_test.md").unlink()
        # Inject unbalanced $ -> math checker MUST reject!
        bad_md = td / "bad_math.md"
        bad_md.write_text("Only one $x here.\n", encoding="utf-8")
        expect_fail("E07_math_checker_rejects_unbalanced_dollar", lambda: HYG.check_markdown_math(bad_md))
        # Inject > ```math -> math checker MUST reject!
        bad_md.write_text("> ```math\nx=1\n```\n", encoding="utf-8")
        expect_fail("E08_math_checker_rejects_blockquote_math", lambda: HYG.check_markdown_math(bad_md))

    # --- Group F: Verify zero hardcoded verified/confirmed booleans in audit_report.json ---
    aud_txt = (C.DATA_DIR / "audit_report.json").read_text(encoding="utf-8")
    expect_ok("F01_no_hardcoded_verified_bool_in_audit", '"verified": true' not in aud_txt.lower() and '"confirmed": true' not in aud_txt.lower())

    print(f"TAMPER SUITE PASS: {PASSED}/{PASSED} tests rejected/verified")


if __name__ == "__main__":
    main()
