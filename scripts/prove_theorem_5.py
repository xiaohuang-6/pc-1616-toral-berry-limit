"""Theorem 5: Exact Berry random-wave local benchmarks on R^d (d=2..6), exact
covariance/gradient/Hessian identities, and quantitative integration of the
Slurm C++17 high-energy lattice-shell diagnostic dataset.

Note: if private Slurm probe output is supplied via env PC1616_PROBE_FILE, this
script parses and commits the exact summary JSON into data/results_t5.json
(keeping zero private paths or hostnames in the repo). Otherwise it validates
the already committed data/probe_results_summary.json snapshot dynamically.
"""
from __future__ import annotations

import math
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as C  # noqa: E402
import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

mp.mp.dps = 80


def berry_j_mp(d: int, r: mp.mpf) -> mp.mpf:
    if r == 0:
        return mp.mpf(1)
    nu = mp.mpf(d) / 2 - 1
    return mp.gamma(nu + 1) * (2 / r) ** nu * mp.besselj(nu, r)


def parse_probe_txt(path: Path) -> list[dict[str, float | int]]:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or not line.startswith("d="):
            continue
        row: dict[str, float | int] = {}
        for tok in line.split():
            k, v = tok.split("=", 1)
            if k in ("d", "E", "mod8", "N", "orbs"):
                row[k] = int(v)
            else:
                row[k] = float(v)
        rows.append(row)
    return rows


def main() -> None:
    r = sp.Symbol("r", positive=True)
    # 1. Exact closed-form Berry covariance kernels j_{d/2-1}(r) and Taylor expansions!
    #    Verify Helmholtz ODE: (d^2/dr^2 + ((d-1)/r) d/dr + 1) j(r) == 0 identically in SymPy!
    odd_closed = {
        3: sp.sin(r) / r,
        5: 3 * (sp.sin(r) - r * sp.cos(r)) / r**3,
        7: 15 * ((3 - r**2) * sp.sin(r) - 3 * r * sp.cos(r)) / r**5,
    }
    for d, expr in odd_closed.items():
        ode = sp.simplify(sp.diff(expr, r, 2) + sp.Rational(d - 1, 1) / r * sp.diff(expr, r) + expr)
        C.require(ode == 0, f"Helmholtz ODE failed for d={d}: {ode}")
        lim0 = sp.limit(expr, r, 0)
        C.require(lim0 == 1, f"j(0) != 1 for d={d}: {lim0}")

    # 2. Exact Taylor series coefficients for all d=2..6:
    #    j_{d/2-1}(r) = 1 - r^2/(2d) + r^4/(8d(d+2)) - r^6/(48d(d+2)(d+4)) + ...
    #    Hence E[d_i Psi d_j Psi] = (1/d)*delta_{ij} and normalized gradient g = sqrt(d)*grad(Psi) has Cov(g) = I_d!
    berry_table = []
    for d in [2, 3, 4, 5, 6]:
        c2 = sp.Rational(-1, 2 * d)
        c4 = sp.Rational(1, 8 * d * (d + 2))
        c6 = sp.Rational(-1, 48 * d * (d + 2) * (d + 4))
        # Verify against mpmath Bessel series at r = 0.01!
        rmp = mp.mpf("0.01")
        j_val = berry_j_mp(d, rmp)
        poly_val = 1 + mp.mpf(c2.p) / c2.q * rmp**2 + mp.mpf(c4.p) / c4.q * rmp**4 + mp.mpf(c6.p) / c6.q * rmp**6
        err_series = float(abs(j_val - poly_val))
        C.require(err_series < 1e-18, f"Series mismatch d={d}: {err_series}")
        # First positive zero r_1(d) = j_{d/2-1, 1}:
        nu = mp.mpf(d) / 2 - 1
        r1 = mp.besseljzero(nu, 1)
        j_at_2 = berry_j_mp(d, mp.mpf(2))
        berry_table.append({
            "d": d,
            "nu": str(sp.Rational(d, 2) - 1),
            "c2_exact": str(c2),
            "c4_exact": str(c4),
            "c6_exact": str(c6),
            "first_zero_r1": mp.nstr(r1, 24),
            "j_at_r_2": mp.nstr(j_at_2, 24),
            "grad_var_per_coord": str(sp.Rational(1, d)),
            "hess_diag_var": str(sp.Rational(3, d * (d + 2))),
            "hess_offdiag_var": str(sp.Rational(1, d * (d + 2))),
        })

    # 3. Exact isotropic Gaussian field reference moments & tail probabilities in 80-dps Arb!
    arb_sqrt2 = flint.arb(2).sqrt()
    def norm_p_abs_le(t: str) -> flint.arb:
        return (flint.arb(t) / arb_sqrt2).erf()

    p05_ref = norm_p_abs_le("0.5")
    p10_ref = norm_p_abs_le("1.0")
    p20_ref = norm_p_abs_le("2.0")
    p30_ref = norm_p_abs_le("3.0")
    # Exact E[min(Z^4, 81)] = E[Z^4 * 1_{|Z|<=3}] + 81 * P(|Z| > 3):
    # Integrate by parts: E[Z^4 1_{|Z|<=a}] = 3*erf(a/sqrt(2)) - sqrt(2/pi)*a*(a^2+3)*exp(-a^2/2).
    z = sp.Symbol("z", real=True)
    e_z4_trunc = sp.simplify(
        sp.integrate(z**4 * sp.exp(-z**2 / 2) / sp.sqrt(2 * sp.pi), (z, -3, 3))
        + 81 * (1 - sp.erf(3 / sp.sqrt(2)))
    )
    arb_pi = flint.arb.pi()
    cap81_arb = (
        3 * p30_ref
        - (flint.arb(2) / arb_pi).sqrt() * 3 * (9 + 3) * (flint.arb(-9) / 2).exp()
        + 81 * (1 - p30_ref)
    )
    C.require(abs(cap81_arb - flint.arb(float(e_z4_trunc.evalf(50)))) < flint.arb("1e-14"), "cap81 mismatch")
    # Exact Cov(Psi^2, |tilde_grad Psi|^2) == 0 (since Psi(0) and grad Psi(0) are independent for any stationary C^1 field!).
    # Verify symbolically that d/dr j(r) at r=0 is 0:
    for d in [3, 5, 7]:
        C.require(sp.limit(sp.diff(odd_closed[d], r), r, 0) == 0, f"j'(0) != 0 for d={d}")

    # Verify Gaussian even moments (2k-1)!! for k=1..4:
    even_moms = {}
    for k in [1, 2, 3, 4]:
        mv = sp.integrate(z ** (2 * k) * sp.exp(-z**2 / 2) / sp.sqrt(2 * sp.pi), (z, -sp.oo, sp.oo))
        df = math.prod(range(1, 2 * k, 2))
        C.require(mv == df, f"Moment mismatch k={k}")
        even_moms[f"m{2*k}"] = int(df)

    # 4. Ingest & validate Slurm C++17 shell-simulation diagnostics if available.
    probe_src = os.environ.get("PC1616_PROBE_FILE", "").strip()
    summary_path = C.DATA_DIR / "probe_results_summary.json"
    rows: list[dict[str, float | int]] = []
    if probe_src and Path(probe_src).exists():
        rows = parse_probe_txt(Path(probe_src))
        C.require(len(rows) > 0, f"Empty probe file: {probe_src}")
        C.write_json(summary_path, {"source": "slurm_cpp17_probe", "row_count": len(rows), "rows": rows})
    elif summary_path.exists():
        import json
        rows = json.loads(summary_path.read_text(encoding="utf-8"))["rows"]

    probe_checks = {}
    if rows:
        # Dynamically check exact theoretical predictions against every simulated row!
        cov_errs = []
        d3_dil_check = {}
        d4_dil_check = {}
        d_stats: dict[int, list[dict[str, float | int]]] = {}
        for row in rows:
            d = int(row["d"])
            d_stats.setdefault(d, []).append(row)
            j2_exact = float(berry_j_mp(d, mp.mpf(2)))
            C.require(abs(float(row["berry_r2"]) - j2_exact) < 1e-3, f"berry_r2 mismatch d={d}")
            if row["N"] >= 100:
                cov_errs.append(abs(float(row["cov_r2"]) - j2_exact))
            if d == 3 and row["E"] in (29, 116, 464, 1856):
                d3_dil_check[row["E"]] = row["N"]
            if d == 4 and row["E"] in (2, 8, 32, 128, 512):
                d4_dil_check[row["E"]] = row["N"]
            if row["exact_m4"] > 0 and d == 2:
                C.require(abs(row["exact_m4"] - (3.0 - 3.0 / row["N"])) < 1e-3, f"d=2 exact_m4 != 3-3/N at E={row['E']}: {row['exact_m4']}")
            if row["exact_m4"] > 0 and d >= 4:
                C.require(row["exact_m4"] > 3.0, f"d={d} exact_m4 <= 3 at E={row['E']}")
        if len(d3_dil_check) == 4:
            C.require(len(set(d3_dil_check.values())) == 1, f"d=3 dilation N not constant: {d3_dil_check}")
        if len(d4_dil_check) == 5:
            C.require(len(set(d4_dil_check.values())) == 1, f"d=4 dilation N not constant: {d4_dil_check}")
        # Summarize highest-E primitive shell per dimension!
        summary_by_d = {}
        for d, lst in sorted(d_stats.items()):
            # Filter out tiny dilation families for d=4
            prim = [x for x in lst if not (d == 4 and x["E"] in (2, 8, 32, 128, 512)) and not (d == 3 and x["E"] in (116, 464, 1856))]
            if prim:
                best_n = max(prim, key=lambda x: x["N"])
                summary_by_d[str(d)] = {
                    "count": len(prim),
                    "max_N_row": best_n,
                    "mean_ks": sum(float(x["ks"]) for x in prim) / len(prim),
                    "mean_rad_ks": sum(float(x["rad_ks"]) for x in prim if float(x["rad_ks"]) >= 0) / max(1, sum(1 for x in prim if float(x["rad_ks"]) >= 0)),
                    "mean_p05": sum(float(x["p05"]) for x in prim) / len(prim),
                    "mean_p10": sum(float(x["p10"]) for x in prim) / len(prim),
                    "mean_exc_p05_keep_gt_05": (
                        sum(float(x["exc_p05"]) for x in prim if float(x["keep"]) > 0.5)
                        / max(1, sum(1 for x in prim if float(x["keep"]) > 0.5))
                    ),
                    "mean_exc_p10_keep_gt_05": (
                        sum(float(x["exc_p10"]) for x in prim if float(x["keep"]) > 0.5)
                        / max(1, sum(1 for x in prim if float(x["keep"]) > 0.5))
                    ),
                }
        probe_checks = {
            "total_rows": len(rows),
            "d3_dilation_N_const": d3_dil_check,
            "d4_dilation_N_const": d4_dil_check,
            "max_cov_r2_err_Nge100": max(cov_errs) if cov_errs else None,
            "summary_by_d": summary_by_d,
        }

    result = {
        "theorem": "T5_berry_benchmarks_and_shell_diagnostics",
        "versions": C.versions_dict(),
        "gaussian_reference": {
            "even_moments": even_moms,
            "p_abs_le_0_5": C.arb_str(p05_ref, 24),
            "p_abs_le_1_0": C.arb_str(p10_ref, 24),
            "p_abs_le_2_0": C.arb_str(p20_ref, 24),
            "p_abs_le_3_0": C.arb_str(p30_ref, 24),
            "E_min_Z4_81": C.arb_str(cap81_arb, 24),
            "cov_Psi2_grad2": "0",
        },
        "berry_kernels_d2_to_d6": berry_table,
        "slurm_probe_summary": probe_checks,
    }
    C.write_json(C.DATA_DIR / "results_t5.json", result)
    print(f"T5 PASS: {len(berry_table)} Berry kernels verified, probe rows={len(rows)}")


if __name__ == "__main__":
    main()
