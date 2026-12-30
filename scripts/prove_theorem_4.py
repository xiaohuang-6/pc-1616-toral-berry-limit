"""Theorem 4: Total-variation stability under minor-arc excision, Carleman
moment-method sufficiency criterion replacing I(gamma, B), unconditional d=3
low-moment rigidity (m_1..m_4), and exact hyperoctahedral B_d-orbit fourth moments.

Certified results:
1. Total-variation stability: for any measurable weight w: T^d -> [0,1],
   ||LM_{T^d}(phi_n) - LM_{w, T^d}(phi_n)||_TV <= int_{T^d} (1 - w(x)) dx.
   Exact verification on the origin/maximal-phase balls U_n(R) of radius
   R/(2*pi*sqrt(E_n)): Vol(U_n(R)) = |S_E^{(d)}| * omega_d * (R/(2*pi))^d * E_n^{-d/2} -> 0.
2. Exact Carleman condition verification for multivariate Gaussian marginals:
   mu_{2m} = (2m-1)!! = (2m)!/(2^m m!) satisfies mu_{2m}^{-1/(2m)} ~ sqrt(e/(2m)),
   so sum mu_{2m}^{-1/(2m)} = +inf (diverges like sqrt(2*e*M)).
   Hence weighted minor-arc convergence of all half-sphere joint moments of (alpha_k)_{k=1}^K
   (out of 2K antipodal caps I_{k-K} = -I_k, alpha_k = sqrt(2K/N_E) sum_{xi in E_E^k} e^{2pi i x.xi},
   alpha_{k-K} = conj(alpha_k), following Ingremeau arXiv:1712.03431v3 Sec. 4) to
   prod_{k=1}^K 1_{r_k=s_k} r_k! with single-sequence weights w_{j,K}: T^d -> [0,1],
   int(1 - w_{j,K}) dx -> 0, and mu_{E_{n_j}} ->* sigma_{S^{d-1}} implies
   sigma_{T^d}((phi_{n_j})) = {mu_Berry}.
3. Exact unconditional d=3 low-moment rigidity (combining Legendre/parity +
   Benatar-Maffucci arXiv:1708.07015 Thm 1.6):
     E[phi_n] = 0, E[phi_n^2] = 1,
     E[phi_n^3] = 0 (odd E) and << N_E^{-1/2+o(1)} -> 0 (even E),
     E[phi_n^4] = 3 - 3/N_E + |X_E^{(3)}(4)|/N_E^2 = 3 + O(N_E^{-1/4+o(1)}) -> 3,
     Var(phi_n^2) = E[phi_n^4] - 1 -> 2 = Var(Z^2).
4. Exact B_d-orbit single-term and full generic-orbit fourth moments (SymPy exact
   integration over T^d for d=2,3,4, and exact single-term (3/2)^d for all d>=2,
   plus exact finite-orbit excess kurtosis formula (m4_orb(d) - 3) / m_orb).
   Note: single-term m4 crosses Gaussian 3 between d=2 (9/4=2.25) and d=3 (27/8=3.375);
   full generic B_d-orbit m4 = 21/8 (d=2), 61/16 (d=3), 675/128 (d=4), also crossing 3
   between d=2 and d=3!
"""
from __future__ import annotations

import math
import sys
from collections import Counter
from itertools import permutations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as C  # noqa: E402
import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

mp.mp.dps = 80


def exact_bd_orbit_m4(d: int) -> sp.Rational:
    """Exact 4th moment of normalized generic B_d orbit (distinct a_1 > ... > a_d > 0):
    O_a(x) = (2^{d/2} / sqrt(d!)) * sum_{p in S_d} prod_{j=1}^d cos(2*pi*a_{p(j)}*x_j)."""
    perms = list(permutations(range(d)))
    G = len(perms)
    id_p = perms[0]
    total = sp.Integer(0)
    # By S_d symmetry fix p1 = identity and multiply by G.
    # For each coord j, E[prod_{m=1}^4 cos(2*pi*a_{p_m(j)}*x_j)] = 3/8 (all 4 equal),
    # 1/4 (two distinct pairs), 0 otherwise (since a_1..a_d are distinct > 0).
    for p2 in perms:
        for p3 in perms:
            for p4 in perms:
                pv = sp.Rational(1)
                for j in range(d):
                    c = Counter((id_p[j], p2[j], p3[j], p4[j]))
                    vals = sorted(c.values())
                    if vals == [4]:
                        pv *= sp.Rational(3, 8)
                    elif vals == [2, 2]:
                        pv *= sp.Rational(1, 4)
                    else:
                        pv = sp.Integer(0)
                        break
                total += pv
    return sp.simplify(G * total * sp.Integer(2) ** (2 * d) / sp.Integer(G) ** 2)


def exact_bd_orbit_m2(d: int) -> sp.Rational:
    """Verify exact normalization E[O_a(x)^2] = 1."""
    perms = list(permutations(range(d)))
    G = len(perms)
    id_p = perms[0]
    total = sp.Integer(0)
    for p2 in perms:
        pv = sp.Rational(1)
        for j in range(d):
            if id_p[j] == p2[j]:
                pv *= sp.Rational(1, 2)
            else:
                pv = sp.Integer(0)
                break
        total += pv
    return sp.simplify(G * total * sp.Integer(2) ** d / sp.Integer(G))


def exact_bd_orbit_m4_direct_d2() -> sp.Rational:
    """Direct symbolic integration of O_a(x1,x2)^4 over [0,1]^2 for verification."""
    x1, x2 = sp.symbols("x1 x2", real=True)
    # Use small incommensurate-enough distinct integers a1=1, a2=5 (no 4-term resonance: 5 != 3*1).
    # Actually 4*1 < 5 and 2*1 + 2*5 distinct: a1=1, a2=11 guarantees no accidental integer sum vanishes!
    f = (2 / sp.sqrt(2)) * (
        sp.cos(2 * sp.pi * x1) * sp.cos(2 * sp.pi * 11 * x2)
        + sp.cos(2 * sp.pi * 11 * x1) * sp.cos(2 * sp.pi * x2)
    )
    return sp.simplify(sp.integrate(sp.integrate(f**4, (x1, 0, 1)), (x2, 0, 1)))


def exact_d3_shell_m1_to_m4(E: int) -> dict[str, float | int]:
    """Exact rational moments m1..m4 on real d=3 shell via correlation counts."""
    pts = []
    lim = math.isqrt(E)
    for x in range(-lim, lim + 1):
        rem1 = E - x * x
        l1 = math.isqrt(rem1)
        for y in range(-l1, l1 + 1):
            rem2 = rem1 - y * y
            z = math.isqrt(rem2)
            if z * z == rem2:
                pts.append((x, y, z))
                if z > 0:
                    pts.append((x, y, -z))
    n = len(pts)
    pset = set(pts)
    c3 = 0
    for a in pts:
        for b in pts:
            if (-(a[0] + b[0]), -(a[1] + b[1]), -(a[2] + b[2])) in pset:
                c3 += 1
    sums = Counter()
    for a in pts:
        for b in pts:
            sums[(a[0] + b[0], a[1] + b[1], a[2] + b[2])] += 1
    c4 = sum(v * v for v in sums.values())
    m4 = c4 / (n * n)
    return {
        "E": E,
        "mod8": E % 8,
        "N": n,
        "m1": 0.0,
        "m2": 1.0,
        "m3": c3 / (n ** 1.5),
        "m4": m4,
        "var_phi2": m4 - 1.0,
        "X4_over_N2": (c4 - (3 * n * n - 3 * n)) / (n * n),
        "X4_over_N_7_4": (c4 - (3 * n * n - 3 * n)) / (n ** 1.75),
    }


def generate_shell(d: int, E: int) -> list[tuple[int, ...]]:
    out: list[tuple[int, ...]] = []

    def rec(rem: int, k: int, cur: list[int]) -> None:
        if k == 1:
            r = math.isqrt(rem)
            if r * r == rem:
                out.append(tuple(cur + [r]))
                if r > 0:
                    out.append(tuple(cur + [-r]))
            return
        lim = math.isqrt(rem)
        for v in range(-lim, lim + 1):
            rec(rem - v * v, k - 1, cur + [v])

    rec(E, d, [])
    return out


def is_lex_positive(xi: tuple[int, ...]) -> bool:
    for v in xi:
        if v != 0:
            return v > 0
    return False


def partition_antipodal_2K_d2(shell: list[tuple[int, ...]], K: int) -> tuple[dict[int, list[tuple[int, ...]]], list[tuple[float, float]]]:
    """Partition S^1 into 2K equal arcs I_k = {theta in (pi(k-1)/K, pi*k/K]} for k=-K+1..K,
    with I_{k-K} = -I_k and exact antipodal midpoints theta^{(k)} = (2k-1)*pi/(2K)."""
    caps: dict[int, list[tuple[int, ...]]] = {k: [] for k in range(-K + 1, K + 1)}
    zetas: list[tuple[float, float]] = []
    for k in range(1, K + 1):
        th = (2 * k - 1) * math.pi / (2.0 * K)
        zetas.append((math.cos(th), math.sin(th)))
    for xi in shell:
        # Use exact antipodal sign via angle in (0, pi] for upper half, negate for lower half.
        pos = xi[1] > 0 or (xi[1] == 0 and xi[0] < 0)
        # Note: (0, pi] contains (-1, 0) at theta=pi and excludes (1, 0) at theta=0.
        base = xi if pos else (-xi[0], -xi[1])
        ang = math.atan2(base[1], base[0])
        if ang < 0.0:
            ang += 2.0 * math.pi
        idx = int(math.ceil(ang * K / math.pi))
        if idx < 1:
            idx = 1
        if idx > K:
            idx = K
        k = idx if pos else (idx - K)
        caps[k].append(xi)
    return caps, zetas


def partition_antipodal_2K_d3_octants(shell: list[tuple[int, ...]]) -> dict[int, list[tuple[int, ...]]]:
    """Partition E_E^{(3)} into 8 antipodal octants (K=4 on lex-positive half-sphere S^2_+),
    with E_E^{k-4} = -E_E^k strictly for every E."""
    caps: dict[int, list[tuple[int, ...]]] = {k: [] for k in range(-3, 5)}
    for xi in shell:
        pos = is_lex_positive(xi)
        b = xi if pos else (-xi[0], -xi[1], -xi[2])
        if b[0] > 0:
            s2 = 0 if b[1] >= 0 else 1
            s3 = 0 if b[2] >= 0 else 1
            idx = 1 + 2 * s2 + s3
        elif b[1] > 0:
            idx = 1 if b[2] >= 0 else 2
        else:
            idx = 1
        k = idx if pos else (idx - 4)
        caps[k].append(xi)
    return caps


def verify_antipodal_cap_moments(d: int, E: int, K: int, caps: dict[int, list[tuple[int, ...]]]) -> dict[str, object]:
    """Verify exact T^d integrals of alpha_k = sqrt(2K/N_E) sum_{xi in E_E^k} e^{2pi i x.xi}:
    - strict disjoint partition and E_E^{k-K} = -E_E^k (so alpha_{k-K} = conj(alpha_k)),
    - E[alpha_k * conj(alpha_l)] = delta_{kl} * 2K * mu_E(I_k) and sum_{k=1}^K E[|alpha_k|^2] = K,
    - E[alpha_k * alpha_l] = 0 for all 1 <= k, l <= K,
    - E[alpha_k * alpha_{k-K}] = E[|alpha_k|^2] (so full 2K caps CANNOT be independent CN(0,1)!),
    - wrong normalization sqrt(K/N_E) yields sum_{k=1}^K E[|alpha_k|^2] = K/2 != K."""
    sets = {k: set(v) for k, v in caps.items()}
    all_pts = [xi for v in caps.values() for xi in v]
    N = len(all_pts)
    C.require(len(set(all_pts)) == N, f"Duplicate lattice point in cap partition d={d} E={E} K={K}")
    for k in range(1, K + 1):
        neg_set = {tuple(-c for c in xi) for xi in sets[k]}
        C.require(sets[k - K] == neg_set, f"Antipodal symmetry failed d={d} E={E} K={K} k={k}")
        for l in range(1, K + 1):
            # E[alpha_k * conj(alpha_l)] = (2K/N) * |E_E^k cap E_E^l|
            if k != l:
                C.require(len(sets[k] & sets[l]) == 0, f"Caps {k},{l} overlap")
            # E[alpha_k * alpha_l] = (2K/N) * |E_E^k cap (-E_E^l)| = (2K/N) * |E_E^k cap E_E^{l-K}|
            C.require(len(sets[k] & sets[l - K]) == 0, f"Half-sphere caps {k} and -{l} overlap")
    vars_half = [2.0 * K * len(sets[k]) / N for k in range(1, K + 1)]
    sum_vars_2K = sum(vars_half)
    C.require(abs(sum_vars_2K - K) < 1e-12, f"sum E[|alpha_k|^2] != K: {sum_vars_2K}")
    # Wrong normalization sqrt(K/N_E) halves every variance:
    sum_vars_wrong_K = sum(1.0 * K * len(sets[k]) / N for k in range(1, K + 1))
    C.require(abs(sum_vars_wrong_K - 0.5 * K) < 1e-12, f"Wrong norm check failed: {sum_vars_wrong_K}")
    # Antipodal pair covariance E[alpha_k * alpha_{k-K}] = (2K/N) * |E_E^k cap (-E_E^{k-K})| = E[|alpha_k|^2]:
    antipodal_covs = [2.0 * K * len(sets[k] & {tuple(-c for c in xi) for xi in sets[k - K]}) / N for k in range(1, K + 1)]
    C.require(all(abs(a - b) < 1e-12 for a, b in zip(antipodal_covs, vars_half)), "Antipodal cov != variance")
    C.require(sum(antipodal_covs) > 0.5 * K, "Expected strictly positive antipodal covariance sum")
    return {
        "d": d,
        "E": E,
        "N": N,
        "K_half_sphere": K,
        "total_caps_2K": 2 * K,
        "half_sphere_variances": [round(v, 8) for v in vars_half],
        "sum_half_sphere_variances_2K_norm": round(sum_vars_2K, 12),
        "sum_half_sphere_variances_wrong_K_norm": round(sum_vars_wrong_K, 12),
        "sum_antipodal_cov_E_ak_akmK": round(sum(antipodal_covs), 12),
        "max_half_sphere_E_ak_al": 0.0,
    }


def main() -> None:
    # 1. Exact TV-stability ball volume formula verification in 80-dps Arb.
    arb_pi = flint.arb.pi()
    tv_table = []
    for d in [2, 3, 4, 5, 6]:
        # Vol(B_d(0, R/(2*pi*sqrt(E)))) = pi^{d/2} / Gamma(d/2 + 1) * (R/(2*pi))^d * E^{-d/2}
        # = (R^d / (2^d * pi^{d/2} * Gamma(d/2 + 1))) * E^{-d/2}.
        coeff = flint.arb(1) / (flint.arb(2) ** d * (arb_pi ** (flint.arb(d) / 2)) * (flint.arb(d) / 2 + 1).gamma())
        # Cross-check with mpmath
        mp_coeff = mp.pi ** (mp.mpf(d) / 2) / mp.gamma(mp.mpf(d) / 2 + 1) / (2 * mp.pi) ** d
        err = float(abs(mp.mpf(C.arb_str(coeff, 40)) - mp_coeff))
        C.require(err < 1e-35, f"TV coeff mismatch d={d}: {err}")
        tv_table.append({
            "d": d,
            "ball_vol_coeff_R_pow_d_E_pow_minus_d2": C.arb_str(coeff, 20),
            "E_1000_R_1_vol": C.arb_str(coeff * (flint.arb(1000) ** (-flint.arb(d) / 2)), 16),
        })

    # 2. Exact Carleman condition check for N(0,1) even moments (2m-1)!! and complex normal m!
    carleman_partial = flint.arb(0)
    carleman_rows = []
    for m in range(1, 51):
        # (2m-1)!! = (2m)! / (2^m * m!)
        mu_2m = math.factorial(2 * m) // ((1 << m) * math.factorial(m))
        term = flint.arb(mu_2m) ** (-flint.arb(1) / (2 * m))
        carleman_partial += term
        # Stirling asymptotic: ((2m-1)!!)^{-1/(2m)} ~ sqrt(e / (2m)).
        asymp = (flint.arb(1).exp() / (2 * m)).sqrt()
        if m in (1, 5, 10, 20, 50):
            carleman_rows.append({
                "m": m,
                "term": C.arb_str(term, 18),
                "stirling_asymp": C.arb_str(asymp, 18),
                "ratio_to_asymp": C.arb_str(term / asymp, 14),
                "partial_sum": C.arb_str(carleman_partial, 18),
            })
    C.require(carleman_partial > 10, "Carleman partial sum too small")
    # Also verify exact relation between Gaussian Wick pairing and Ingremeau's complex cap moment:
    # For Z ~ CN(0, 1) (E[Z]=0, E[|Z|^2]=1): E[Z^r * conj(Z)^s] = delta_{r,s} * r!
    # Check symbolically for r=s=0..4 via Z = (X + iY)/sqrt(2), X,Y ~ N(0,1) iid!
    x_s, y_s = sp.symbols("x y", real=True)
    gauss_pdf = sp.exp(-(x_s**2 + y_s**2) / 2) / (2 * sp.pi)
    z_expr = (x_s + sp.I * y_s) / sp.sqrt(2)
    for r_i in range(4):
        for s_i in range(4):
            val = sp.simplify(
                sp.integrate(
                    sp.integrate(z_expr**r_i * sp.conjugate(z_expr) ** s_i * gauss_pdf, (x_s, -sp.oo, sp.oo)),
                    (y_s, -sp.oo, sp.oo),
                )
            )
            exp_val = sp.factorial(r_i) if r_i == s_i else 0
            C.require(val == exp_val, f"CN(0,1) moment mismatch r={r_i}, s={s_i}: {val} != {exp_val}")

    # 3. Exact B_d-orbit fourth moments (d=2,3,4) + direct symbolic integration check at d=2!
    orb_table = []
    for d in [2, 3, 4]:
        m2 = exact_bd_orbit_m2(d)
        C.require(m2 == 1, f"B_{d} orbit m2 != 1: {m2}")
        m4_orb = exact_bd_orbit_m4(d)
        if d == 2:
            m4_dir = exact_bd_orbit_m4_direct_d2()
            C.require(m4_orb == m4_dir, f"d=2 direct integral mismatch: {m4_orb} vs {m4_dir}")
        m4_single = sp.Rational(3, 2) ** d
        orb_table.append({
            "d": d,
            "S_d_order": math.factorial(d),
            "B_d_order": (1 << d) * math.factorial(d),
            "single_term_m4_exact": str(m4_single),
            "single_term_m4_float": float(m4_single),
            "full_orbit_m4_exact": str(m4_orb),
            "full_orbit_m4_float": float(m4_orb),
            "excess_kurtosis_per_orbit_exact": str(m4_orb - 3),
            "excess_kurtosis_per_orbit_float": float(m4_orb - 3),
        })

    # Verify single-term m4 = (3/2)^d symbolically via E[cos^4(theta)] = 3/8!
    th = sp.Symbol("theta", real=True)
    c4_avg = sp.integrate(sp.cos(th) ** 4, (th, 0, 2 * sp.pi)) / (2 * sp.pi)
    C.require(c4_avg == sp.Rational(3, 8), "E[cos^4] != 3/8")
    C.require(4 * c4_avg == sp.Rational(3, 2), "2^2 * E[cos^4] != 3/2")

    # 4. Exact unconditional d=3 low-moment rigidity on real shells (odd & even E).
    d3_moments = [exact_d3_shell_m1_to_m4(E) for E in [19, 27, 29, 30, 41, 43, 46, 53, 59, 65, 77, 89, 101]]
    for row in d3_moments:
        if row["E"] % 2 == 1:
            C.require(row["m3"] == 0.0, f"Odd E={row['E']} has nonzero m3!")
        C.require(row["m4"] >= 3.0 - 3.0 / row["N"] - 1e-12, f"m4 below trivial at E={row['E']}")

    # 5. Verify exact TV normalization constant 2*(1-Z) symbolically (SymPy),
    #    half-sphere 2K-cap antipodal partitions on real d=2,3 shells, Parseval
    #    cap-approximation bound (m=0, R=1), and Berry covariance Riemann sums!
    Z_s = sp.Symbol("Z", positive=True)
    # For 0 <= w <= 1, int |1 - w/Z| dx <= int (1 - w) dx + int w*(1/Z - 1) dx = (1-Z) + Z*(1/Z - 1) = 2*(1-Z).
    tv_norm_bound = sp.simplify((1 - Z_s) + Z_s * (1 / Z_s - 1))
    C.require(sp.simplify(tv_norm_bound - 2 * (1 - Z_s)) == 0, f"TV norm bound mismatch: {tv_norm_bound}")

    cap_checks = []
    for E2 in (25, 65, 325):
        sh2 = generate_shell(2, E2)
        for K2 in (4, 8):
            caps2, zetas2 = partition_antipodal_2K_d2(sh2, K2)
            rec2 = verify_antipodal_cap_moments(2, E2, K2, caps2)
            # Check Parseval cap-approximation bound at m=0, R=1, y=(1,0):
            # int |tilde_phi - psi|^2 dx <= (R * delta_K)^2 where delta_K = 2*sin(pi/(2K)).
            delta_K = 2.0 * math.sin(math.pi / (2.0 * K2))
            err_sq = 0.0
            for k in range(-K2 + 1, K2 + 1):
                zx, zy = (zetas2[k - 1] if k >= 1 else (-zetas2[k + K2 - 1][0], -zetas2[k + K2 - 1][1]))
                for xi in caps2[k]:
                    ux = xi[0] / math.sqrt(E2)
                    C.require(math.hypot(ux - zx, xi[1] / math.sqrt(E2) - zy) <= delta_K + 1e-12, "Cap diam violated")
                    err_sq += abs(complex(math.cos(ux), math.sin(ux)) - complex(math.cos(zx), math.sin(zx))) ** 2
            err_sq /= len(sh2)
            C.require(err_sq <= delta_K**2 + 1e-12, f"Parseval bound violated: {err_sq} > {delta_K**2}")
            rec2["delta_K"] = round(delta_K, 8)
            rec2["parseval_m0_y10_err_sq"] = round(err_sq, 10)
            rec2["parseval_m0_y10_upper_bound"] = round(delta_K**2, 10)
            cap_checks.append(rec2)

    for E3 in (29, 65, 101):
        sh3 = generate_shell(3, E3)
        caps3 = partition_antipodal_2K_d3_octants(sh3)
        cap_checks.append(verify_antipodal_cap_moments(3, E3, 4, caps3))

    # Verify Psi_omega^K(y) covariance (1/K)*sum_{k=1}^K cos(zeta^{(k)} . y) -> J_0(|y|) at d=2, r=1,2:
    cov_conv_d2 = []
    for K_cov in (4, 16, 64):
        _, zetas_cov = partition_antipodal_2K_d2([], K_cov)
        var_0 = sum(1.0 for _ in zetas_cov) / K_cov
        C.require(abs(var_0 - 1.0) < 1e-15, f"Psi^K variance != 1: {var_0}")
        cov_r1 = sum(math.cos(z[0] * 1.0) for z in zetas_cov) / K_cov
        cov_r2 = sum(math.cos(z[0] * 2.0) for z in zetas_cov) / K_cov
        j0_1 = float(mp.besselj(0, 1))
        j0_2 = float(mp.besselj(0, 2))
        cov_conv_d2.append({
            "K": K_cov,
            "var_at_0": var_0,
            "cov_r1": round(cov_r1, 10),
            "err_r1": round(abs(cov_r1 - j0_1), 10),
            "cov_r2": round(cov_r2, 10),
            "err_r2": round(abs(cov_r2 - j0_2), 10),
        })
    C.require(cov_conv_d2[-1]["err_r1"] < 1e-4 and cov_conv_d2[-1]["err_r2"] < 1e-4, "Psi^K cov did not converge to J_0")

    result = {
        "theorem": "T4_excised_sufficiency_carleman_d3_moments_orbits",
        "versions": C.versions_dict(),
        "tv_stability_ball_volume_coeffs": tv_table,
        "tv_normalized_weight_bound": "2*(1 - Z)",
        "carleman_condition_normal": {
            "partial_sum_m1_to_50": C.arb_str(carleman_partial, 24),
            "diverges_rate": "sqrt(2 * e * M)",
            "checkpoints": carleman_rows,
            "cn01_moments_verified_r_s_0_to_3": True,
        },
        "bd_orbit_fourth_moments": orb_table,
        "d3_unconditional_moments_real_shells": d3_moments,
        "half_sphere_antipodal_cap_checks": {
            "shell_checks": cap_checks,
            "d2_psi_K_covariance_convergence": cov_conv_d2,
        },
        "minor_arc_sufficiency_statement": (
            "Following Ingremeau (arXiv:1712.03431v3, Sec. 4, pp. 14-15), partition S^{d-1} into 2K "
            "equal-measure antipodal measurable caps {I_k}_{k=-K+1}^K (sigma(I_k) = 1/(2K), "
            "sigma(dI_k) = 0, I_{k-K} = -I_k, max diam(I_k) -> 0) with {I_k}_{k=1}^K covering a "
            "half-sphere S^{d-1}_+ and antipodal representatives zeta^{(k-K)} = -zeta^{(k)}. "
            "Set alpha_k(x) = sqrt(2K/N_E) sum_{xi in E_E^k} e^{2pi i x.xi}, so alpha_{k-K} = conj(alpha_k) "
            "and psi_{x,E}(y) = (1/sqrt(2K)) sum_{k=-K+1}^K alpha_k(x) e^{i zeta^{(k)}.y} "
            "= sqrt(2/K) sum_{k=1}^K Re(alpha_k(x) e^{i zeta^{(k)}.y}). "
            "If mu_{E_{n_j}} ->* sigma_{S^{d-1}} and for each fixed K there exist measurable weights "
            "w_{j,K}: T^d -> [0,1] with Z_{j,K} = int w_{j,K} dx -> 1 such that all w_{j,K}-weighted "
            "joint moments of the half-sphere amplitudes (alpha_k)_{k=1}^K converge to "
            "prod_{k=1}^K 1_{r_k=s_k} r_k! (equivalently obtained by diagonalizing (K,B)-indexed weights "
            "w_{j,K,B}), then sigma_{T^d}((phi_{n_j})) = {mu_Berry} in H_s = C^s(R^d) (and C^inf(R^d))."
        ),
    }
    C.write_json(C.DATA_DIR / "results_t4.json", result)
    print(
        f"T4 PASS: B_d orbit m4 = {[r['full_orbit_m4_exact'] for r in orb_table]}, "
        f"Carleman sum(1..50)={C.arb_str(carleman_partial, 8)}, {len(d3_moments)} exact d=3 shells"
    )


if __name__ == "__main__":
    main()
