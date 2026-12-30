# PC-1616: Obstructions, Spike–Bulk Moment Separation, Dyadic Renormalization, and Excised Sufficiency for Deterministic Flat Toral Eigenfunctions ($d \ge 3$)

Partial result toward OpenRSI Physics Commons problem **[PC-1616](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1616)** (`PC-001616`): *Berry random-wave local weak limit for deterministic flat eigenfunctions on higher-dimensional tori*.

## Status and Honest Scope

The main conjecture of PC-1616 — whether there exists a density-one sequence $(n_j)$ of lattice shells $\mathcal{E}_{E_n} = \{\xi \in \mathbb{Z}^d : |\xi|^2 = E_n\}$ in dimension $d \ge 3$ along which the deterministic real-valued $L^2$-normalized eigenfunctions

$$\varphi_n(x) = |\mathcal{E}_{E_n}|^{-1/2} \sum_{\xi \in \mathcal{E}_{E_n}} e^{2\pi i x \cdot \xi}$$

satisfy $\sigma_{\mathbb{T}^d}((\varphi_{n_j})_j) = \{\mu_{\mathrm{Berry}}\}$ — remains **open**.

This repository provides five certified, self-contained, falsifiable results (Symbolic `SymPy 1.14.0`, 80-dps `python-flint 0.9.0` Arb / `mpmath 1.4.1`, independent zero-warning ISO C++17 cross-check, Slurm high-energy shell diagnostics, and dynamic printed-PDF source audit):

1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/results_t1.json`)** — Exact parity selection rule, Legendre three-square densities (`9/20` odd, `11/20` even among representable integers), $\ell = 3$ equilateral-triangle dichotomy, and an unconditional inclusion–exclusion exponent-gap certificate upgrading repetition-allowing correlation bounds (explicitly crediting Benatar–Maffucci `arXiv:1708.07015` and Cherubini–Laaksonen `arXiv:2007.12143`) to **distinct minimally vanishing subsets** $\mathcal{M}_E^{(d)}(\ell)$ in Ingremeau's sense (`arXiv:1712.03431`, Def. 4.1). This proves that $I(\gamma, B)$ with $\gamma < 1/2$ fails for all even $\ell \ge \ell_{\mathrm{even}}^*(d)$ ($\ell \ge 8$ in $d = 3$, $\ell \ge 6$ in $d = 4$, $\ell \ge 4$ in $d \ge 5$), saturates $\gamma_{\mathrm{eff}} = 1/2$ at $(d, \ell) = (3, 6)$ and $(4, 4)$, and breaks Buckley–Wigman Claim 6.3 Eq. (6.35) off-diagonal decay.
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`)** — Exact 2-torsion maximal-phase set $S_E^{(d)}$ (`|S_E^{(3)}| = 8` for $E \equiv 3 \pmod 8$, `2` otherwise for $4 \nmid E$; `|S_E^{(4)}| = 2` for odd $E$, `8` for $E \equiv 4 \pmod 8$), exact closed-form spherical-Bessel convolution densities $p_{S^2}^{*2k}(0)$ via central B-splines ($1/(8\pi)$, $1/(16\pi)$, $1/(24\pi)$, $35/(1152\pi)$, $809/(34560\pi)$ for $2k = 4,6,8,10,12$), exact $p_{S^3}^{*4}(0) = 2/\pi^4$ ($I_{4,4} = 32$), exact $p_{S^4}^{*4}(0) = 9/(70\pi^2)$ via 4-fold polynomial convolution, certified high-precision values for $(d,2k)=(4,6),(6,4)$, nodal-volume constants $\mathcal{G}_d$ and Berry-cancellation variance coefficients $c_d$, and the **Spike–Bulk Moment Separation Theorem** giving $\liminf \int_{\mathbb{T}^d}\varphi_{n_j}^{2k}\,dx \ge (2k-1)!! + p_{\mathbb{S}^{d-1}}^{*2k}(0)\liminf(|S_{E_{n_j}}^{(d)}| N_{E_{n_j}}^k E_{n_j}^{-d/2})$ (hence $L^8$ diverges in $d = 3$, $L^6$ in $d = 4$, $L^4$ in $d \ge 5$; in $d = 4$ odd $E$, $\liminf \ge 3 + \frac{256}{\pi^4}(\sigma_1(E)/E)^2 \ge 5.62809$ along any Berry-limit sequence; and an unconditional $B(s,1/(6\sqrt{E}))$ lower bound gives $\limsup \int_{\mathbb{T}^3}\varphi_E^6\,dx = +\infty$) — contrasting directly with Xie & Zhang's uniform $L^6$ bound on $\mathbb{T}^2$ (`arXiv:2610.37423v2`, 20 Nov 2026).
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`)** — Exact dyadic dilation-invariance families $\mathcal{E}_{4^a m}^{(3)} = 2^a \mathcal{E}_m^{(3)}$ and $\mathcal{E}_{4^a(2m)}^{(4)} = 2^a \mathcal{E}_{2m}^{(4)}$ producing infinite non-Berry subsequences with compactly supported local weak limits, the exact $1:2$ even/odd-coset renormalization split for $E = 4^a m$ ($m$ odd, $a \ge 1$) in $d = 4$, explicit non-existence witnesses for all $d \ge 5$, and the exact codimension-1 hyperplane variance identity at $x_1 = 1/4$ in $d = 4$ ($\sigma^2(1/4) = \frac{1}{2} - r_3(E)/r_4(E)$ for $E \equiv 3 \pmod 4$, $\frac{3}{2} - r_3(E)/r_4(E)$ for $E \equiv 1 \pmod 4$).
4. **Theorem 4 (`scripts/prove_theorem_4.py`, `data/results_t4.json`)** — Total-variation stability of local weak limits under minor-arc excision, Carleman-determinate weighted minor-arc moment sufficiency criterion replacing $I(\gamma, B)$ (stated for $K$ caps partitioning a half-sphere $\mathbb{S}_+^{d-1}$ with antipodal conjugates $\alpha_{k-K} = \overline{\alpha_k}$ on $-\mathbb{S}_+^{d-1}$ and normalization $\alpha_k = \sqrt{2K/N_E}\sum_{\xi\in\mathcal{E}_E^k} e^{2\pi i x\cdot\xi}$, following Ingremeau `arXiv:1712.03431v3` Section 4), unconditional $d = 3$ low-moment rigidity ($m_1 = 0$, $m_2 = 1$, $m_3 = 0$ for odd $E$, $m_4 = 3 + O(N_E^{-1/4+o(1)})$), and exact hyperoctahedral $B_d$-orbit fourth moments (`21/8` in $d = 2$, `61/16` in $d = 3$, `675/128` in $d = 4$).
5. **Theorem 5 (`scripts/prove_theorem_5.py`, `data/results_t5.json`)** — Certified Berry random-wave local benchmarks on $\mathbb{R}^d$ ($d = 2, \dots, 6$) and high-energy deterministic C++17 shell simulation diagnostics comparing real shells against Rademacher-sign controls and Gaussian references.

## Verification

Run:

```bash
./verify.sh
```

`verify.sh` refuses `-O` / `PYTHONOPTIMIZE=1` with exit code `2`, runs `prove_theorem_1.py`–`prove_theorem_5.py` and `audit_literature.py`, compiles and executes the zero-dependency ISO C++17 cross-check (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`), runs the adversarial tamper suite (`tests/tamper_suite.py`), verifies `manifest.json` SHA-256 digests, and enforces bytecode/leak/Markdown-math hygiene.

## Files

- `proof.md` — Complete mathematical proofs and results summary
- `log.md` — Chronological derivation and bug-catch log
- `scripts/` — Theorem derivation scripts, dynamic literature audit, manifest and hygiene checkers
- `src/crosscheck.cpp` — Zero-dependency ISO C++17 independent cross-check
- `tests/tamper_suite.py` — Adversarial math, optimization-flag, manifest, and hygiene tamper tests
- `data/` — Deterministic JSON outputs
- `manifest.json` — SHA-256 manifest of all repository files
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log

## Licensing

Code under Apache-2.0; text and data under CC BY 4.0. No third-party PDFs, `.tex` sources, or official catalogue files are redistributed.
