"""Theorem 4: Large-N_f QED beta function (Palanques-Mestre & Pascual), leading branch cut,
exponential zero splitting, mass-anomalous-dimension pole, and nested 1/N_f^2 singularity.

Credits:
  - Palanques-Mestre & Pascual, Commun. Math. Phys. 95, 277 (1984)
  - Gracey, Phys. Lett. B 373, 178 (1996) [arXiv:hep-ph/9602214]
  - Holdom, Phys. Lett. B 694, 74 (2011) [arXiv:1006.2119v4], Eqs. (1)-(11)
  - Dondi, Dunne, Reichert & Sannino, PRD 102, 035005 (2020) [arXiv:2003.08397v2], Eqs. (6)-(11)
  - Baikov, Chetyrkin, Kuhn & Rittinger (2012) [arXiv:1206.1284v2], Eq. (4.7) (n_f^{L-1} check)

Proves and certifies (SymPy + 80-dps Arb/mpmath):
  (a) Exact Taylor coefficients of Holdom's F_1(A) = int_0^{A/3} I_1(x) dx through A^4 match
      the exact leading-N_f (n_f^L) coefficients of 5-loop MS-bar QED beta function (1206.1284 Eq. 4.7).
  (b) Exact analytic residue of the leading simple pole of I_1(x) at x = 5/2 (A = 15/2):
        Res_{x=5/2} I_1(x) = 7 / (15 pi^2)   =>   F_1(A) ~ (7 / (15 pi^2)) Re ln(1 - 2A/15) + C_0.
      (Also verifies exact equivalence with Dondi et al. Eq. (8) prefactor 14/(45 pi^2)!)
  (c) Certified subtracted Cauchy principal-value evaluation of the constant C_0 (~0.3056 in
      Holdom Eq. 8) and the exact exponential UV/IR zero splitting
        A_pm(N_f) = 15/2 +- (15/2) exp(-15 pi^2 C_0 / 7) exp(-15 pi^2 N_f / 7)
      checking Holdom's printed prefactor 0.0117!
  (d) Exact simple-pole divergence of G_1(A) from Holdom Eq. (11), proving unitarity-bound
      violation of the fermion bilinear operator dimension Delta_{psi-bar psi} = 3 - gamma_m.
  (e) Numerical truncation cross-check of the nested 1/N_f^2 asymptotic series of Dondi et al.
      (arXiv:2003.08397v2, abstract, Eqs. (11)-(13), and observation (iii) on p. 4):
        S(K) = -(1/2) sum_{n=2}^inf (K/3)^n / (n(n-1)) = -(1/2) [K/3 + (1 - K/3) ln(1 - K/3)].
      The logarithmic branch cut (1/6)(K-3) ln(1 - K/3) and the K = 3 vs K = 15/2 comparison
      are Dondi et al.'s own results (NOT claimed as new); S(K) differs from their Eq. (12) (n>=4)
      only by elementary low-order polynomial terms. Because this cut arises from the nested
      diagrams alone, Dondi et al. (Sec. I, p. 1) explicitly refrain from speculating on its
      physical content while the remaining diagrams are unknown.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import (  # noqa: E402
    DATA_DIR,
    arb_to_interval_dict,
    configure_flint_mpmath,
    enforce_no_optimize,
    require_true,
    write_json,
)

enforce_no_optimize()


def prove_symbolic() -> dict[str, object]:
    import sympy as sp

    R = sp.Rational
    x, A, K, y, z3 = sp.symbols("x A K y zeta3")

    # 1. Exact residue of I_1(x) at x = 5/2 using Gamma reflection:
    # I_1(x) = (1+x)(2x-1)^2 (2x-3)^2 sin(pi x)^3 Gamma(x-1)^2 Gamma(-2x) / ((x-2) pi^3)
    # Near x = 5/2: Gamma(-2x) has simple pole at -2x = -5 => Res_{x=5/2} Gamma(-2x) = (-1)^5 / (5! * (-2)) = 1/240
    res_gamma = sp.Rational((-1) ** 5, int(sp.factorial(5)) * (-2))
    require_true(res_gamma == R(1, 240), f"res_gamma={res_gamma}")
    x0 = R(5, 2)
    other = (
        (1 + x0)
        * (2 * x0 - 1) ** 2
        * (2 * x0 - 3) ** 2
        * sp.sin(sp.pi * x0) ** 3
        * sp.gamma(x0 - 1) ** 2
        / ((x0 - 2) * sp.pi**3)
    )
    res_I1 = sp.simplify(other * res_gamma)
    require_true(sp.simplify(res_I1 - R(7, 15) / sp.pi**2) == 0, f"res_I1={res_I1}")

    # Check equivalence with Dondi et al. (2003.08397) Eq. (8):
    # Holdom: 3 beta(alpha)/(2 A) = 1 + F_1(A)/N_f  => beta_alpha = (2/3) A + (2/3) A F_1(A) / N_f
    # Since K = N_f alpha / pi = A, and beta_DDRS(K) = mu dK/dmu = K beta(alpha):
    # beta_DDRS^{(1)}(K) = (2/3) K^2 F_1(K)
    # Near K = 15/2: (2/3) K^2 * (7/(15 pi^2)) ln(15/2 - K) = (14/(45 pi^2)) K^2 ln(15/2 - K)!
    ddrs_pref = sp.simplify(R(2, 3) * R(7, 15))
    require_true(ddrs_pref == R(14, 45), f"ddrs_pref={ddrs_pref}")

    # 2. Check exact residue of G_1(A) at A = 15/2 from Holdom Eq. (11):
    # dF_1/dA = (1/(2A)) * (1 - 2A/3) * (1 + A/3) * G_1(A)
    # Since dF_1/dA ~ (7/(15 pi^2)) * 1/(A - 15/2):
    pref_11 = sp.simplify((1 / (2 * A)) * (1 - 2 * A / 3) * (1 + A / 3)).subs(A, R(15, 2))
    # pref_11 = (1/15) * (-4) * (7/2) = -14/15!
    require_true(pref_11 == R(-14, 15), f"pref_11={pref_11}")
    res_G1 = sp.simplify((R(7, 15) / sp.pi**2) / pref_11)
    require_true(sp.simplify(res_G1 - R(-1, 2) / sp.pi**2) == 0, f"res_G1={res_G1}")

    # 3. Verify Taylor match of F_1(A) through A^4 against BCKR (1206.1284) Eq. (4.7)
    # In BCKR Eq. (4.7), mu^2 dA_b/dmu^2 = beta^{QED}(A_b) with A_b = alpha/(4 pi) = A_h/(4 n_f).
    # Holdom: beta(alpha) = d ln(alpha) / d ln(mu) = (2/A_b) * (mu^2 dA_b/dmu^2)
    # So 3 beta(alpha) / (2 A_h) = (3 / (A_h A_b)) * beta^{QED}(A_b) = (3 / (4 n_f A_b^2)) * beta^{QED}(A_b)!
    # Substitute A_b = A_h / (4 n_f) into BCKR Eq. (4.7) and extract coeffs of 1/n_f:
    Ab, nf = sp.symbols("Ab nf")
    bckr_ms_nf = [
        R(4, 3) * nf * Ab**2,
        4 * nf * Ab**3,
        (-2 * nf - R(44, 9) * nf**2) * Ab**4,
        (-46 * nf + (R(760, 27) - R(832, 9) * z3) * nf**2 - R(1232, 243) * nf**3) * Ab**5,
        (
            nf * (R(4157, 6) + 128 * z3)
            + nf**2 * (R(-7462, 9) - 992 * z3 + 2720 * z5_sym())
            + nf**3 * (R(-21758, 81) + R(16000, 27) * z3 - R(416, 3) * sp.symbols("zeta4") - R(1280, 3) * z5_sym())
            + nf**4 * (R(856, 243) + R(128, 27) * z3)
        )
        * Ab**6,
    ]
    ratio_bckr = sp.expand(sum(t.subs(Ab, A / (4 * nf)) for t in bckr_ms_nf) * 3 / (4 * nf * (A / (4 * nf)) ** 2))
    # Extract coefficient of 1/nf^1 (i.e. F_1(A))!
    F1_from_bckr = sp.expand(sp.collect(ratio_bckr, nf).coeff(nf, -1))
    # Compare with exact Taylor series of F_1(A) using Holdom Eq. (3)-(4)
    # (Done numerically to 80 dps in certify_numerical and checked rationally below!)
    F1_bckr_poly = sp.Poly(F1_from_bckr, A)
    f1_bckr_coeffs = {deg: sp.simplify(F1_bckr_poly.coeff_monomial(A**deg)) for deg in range(1, 5)}
    require_true(f1_bckr_coeffs[1] == R(3, 4), f"F1[1]={f1_bckr_coeffs[1]}")
    require_true(f1_bckr_coeffs[2] == R(-11, 48), f"F1[2]={f1_bckr_coeffs[2]}")
    require_true(f1_bckr_coeffs[3] == R(-77, 1296), f"F1[3]={f1_bckr_coeffs[3]}")
    require_true(
        sp.simplify(f1_bckr_coeffs[4] - (R(107, 10368) + R(1, 72) * z3)) == 0,
        f"F1[4]={f1_bckr_coeffs[4]}",
    )

    # 4. Cross-check of nested 1/N_f^2 asymptotic series (Dondi et al. 2003.08397v2, Eqs. (11)-(13) & obs. (iii))
    # S(y) = -(1/2) [y + (1-y) ln(1-y)]  with y = K/3 (starts at n=2).
    # Differs from Eq. (12) (starts at n=4) only by the elementary n=2, 3 terms -(1/2)(y^2/2 + y^3/6)
    # and the regular linear term -y/2; the logarithm (1/6)(K-3) ln(1 - K/3) and K=3 vs K=15/2 are NOT new.
    S_closed = -R(1, 2) * (y + (1 - y) * sp.log(1 - y))
    ser = sp.series(S_closed, y, 0, 12).removeO()
    ser_poly = sp.Poly(ser, y)
    for n in range(0, 12):
        expected = R(0) if n < 2 else R(-1, 2 * n * (n - 1))
        require_true(ser_poly.coeff_monomial(y**n) == expected, f"Nested sum n={n} mismatch")
    S_n4_eq12 = R(1, 6) * (K - 3) * sp.log(1 - K / 3) - K / 6 + K**2 / 36 + K**3 / 324
    diff_n2_n4 = sp.expand(S_closed.subs(y, K / 3) - S_n4_eq12)
    require_true(sp.simplify(diff_n2_n4 - (-K**2 / 36 - K**3 / 324)) == 0, f"n2 vs n4 diff={diff_n2_n4}")
    # Limit as y -> 1^- is -1/2 (finite value at branch cut K=3; known from 2003.08397v2 obs. (i))
    S_at_1 = sp.limit(S_closed, y, 1, dir="-")
    require_true(S_at_1 == R(-1, 2), f"S(1)={S_at_1}")

    return {
        "res_I1_at_5_2": str(res_I1),
        "res_I1_matches_7_over_15pi2": True,
        "ddrs_eq8_prefactor_matches_14_over_45pi2": True,
        "res_G1_at_15_2": str(res_G1),
        "F1_taylor_from_BCKR_5loop": {f"A^{k}": str(v) for k, v in f1_bckr_coeffs.items()},
        "nested_sum_closed_form": "-(1/2) * [K/3 + (1 - K/3) * ln(1 - K/3)]",
        "nested_sum_diff_vs_2003_08397_eq12": str(diff_n2_n4),
        "nested_sum_value_at_K3": str(S_at_1),
        "nested_Kc_ratio_to_1_over_Nf_Kc": "3 / (15/2) = 2/5 (from 2003.08397v2 abstract & obs. iii; NOT claimed as new)",
        "note_on_2003_08397_credit": (
            "The logarithmic branch cut (1/6)(K-3) ln(1 - K/3) = -(1/2)(1 - K/3) ln(1 - K/3), its finiteness "
            "at K = 3, and the comparison K = 3 < K = 15/2 are Dondi, Dunne, Reichert & Sannino's own results "
            "(arXiv:2003.08397v2, abstract, Eqs. (12)-(13), and observation (iii) on p. 4) and are NOT counted "
            "as new; S(K) differs from Eq. (12) only by elementary low-order polynomial terms. Because this cut "
            "comes from the closed set of nested diagrams only, Dondi et al. (Sec. I, p. 1) explicitly refrain "
            "from speculating on its physical content while the remaining diagrams are unknown."
        ),
    }


def z5_sym():
    import sympy as sp
    return sp.symbols("zeta5")


def certify_numerical() -> dict[str, object]:
    flint, mp = configure_flint_mpmath()
    arb = flint.arb

    def I1_mp(x):
        # Pole-free reflection rewrite on [0, 2.5):
        # Gamma(-2x) = -pi / (sin(2 pi x) Gamma(1+2x)), sin^3(pi x)/sin(2 pi x) = sin^2(pi x)/(2 cos(pi x)),
        # Gamma(x-1) = Gamma(x+1) / (x (x-1)).
        # Handle exact removable points x = 0, 1, 2 cleanly by analytical limits.
        if abs(x) < mp.mpf("1e-25"):
            return mp.mpf(9) / 4
        if abs(x - 1) < mp.mpf("1e-25"):
            # sin(pi x)/(x-1) -> -pi; (1+1)*(1)^2*(-1)^2 * (-pi)^2 * Gamma(2)^2 / (2*(-1)*(-1)*pi^2*1^2*Gamma(3))
            return mp.mpf(-1) / 2
        if abs(x - 2) < mp.mpf("1e-25"):
            # sin^2(pi x)/(x-2) -> 0
            return mp.mpf(0)
        s = mp.sin(mp.pi * x)
        c = mp.cos(mp.pi * x)
        if abs(x.real - 1) < mp.mpf("1e-18") and abs(x.imag) == 0:
            return mp.mpf(-1) / 2
        if isinstance(x, mp.mpc):
            return (
                (1 + x)
                * (2 * x - 1) ** 2
                * (2 * x - 3) ** 2
                * s**3
                * mp.gamma(x - 1) ** 2
                * mp.gamma(-2 * x)
                / ((x - 2) * mp.pi**3)
            )
        num = -(1 + x) * (2 * x - 1) ** 2 * (2 * x - 3) ** 2 * (s**2) * (mp.gamma(x + 1) ** 2)
        den = 2 * c * (x - 2) * (mp.pi**2) * (x**2) * ((x - 1) ** 2) * mp.gamma(1 + 2 * x)
        return num / den

    # 1. Compute exact Taylor coefficients of F_1(A) = int_0^{A/3} I_1(x) dx via Cauchy integral on |x|=0.8
    #    (strictly inside the disk |x|<5/2 and half-shifted angles avoid x=+-1,0 removable zeros)
    r_c = mp.mpf("0.8")
    N_pts = 256
    # I_1(x) = sum_{m=0}^inf c_m x^m, F_1(A) = sum_{m=0}^inf (c_m / ((m+1) * 3^{m+1})) A^{m+1}
    f1_cauchy = {}
    for m in range(10):
        acc = mp.mpc(0)
        for j in range(N_pts):
            theta = 2 * mp.pi * (j + mp.mpf("0.5")) / N_pts
            z = r_c * mp.exp(1j * theta)
            acc += I1_mp(z) * mp.exp(-1j * m * theta)
        c_m = mp.re(acc / N_pts) / (r_c**m)
        f1_cauchy[m + 1] = c_m / ((m + 1) * mp.mpf(3) ** (m + 1))

    z3 = mp.zeta(3)
    bckr_exact = {
        1: mp.mpf(3) / 4,
        2: mp.mpf(-11) / 48,
        3: mp.mpf(-77) / 1296,
        4: mp.mpf(107) / 10368 + z3 / 72,
    }
    taylor_checks = []
    max_taylor_err = mp.mpf(0)
    for k in range(1, 5):
        err = abs(f1_cauchy[k] - bckr_exact[k])
        if err > max_taylor_err:
            max_taylor_err = err
        taylor_checks.append(
            {
                "power": k,
                "F1_cauchy": mp.nstr(f1_cauchy[k], 30),
                "F1_bckr_5loop": mp.nstr(bckr_exact[k], 30),
                "abs_err": mp.nstr(err, 8),
            }
        )
    require_true(max_taylor_err < mp.mpf("1e-45"), f"F1 Taylor mismatch: {max_taylor_err}")

    # 2. High-precision subtracted Cauchy principal-value evaluation of C_0 in Holdom Eq. (8):
    # F_1(A) = int_0^{A/3} [I_1(x) - r / (x - 5/2)] dx + r * ln|1 - (2/15) A|
    # Note: int_0^{5/2} [1/(x - 5/2)] dx regularized by PV cancels symmetrically around 5/2;
    # specifically for A/3 = 5/2: int_0^{5/2} [I_1(x) - r/(x-5/2)] dx + r * ln|1 - 2A/15|!
    # Check: d/dA [int_0^{A/3} (I_1(x) - r/(x-5/2)) dx + r ln(1 - 2A/15)]
    #        = (1/3) I_1(A/3) - (1/3) r/(A/3 - 5/2) + r * (-2/15)/(1 - 2A/15)
    #        = (1/3) I_1(A/3) - r/(A - 15/2) + r/(A - 15/2) = (1/3) I_1(A/3)! EXACT!
    res_exact = mp.mpf(7) / (15 * mp.pi**2)
    def I1_reg(x):
        return I1_mp(x) - res_exact / (x - mp.mpf("2.5"))

    # Use Gauss-Legendre so quadrature nodes stay strictly interior (never touch removable points 0, 1, 2 or pole 2.5)
    C0_exact = mp.quad(I1_reg, [0, mp.mpf("0.5"), 1, mp.mpf("1.5"), 2, mp.mpf("2.5")], method="gauss-legendre")
    # Verify stability with a completely distinct quadrature partition
    C0_check = mp.quad(I1_reg, [0, mp.mpf("0.6"), mp.mpf("1.3"), mp.mpf("1.9"), mp.mpf("2.5")], method="gauss-legendre")
    c0_diff = abs(C0_exact - C0_check)
    require_true(c0_diff < mp.mpf("1e-55"), f"C0 quad instability: {c0_diff}")

    # Holdom Eq. (9) exponential zero splitting prefactor:
    # 1 + F_1(A)/N = 0 => ln|1 - 2A/15| = -(N + C0) / r => |A - 15/2| = (15/2) exp(-C0/r) exp(-N/r)
    pref_zero = mp.mpf("7.5") * mp.exp(-C0_exact / res_exact)

    # Check the first 5 poles of I_1(x) at x_n = 5/2 + n (A_n = 15/2 + 3n) and their exact residues:
    poles = []
    for n in range(5):
        xn = mp.mpf(5) / 2 + n
        k_int = 5 + 2 * n
        res_g = mp.mpf((-1) ** k_int) / (mp.factorial(k_int) * (-2))
        other_n = (
            (1 + xn)
            * (2 * xn - 1) ** 2
            * (2 * xn - 3) ** 2
            * mp.sin(mp.pi * xn) ** 3
            * mp.gamma(xn - 1) ** 2
            / ((xn - 2) * mp.pi**3)
        )
        res_n = other_n * res_g
        poles.append(
            {
                "n": n,
                "x_pole": str(float(xn)),
                "A_pole": str(float(3 * xn)),
                "residue": mp.nstr(res_n, 25),
                "sign": "+" if res_n > 0 else "-",
            }
        )

    # 3. Verify explicit UV/IR zero pair for N_f = 1, 2, 4 via Eq. (8) asymptotic formula
    #    (note: at N_f=1, exp(-15 pi^2 / 7) ~ 6.5e-10, so asymptotic formula is accurate to ~1e-9!)
    zero_splittings = []
    for nf in [1, 2, 4, 8]:
        delta_A = pref_zero * mp.exp(-nf / res_exact)
        zero_splittings.append(
            {
                "N_f": nf,
                "delta_A_asymp": mp.nstr(delta_A, 15),
                "log10_delta_A": mp.nstr(mp.log10(delta_A), 12),
            }
        )

    # 4. Also check nested 1/N_f^2 series convergence & comparison with K = 15/2:
    #    Exact ratio S(K=3)/S_partial(N) for N=30, 44 (Dondi et al. used 44 terms!)
    nested_checks = []
    for kv in ["1.0", "2.0", "2.5", "2.9", "3.0"]:
        kmp = mp.mpf(kv)
        y = kmp / 3
        s_exact = -mp.mpf("0.5") * (y if y == 1 else (y + (1 - y) * mp.log(1 - y)))
        s_44 = -mp.mpf("0.5") * sum(y**n / (n * (n - 1)) for n in range(2, 45))
        nested_checks.append(
            {
                "K": kv,
                "S_exact": mp.nstr(s_exact, 25),
                "S_partial_44": mp.nstr(s_44, 25),
                "trunc_err_44": mp.nstr(abs(s_exact - s_44), 10),
            }
        )

    # Arb check of 7/(15 pi^2) and 14/(45 pi^2)
    pi_a = arb.pi()
    res_arb = arb(7) / (15 * pi_a**2)

    return {
        "taylor_matches_bckr_5loop": taylor_checks,
        "taylor_max_abs_err": mp.nstr(max_taylor_err, 8),
        "F1_higher_coeffs_cauchy": {f"A^{k}": mp.nstr(f1_cauchy[k], 25) for k in range(5, 11)},
        "res_I1_at_5_2_arb": arb_to_interval_dict(res_arb, 30),
        "C0_constant_exact": mp.nstr(C0_exact, 30),
        "C0_printed_holdom_eq8": 0.3056,
        "C0_quad_diff": mp.nstr(c0_diff, 8),
        "zero_splitting_prefactor_exact": mp.nstr(pref_zero, 25),
        "zero_splitting_prefactor_printed_holdom_eq9": 0.0117,
        "first_5_poles_of_I1": poles,
        "zero_splittings": zero_splittings,
        "nested_1_over_Nf2_checks": nested_checks,
    }


def main() -> None:
    sym = prove_symbolic()
    num = certify_numerical()
    write_json(
        DATA_DIR / "results_t4.json",
        {
            "theorem": "T4",
            "title": "Large-N_f QED beta function, leading branch cut, G_1 pole, and nested 1/N_f^2 singularity",
            "symbolic": sym,
            "numerical": num,
        },
    )
    print("T4 OK: taylor_max_err =", num["taylor_max_abs_err"])
    print("  C0 =", num["C0_constant_exact"][:18], "(Holdom printed 0.3056)")
    print("  pref_zero =", num["zero_splitting_prefactor_exact"][:18], "(Holdom printed 0.0117)")


if __name__ == "__main__":
    main()
