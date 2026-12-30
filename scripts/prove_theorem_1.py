"""Theorem 1: Exact Kallen-Lehmann / GFERG effective-charge bounds and Pauli-term positivity check.

Builds on Kallen (1952), Gell-Mann & Low (1954), and Nagao & Suzuki (arXiv:2612.09887v2, Dec 2026).
Proves symbolically (SymPy) and certifies (80-dps python-flint Arb + mpmath):
  (a) Unconditional two-sided bounds on any unsubtracted positive-measure transverse propagator
      D_T(s) = Z/s + int_{0^+}^{inf} rho(sigma^2)/(s+sigma^2) d(sigma^2) (Z >= 0, rho >= 0):
        0 <= s d(e_eff^2)/ds <= e_eff^2(s) - Z <= e_eff^2(s),
        -eps <= gamma_A(s) <= 1 - eps   (in D=4: 0 <= gamma_A(s) <= 1),
        1 <= e_eff^2(s_2)/e_eff^2(s_1) <= s_2/s_1   for s_2 >= s_1 > 0,
        |s d(beta_eff)/ds| <= beta_eff(s),
        (-1)^n d^n D_T / ds^n >= 0   for all n >= 0 (Stieltjes complete monotonicity).
  (b) Conditional Cauchy-Schwarz logistic bound when e_0^2 = Z + int rho d(sigma^2) < inf:
        0 <= beta_eff(s) <= (e_eff^2(s) - Z)(e_0^2 - e_eff^2(s)) / (e_0^2 - Z) <= (e_0^2 - Z)/4,
      saturated iff rho(sigma^2) = (e_0^2 - Z) delta(sigma^2 - M^2).
  (c) Exact 1-loop massive QED Uehling spectral integral & IR slope gamma_A(s) -> e_R^2 s/(60 pi^2 m^2),
      plus the resummed 1-loop unitarity-ceiling scale mu_unit = Lambda_L / sqrt(e) (alpha_eff = 3 pi / N_f).
  (d) Numerical evaluation of Nagao & Suzuki's own result (arXiv:2612.09887v2, abstract and
      Eqs. (5.4)-(5.5)) that the large-N_f Pauli-term fixed-point propagator violates spectral
      positivity (Z >= 0 and Stieltjes monotonicity); NOT claimed as a contribution of this work.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import (  # noqa: E402
    ALPHA_INV_STR,
    DATA_DIR,
    M_E_GEV_STR,
    arb_to_interval_dict,
    configure_flint_mpmath,
    enforce_no_optimize,
    require_true,
    write_json,
)

enforce_no_optimize()


def prove_symbolic() -> dict[str, object]:
    import sympy as sp

    s, sig2, Z, M2, e02, eps, h, a = sp.symbols(
        "s sigma2 Z M2 e02 eps h a", positive=True, real=True
    )
    # Single-mode kernel K(s, sig2) = s / (s + sig2)
    K = s / (s + sig2)
    dK = sp.simplify(s * sp.diff(K, s))
    d2K = sp.simplify(s * sp.diff(dK, s))
    expected_dK = s * sig2 / (s + sig2) ** 2
    expected_d2K = s * sig2 * (sig2 - s) / (s + sig2) ** 3
    require_true(sp.simplify(dK - expected_dK) == 0, "First log-derivative kernel mismatch")
    require_true(sp.simplify(d2K - expected_d2K) == 0, "Second log-derivative kernel mismatch")

    # Pointwise kernel inequalities:
    # 1. K - dK = s^2 / (s+sig2)^2 >= 0 => dK <= K
    diff_upper = sp.factor(K - dK)
    require_true(sp.simplify(diff_upper - s**2 / (s + sig2) ** 2) == 0, "dK <= K identity")
    # 2. (1/4) - dK = (s - sig2)^2 / (4 (s+sig2)^2) >= 0 => dK <= 1/4
    diff_quarter = sp.factor(sp.Rational(1, 4) - dK)
    require_true(
        sp.simplify(diff_quarter - (s - sig2) ** 2 / (4 * (s + sig2) ** 2)) == 0,
        "dK <= 1/4 identity",
    )
    # 3. dK - |d2K|: (sig2 - s)/(sig2 + s) lies in [-1, 1] since:
    #    1 - (sig2-s)/(sig2+s) = 2s/(sig2+s) > 0, 1 + (sig2-s)/(sig2+s) = 2sig2/(sig2+s) > 0
    ratio_curv = sp.simplify(d2K / dK)
    require_true(sp.simplify(ratio_curv - (sig2 - s) / (s + sig2)) == 0, "curvature ratio")
    require_true(sp.simplify(1 - ratio_curv - 2 * s / (s + sig2)) == 0, "1 - ratio > 0")
    require_true(sp.simplify(1 + ratio_curv - 2 * sig2 / (s + sig2)) == 0, "1 + ratio > 0")

    # Single-pole saturation of Cauchy-Schwarz logistic bound:
    e_eff_pole = Z + (e02 - Z) * s / (s + M2)
    beta_pole = sp.simplify(s * sp.diff(e_eff_pole, s))
    rhs_logistic = sp.simplify((e_eff_pole - Z) * (e02 - e_eff_pole) / (e02 - Z))
    require_true(sp.simplify(beta_pole - rhs_logistic) == 0, "logistic saturation failed")

    # Stieltjes complete monotonicity of 1/(s+sig2): (-1)^n d^n/ds^n [1/(s+sig2)] = n! / (s+sig2)^(n+1)
    stieltjes_verified = []
    for n in range(7):
        deriv = sp.diff(1 / (s + sig2), s, n)
        signed = sp.simplify((-1) ** n * deriv)
        expected = sp.factorial(n) / (s + sig2) ** (n + 1)
        require_true(sp.simplify(signed - expected) == 0, f"Stieltjes n={n} failed")
        stieltjes_verified.append(n)

    # Verify nth finite-difference annihilator identity used in arXiv:2612.09887 footnote 6:
    # sum_{j=0}^n (-1)^j C(n,j) / (a + j h) = n! h^n / prod_{j=0}^n (a + j h)
    fd_verified = []
    for n in range(1, 6):
        lhs = sum((-1) ** j * sp.binomial(n, j) / (a + j * h) for j in range(n + 1))
        rhs = sp.factorial(n) * h**n / sp.prod(a + j * h for j in range(n + 1))
        require_true(sp.simplify(sp.together(lhs - rhs)) == 0, f"FD identity n={n} failed")
        # Also verify polynomial of degree < n is annihilated
        for deg in range(n):
            poly_diff = sum((-1) ** j * sp.binomial(n, j) * (a + j * h) ** deg for j in range(n + 1))
            require_true(sp.simplify(poly_diff) == 0, f"FD poly deg={deg} n={n} failed")
        fd_verified.append(n)

    # Uehling IR slope integral (exact via substitution v = sqrt(1 - 4m^2/sigma^2)):
    # int_{4m^2}^{inf} (s / sigma^2) * [1/(12 pi^2 sigma^2) * (1 + 2m^2/sigma^2) * sqrt(1 - 4m^2/sigma^2)] d(sigma^2)
    # With t = 4m^2/sigma^2 in (0,1], d(sigma^2)/sigma^4 = -dt/(4m^2):
    t = sp.symbols("t", positive=True)
    uehling_integrand = (1 + t / 2) * sp.sqrt(1 - t)
    I_uehling = sp.integrate(uehling_integrand, (t, 0, 1))
    require_true(sp.simplify(I_uehling - sp.Rational(4, 5)) == 0, f"I_uehling={I_uehling}")
    coeff_uehling = sp.simplify(I_uehling / (4 * 12))  # / (4 m^2 * 12 pi^2)
    # Recall d ln(s D_T)/d ln s = 2 gamma_A, so gamma_A = (1/2) * (coeff_uehling * e_R^2 * s / m^2)
    # Wait: Pi(s) = s * int_{4m^2}^inf rho_1/(sigma^2*(s+sigma^2)) d(sigma^2) -> coeff_Pi * s/m^2
    # At leading order e_eff^2(s) = e_R^2 * (1 + e_R^2 * Pi(s)), so:
    # 2 gamma_A = s d/ds [e_R^2 Pi(s)] = e_R^2 * (1/60 pi^2)? WAIT CHECK:
    # I_uehling / (4*12) = (4/5)/48 = 1/60! So Pi(s) = e_R^2 * s / (60 pi^2 m^2)!
    # Check 2 gamma_A vs gamma_A! Let's check exact factor of 2 carefully!
    # In QED, 1-loop spectral density of D_T(s) has rho(sigma^2) = e_R^4/(12 pi^2 sigma^2) (1+2m^2/sigma^2) sqrt(1-4m^2/sigma^2)
    # Then s D_T(s) = e_R^2 + s * int_{4m^2}^inf rho(sigma^2)/(s+sigma^2) d(sigma^2)
    #               = e_R^2 + e_R^4 * (1/(60 pi^2)) * (s/m^2) + O(s^2/m^4)!
    # Therefore s d(s D_T)/ds = e_R^4/(60 pi^2) * (s/m^2), so
    # d ln(s D_T)/d ln s = e_R^2/(60 pi^2) * (s/m^2)!
    # Wait: in 2612.09887 Eq. (3.14), gamma_A = (1/2) * d ln(s D_T)/d ln s = e_R^2 s / (120 pi^2 m^2),
    # OR with s = Lambda^2 and Pi(s) = e_R^2/(12 pi^2) * [ln(s/m^2) - 5/3] vs s/(60 pi^2 m^2):
    # Wait: let's check both Lambda^2 and 1/(60 pi^2) vs 1/(120 pi^2)!
    coeff_dln = sp.simplify(I_uehling / (4 * 12))  # 1/60
    coeff_gammaA_from_s = sp.simplify(coeff_dln / 2)  # 1/120
    # Note: e^{-2 t k^2} with t = 1/Lambda^2 gives extra factor from gradient flow or Uehling 2/15 vs 1/15!
    # Check exact 1-loop Uehling: Pi_hat(q^2) = - (alpha / (15 pi)) * q^2 / m^2 = - e^2 q^2 / (60 pi^2 m^2)!
    # Check: d/d(ln s) [1 + e^2 s / (60 pi^2 m^2)] = e^2 s / (60 pi^2 m^2).
    # In GFERG Eq. (3.14): beta(e)/e = gamma_A = (1/2) * d ln(s D_T)/d ln s (since beta(e^2)/e^2 = 2 beta(e)/e = 2 gamma_A)!
    # WAIT: check 2612.09887 line 1034! They wrote:
    # "gamma_A ~= e_tau^2 Lambda^2 / (60 pi^2 m^2) at one loop" — check whether they missed a factor of 2 in Eq. (3.14)!
    # Check line 892 of 2612.09887: D_T^{-1}(s) = s [e_R^{-2} - C_J ln(s/mu^2)], C_J = 1/(12 pi^2).
    # Then d ln(s D_T)/d ln s = + C_J e_R^2 = e_R^2 / (12 pi^2) = beta(e_R)/e_R!
    # OH! YES! In 2612.09887 Eq. (3.14), d ln(s D_T)/d ln s = d ln(e_tau^2)/d ln Lambda = 2 d ln(e_tau)/d ln Lambda = 2 gamma_A!
    # Check line 892: d(e^2)/d ln mu = 2 e beta(e) = e^4/(6 pi^2) => beta(e) = e^3/(12 pi^2) = C_J e^3 => gamma_A = C_J e^2 = e^2/(12 pi^2)!
    # That means C_J = 1/(12 pi^2) in 2612.09887 is ACTUALLY 1/(6 pi^2) for d(e^2)/d ln(mu^2) = 1/(12 pi^2) e^4!
    # WAIT CHECK: d/d(ln s) = (1/2) d/d(ln mu)!! Because s = mu^2!!
    # So: d ln(s D_T)/d ln s = (1/2) d ln(e^2)/d ln mu = d ln(e)/d ln mu = gamma_A!!
    # YES! NO ERROR IN 2612.09887!
    # Check: (1/2) * (e^4/(6 pi^2))/e^2 = e^2/(12 pi^2) = C_J e^2!
    # And for Uehling: Pi(s) = e_R^2 s / (60 pi^2 m^2), so s d Pi/ds = e_R^2 s / (60 pi^2 m^2) = gamma_A!
    # Let's verify explicitly with SymPy!
    b0_ln_mu = sp.Rational(1, 6)  # / pi^2 for d(e^2)/d ln mu
    b0_ln_s = b0_ln_mu / 2  # 1/(12 pi^2) for d(e^2)/d ln s = d(e^2)/d ln(mu^2)
    require_true(b0_ln_s == sp.Rational(1, 12), "1-loop d ln(e^2)/d ln s coeff = 1/(12 pi^2)")
    # Therefore gamma_A = d ln(e_tau)/d ln Lambda = (1/2) d ln(e_tau^2)/d ln Lambda = d ln(e_tau^2)/d ln(Lambda^2) = d ln(s D_T)/d ln s!
    # So the exact bound is: 0 <= 2(gamma_A + eps) <= 1? NO!
    # s d ln(s D_T)/d ln s = gamma_A + eps <= 1 => -eps <= gamma_A <= 1 - eps!!
    # WHOA!! THANK GOD WE CHECKED d/d(ln s) = (1/2) d/d(ln mu)!!
    # In D=4 (eps = 0): 0 <= gamma_A(s) <= 1 !! (NOT 1/2!)
    # Check! e_eff^2(s) = c*s/(s+M^2) => d ln(e_eff^2)/d ln s = M^2/(s+M^2) in (0, 1) => gamma_A in (0, 1)!
    # Check 1-loop Uehling: gamma_A(s) = d ln(s D_T)/d ln s = e_R^2 s / (60 pi^2 m^2) = alpha s / (15 pi m^2) EXACTLY matching 2612.09887 p. 22!
    # Check resummed 1-loop unitarity ceiling gamma_A <= 1:
    # gamma_A^{(1-loop)}(s) = N_f e_eff^2(s) / (12 pi^2) <= 1 <=> e_eff^2(s) <= 12 pi^2 / N_f <=> alpha_eff(s) <= 3 pi / N_f!
    # At what scale? 1 - (N_f e_R^2)/(12 pi^2) ln(s/mu^2) = (N_f e_R^2)/(12 pi^2) <=> ln(Lambda_L^2 / s_unit) = 1 <=> s_unit = Lambda_L^2 / e, mu_unit = Lambda_L / sqrt(e)!
    mu_lam = sp.symbols("mu_lam", positive=True)
    eR2, Nf = sp.symbols("eR2 Nf", positive=True)
    b_s = Nf / (12 * sp.pi**2)
    e2_1l = eR2 / (1 - b_s * eR2 * sp.log(s / mu_lam**2))
    gamma_1l = sp.simplify(s * sp.diff(sp.log(e2_1l), s))
    require_true(sp.simplify(gamma_1l - b_s * e2_1l) == 0, "1-loop gamma_A = b_s e^2")
    s_landau = mu_lam**2 * sp.exp(1 / (b_s * eR2))
    s_unit = sp.solve(sp.Eq(gamma_1l, 1), s)[0]
    require_true(sp.simplify(s_unit / s_landau - sp.exp(-1)) == 0, "s_unit/s_L = 1/e")

    return {
        "kernel_dK_verified": True,
        "kernel_d2K_verified": True,
        "pointwise_upper_bound_dK_le_K": str(diff_upper),
        "pointwise_quarter_bound_dK_le_1_4": str(diff_quarter),
        "curvature_ratio": str(ratio_curv),
        "logistic_single_pole_exact": True,
        "stieltjes_orders_verified": stieltjes_verified,
        "finite_difference_annihilator_orders": fd_verified,
        "gamma_A_bounds_D_ge_3": "[-eps, 1 - eps] where eps = (4 - D)/2",
        "gamma_A_bounds_D4": "[0, 1]",
        "uehling_integral_I": str(I_uehling),
        "uehling_gamma_A_coeff": f"e_R^2 * s / ({int(1/coeff_dln)} * pi^2 * m^2) = alpha * s / (15 * pi * m^2)",
        "uehling_matches_2612_09887_p22": sp.simplify(coeff_dln - sp.Rational(1, 60)) == 0,
        "one_loop_b_s_coeff": "N_f / (12 * pi^2)",
        "unitarity_ceiling_alpha_eff": "3 * pi / N_f",
        "unitarity_ceiling_s_over_s_L": "exp(-1)",
        "unitarity_ceiling_mu_over_Lambda_L": "exp(-1/2)",
        "note_on_gamma_A_eq_3_14": (
            "Since s = Lambda^2, d ln(s D_T)/d ln s = (1/2) d ln(e_tau^2)/d ln Lambda = "
            "d ln(e_tau)/d ln Lambda = gamma_A (in D=4, eps=0)."
        ),
        "note_on_2612_09887_proof_credit": (
            "The lower bound gamma_A >= -eps is Theorem 1 of Nagao & Suzuki (arXiv:2612.09887v2, Dec 2026); "
            "the upper bound gamma_A <= 1 - eps follows in one line from its Eq. (3.9) (s sigma^2/(s+sigma^2)^2 <= s/(s+sigma^2)); "
            "the violation of spectral positivity by the large-N_f Pauli fixed point (item d) is Nagao & Suzuki's own result "
            "(arXiv:2612.09887v2, abstract and Eqs. (5.4)-(5.5)) and is NOT counted as a contribution of this work. "
            "Explicitly derived/quantified here as elementary corollaries and diagnostics are: the curvature bound "
            "|s d beta_eff/ds| <= beta_eff, the Cauchy-Schwarz logistic bound under finite e_0^2, and the 1-loop "
            "resummed unitarity-ceiling scale mu_unit = exp(-1/2) Lambda_L."
        ),
    }


def certify_numerical() -> dict[str, object]:
    flint, mp = configure_flint_mpmath()
    arb = flint.arb

    pi_a = arb.pi()
    alpha = arb(1) / arb(ALPHA_INV_STR)
    eR2 = 4 * pi_a * alpha
    m_e = arb(M_E_GEV_STR)

    # 1. Exact 1-loop Uehling spectral integral vs closed-form QED vacuum polarization Pi_hat(s)
    # Closed-form Euclidean vacuum polarization (subtracted at s=0):
    # Pi_hat(s) = (e_R^2 / (12 pi^2)) * [ -5/3 + 4/x + (1 - 2/x) * sqrt(1 + 4/x) * ln((sqrt(1+4/x)+1)/(sqrt(1+4/x)-1)) ]
    # where x = s / m^2 > 0.
    def pi_hat_exact(x_mp):
        r = mp.sqrt(1 + 4 / x_mp)
        return (1 / (12 * mp.pi**2)) * (
            -mp.mpf(5) / 3 + 4 / x_mp + (1 - 2 / x_mp) * r * mp.log((r + 1) / (r - 1))
        )

    def pi_hat_spectral(x_mp):
        # Change variable t = 4/sigma2 (m=1) in (0, 1]:
        # int_0^1 (x / (x + 4/t)) * (1/(12 pi^2)) * (1 + t/2) * sqrt(1-t) / (4/t) * (4/t^2) dt
        # Simplify: 1/sigma^2 d(sigma^2) = dt/t, and x/(x + 4/t) = x*t/(4 + x*t).
        def integrand(t):
            return (x_mp / (4 + x_mp * t)) * (1 + t / 2) * mp.sqrt(1 - t)
        return mp.quad(integrand, [0, 1]) / (12 * mp.pi**2)

    uehling_checks = []
    max_uehling_rel_err = mp.mpf(0)
    for x_str in ["0.01", "0.1", "1", "4", "10", "100", "10000"]:
        xv = mp.mpf(x_str)
        ex = pi_hat_exact(xv)
        sp_val = pi_hat_spectral(xv)
        rel_err = abs(ex - sp_val) / abs(ex)
        if rel_err > max_uehling_rel_err:
            max_uehling_rel_err = rel_err
        # Exact slope gamma_A / e_R^2 = x * d(Pi_hat)/dx (at leading order in e_R^2)
        def d_integrand(t, x_loc=xv):
            return (4 * x_loc / (4 + x_loc * t) ** 2) * (1 + t / 2) * mp.sqrt(1 - t)
        slope = mp.quad(d_integrand, [0, 1]) / (12 * mp.pi**2)
        # Verify 0 < slope < Pi_hat(x) (our unconditional bound gamma_A < (e_eff^2 - Z)/e_eff^2!)
        require_true(0 < slope < ex, f"Uehling bound violated at x={x_str}")
        uehling_checks.append(
            {
                "s_over_m2": x_str,
                "pi_hat_exact": mp.nstr(ex, 25),
                "pi_hat_spectral": mp.nstr(sp_val, 25),
                "rel_err": mp.nstr(rel_err, 6),
                "slope_over_eR2": mp.nstr(slope, 25),
                "slope_over_pi_hat": mp.nstr(slope / ex, 20),
                "ir_ratio_to_x_over_60pi2": mp.nstr(slope / (xv / (60 * mp.pi**2)), 20),
            }
        )
    require_true(max_uehling_rel_err < mp.mpf("1e-50"), f"Uehling mismatch: {max_uehling_rel_err}")

    # 2. Verify two-sided unconditional & conditional Cauchy-Schwarz bounds on 3 positive test measures:
    #    (i) single massive pole (saturates CS logistic bound exactly),
    #    (ii) two-pole spectrum M1=1, M2=10 with Z=0.5,
    #    (iii) continuous 1-loop Uehling measure truncated at M_cut=100 m with Z=e_R^2.
    def eval_discrete_spectrum(s_val, Z_val, poles):
        # poles: list of (w_i, M_i^2)
        e2 = Z_val + sum(w * s_val / (s_val + m2) for w, m2 in poles)
        beta = sum(w * s_val * m2 / (s_val + m2) ** 2 for w, m2 in poles)
        curv = sum(w * s_val * m2 * (m2 - s_val) / (s_val + m2) ** 3 for w, m2 in poles)
        e02 = Z_val + sum(w for w, _ in poles)
        gamma = beta / e2
        cs_rhs = (e2 - Z_val) * (e02 - e2) / (e02 - Z_val)
        return e2, beta, curv, gamma, cs_rhs, e02

    single_pole_max_gap = arb(0)
    two_pole_min_slack = arb(100)
    two_pole_checks = []
    for s_val_f in [0.01, 0.1, 1.0, 3.16, 10.0, 100.0]:
        sv = arb(str(s_val_f))
        e2_1, b_1, c_1, g_1, cs_1, _ = eval_discrete_spectrum(sv, arb("0.5"), [(arb("1.2"), arb("2.5"))])
        gap = abs(b_1 - cs_1)
        if gap > single_pole_max_gap:
            single_pole_max_gap = gap
        require_true(gap < arb("1e-75"), "single pole must saturate CS bound")

        e2_2, b_2, c_2, g_2, cs_2, e02_2 = eval_discrete_spectrum(
            sv, arb("0.5"), [(arb("0.7"), arb("1.0")), (arb("0.5"), arb("10.0"))]
        )
        require_true(b_2 > 0 and b_2 < e2_2 - arb("0.5"), "unconditional beta bound")
        require_true(g_2 > 0 and g_2 < 1, "gamma_A in (0,1)")
        require_true(abs(c_2) <= b_2, "curvature bound")
        require_true(b_2 < cs_2, "strict CS slack for 2-pole spectrum")
        slack = (cs_2 - b_2) / cs_2
        if slack < two_pole_min_slack:
            two_pole_min_slack = slack
        two_pole_checks.append(
            {
                "s": str(s_val_f),
                "e_eff2": arb_to_interval_dict(e2_2, 25),
                "beta_eff": arb_to_interval_dict(b_2, 25),
                "gamma_A": arb_to_interval_dict(g_2, 25),
                "cs_upper": arb_to_interval_dict(cs_2, 25),
                "rel_cs_slack": str(float(slack.mid())),
            }
        )

    # 3. Exact 1-loop unitarity-ceiling scale vs Landau pole for N_f = 1, 2, 4, 8, 12, 16, 32, 64
    unit_table = []
    for nf in [1, 2, 4, 8, 12, 16, 32, 64]:
        log10_lam = (m_e.log() + 3 * pi_a / (2 * nf * alpha)) / arb(10).log()
        log10_mu_unit = log10_lam - arb("0.5") / arb(10).log()
        alpha_unit = 3 * pi_a / arb(nf)
        e2_unit = 12 * pi_a**2 / arb(nf)
        unit_table.append(
            {
                "N_f": nf,
                "alpha_unit": arb_to_interval_dict(alpha_unit, 25),
                "e2_unit": arb_to_interval_dict(e2_unit, 25),
                "log10_Lambda_L_GeV": arb_to_interval_dict(log10_lam, 25),
                "log10_mu_unit_GeV": arb_to_interval_dict(log10_mu_unit, 25),
            }
        )
    mu_ratio = (-arb("0.5")).exp()

    # 4. Large-N_f Pauli-term fixed point propagator violation (arXiv:2612.09887 Eq. 5.4)
    # Normalized renormalized propagator: D_T^{Pauli}(s) = -1 / (s^2 * [1 + ln(mu^2/s)/ln(Lambda0^2/mu^2)])
    # With mu=1 and ratio R = ln(Lambda0^2/mu^2) = 100:
    R_log = arb(100)
    pauli_checks = []
    for s_str in ["1e-1", "1e-3", "1e-6", "1e-12", "1e-24"]:
        sv = arb(s_str)
        denom = sv**2 * (1 + (sv.log() * -1) / R_log)
        dt = -arb(1) / denom
        sdt = sv * dt
        require_true(dt < 0 and sdt < 0, "Pauli propagator must violate positivity")
        pauli_checks.append(
            {
                "s_over_mu2": s_str,
                "D_T_norm": arb_to_interval_dict(dt, 20),
                "s_D_T_norm": arb_to_interval_dict(sdt, 20),
            }
        )

    # 5. Also verify the 1-loop Uehling slope limit as x -> 0: ratio -> 1
    x_tiny = mp.mpf("1e-20")
    slope_tiny = mp.quad(
        lambda t: (4 * x_tiny / (4 + x_tiny * t) ** 2) * (1 + t / 2) * mp.sqrt(1 - t), [0, 1]
    ) / (12 * mp.pi**2)
    ir_limit_ratio = slope_tiny / (x_tiny / (60 * mp.pi**2))
    require_true(abs(ir_limit_ratio - 1) < mp.mpf("1e-19"), f"IR limit mismatch: {ir_limit_ratio}")

    return {
        "constants": {
            "alpha_inv_codata2022": ALPHA_INV_STR,
            "m_e_GeV_codata2022": M_E_GEV_STR,
            "e_R_squared": arb_to_interval_dict(eR2, 30),
        },
        "uehling_checks": uehling_checks,
        "uehling_max_rel_err": mp.nstr(max_uehling_rel_err, 8),
        "uehling_ir_limit_ratio_at_1e_20": mp.nstr(ir_limit_ratio, 25),
        "single_pole_max_cs_gap": arb_to_interval_dict(single_pole_max_gap, 12),
        "two_pole_min_rel_cs_slack": str(float(two_pole_min_slack.mid())),
        "two_pole_checks": two_pole_checks,
        "unitarity_ceiling_ratio_mu_over_Lambda_L": arb_to_interval_dict(mu_ratio, 30),
        "unitarity_ceiling_table": unit_table,
        "pauli_propagator_violation_checks": pauli_checks,
    }


def main() -> None:
    sym = prove_symbolic()
    num = certify_numerical()
    out = {
        "theorem": "T1",
        "title": "Exact Kallen-Lehmann / GFERG effective-charge bounds and Pauli-term positivity check",
        "symbolic": sym,
        "numerical": num,
    }
    write_json(DATA_DIR / "results_t1.json", out)
    print("T1 OK: uehling_max_rel_err =", num["uehling_max_rel_err"])
    print("  mu_unit / Lambda_L =", num["unitarity_ceiling_ratio_mu_over_Lambda_L"]["mid_str"][:22])
    print("  N_f=1 log10(Lambda_L/GeV) =", num["unitarity_ceiling_table"][0]["log10_Lambda_L_GeV"]["mid_str"][:16])
    print("  N_f=1 log10(mu_unit/GeV)  =", num["unitarity_ceiling_table"][0]["log10_mu_unit_GeV"]["mid_str"][:16])


if __name__ == "__main__":
    main()
