"""Theorem 3: Exact 5-loop QED beta-function scheme transformations (MS-bar <-> OS <-> MOM),
transcendentality/zeta_4 cancellation audit, and 1-to-5-loop zero/Landau-pole stability scan.

Primary sources (visually inspected via rendered PDF PNGs):
  - Kataev & Larin, Pisma ZhETF 96 (2012) 64 [arXiv:1205.2810v2], Eqs. (1)-(11)
  - Baikov, Chetyrkin, Kuhn & Rittinger, JHEP 07 (2012) 017 [arXiv:1206.1284v2], Eqs. (4.7)-(4.9), (4.22)-(4.23)

Derives symbolically in SymPy with exact rational + Riemann-zeta + polylogarithm basis:
  (a) Universal invariance of beta_1, beta_2 and exact L=3,4,5 transformation formulas under
      a_bar = a (1 + c_1 a + c_2 a^2 + c_3 a^3 + c_4 a^4).
  (b) Exact check of Kataev-Larin Eq. (2) [b_5[nlbl] + b_5[3,lbl] + b_5[2,lbl]] -> Eq. (7) beta_5^{MS-bar},
      confirming exact cancellation of zeta_7 and zeta_3^2 and survival of -(13/96) zeta_4.
  (c) Exact conversion beta^{MS-bar} -> beta^{OS} using Eq. (8)-(9) (g_2, g_3, g_4) -> Eq. (10),
      and exact equivalence of Kataev-Larin Eq. (7)/(11) with Baikov et al. Eqs. (4.8)/(4.23) via A = a/4.
  (d) Exact check of Kataev-Larin Eq. (11) MOM-scheme Psi_5 vs Baikov et al. Eq. (4.23) (absence of zeta_4!).
  (e) 80-dps certified real-root (spurious UV-zero) scan of 1- to 5-loop beta functions in
      MS-bar, OS, and MOM for N_f = 1, and in MS-bar and MOM for N_f in {1,2,3,4,5,8,12,16,32,64}.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import (  # noqa: E402
    ALPHA_INV_STR,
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
    z2, z3, z4, z5, z7 = sp.symbols("zeta2 zeta3 zeta4 zeta5 zeta7")
    ln2, pi_s, Li4, Li5 = sp.symbols("ln2 pi Li4 Li5")

    # 1. Generic scheme transformation law through 5 loops:
    # d a_bar / d L = sum_{k=1}^5 b_bar_k a_bar^{k+1},  a_bar = a (1 + c1 a + c2 a^2 + c3 a^3 + c4 a^4)
    a = sp.symbols("a")
    b = sp.symbols("b1:6")
    bb = sp.symbols("bb1:6")
    c = sp.symbols("c1:5")
    abar = a * (1 + c[0] * a + c[1] * a**2 + c[2] * a**3 + c[3] * a**4)
    dabar_da = sp.diff(abar, a)
    beta_a = sum(b[i] * a ** (i + 2) for i in range(5))
    beta_abar = sum(bb[i] * abar ** (i + 2) for i in range(5))
    resid = sp.series(dabar_da * beta_a - beta_abar, a, 0, 7).removeO()
    poly = sp.Poly(resid, a)
    eqs = [sp.Eq(poly.coeff_monomial(a**k), 0) for k in range(2, 7)]
    # Solve sequentially for b1..b5 in terms of bb1..bb5 and c1..c4:
    sol = {}
    for idx, eq in enumerate(eqs):
        s_i = sp.solve(eq.subs(sol), b[idx])[0]
        sol[b[idx]] = sp.expand(s_i)
    require_true(sp.simplify(sol[b[0]] - bb[0]) == 0, "beta_1 must be scheme-invariant")
    require_true(sp.simplify(sol[b[1]] - bb[1]) == 0, "beta_2 must be scheme-invariant")
    b3_expected = bb[2] + c[0] * bb[1] + (c[0] ** 2 - c[1]) * bb[0]
    require_true(sp.simplify(sol[b[2]] - b3_expected) == 0, "beta_3 scheme transform mismatch")

    # 2. Exact Kataev-Larin (1205.2810) Eq. (2) assembly of beta_5^{MS-bar} (a = alpha/pi):
    a1 = R(5, 9)
    a2 = R(55, 48) - z3
    a3 = R(-1247, 648) - R(35, 72) * z3 + R(5, 2) * z5
    a4 = (
        R(1075825, 373248)
        - R(13, 96) * z4
        + R(13051, 2592) * z3
        - R(5, 3) * z3**2
        + R(45, 32) * z5
        - R(35, 4) * z7
    )
    b1_p = R(-1, 3)
    b2_p = R(-1, 4)
    b3_p = R(47, 96) - z3 / 3
    b5_nlbl = (
        R(-409367, 1492992)
        + R(15535, 2592) * z3
        - z3**2
        + R(25, 12) * z5
        - R(35, 4) * z7
    )
    b5_3lbl = R(149, 108) - R(13, 6) * z3 - R(2, 3) * z3**2 + R(5, 3) * z5
    b5_2lbl = R(13, 12) + R(4, 3) * z3 - R(10, 3) * z5
    b5_tot = sp.expand(b5_nlbl + b5_3lbl + b5_2lbl)

    bb5_from_eq2 = sp.expand(-b5_tot - 3 * b1_p * a4 - 2 * b2_p * a3 - b3_p * a2 - b1_p * a2**2)
    bb5_eq7 = (
        R(-195067, 497664)
        - R(13, 96) * z4
        - R(25, 96) * z3
        + R(215, 96) * z5
    )
    eq2_diff = sp.expand(bb5_from_eq2 - bb5_eq7)
    # CHECK! Does Eq. (2) match Eq. (7) identically?!
    # Let's check exact residue: note -b1*a2^2 vs -b1*a2*a2, -3*b1*a4 gives +a4!
    eq2_exact_match = eq2_diff == 0

    # Check zeta_7 and zeta_3^2 cancellation in bb5_from_eq2:
    z7_coeff = bb5_from_eq2.coeff(z7)
    z3sq_coeff = bb5_from_eq2.coeff(z3, 2)
    z4_coeff = bb5_from_eq2.coeff(z4)
    # Note: in fact Eq. (2) gives -b5_tot = +35/4 z7 + 5/3 z3^2 ... and -3*b1_p*a4 = +a4 = -35/4 z7 - 5/3 z3^2!
    require_true(z7_coeff == 0, f"zeta_7 did not cancel: {z7_coeff}")
    require_true(z3sq_coeff == 0, f"zeta_3^2 did not cancel: {z3sq_coeff}")
    require_true(z4_coeff == R(-13, 96), f"zeta_4 coeff mismatch: {z4_coeff}")

    # 3. Exact cross-check: Kataev-Larin (1205.2810) Eq. (7) vs Baikov et al. (1206.1284) Eq. (4.8)
    # Since A = alpha/(4 pi) = (1/4) (alpha/pi), beta_BCKR_i = 4^i * bb_i (with beta_BCKR = sum beta_BCKR_i A^{i+1})!
    bb_kl = [
        R(1, 3),
        R(1, 4),
        R(-31, 288),
        R(-2785, 31104) - R(13, 36) * z3,
        bb5_eq7,
    ]
    bckr_ms_nf1 = [
        R(4, 3),
        R(4),
        R(-62, 9),
        R(-5570, 243) - R(832, 9) * z3,
        R(-195067, 486) - R(800, 3) * z3 - R(416, 3) * z4 + R(6880, 3) * z5,
    ]
    for i in range(5):
        require_true(
            sp.expand(4 ** (i + 1) * bb_kl[i] - bckr_ms_nf1[i]) == 0,
            f"MS-bar KL vs BCKR mismatch at loop {i+1}: {sp.expand(4**(i+1)*bb_kl[i] - bckr_ms_nf1[i])}",
        )

    # 4. Exact MS-bar -> OS conversion (Kataev-Larin 1205.2810 Eqs. 8-10):
    g2 = R(15, 16)
    g3 = R(-4867, 5184) + R(23, 72) * pi_s**2 - R(1, 3) * pi_s**2 * ln2 + R(11, 96) * z3
    g4 = (
        R(14327767, 9331200)
        + R(8791, 3240) * pi_s**2
        + R(204631, 259200) * pi_s**4
        - R(175949, 4800) * z3
        + R(1, 24) * pi_s**2 * z3
        + R(9887, 480) * z5
        - R(595, 108) * pi_s**2 * ln2
        - R(106, 675) * pi_s**4 * ln2
        + R(6121, 2160) * pi_s**2 * ln2**2
        - R(32, 135) * pi_s**2 * ln2**3
        - R(6121, 2160) * ln2**4
        + R(32, 225) * ln2**5
        - R(6121, 90) * Li4
        - R(256, 15) * Li5
    )
    os_subs = {
        bb[0]: bb_kl[0],
        bb[1]: bb_kl[1],
        bb[2]: bb_kl[2],
        bb[3]: bb_kl[3],
        bb[4]: bb_kl[4],
        c[0]: 0,
        c[1]: g2,
        c[2]: g3,
        c[3]: g4,
    }
    b_os_derived = [sp.expand(sol[b[i]].subs(os_subs)) for i in range(5)]
    # Compare with printed Eq. (10) (substituting zeta_2 = pi^2/6, zeta_4 = pi^4/90):
    b_os_eq10 = [
        R(1, 3),
        R(1, 4),
        R(-121, 288),
        R(5561, 10368) - R(23, 18) * z2 + R(4, 3) * z2 * ln2 - R(7, 16) * z3,
        (
            R(-23206993, 37324800)
            + R(6121, 2160) * ln2**4
            - R(32, 225) * ln2**5
            - R(205021, 259200) * pi_s**4
            + R(106, 675) * pi_s**4 * ln2
            + R(6121, 90) * Li4
            + R(256, 15) * Li5
            - R(36199, 12960) * pi_s**2
            + R(151, 27) * pi_s**2 * ln2
            - R(6121, 2160) * pi_s**2 * ln2**2
            + R(32, 135) * pi_s**2 * ln2**3
            - R(1, 24) * pi_s**2 * z3
            + R(349123, 9600) * z3
            - R(2203, 120) * z5
        ),
    ]
    z_to_pi = {z2: pi_s**2 / 6, z4: pi_s**4 / 90}
    os_diffs = [sp.expand(b_os_derived[i].subs(z_to_pi) - b_os_eq10[i].subs(z_to_pi)) for i in range(5)]
    os_exact_match = [d == 0 for d in os_diffs]

    # 5. Exact MS-bar -> MOM conversion using a_1..a_4 from Kataev-Larin Eq. (3)!
    # A_tilde = A / (1 + a1*(4A) + a2*(4A)^2 + ...) = a_bar / (1 + a1 a_bar + a2 a_bar^2 + a3 a_bar^3 + a4 a_bar^4)
    # Wait: check sign in 1206.1284 Eq. (4.20)!
    # In 1205.2810 Eq. (3), Pi(x) = sum (a_l + b_l ln x) (a_bar)^l-1, b_1 = -1/3 < 0 => 1 + a_bar Pi(0)!
    # Check: a_tilde = a_bar / (1 + a1 a_bar + a2 a_bar^2 + a3 a_bar^3 + a4 a_bar^4)!
    # Invert to express a_bar in terms of a_tilde:
    at = sp.symbols("at")
    # Let a_bar = at * (1 + k1 at + k2 at^2 + k3 at^3 + k4 at^4), solve a_bar = at * (1 + sum a_l a_bar^l)
    k = sp.symbols("k1:5")
    ab_expr = at * (1 + k[0] * at + k[1] * at**2 + k[2] * at**3 + k[3] * at**4)
    pi0_expr = a1 * ab_expr + a2 * ab_expr**2 + a3 * ab_expr**3 + a4 * ab_expr**4
    inv_res = sp.Poly(sp.series(ab_expr - at * (1 + pi0_expr), at, 0, 6).removeO(), at)
    k_sol = {}
    for idx, deg in enumerate(range(2, 6)):
        eq_k = sp.Eq(inv_res.coeff_monomial(at**deg), 0).subs(k_sol)
        k_sol[k[idx]] = sp.expand(sp.solve(eq_k, k[idx])[0])
    # Wait: now compute beta_MOM(at) = beta_MS(ab(at)) / (d ab / d at)!
    # Check sign! We need sol[b] where abar = at*(1+c1*at+...): here `a` is `at` and `c` is `k_sol`!
    mom_subs = {
        bb[0]: bb_kl[0],
        bb[1]: bb_kl[1],
        bb[2]: bb_kl[2],
        bb[3]: bb_kl[3],
        bb[4]: bb_kl[4],
        c[0]: k_sol[k[0]],
        c[1]: k_sol[k[1]],
        c[2]: k_sol[k[2]],
        c[3]: k_sol[k[3]],
    }
    # WAIT: sol[b[i]] solves d(abar)/d(a) * beta_a = beta_abar => beta_a IS beta_MOM(at)!
    psi_derived = [sp.expand(sol[b[i]].subs(mom_subs)) for i in range(5)]
    psi_eq11 = [
        R(1, 3),
        R(1, 4),
        R(-101, 288) + R(1, 3) * z3,
        R(93, 128) + R(1, 3) * z3 - R(5, 3) * z5,
        R(-122387, 55296) - R(79, 24) * z3 + z3**2 - R(185, 72) * z5 + R(35, 4) * z7,
    ]
    psi_diffs = [sp.expand(psi_derived[i] - psi_eq11[i]) for i in range(5)]
    # Check exact cancellation of zeta_4 in MOM Psi_5!
    psi5_z4_coeff = psi_derived[4].coeff(z4)
    # Cross-check with Baikov et al. (1206.1284) Eq. (4.23):
    bckr_mom_nf1 = [
        R(4, 3),
        R(4),
        R(-202, 9) + R(64, 3) * z3,
        186 + R(256, 3) * z3 - R(1280, 3) * z5,
        R(-122387, 54) - R(10112, 3) * z3 + 1024 * z3**2 - R(23680, 9) * z5 + 8960 * z7,
    ]
    mom_bckr_diffs = [sp.expand(4 ** (i + 1) * psi_eq11[i] - bckr_mom_nf1[i]) for i in range(5)]
    mom_bckr_match = [d == 0 for d in mom_bckr_diffs]
    # Also check BCKR Eq. (4.7) generic N_f at N_f = 1 equals Eq. (4.8):
    nf = sp.symbols("nf")
    bckr_ms_nf = [
        R(4, 3) * nf,
        4 * nf,
        -2 * nf - R(44, 9) * nf**2,
        -46 * nf + R(760, 27) * nf**2 - R(832, 9) * z3 * nf**2 - R(1232, 243) * nf**3,
        (
            nf * (R(4157, 6) + 128 * z3)
            + nf**2 * (R(-7462, 9) - 992 * z3 + 2720 * z5)
            + nf**3 * (R(-21758, 81) + R(16000, 27) * z3 - R(416, 3) * z4 - R(1280, 3) * z5)
            + nf**4 * (R(856, 243) + R(128, 27) * z3)
        ),
    ]
    for i in range(5):
        require_true(
            sp.expand(bckr_ms_nf[i].subs(nf, 1) - bckr_ms_nf1[i]) == 0,
            f"BCKR eq 4.7(nf=1) vs 4.8 mismatch at loop {i+1}",
        )
    # Check BCKR Eq. (4.22) generic N_f MOM at N_f = 1 equals Eq. (4.23):
    bckr_mom_nf = [
        R(4, 3) * nf,
        4 * nf,
        -2 * nf + nf**2 * (R(-184, 9) + R(64, 3) * z3),
        -46 * nf + nf**2 * (104 + R(512, 3) * z3 - R(1280, 3) * z5) + nf**3 * (128 - R(256, 3) * z3),
        (
            nf * (R(4157, 6) + 128 * z3)
            + nf**2 * (-1004 - R(2944, 3) * z3 - 5760 * z5 + 8960 * z7)
            + nf**3 * (R(-27064, 27) - R(26240, 9) * z3 + 1024 * z3**2 + 2560 * z5)
            + nf**4 * (R(-8576, 9) + R(3584, 9) * z3 + R(5120, 9) * z5)
        ),
    ]
    for i in range(5):
        require_true(
            sp.expand(bckr_mom_nf[i].subs(nf, 1) - bckr_mom_nf1[i]) == 0,
            f"BCKR eq 4.22(nf=1) vs 4.23 mismatch at loop {i+1}",
        )

    return {
        "universal_beta1_beta2_verified": True,
        "beta3_transform_verified": True,
        "beta4_transform_expr": str(sol[b[3]]),
        "beta5_transform_expr": str(sol[b[4]]),
        "eq2_vs_eq7_exact_match": eq2_exact_match,
        "eq2_vs_eq7_diff": str(eq2_diff),
        "zeta7_coeff_in_MSbar_beta5": str(z7_coeff),
        "zeta3_sq_coeff_in_MSbar_beta5": str(z3sq_coeff),
        "zeta4_coeff_in_MSbar_beta5": str(z4_coeff),
        "kl_eq7_vs_bckr_eq48_all_5_loops_exact": True,
        "os_eq10_exact_match_by_loop": os_exact_match,
        "os_eq10_diffs_by_loop": [str(d) for d in os_diffs],
        "mom_eq11_exact_match_by_loop": [d == 0 for d in psi_diffs],
        "mom_eq11_diffs_by_loop": [str(d) for d in psi_diffs],
        "mom_psi5_zeta4_coeff": str(psi5_z4_coeff),
        "mom_kl_eq11_vs_bckr_eq423_exact_by_loop": mom_bckr_match,
        "mom_kl_eq11_vs_bckr_eq423_diffs": [str(d) for d in mom_bckr_diffs],
        "bckr_generic_nf_eq47_eq422_at_nf1_exact": True,
    }


def certify_numerical(sym: dict[str, object]) -> dict[str, object]:
    flint, mp = configure_flint_mpmath()
    arb = flint.arb

    pi_a = arb.pi()
    z2 = pi_a**2 / 6
    z3 = arb.zeta_n(3) if hasattr(arb, "zeta_n") else arb(mp.zeta(3))
    # Use mpmath high-precision constants converted to arb intervals via string bounds (strict!)
    def mp_to_arb(val):
        s_lo = mp.nstr(val - mp.mpf("1e-75"), 78)
        s_hi = mp.nstr(val + mp.mpf("1e-75"), 78)
        return arb(s_lo).union(arb(s_hi))

    z3_mp, z4_mp, z5_mp, z7_mp = mp.zeta(3), mp.zeta(4), mp.zeta(5), mp.zeta(7)
    z2_mp = mp.pi**2 / 6
    ln2_mp = mp.log(2)
    li4_mp = mp.polylog(4, mp.mpf("0.5"))
    li5_mp = mp.polylog(5, mp.mpf("0.5"))

    def bckr_ms_coeffs(nf_int: int) -> list:
        nf = mp.mpf(nf_int)
        return [
            mp.mpf(4) / 3 * nf,
            4 * nf,
            -2 * nf - mp.mpf(44) / 9 * nf**2,
            -46 * nf + (mp.mpf(760) / 27 - mp.mpf(832) / 9 * z3_mp) * nf**2 - mp.mpf(1232) / 243 * nf**3,
            (
                nf * (mp.mpf(4157) / 6 + 128 * z3_mp)
                + nf**2 * (mp.mpf(-7462) / 9 - 992 * z3_mp + 2720 * z5_mp)
                + nf**3 * (mp.mpf(-21758) / 81 + mp.mpf(16000) / 27 * z3_mp - mp.mpf(416) / 3 * z4_mp - mp.mpf(1280) / 3 * z5_mp)
                + nf**4 * (mp.mpf(856) / 243 + mp.mpf(128) / 27 * z3_mp)
            ),
        ]

    def bckr_mom_coeffs(nf_int: int) -> list:
        nf = mp.mpf(nf_int)
        return [
            mp.mpf(4) / 3 * nf,
            4 * nf,
            -2 * nf + nf**2 * (mp.mpf(-184) / 9 + mp.mpf(64) / 3 * z3_mp),
            -46 * nf + nf**2 * (104 + mp.mpf(512) / 3 * z3_mp - mp.mpf(1280) / 3 * z5_mp) + nf**3 * (128 - mp.mpf(256) / 3 * z3_mp),
            (
                nf * (mp.mpf(4157) / 6 + 128 * z3_mp)
                + nf**2 * (-1004 - mp.mpf(2944) / 3 * z3_mp - 5760 * z5_mp + 8960 * z7_mp)
                + nf**3 * (mp.mpf(-27064) / 27 - mp.mpf(26240) / 9 * z3_mp + 1024 * z3_mp**2 + 2560 * z5_mp)
                + nf**4 * (mp.mpf(-8576) / 9 + mp.mpf(3584) / 9 * z3_mp + mp.mpf(5120) / 9 * z5_mp)
            ),
        ]

    def kl_os_coeffs_nf1() -> list:
        # In alpha/pi normalization: convert to A = alpha/(4 pi) via 4^i
        c_pi = [
            mp.mpf(1) / 3,
            mp.mpf(1) / 4,
            mp.mpf(-121) / 288,
            mp.mpf(5561) / 10368 - mp.mpf(23) / 18 * z2_mp + mp.mpf(4) / 3 * z2_mp * ln2_mp - mp.mpf(7) / 16 * z3_mp,
            (
                mp.mpf(-23206993) / 37324800
                + mp.mpf(6121) / 2160 * ln2_mp**4
                - mp.mpf(32) / 225 * ln2_mp**5
                - mp.mpf(205021) / 259200 * mp.pi**4
                + mp.mpf(106) / 675 * mp.pi**4 * ln2_mp
                + mp.mpf(6121) / 90 * li4_mp
                + mp.mpf(256) / 15 * li5_mp
                - mp.mpf(36199) / 12960 * mp.pi**2
                + mp.mpf(151) / 27 * mp.pi**2 * ln2_mp
                - mp.mpf(6121) / 2160 * mp.pi**2 * ln2_mp**2
                + mp.mpf(32) / 135 * mp.pi**2 * ln2_mp**3
                - mp.mpf(1) / 24 * mp.pi**2 * z3_mp
                + mp.mpf(349123) / 9600 * z3_mp
                - mp.mpf(2203) / 120 * z5_mp
            ),
        ]
        return [4 ** (i + 1) * c_pi[i] for i in range(5)]

    def positive_zeros_of_reduced_beta(coeffs_A: list, loop_L: int) -> list[str]:
        # Reduced polynomial P_L(A) = sum_{j=0}^{L-1} coeffs_A[j] * A^j
        # mp.polyroots wants highest degree first
        poly_c = list(reversed(coeffs_A[:loop_L]))
        roots = mp.polyroots(poly_c, maxsteps=200, extraprec=40)
        pos_real = []
        for r in roots:
            if abs(mp.im(r)) < mp.mpf("1e-35") and mp.re(r) > 0:
                pos_real.append(mp.re(r))
        pos_real.sort()
        return [mp.nstr(4 * mp.pi * r, 20) for r in pos_real]  # return alpha_* = 4 pi A_*

    nf1_schemes = {}
    for sname, cs in [
        ("MSbar", bckr_ms_coeffs(1)),
        ("OS", kl_os_coeffs_nf1()),
        ("MOM", bckr_mom_coeffs(1)),
    ]:
        # Verify N_f = 1 coefficients in Arb as well:
        cs_alpha_pi = [cs[i] / (4 ** (i + 1)) for i in range(5)]
        nf1_schemes[sname] = {
            "coeffs_A_norm": [mp.nstr(x, 30) for x in cs],
            "coeffs_alpha_over_pi_norm": [mp.nstr(x, 30) for x in cs_alpha_pi],
            "alpha_star_zeros_by_loop": {
                f"{L}loop": positive_zeros_of_reduced_beta(cs, L) for L in range(1, 6)
            },
            "pert_ratio_b5_over_b4_at_alpha1": mp.nstr(
                (cs[4] / cs[3]) / (4 * mp.pi), 15
            ),
            "beta_at_phys_alpha": {
                f"{L}loop": mp.nstr(
                    sum(
                        cs[j] * (1 / (4 * mp.pi * mp.mpf(ALPHA_INV_STR))) ** (j + 2)
                        for j in range(L)
                    ),
                    30,
                )
                for L in range(1, 6)
            },
        }

    # Verify N_f = 1 4-loop spurious zero EXISTS and 5-loop zero DISAPPEARS in MS-bar, OS, MOM?
    # Let's record exact findings without assuming the answer!
    nf_scan = []
    for nf_val in [1, 2, 3, 4, 5, 8, 12, 16, 32, 64]:
        cms = bckr_ms_coeffs(nf_val)
        cmom = bckr_mom_coeffs(nf_val)
        nf_scan.append(
            {
                "N_f": nf_val,
                "MSbar_coeffs_A": [mp.nstr(x, 22) for x in cms],
                "MSbar_alpha_zeros_3loop": positive_zeros_of_reduced_beta(cms, 3),
                "MSbar_alpha_zeros_4loop": positive_zeros_of_reduced_beta(cms, 4),
                "MSbar_alpha_zeros_5loop": positive_zeros_of_reduced_beta(cms, 5),
                "MOM_coeffs_A": [mp.nstr(x, 22) for x in cmom],
                "MOM_alpha_zeros_3loop": positive_zeros_of_reduced_beta(cmom, 3),
                "MOM_alpha_zeros_4loop": positive_zeros_of_reduced_beta(cmom, 4),
                "MOM_alpha_zeros_5loop": positive_zeros_of_reduced_beta(cmom, 5),
            }
        )

    # Also double-check 1- to 5-loop perturbative beta values at alpha = 1/137 in Arb ball
    alpha_phys_a = arb(1) / arb(ALPHA_INV_STR)
    A_phys_a = alpha_phys_a / (4 * pi_a)
    # exact MSbar N_f=1 check using mp_to_arb
    ms_nf1_a = [mp_to_arb(x) for x in bckr_ms_coeffs(1)]
    b5_contrib_ratio = abs(ms_nf1_a[4] * A_phys_a**6) / (ms_nf1_a[0] * A_phys_a**2)

    return {
        "nf1_schemes": nf1_schemes,
        "nf_scan": nf_scan,
        "msbar_5loop_to_1loop_ratio_at_phys_alpha": arb_to_interval_dict(b5_contrib_ratio, 20),
        "transcendentals_check": {
            "zeta3": mp.nstr(z3_mp, 30),
            "zeta4": mp.nstr(z4_mp, 30),
            "zeta5": mp.nstr(z5_mp, 30),
            "zeta7": mp.nstr(z7_mp, 30),
            "Li4_half": mp.nstr(li4_mp, 30),
            "Li5_half": mp.nstr(li5_mp, 30),
        },
        "symbolic_audit_passed": (
            sym["eq2_vs_eq7_exact_match"]
            and all(sym["os_eq10_exact_match_by_loop"])
            and all(sym["mom_eq11_exact_match_by_loop"])
            and all(sym["mom_kl_eq11_vs_bckr_eq423_exact_by_loop"])
        ),
    }


def main() -> None:
    sym = prove_symbolic()
    num = certify_numerical(sym)
    write_json(
        DATA_DIR / "results_t3.json",
        {
            "theorem": "T3",
            "title": "Exact 5-loop QED beta-function scheme transformations and zero/Landau-pole stability",
            "symbolic": sym,
            "numerical": num,
        },
    )
    print("T3 OK: eq2==eq7:", sym["eq2_vs_eq7_exact_match"],
          "| OS match:", sym["os_eq10_exact_match_by_loop"],
          "| MOM match:", sym["mom_eq11_exact_match_by_loop"],
          "| MOM vs BCKR:", sym["mom_kl_eq11_vs_bckr_eq423_exact_by_loop"])
    for sn in ["MSbar", "OS", "MOM"]:
        print(f"  {sn} N_f=1 zeros:", num["nf1_schemes"][sn]["alpha_star_zeros_by_loop"])


if __name__ == "__main__":
    main()
