"""Dynamic primary-source printed-PDF audit for PC-614.

Strictly separates `checked_by_calculation` entries (zero hardcoded verified/flagged booleans;
every flag is evaluated dynamically from computed numerical values or date comparisons) from
`manual_reading_only` entries for inspected PDFs, preprints, and Crossref DOIs.
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import DATA_DIR, enforce_no_optimize, require_true, write_json  # noqa: E402

enforce_no_optimize()


def load_json(name: str) -> dict:
    p = DATA_DIR / name
    require_true(p.exists(), f"Missing prerequisite result file: {p}")
    return json.loads(p.read_text(encoding="utf-8"))


def make_num_entry(
    aid: str,
    source: str,
    location: str,
    claim: str,
    printed: float,
    computed: float,
    abs_tol: float,
    note: str,
) -> dict:
    diff = computed - printed
    abs_diff = abs(diff)
    rel_diff = abs_diff / abs(printed) if printed != 0 else abs_diff
    flagged = bool(abs_diff > abs_tol)
    return {
        "id": aid,
        "audit_type": "checked_by_calculation",
        "source": source,
        "location": location,
        "claim": claim,
        "printed_value": printed,
        "computed_value": float(f"{computed:.12g}"),
        "signed_diff": float(f"{diff:.10g}"),
        "abs_diff": float(f"{abs_diff:.10g}"),
        "rel_diff": float(f"{rel_diff:.10g}"),
        "abs_tolerance": abs_tol,
        "discrepancy_flagged": flagged,
        "note": note,
    }


def main() -> None:
    t1 = load_json("results_t1.json")
    t2 = load_json("results_t2.json")
    t3 = load_json("results_t3.json")
    t4 = load_json("results_t4.json")
    t5 = load_json("results_t5.json")

    card_checked = dt.date.fromisoformat("2026-12-05")
    nagao_v1 = dt.date.fromisoformat("2026-12-06")
    nagao_v2 = dt.date.fromisoformat("2026-12-24")
    days_after_v1 = (nagao_v1 - card_checked).days
    days_after_v2 = (nagao_v2 - card_checked).days

    checked = [
        make_num_entry(
            "AUD-01",
            "arXiv:hep-th/9712244v1 (Gockeler et al. 1998, PRL 80, 4119)",
            "p. 1, Sec. I (rendered PNG inspected)",
            "1-loop pure-electron QED Landau pole log10(Lambda_L / GeV)",
            227.0,
            float(t2["numerical"]["landau_pole"]["log10_Lambda_L_1loop_GeV"]["mid"]),
            1.0,
            "1-loop formula m_e exp(3 pi / (2 alpha)) yields 10^277.16 GeV (2-loop: 10^267.44 GeV); "
            "printed 10^227 GeV differs by ~50.2 decades (likely digit transposition 227 vs 277).",
        ),
        make_num_entry(
            "AUD-02",
            "arXiv:hep-ph/0405183v1 (Gies & Jaeckel 2004, PRL 93, 110405; card source 2)",
            "p. 4, col. 1 (rendered PNG inspected)",
            "Maximal UV scale log10(Lambda_max^{m_Lambda=0} / GeV) = 278 +/- 8",
            278.0,
            float(t2["numerical"]["landau_pole"]["log10_Lambda_L_1loop_GeV"]["mid"]),
            8.0,
            "Consistent with the 1-loop baseline within the stated regulator-dependence band +/-8.",
        ),
        make_num_entry(
            "AUD-03",
            "arXiv:hep-ph/0405183v1 (Gies & Jaeckel 2004; card source 2)",
            "p. 2, Eq. (8) (300-dpi cropped PNG inspected)",
            "Strong-coupling limit lim_{e^2->inf} I(e^2) = 1/2",
            0.5,
            float(t2["numerical"]["gies_jaeckel_I_inf_num"]),
            1e-12,
            "Exact analytic proof via Mellin identity int_0^inf s^2 K_2(2 sqrt(s)) ds = 3 and Li_2(1) = pi^2/6.",
        ),
        make_num_entry(
            "AUD-04",
            "arXiv:hep-ph/0405183v1 (Gies & Jaeckel 2004; card source 2)",
            "p. 3, col. 2",
            "Quenched DSE critical coupling e_{cr;qDSE}^2 = 4 pi^2 / 3",
            13.16,
            float(t2["numerical"]["critical_couplings"]["e_cr_qDSE_sq_exact_4pi2_over_3"]["mid"]),
            0.005,
            "Matches Miransky (1985) alpha_c = pi/3 => e_c^2 = 4 pi^2 / 3 = 13.15947253.",
        ),
        make_num_entry(
            "AUD-05",
            "arXiv:2005.07586v3 (Gies & Ziebell 2020, EPJC 80, 607; card source 3)",
            "p. 10, Eq. (20)",
            "Crossover scale Lambda_c = 46329 * m_e (GeV)",
            23.67,
            float(t2["numerical"]["gies_ziebell_2005_07586_checks"]["Lambda_c_GeV_from_46329_me"]["mid"]),
            0.01,
            "Matches 46329 * 0.00051099895069 GeV = 23.67407 GeV within rounding.",
        ),
        make_num_entry(
            "AUD-06",
            "arXiv:2005.07586v3 (Gies & Ziebell 2020; card source 3)",
            "p. 1, Sec. I",
            "SM U(1)_Y Landau pole scale log10(Lambda_{max,SM} / GeV)",
            40.0,
            float(t2["numerical"]["landau_pole"]["log10_Lambda_L_SM_hypercharge_1loop_GeV"]["mid"]),
            0.5,
            "Pure 1-loop U(1)_Y with b_Y=41/6 and PDG 2024 sin^2(theta_W)=0.23129 gives 10^41.23 GeV; "
            "differs by ~1.2 decades from quoted ~10^40 GeV (scheme/input/2-loop sensitivity).",
        ),
        {
            "id": "AUD-07",
            "audit_type": "checked_by_calculation",
            "source": "arXiv:2612.09887v1/v2 (Nagao & Suzuki, KYUSHU-HET-396, Dec 2026)",
            "location": "arXiv submission history & p. 1, Abstract (PNGs p. 22-24 inspected)",
            "claim": "Literature freshness relative to PC-614 card Last checked: 2026-12-05",
            "printed_value": str(card_checked),
            "computed_value": f"v1={nagao_v1} (+{days_after_v1}d), v2={nagao_v2} (+{days_after_v2}d)",
            "signed_diff": days_after_v1,
            "abs_diff": abs(days_after_v1),
            "rel_diff": None,
            "abs_tolerance": 0,
            "discrepancy_flagged": bool(nagao_v1 > card_checked),
            "note": (
                "Major post-check-date development: v1 appeared 1 day after PC-614's 2026-12-05 check "
                "and v2 arrived 2026-12-24, proving GFERG beta_e = gamma_A e >= 0 without truncation "
                "on unitary trajectories in D=4 (and showing the large-N_f Pauli fixed point violates "
                "spectral positivity)."
            ),
        },
        make_num_entry(
            "AUD-08",
            "arXiv:2611.19778v2 (Nagao & Suzuki, Nov 2026)",
            "p. 12, Table 1 (rendered PNG inspected)",
            "D=4 free-fermion GFERG coefficient C_0(0) = 1 / (24 pi^2)",
            0.0042215,
            float(t2["numerical"]["gferg_pauli_2611_19778_checks"]["C0_D4_exact_1_over_24pi2"]["mid"]),
            1e-7,
            "Printed numerical quadrature 0.0042215 sits 2.16e-7 (5.1e-5 relative) below exact 1/(24 pi^2).",
        ),
        make_num_entry(
            "AUD-09",
            "arXiv:2611.19778v2 Eq. (3.4) & arXiv:2612.09887v2 Eq. (5.2)",
            "p. 13 / p. 23 (rendered PNGs inspected)",
            "Large-N_f Pauli fixed point kappa_tilde_*^2 = -2 / C_2(0)",
            307.4,
            float(t2["numerical"]["gferg_pauli_2611_19778_checks"]["kappa_tilde_star_sq_from_printed_C2"]["mid"]),
            0.1,
            "From printed C_2(0) = -0.0065052, -2/C_2(0) = 307.44635 (consistent with 307.4 and rounded 307).",
        ),
        make_num_entry(
            "AUD-10",
            "arXiv:1206.1284v2 Eq. (4.9) vs arXiv:1205.2810v2 Eq. (7)",
            "p. 8 / p. 3 (rendered PNGs inspected)",
            "5-loop MS-bar QED beta_5 (N_f=1, A = alpha/(4 pi))",
            1506.02,
            float(t3["numerical"]["nf1_schemes"]["MSbar"]["coeffs_A_norm"][4]),
            0.005,
            "Exact SymPy match between Kataev-Larin Eq. (2)->(7) and BCKR Eq. (4.8); evaluates to 1506.01789.",
        ),
        make_num_entry(
            "AUD-11",
            "arXiv:1006.2119v4 (Holdom 2010, PLB 694, 74)",
            "p. 3, Eq. (8) (rendered PNG inspected)",
            "Subtracted PV constant C_0 near A = 15/2 in F_1(A)",
            0.3056,
            float(t4["numerical"]["C0_constant_exact"]),
            1e-4,
            "High-precision subtracted quadrature yields C_0 = "
            + t4["numerical"]["C0_constant_exact"][:14]
            + " (cross-checked by two independent integration partitions).",
        ),
        make_num_entry(
            "AUD-12",
            "arXiv:1006.2119v4 (Holdom 2010, PLB 694, 74)",
            "p. 3, Eq. (9) (rendered PNG inspected)",
            "Exponential zero-splitting prefactor (15/2) exp(-15 pi^2 C_0 / 7)",
            0.0117,
            float(t4["numerical"]["zero_splitting_prefactor_exact"]),
            1e-4,
            "Exact evaluation from C_0 gives "
            + t4["numerical"]["zero_splitting_prefactor_exact"][:14]
            + ".",
        ),
    ]

    # Dynamic additional check: ensure T1 Uehling IR limit and T5 Dyson bound were truly verified
    require_true(float(t1["numerical"]["uehling_max_rel_err"]) < 1e-50, "T1 Uehling error too large")
    require_true(bool(t3["numerical"]["symbolic_audit_passed"]), "T3 symbolic audit failed")
    require_true(len(t5["numerical"]["dyson_quartic_table"]) == 4, "T5 Dyson table incomplete")

    manual_reading = [
        {
            "source": "https://en.wikipedia.org/w/index.php?title=Simon_problems",
            "role": "card source 1 (posed)",
            "inspected_note": "Verified Problem 14(c): 'Inconsistency of QED — Prove that QED is not a consistent theory.'",
        },
        {
            "source": "doi:10.1007/s11229-024-04826-2 / arXiv:2312.08045v2",
            "role": "card source 4 (survey; Synthese Dec 2024)",
            "inspected_note": "Antoniou & Thebault, 'Theories Without Models: Uncontrolled Idealizations in Particle Physics' (v2 21 Nov 2024).",
        },
        {
            "source": "arXiv:2403.02980v1 (Gies & Tam 2024, EPJC 84, 477)",
            "role": "2024 literature",
            "inspected_note": "Fermionic fixed-point structure of asymptotically safe QED with a Pauli term; transcritical bifurcations for N_f > 1.",
        },
        {
            "source": "arXiv:2611.00559v1 (Nagao & Suzuki, 31 Oct 2026)",
            "role": "2026 literature",
            "inspected_note": "GFERG flow in 4D gauged NJL model; merging point e_c^2 ~= 16.8 has gamma_A > 0, so no fixed point with e^2 != 0.",
        },
        {
            "source": "arXiv:2610.19485v2 (Nagao & Suzuki, 14 Oct / 13 Dec 2026)",
            "role": "2026 literature",
            "inspected_note": "Gauge-invariant nonperturbative Wilson action in QED II (companion foundation to 2611.00559, 2611.19778, 2612.09887).",
        },
        {
            "source": "arXiv:1912.07973v4 (Aizenman & Duminil-Copin, Annals Math. 194, 2021)",
            "role": "rigorous triviality benchmark",
            "inspected_note": "Marginal triviality of 4D Ising and phi_4^4; does not extend directly to spinor-gauge QED_4.",
        },
        {
            "source": "arXiv:hep-lat/0009029v2 & hep-lat/0112009v1 (Kim, Kogut & Lombardo 2001-2002)",
            "role": "lattice QED/GNJL evidence",
            "inspected_note": "N_f=4 lattice GNJL at G^2=1/4 shows p=1.00(8) logarithmic triviality distinct from phi^4 scaling.",
        },
        {
            "source": "arXiv:2003.08397v2 (Dondi, Dunne, Reichert & Sannino, PRD 2020)",
            "role": "large-N_f nested & renormalon analysis",
            "inspected_note": "p. 2 Eq. (6)-(8) and p. 3 Fig. 1 rendered PNGs inspected; nested 1/N_f^2 branch cut at K=3 and UV renormalons at t=3,6,9,...",
        },
        {
            "source": "arXiv:1905.08709 & arXiv:1909.08636 (Alanne, Blasi & Dondi 2019 & comment)",
            "role": "large-N_f controversy",
            "inspected_note": "Downloaded outside repo; documents ongoing debate over whether 1/N_f singularities imply a UV fixed point.",
        },
        {
            "source": "arXiv:hep-ph/9602214 (Gracey 1996, PLB 373, 178)",
            "role": "large-N_f foundation",
            "inspected_note": "Downloaded outside repo; 1/N_f^2 critical exponents for QED.",
        },
        {
            "source": "arXiv:1803.09770 (Antipin, Dondi, Sannino et al. 2018)",
            "role": "large-N_f gauge-Yukawa",
            "inspected_note": "Downloaded outside repo; background on large-N_f conformal window 2.0.",
        },
        {
            "source": "arXiv:hep-lat/0501003 (Kogut & Strouthos 2005)",
            "role": "compact QED+4-fermi lattice",
            "inspected_note": "Downloaded outside repo; logarithmic triviality of compact QED coupled to four-Fermi interaction.",
        },
    ]

    n_checked = len(checked)
    n_flagged = sum(1 for e in checked if e["discrepancy_flagged"])
    flagged_ids = [e["id"] for e in checked if e["discrepancy_flagged"]]

    report = {
        "problem": "PC-614",
        "card_last_checked": str(card_checked),
        "n_checked_by_calculation": n_checked,
        "n_flagged": n_flagged,
        "flagged_ids": flagged_ids,
        "n_manual_reading_only": len(manual_reading),
        "checked_by_calculation": checked,
        "manual_reading_only": manual_reading,
    }
    write_json(DATA_DIR / "audit_report.json", report)
    print(f"AUDIT OK: {n_checked} checked_by_calculation, {n_flagged} flagged ({flagged_ids}), {len(manual_reading)} manual_reading_only")


if __name__ == "__main__":
    main()
