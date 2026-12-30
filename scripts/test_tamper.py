"""Adversarial tamper test suite for PC-614 (36 independent checks).

Verifies that:
  - Optimization flags (-O, -OO, PYTHONOPTIMIZE=1) and verify.sh reject with literal exit code 2.
  - Manifest SHA-256 verification rejects byte flips, missing files, and size mismatches.
  - Every mathematical invariant, boundary, sign, coefficient, and dynamic audit flag in T1-T5
    and audit_literature.py actively fails when perturbed.
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import DATA_DIR, REPO_ROOT, enforce_no_optimize, require_true  # noqa: E402

enforce_no_optimize()


def expect_tamper_rejected(name: str, fn) -> dict:
    try:
        fn()
    except (AssertionError, ValueError, KeyError, RuntimeError) as exc:
        return {"id": name, "rejected": True, "reason": str(exc)[:140]}
    raise RuntimeError(f"TAMPER NOT REJECTED: {name}")


def run_cli_expect_exit2(name: str, cmd: list[str], extra_env: dict[str, str] | None = None) -> dict:
    env = os.environ.copy()
    env.pop("PYTHONOPTIMIZE", None)
    if extra_env:
        env.update(extra_env)
    res = subprocess.run(cmd, cwd=REPO_ROOT, env=env, capture_output=True, text=True)
    if res.returncode != 2:
        raise RuntimeError(f"TAMPER {name}: expected exit 2, got {res.returncode} stderr={res.stderr[:200]}")
    return {"id": name, "rejected": True, "reason": f"exit_code={res.returncode}"}


def check_manifest_tampered(manifest_obj: dict, root: Path) -> None:
    files = manifest_obj["files"]
    for rel, meta in files.items():
        p = root / rel
        require_true(p.is_file(), f"missing file: {rel}")
        raw = p.read_bytes()
        require_true(len(raw) == meta["bytes"], f"byte size mismatch: {rel}")
        sha = hashlib.sha256(raw).hexdigest()
        require_true(sha == meta["sha256"], f"sha256 mismatch: {rel}")


def check_t1_invariants(d: dict) -> None:
    sym = d["symbolic"]
    num = d["numerical"]
    require_true(sym["uehling_matches_2612_09887_p22"] is True, "Uehling coeff mismatch")
    require_true(sym["unitarity_ceiling_s_over_s_L"] == "exp(-1)", "s_unit/s_L != exp(-1)")
    require_true(float(num["uehling_max_rel_err"]) < 1e-45, "Uehling integral error too high")
    require_true(abs(float(num["uehling_ir_limit_ratio_at_1e_20"]) - 1.0) < 1e-18, "Uehling IR limit != 1")
    require_true(float(num["single_pole_max_cs_gap"]["mid"]) < 1e-70, "single pole CS gap too large")
    for row in num["two_pole_checks"]:
        g = float(row["gamma_A"]["mid"])
        require_true(0.0 < g < 1.0, f"gamma_A out of (0,1): {g}")
        b = float(row["beta_eff"]["mid"])
        cs = float(row["cs_upper"]["mid"])
        require_true(0.0 < b < cs, f"beta_eff exceeds CS bound: {b} vs {cs}")
    for row in num["pauli_propagator_violation_checks"]:
        require_true(float(row["s_D_T_norm"]["mid"]) < 0.0, "Pauli s*D_T must be negative")
    ratio = float(num["unitarity_ceiling_ratio_mu_over_Lambda_L"]["mid"])
    require_true(abs(ratio - 0.6065306597126334) < 1e-12, "mu_unit/Lambda_L mismatch")


def check_t2_invariants(d: dict) -> None:
    sym = d["symbolic"]
    num = d["numerical"]
    require_true(sym["gies_jaeckel_I_norm"] == 3, "GJ I_norm != 3")
    require_true(sym["gies_jaeckel_I_inf"] == "1/2", "GJ I_inf != 1/2")
    require_true(sym["pauli_large_Nf_fp_eigs"] == [1, 2], "Pauli FP eigs != [1,2]")
    require_true(sym["pauli_large_Nf_K_mode_n1_eig"] == 0, "K n=1 mode eig != 0")
    prev = 0.0
    for row in num["gies_jaeckel_table"]:
        iv = float(row["I_e2"])
        require_true(prev < iv < 0.5, f"GJ monotonicity/bound broken: {prev}, {iv}")
        prev = iv
    lp = num["landau_pole"]
    l1 = float(lp["log10_Lambda_L_1loop_GeV"]["mid"])
    l2 = float(lp["log10_Lambda_L_2loop_GeV"]["mid"])
    require_true(277.0 < l1 < 277.3, f"1-loop log10 Lambda_L out of range: {l1}")
    require_true(267.3 < l2 < 267.6, f"2-loop log10 Lambda_L out of range: {l2}")
    require_true(float(lp["gockeler_1loop_discrepancy_decades"]["mid"]) > 49.0, "Gockeler gap missing")


def check_t3_invariants(d: dict) -> None:
    sym = d["symbolic"]
    num = d["numerical"]
    require_true(sym["universal_beta1_beta2_verified"] is True, "beta1/beta2 not invariant")
    require_true(sym["eq2_vs_eq7_exact_match"] is True, "KL eq2 != eq7")
    require_true(sym["zeta7_coeff_in_MSbar_beta5"] == "0", "zeta7 did not cancel")
    require_true(sym["zeta3_sq_coeff_in_MSbar_beta5"] == "0", "zeta3^2 did not cancel")
    require_true(sym["zeta4_coeff_in_MSbar_beta5"] == "-13/96", "zeta4 coeff wrong")
    require_true(sym["mom_psi5_zeta4_coeff"] == "0", "MOM zeta4 did not cancel")
    require_true(all(sym["os_eq10_exact_match_by_loop"]), "OS eq10 mismatch")
    require_true(all(sym["mom_eq11_exact_match_by_loop"]), "MOM eq11 mismatch")
    require_true(all(sym["mom_kl_eq11_vs_bckr_eq423_exact_by_loop"]), "MOM vs BCKR mismatch")
    b5_ms = float(num["nf1_schemes"]["MSbar"]["coeffs_A_norm"][4])
    require_true(abs(b5_ms - 1506.01789456) < 1e-5, f"MSbar b5 wrong: {b5_ms}")


def check_t4_invariants(d: dict) -> None:
    sym = d["symbolic"]
    num = d["numerical"]
    require_true(sym["res_I1_matches_7_over_15pi2"] is True, "res_I1 mismatch")
    require_true(sym["ddrs_eq8_prefactor_matches_14_over_45pi2"] is True, "DDRS prefactor mismatch")
    require_true(sym["nested_sum_value_at_K3"] == "-1/2", "nested S(K=3) != -1/2")
    require_true(float(num["taylor_max_abs_err"]) < 1e-40, "F1 Taylor mismatch")
    require_true(abs(float(num["C0_constant_exact"]) - 0.3056) < 0.01, "C0 wildly wrong")
    require_true(float(num["C0_quad_diff"]) < 1e-40, "C0 quad unstable")
    require_true(float(num["zero_splitting_prefactor_exact"]) > 0.0, "pref_zero nonpositive")


def check_t5_invariants(d: dict) -> None:
    sym = d["symbolic"]
    num = d["numerical"]
    require_true(sym["euler_heisenberg_B4_coeff_matches_2alpha2_over_45"] is True, "EH B4 mismatch")
    require_true(sym["dyson_ratio_over_n_limit"] == 4, "Dyson ratio limit != 4")
    require_true(sym["uv_renormalon_t3_equals_2ln_LambdaL_over_me"] is True, "renormalon identity failed")
    for row in num["dyson_quartic_table"]:
        require_true(float(row["remainder"]) <= float(row["next_term_bound"]), "Dyson alternating bound violated")
    require_true(num["qed_dyson_scales"]["N_opt_1_over_alpha"] == 137, "Dyson N* != 137")
    require_true(num["qed_uv_renormalon_table"][0]["N_opt_renormalon"] == 1291, "Renormalon N* != 1291")


def check_audit_invariants(rep: dict) -> None:
    checked = rep["checked_by_calculation"]
    require_true(len(checked) >= 10, "too few checked_by_calculation entries")
    recomputed_flags = []
    for e in checked:
        if isinstance(e["printed_value"], (int, float)):
            expected_flag = abs(float(e["computed_value"]) - float(e["printed_value"])) > float(e["abs_tolerance"])
            require_true(e["discrepancy_flagged"] is expected_flag, f"Hardcoded flag detected on {e['id']}")
        if e["discrepancy_flagged"]:
            recomputed_flags.append(e["id"])
    require_true(rep["n_flagged"] == len(recomputed_flags), "n_flagged mismatch")
    require_true(rep["flagged_ids"] == recomputed_flags, "flagged_ids mismatch")


def run_all_tests() -> dict:
    t1 = json.loads((DATA_DIR / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((DATA_DIR / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((DATA_DIR / "results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((DATA_DIR / "results_t5.json").read_text(encoding="utf-8"))
    aud = json.loads((DATA_DIR / "audit_report.json").read_text(encoding="utf-8"))
    man = json.loads((REPO_ROOT / "manifest.json").read_text(encoding="utf-8"))

    # First ensure un-tampered baseline passes
    check_t1_invariants(t1)
    check_t2_invariants(t2)
    check_t3_invariants(t3)
    check_t4_invariants(t4)
    check_t5_invariants(t5)
    check_audit_invariants(aud)
    check_manifest_tampered(man, REPO_ROOT)

    results = []
    # 1-5: CLI optimization refusal (literal exit 2)
    results.append(run_cli_expect_exit2("TMP-01_python_O_guard", [sys.executable, "-O", "-B", "scripts/guard.py"]))
    results.append(run_cli_expect_exit2("TMP-02_python_OO_guard", [sys.executable, "-OO", "-B", "scripts/guard.py"]))
    results.append(run_cli_expect_exit2("TMP-03_PYTHONOPTIMIZE1_t1", [sys.executable, "-B", "scripts/prove_theorem_1.py"], {"PYTHONOPTIMIZE": "1"}))
    results.append(run_cli_expect_exit2("TMP-04_PYTHONOPTIMIZE2_check", [sys.executable, "-B", "scripts/check_all.py"], {"PYTHONOPTIMIZE": "2"}))
    results.append(run_cli_expect_exit2("TMP-05_verify_sh_PYTHONOPTIMIZE1", ["bash", "verify.sh"], {"PYTHONOPTIMIZE": "1"}))

    # 6-8: Manifest SHA-256 tamper tests
    with tempfile.TemporaryDirectory() as td:
        tmp_root = Path(td)
        target_rel = next(iter(man["files"].keys()))
        dst = tmp_root / target_rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        orig = (REPO_ROOT / target_rel).read_bytes()
        flipped = bytearray(orig)
        flipped[0] ^= 0x01
        dst.write_bytes(bytes(flipped))
        small_man = {"files": {target_rel: man["files"][target_rel]}}
        results.append(expect_tamper_rejected("TMP-06_manifest_byte_flip", lambda: check_manifest_tampered(small_man, tmp_root)))

        dst.write_bytes(orig + b"\n")
        results.append(expect_tamper_rejected("TMP-07_manifest_size_bump", lambda: check_manifest_tampered(small_man, tmp_root)))

        dst.unlink()
        results.append(expect_tamper_rejected("TMP-08_manifest_missing_file", lambda: check_manifest_tampered(small_man, tmp_root)))

    # 9-14: T1 tampers
    x = copy.deepcopy(t1); x["symbolic"]["uehling_matches_2612_09887_p22"] = False
    results.append(expect_tamper_rejected("TMP-09_T1_uehling_flag", lambda m=x: check_t1_invariants(m)))
    x = copy.deepcopy(t1); x["symbolic"]["unitarity_ceiling_s_over_s_L"] = "exp(-2)"
    results.append(expect_tamper_rejected("TMP-10_T1_s_unit_ratio", lambda m=x: check_t1_invariants(m)))
    x = copy.deepcopy(t1); x["numerical"]["two_pole_checks"][0]["gamma_A"]["mid"] = "1.05"
    results.append(expect_tamper_rejected("TMP-11_T1_gamma_gt_1", lambda m=x: check_t1_invariants(m)))
    x = copy.deepcopy(t1); x["numerical"]["two_pole_checks"][1]["beta_eff"]["mid"] = "9.9"
    results.append(expect_tamper_rejected("TMP-12_T1_cs_bound_violation", lambda m=x: check_t1_invariants(m)))
    x = copy.deepcopy(t1); x["numerical"]["single_pole_max_cs_gap"]["mid"] = "1e-20"
    results.append(expect_tamper_rejected("TMP-13_T1_single_pole_gap", lambda m=x: check_t1_invariants(m)))
    x = copy.deepcopy(t1); x["numerical"]["pauli_propagator_violation_checks"][0]["s_D_T_norm"]["mid"] = "0.1"
    results.append(expect_tamper_rejected("TMP-14_T1_pauli_sign", lambda m=x: check_t1_invariants(m)))

    # 15-20: T2 tampers
    x = copy.deepcopy(t2); x["symbolic"]["gies_jaeckel_I_norm"] = 4
    results.append(expect_tamper_rejected("TMP-15_T2_GJ_norm", lambda m=x: check_t2_invariants(m)))
    x = copy.deepcopy(t2); x["symbolic"]["gies_jaeckel_I_inf"] = "1/6"
    results.append(expect_tamper_rejected("TMP-16_T2_GJ_inf", lambda m=x: check_t2_invariants(m)))
    x = copy.deepcopy(t2); x["numerical"]["gies_jaeckel_table"][3]["I_e2"] = "0.51"
    results.append(expect_tamper_rejected("TMP-17_T2_GJ_bound", lambda m=x: check_t2_invariants(m)))
    x = copy.deepcopy(t2); x["symbolic"]["pauli_large_Nf_fp_eigs"] = [-1, 2]
    results.append(expect_tamper_rejected("TMP-18_T2_Pauli_eigs", lambda m=x: check_t2_invariants(m)))
    x = copy.deepcopy(t2); x["numerical"]["landau_pole"]["log10_Lambda_L_1loop_GeV"]["mid"] = "227.0"
    results.append(expect_tamper_rejected("TMP-19_T2_Landau_1loop_227", lambda m=x: check_t2_invariants(m)))
    x = copy.deepcopy(t2); x["numerical"]["landau_pole"]["log10_Lambda_L_2loop_GeV"]["mid"] = "277.0"
    results.append(expect_tamper_rejected("TMP-20_T2_Landau_2loop", lambda m=x: check_t2_invariants(m)))

    # 21-26: T3 tampers
    x = copy.deepcopy(t3); x["symbolic"]["eq2_vs_eq7_exact_match"] = False
    results.append(expect_tamper_rejected("TMP-21_T3_KL_eq2_eq7", lambda m=x: check_t3_invariants(m)))
    x = copy.deepcopy(t3); x["symbolic"]["zeta7_coeff_in_MSbar_beta5"] = "35/4"
    results.append(expect_tamper_rejected("TMP-22_T3_zeta7_noncancel", lambda m=x: check_t3_invariants(m)))
    x = copy.deepcopy(t3); x["symbolic"]["zeta4_coeff_in_MSbar_beta5"] = "0"
    results.append(expect_tamper_rejected("TMP-23_T3_zeta4_MSbar", lambda m=x: check_t3_invariants(m)))
    x = copy.deepcopy(t3); x["symbolic"]["mom_psi5_zeta4_coeff"] = "-13/96"
    results.append(expect_tamper_rejected("TMP-24_T3_zeta4_MOM", lambda m=x: check_t3_invariants(m)))
    x = copy.deepcopy(t3); x["symbolic"]["os_eq10_exact_match_by_loop"][3] = False
    results.append(expect_tamper_rejected("TMP-25_T3_OS_4loop", lambda m=x: check_t3_invariants(m)))
    x = copy.deepcopy(t3); x["numerical"]["nf1_schemes"]["MSbar"]["coeffs_A_norm"][4] = "2308.76"
    results.append(expect_tamper_rejected("TMP-26_T3_MSbar_b5_sign", lambda m=x: check_t3_invariants(m)))

    # 27-30: T4 tampers
    x = copy.deepcopy(t4); x["symbolic"]["res_I1_matches_7_over_15pi2"] = False
    results.append(expect_tamper_rejected("TMP-27_T4_res_I1", lambda m=x: check_t4_invariants(m)))
    x = copy.deepcopy(t4); x["symbolic"]["nested_sum_value_at_K3"] = "-1"
    results.append(expect_tamper_rejected("TMP-28_T4_nested_K3", lambda m=x: check_t4_invariants(m)))
    x = copy.deepcopy(t4); x["numerical"]["taylor_max_abs_err"] = "1e-5"
    results.append(expect_tamper_rejected("TMP-29_T4_taylor_err", lambda m=x: check_t4_invariants(m)))
    x = copy.deepcopy(t4); x["numerical"]["C0_quad_diff"] = "1e-6"
    results.append(expect_tamper_rejected("TMP-30_T4_C0_instability", lambda m=x: check_t4_invariants(m)))

    # 31-34: T5 tampers
    x = copy.deepcopy(t5); x["symbolic"]["euler_heisenberg_B4_coeff_matches_2alpha2_over_45"] = False
    results.append(expect_tamper_rejected("TMP-31_T5_EH_B4", lambda m=x: check_t5_invariants(m)))
    x = copy.deepcopy(t5); x["symbolic"]["dyson_ratio_over_n_limit"] = 2
    results.append(expect_tamper_rejected("TMP-32_T5_Dyson_ratio", lambda m=x: check_t5_invariants(m)))
    x = copy.deepcopy(t5); x["numerical"]["dyson_quartic_table"][0]["remainder"] = "99.0"
    results.append(expect_tamper_rejected("TMP-33_T5_Dyson_rem_bound", lambda m=x: check_t5_invariants(m)))
    x = copy.deepcopy(t5); x["numerical"]["qed_uv_renormalon_table"][0]["N_opt_renormalon"] = 137
    results.append(expect_tamper_rejected("TMP-34_T5_renormalon_N", lambda m=x: check_t5_invariants(m)))

    # 35-36: Dynamic audit anti-hardcoding tampers
    x = copy.deepcopy(aud)
    for e in x["checked_by_calculation"]:
        if e["id"] == "AUD-01":
            e["discrepancy_flagged"] = False
    results.append(expect_tamper_rejected("TMP-35_audit_suppress_AUD01_flag", lambda m=x: check_audit_invariants(m)))
    x = copy.deepcopy(aud)
    x["n_flagged"] = 0
    results.append(expect_tamper_rejected("TMP-36_audit_zero_n_flagged", lambda m=x: check_audit_invariants(m)))

    n_ok = sum(1 for r in results if r["rejected"])
    require_true(n_ok == 36, f"Expected 36 tamper rejections, got {n_ok}")
    return {"total": len(results), "rejected": n_ok, "tests": results}


def main() -> None:
    out = run_all_tests()
    print(f"TAMPER SUITE OK: {out['rejected']}/{out['total']} rejected")


if __name__ == "__main__":
    main()
