"""Master verification gate for PC-614 (run via ./verify.sh)."""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import DATA_DIR, REPO_ROOT, enforce_no_optimize, require_true, write_json  # noqa: E402
import test_tamper  # noqa: E402

enforce_no_optimize()


def check_pyc_zero() -> int:
    pyc = [p for p in REPO_ROOT.rglob("*.pyc") if ".git" not in p.parts]
    pycache = [p for p in REPO_ROOT.rglob("__pycache__") if ".git" not in p.parts]
    require_true(len(pyc) == 0 and len(pycache) == 0, f"PYC/pycache found: {pyc} {pycache}")
    return 0


def check_leaks() -> int:
    # Scan all tracked/text files for forbidden local paths, tokens, emails, or redistributed PDFs
    patterns = [
        re.compile(r"/global/homes/"),
        re.compile(r"/pscratch/"),
        re.compile(r"ghp_[A-Za-z0-9]{20,}"),
        re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
        re.compile(r"answer_keys"),
    ]
    hits = []
    for p in REPO_ROOT.rglob("*"):
        if ".git" in p.parts or not p.is_file():
            continue
        rel = p.relative_to(REPO_ROOT).as_posix()
        # Allow literal pattern check only in check_all.py itself
        if rel == "scripts/check_all.py":
            continue
        if p.suffix.lower() in {".pdf", ".tex"}:
            hits.append(f"forbidden_ext:{rel}")
            continue
        try:
            txt = p.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        for pat in patterns:
            if pat.search(txt):
                hits.append(f"{pat.pattern}:{rel}")
    require_true(len(hits) == 0, f"LEAK_HITS={len(hits)}: {hits[:5]}")
    return 0


def check_markdown_math() -> dict[str, object]:
    out = {}
    for md_name in ["README.md", "proof.md", "log.md"]:
        p = REPO_ROOT / md_name
        if not p.exists():
            continue
        txt = p.read_text(encoding="utf-8")
        # Strip fenced code blocks before counting $ / $$
        cleaned = re.sub(r"```.*?```", "", txt, flags=re.S)
        dd_count = cleaned.count("$$")
        require_true(dd_count % 2 == 0, f"{md_name}: unbalanced $$ ({dd_count})")
        no_dd = cleaned.replace("$$", "")
        # Remove inline code spans `...` and escaped \$
        no_code = re.sub(r"`[^`]*`", "", no_dd)
        no_esc = no_code.replace(r"\$", "")
        d_count = no_esc.count("$")
        require_true(d_count % 2 == 0, f"{md_name}: unbalanced $ ({d_count})")
        require_true("> ```math" not in txt, f"{md_name}: forbidden > ```math")
        out[md_name] = {"double_dollar": dd_count, "single_dollar": d_count}
    return out


def check_manifest() -> int:
    man_path = REPO_ROOT / "manifest.json"
    require_true(man_path.exists(), "manifest.json missing")
    man = json.loads(man_path.read_text(encoding="utf-8"))
    for rel, meta in man["files"].items():
        p = REPO_ROOT / rel
        require_true(p.is_file(), f"manifest missing file: {rel}")
        raw = p.read_bytes()
        require_true(len(raw) == meta["bytes"], f"manifest size mismatch: {rel}")
        sha = hashlib.sha256(raw).hexdigest()
        require_true(sha == meta["sha256"], f"manifest sha256 mismatch: {rel}")
    return len(man["files"])


def run_cpp_crosscheck() -> dict[str, object]:
    src = REPO_ROOT / "cpp" / "crosscheck.cpp"
    require_true(src.exists(), "cpp/crosscheck.cpp missing")
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "pc614_cc"
        comp = subprocess.run(
            ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", str(src), "-o", str(exe)],
            capture_output=True,
            text=True,
        )
        require_true(comp.returncode == 0, f"C++17 compile failed: {comp.stderr}")
        run = subprocess.run([str(exe)], capture_output=True, text=True)
        require_true(run.returncode == 0, f"C++17 run failed: {run.stderr}")
        cc = json.loads(run.stdout)

    t1 = json.loads((DATA_DIR / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((DATA_DIR / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((DATA_DIR / "results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((DATA_DIR / "results_t5.json").read_text(encoding="utf-8"))

    def rel(a: float, b: float) -> float:
        return abs(a - b) / max(abs(b), 1e-300)

    errs = {
        "T1_pi_hat_x10": rel(cc["T1"]["pi_hat_x10"], float(t1["numerical"]["uehling_checks"][4]["pi_hat_exact"])),
        "T1_mu_unit_ratio": rel(cc["T1"]["mu_unit_ratio"], float(t1["numerical"]["unitarity_ceiling_ratio_mu_over_Lambda_L"]["mid"])),
        "T1_log10_Lambda_L_1loop": rel(cc["T1"]["log10_Lambda_L_1loop"], float(t1["numerical"]["unitarity_ceiling_table"][0]["log10_Lambda_L_GeV"]["mid"])),
        "T1_pauli_D_T_1e6": rel(cc["T1"]["pauli_D_T_1e6"], float(t1["numerical"]["pauli_propagator_violation_checks"][2]["D_T_norm"]["mid"])),
        "T2_I_norm": rel(cc["T2"]["I_norm"], float(t2["numerical"]["gies_jaeckel_I_norm_num"])),
        "T2_I_e10": rel(cc["T2"]["I_e10"], float(t2["numerical"]["gies_jaeckel_table"][2]["I_e2"])),
        "T2_I_e100": rel(cc["T2"]["I_e100"], float(t2["numerical"]["gies_jaeckel_table"][4]["I_e2"])),
        "T2_I_e1000": rel(cc["T2"]["I_e1000"], float(t2["numerical"]["gies_jaeckel_table"][6]["I_e2"])),
        "T2_log10_Lambda_L_2loop": rel(cc["T2"]["log10_Lambda_L_2loop"], float(t2["numerical"]["landau_pole"]["log10_Lambda_L_2loop_GeV"]["mid"])),
        "T2_e_cr_qDSE_sq": rel(cc["T2"]["e_cr_qDSE_sq"], float(t2["numerical"]["critical_couplings"]["e_cr_qDSE_sq_exact_4pi2_over_3"]["mid"])),
        "T3_ms_b5_A": rel(cc["T3"]["ms_b5_A"], float(t3["numerical"]["nf1_schemes"]["MSbar"]["coeffs_A_norm"][4])),
        "T3_os_b5_A": rel(cc["T3"]["os_b5_A"], float(t3["numerical"]["nf1_schemes"]["OS"]["coeffs_A_norm"][4])),
        "T3_mom_b5_A": rel(cc["T3"]["mom_b5_A"], float(t3["numerical"]["nf1_schemes"]["MOM"]["coeffs_A_norm"][4])),
        "T3_beta_ms_phys": rel(cc["T3"]["beta_ms_phys"], float(t3["numerical"]["nf1_schemes"]["MSbar"]["beta_at_phys_alpha"]["5loop"])),
        "T3_beta_os_phys": rel(cc["T3"]["beta_os_phys"], float(t3["numerical"]["nf1_schemes"]["OS"]["beta_at_phys_alpha"]["5loop"])),
        "T3_beta_mom_phys": rel(cc["T3"]["beta_mom_phys"], float(t3["numerical"]["nf1_schemes"]["MOM"]["beta_at_phys_alpha"]["5loop"])),
        "T4_res_52": rel(cc["T4"]["res_52"], float(t4["numerical"]["res_I1_at_5_2_arb"]["mid"])),
        "T4_C0_holdom": rel(cc["T4"]["C0_holdom"], float(t4["numerical"]["C0_constant_exact"])),
        "T4_pref_zero": rel(cc["T4"]["pref_zero"], float(t4["numerical"]["zero_splitting_prefactor_exact"])),
        "T4_nested_K2p5": rel(cc["T4"]["nested_K2p5"], float(t4["numerical"]["nested_1_over_Nf2_checks"][2]["S_exact"])),
        "T5_Z_005": rel(cc["T5"]["Z_005"], float(t5["numerical"]["dyson_quartic_table"][0]["Z_exact"])),
        "T5_Z_alpha": rel(cc["T5"]["Z_alpha"], float(t5["numerical"]["dyson_quartic_table"][3]["Z_exact"])),
        "T5_log10_dyson_rem": rel(cc["T5"]["log10_dyson_rem"], float(t5["numerical"]["qed_dyson_scales"]["log10_exp_minus_1_over_alpha"]["mid"])),
        "T5_log10_ren_amb_nf1": rel(cc["T5"]["log10_ren_amb_nf1"], float(t5["numerical"]["qed_uv_renormalon_table"][0]["log10_ambiguity"]["mid"])),
    }
    max_err = max(errs.values())
    require_true(max_err < 1e-11, f"C++17 cross-check exceeded 1e-11: max_err={max_err} errs={errs}")
    return {"cpp": cc, "rel_errors": errs, "max_rel_err": max_err}


def main() -> None:
    pyc_count = check_pyc_zero()
    leak_hits = check_leaks()
    md_check = check_markdown_math()
    n_manifest = check_manifest()
    cc_res = run_cpp_crosscheck()
    tamper_res = test_tamper.run_all_tests()

    # Check live audit report invariants
    aud = json.loads((DATA_DIR / "audit_report.json").read_text(encoding="utf-8"))
    test_tamper.check_audit_invariants(aud)

    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={leak_hits}")
    print(f"MANIFEST_FILES={n_manifest}")
    print(f"MD_MATH_BALANCED={list(md_check.keys())}")
    print(f"CPP_MAX_REL_ERR={cc_res['max_rel_err']:.3e}")
    for k in ["T1_pi_hat_x10", "T2_I_e100", "T3_os_b5_A", "T4_C0_holdom", "T5_Z_005"]:
        print(f"  {k}={cc_res['rel_errors'][k]:.3e}")
    print(f"AUDIT={aud['n_checked_by_calculation']} checked, {aud['n_flagged']} flagged {aud['flagged_ids']}")
    print(f"TAMPER={tamper_res['rejected']}/{tamper_res['total']} rejected")
    print("CHECK_ALL=PASS")


if __name__ == "__main__":
    main()
