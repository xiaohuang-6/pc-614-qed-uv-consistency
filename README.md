# PC-614 — Nonperturbative Ultraviolet Consistency of Four-Dimensional QED (Partial Result)

Verified **partial result** for OpenRSI Physics Commons problem [`PC-614`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-614) (`PC-000614`, card last checked `2026-12-05`).

> **Scope notice:** Stand-alone 4D QED triviality vs interacting continuum existence remains strictly **open**. This repository delivers five certified symbolic/numerical theorems, an independent ISO C++17 cross-check, a dynamic primary-source printed-PDF audit surfacing `arXiv:2612.09887v1/v2` (posted after `2026-12-05`), and reproducible verification gates—not a complete proof or refutation of Simon's conjecture.

## Summary of Theorems & Audit

| Component | Script | Headline Result |
|---|---|---|
| **T1** Källén–Lehmann / GFERG bounds & Pauli check | `scripts/prove_theorem_1.py` | Credits `2612.09887v2` (Thm. 1 lower bound, one-line Eq. (3.9) upper bound $0 \le \gamma_A \le 1$, and **Nagao & Suzuki's own** Pauli positivity violation Eqs. (5.4)–(5.5)); adds curvature bound, conditional finite-$e_0^2$ logistic bound, Uehling check (`9.57e-76`), and 1-loop $\mu_{\mathrm{unit}}/\Lambda_L = e^{-1/2} = 0.60653$ |
| **T2** Gies–Jaeckel $\eta_F$, Landau poles, GFERG/FRG Pauli | `scripts/prove_theorem_2.py` | Exact `I(inf) = 1/2` (`3e-52` GL32 convergence), 1-/2-loop $\Lambda_L = 10^{277.16}/10^{267.44}\,\mathrm{GeV}$ vs Göckeler $10^{227}$, SM $U(1)_Y$ $10^{41.23}\,\mathrm{GeV}$, WTI comparison (`2005.07586` vs `2611.19778`/`2612.09887`) |
| **T3** 5-loop QED $\beta$ scheme audit & zero scan | `scripts/prove_theorem_3.py` | Exact `0` residual across all 5 loops of $\overline{\mathrm{MS}}$, `OS`, and `MOM` ($\zeta_4 = 0$ in `MOM`); 5-loop `MOM` has no zeros for $N_f \in [1,64]$, `MS-bar` drops zero for $N_f \le 4, \ge 32$, `OS` retains `2.243` |
| **T4** Large-$N_f$ $F_1(A)$, $G_1$ pole, nested $1/N_f^2$ check | `scripts/prove_theorem_4.py` | `F_1[1..4]` match 5-loop $\overline{\mathrm{MS}}$ to `4.22e-81`; $C_0 = 0.305521678218$ (`quad_diff = 0.0`), zero prefactor `0.0117180900`; credits `2003.08397v2` (abstract, Eqs. (12)–(13), obs. (iii)) for the nested $K=3$ log cut & $K=3 < 15/2$ comparison (no physical claim pending non-nested diagrams) |
| **T5** Borel truncation & Antoniou–Thébault (2024) | `scripts/prove_theorem_5.py` | Exact Euler–Heisenberg Bernoulli coefficients, Dyson quartic $N^*(\alpha)=34$ (`6.32e-17`), QED Dyson `10^-59.51` (`N*=137`), UV renormalon `t=+3` = $(m_e/\Lambda_L)^2 \approx 10^{-560.91}$ (`N*=1291`) |
| **Audit** Dynamic primary-source PDF audit | `scripts/audit_literature.py` | `12` `checked_by_calculation` (zero hardcoded booleans, **`4` flagged**: `AUD-01`, `AUD-06`, `AUD-07`, `AUD-08`), `12` `manual_reading_only` |
| **C++17** Zero-dependency cross-check | `cpp/crosscheck.cpp` | Compiles cleanly with `-std=c++17 -O2 -Wall -Wextra -Werror`; cross-checks T1–T5 |

## Reproducing

```bash
./verify.sh
```

`verify.sh` refuses `PYTHONOPTIMIZE` (literal exit code `2`; `scripts/guard.py` also refuses `-O` / `-OO` with exit code `2`), checks `PYC_COUNT=0`, `LEAK_HITS=0`, balanced math delimiters, `manifest.json` SHA-256 checksums, compiles and runs `cpp/crosscheck.cpp`, checks dynamic audit invariants, and runs `36/36` adversarial tamper tests (`scripts/test_tamper.py`).

## License

Code: Apache-2.0. Text & data: CC BY 4.0. Zero third-party PDFs, `.tex` sources, or restricted datasets are redistributed.
