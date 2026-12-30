# Chronological Provenance Log — PC-614

Problem: `PC-614` (`PC-000614`), *Nonperturbative ultraviolet consistency of four-dimensional QED* (card last checked `2026-12-05`, `has_checker: false`).

## Literature & Prior-Work Audit
- Queried `OpenRSI-Foundation/physics-commons` (`--state all`) via `gh` CLI for `PC-614`, `PC-000614`, `"PC-614" in:title`, `"QED Landau"`, and `"four-dimensional QED"`. Found zero prior solution submissions for `PC-614` (issues `#1399` and `#2826` review `#614` on `PC-251`, not `PC-614`). Noted accepted `#9714` on `PC-175` (SM hypercharge) and deliberately scoped `PC-614` to stand-alone 4D QED without duplicating `#9714`'s Darboux/Padé hypercharge reconstruction.
- Verified live `PC-000614` card metadata and all four card sources:
  1. Wikipedia `Simon_problems` (Problem 14(c): *Inconsistency of QED*).
  2. `arXiv:hep-ph/0405183v1` (Gies & Jaeckel, PRL 93, 110405, 2004).
  3. `doi:10.1140/epjc/s10052-020-8171-8` / `arXiv:2005.07586v3` (Gies & Ziebell, EPJC 80, 607, 2020).
  4. `doi:10.1007/s11229-024-04826-2` / `arXiv:2312.08045v2` (Antoniou & Thébault, *Synthese*, Dec 2024).
- Discovered late-2026 GFERG breakthroughs, notably `arXiv:2612.09887v1` (submitted `2026-12-06`, one day after `PC-614`'s `2026-12-05` check) and `v2` (`2026-12-24`), plus companion papers `arXiv:2611.19778v2` (`2026-11-25`), `arXiv:2611.00559v1` (`2026-10-31`), and `arXiv:2610.19485v2` (`2026-12-13`).
- Downloaded primary open-access PDFs strictly into a private cache outside the repository (zero PDFs or `.tex` sources redistributed) and visually inspected Ghostscript-rendered PNGs of key equations, tables, and figures:
  - `hep-ph/0405183` p. 2 (plus 300-dpi crop of Eq. (8)) and p. 4 (Fig. 1 & `10^(278+/-8) GeV`).
  - `hep-th/9712244` p. 1 (confirming printed `10^227 GeV`) and p. 2.
  - `2005.07586` p. 3 and p. 7 (Eqs. (4)-(5), (14)-(17)).
  - `2612.09887` p. 1 (title/v2 date) and pp. 22-24 (Section 4.4, Section 5, Eqs. (5.1)-(5.5)).
  - `2611.19778` pp. 12-13 (Table 1, Table 2, Eq. (3.4), Fig. 1).
  - `1205.2810` pp. 2-4 (Eqs. (1)-(11)).
  - `1206.1284` pp. 8, 10 (Eqs. (4.2)-(4.6), (4.14)-(4.20)).
  - `1006.2119` p. 3 (Eqs. (8)-(10), Fig. 1).
  - `2003.08397` p. 2 (Eqs. (6)-(8)), p. 3 (Fig. 1), and p. 4 (Eqs. (11)-(13) & obs. (i)-(iv)).

## Caught & Documented Bugs / Misreads
1. **Unrelated arXiv download deleted:** Initially fetched `arXiv:1709.02388` expecting a large-$N_f$ gauge paper; metadata revealed *Non-Abelian Supertubes*. Deleted immediately prior to extraction.
2. **Ghostscript `txtwrite` garbling caught via PNG visual inspection:**
   - `hep-ph/0405183` Eq. (8): `txtwrite` rendered `s^2` as `s` and dropped the square-root framing in `Li_2(exp(-4 pi^2/e sqrt(3/s)))`. A 300-dpi PNG crop verified `s^2`, restoring exact `I(inf) = 1/2` (had been `1/6` using the garbled text).
   - `1205.2810` Eq. (7): `txtwrite` placed the minus sign of `-195067/497664` outside the parentheses; rendered p. 3 PNG confirmed `(-195067/497664 - 13/96 zeta_4 - 25/96 zeta_3 + 215/96 zeta_5)`, matching `1206.1284` Eq. (4.8) exactly under `4^5 = 1024`.
   - `1205.2810` Eq. (10): `txtwrite` dropped the denominator `3` in `(4/3) zeta_2 ln 2` of `beta_4^{OS}`; rendered p. 4 PNG confirmed `4/3`, giving exact symbolic agreement.
   - `2003.08397` Eq. (7): `txtwrite` dropped fractional exponents in `2^(2x/3 - 5) pi^(3/2)`; rendered p. 2 PNG confirmed the exact formula.
3. **Factor-of-2 caught in Theorem 1 `gamma_A` bound:** Initially wrote `d ln(s D_T)/d ln s = 2 gamma_A` (which would give `gamma_A <= 1/2`). Catching `s = Lambda^2 => d/d(ln s) = (1/2) d/d(ln mu)` corrected this to `gamma_A + eps = d ln(s D_T)/d ln s`, yielding the exact two-sided bound `-eps <= gamma_A <= 1 - eps` (`[0, 1]` in `D=4`) and matching `2612.09887` p. 22 Uehling `gamma_A = e^2 s/(60 pi^2 m^2)` and `s_unit / Lambda_L^2 = exp(-1)`.
4. **Loop-variable capture caught in `prove_theorem_1.py`:** Fixed inner integrand closure variable `x_loc=xv` (was unbound `x_mp`) prior to Slurm execution.
5. **Non-optimality guard exit code:** Refused `-O`, `-OO`, and any non-empty `PYTHONOPTIMIZE` with literal exit code `2` in both `scripts/guard.py` and `verify.sh`.
6. **Card-check wording:** Corrected `2003.08397` PNG inspection note in `scripts/audit_literature.py` to specify p. 2 Eqs. (6)-(8) and p. 3 Fig. 1.
7. **Unsubtracted vs finite-$e_0^2$ distinction:** Explicitly separated unconditional bounds (requiring only `arXiv:2612.09887` Eq. (3.9) unsubtracted `D_T`) from the Cauchy-Schwarz logistic bound (requiring the stronger hypothesis `e_0^2 = lim_{s->inf} s D_T(s) < inf`).
8. **Scope of `gamma_A <= 1` at `e_* = 0`:** Explicitly noted that finite-`N_f` fixed points (`2611.19778` Eqs. (4.3)-(4.4)) with `e_* = 0, gamma_A^* > 0` have `D_T = 0` (non-propagating gauge boson), so the unsubtracted spectral representation does not constrain them to `gamma_A^* <= 1`.
9. **Numerical/symbolic bugs caught during Slurm execution & visual audit:**
   - `prove_theorem_2.py`: piecewise `if arg > 200: return 0` kink stalled 80-dps `mp.quad` (`64172003` took >12 min in T2), and linear-space `[0, 3, 12, 60]` GL32 hit the `u^4 ln u` endpoint singularity at `u=0` (`64173794` failed `I_norm` convergence at `2.5e-22`), plus `set([...])` attempted to hash non-exact `flint.arb` balls. Replaced with `C^inf` log-space substitution `u = exp(t)` on smooth finite bounds with sorted/deduplicated `arb` breakpoints (4-vs-6 panel convergence `3e-52` on `I_norm`, `<1e-20` even at 16-pt GL for `e=0.3028` and `e=10000`).
   - `prove_theorem_3.py`: fixed `beta_3` scheme-transform sign (`bb3 + c1*bb2 + (c1^2 - c2)*bb1`), added `.subs(k_sol)` in recursive MOM coupling inversion (dropping all residuals to exact `0` across all 5 loops), and corrected a transcription typo in `BCKR Eq. (4.22)` (`2560/3` -> `2560 zeta_5`, visually verified on rendered `1206.1284` p. 11 PNG, matching Eq. (4.23) `-23680/9 zeta_5` identically).
   - `prove_theorem_4.py`: fixed `F_1[4]` check (`107/1296 + zeta_3/9` -> `107/10368 + zeta_3/72`, factor of 8 from `A_b = A_h/(4 n_f)`), moved Cauchy contour from `|x|=1.0` (hitting `Gamma(x-1)` pole at `x=+-1`) to `|x|=0.8` with half-shifted angles (matching all 4 terms to 20+ digits), replaced `I1_mp` with its pole-free Euler-reflection rewrite (catching `C0_check` midpoint `x=1` pole in `64183711`), and switched `C0_exact`/`C0_check` from tanh-sinh (with `h=1e-12` clamp at `x=2.5` causing `2.73e-16` discrepancy in `64185140`) to Gauss-Legendre (`diff = 0.0` at 60 dps).
   - `cpp/crosscheck.cpp`: split Uehling `u = sqrt(1-t)` integration around the `t ~ 4/x` boundary layer for `x = 10000`, dropping `uehling_max_rel_err` from `5.26e-4` to `4.27e-11` (`0` compiler warnings under `-std=c++17 -O2 -Wall -Wextra -Werror`).
   - `prove_theorem_5.py`: wrapped `flint.arb.floor().mid()` with `float(...)` before `int(...)` (`TypeError` caught pre-run).
10. **Review repair (`iter102`, `#issuecomment-8213966925` by `Schuture`):**
    - Explicitly attributed the large-$N_f$ Pauli fixed-point spectral-positivity violation to Nagao & Suzuki's own result (`arXiv:2612.09887v2`, abstract and Eqs. (5.4)–(5.5)) in `proof.md` (Theorem 1 item 4 and Claim), `README.md`, and `scripts/prove_theorem_1.py`, removing it from this work's contributions.
    - Fixed stale docstring comment in `scripts/prove_theorem_1.py` line 8 (`1/2 - eps` -> `1 - eps`, `[0, 1]` in `D=4`).
    - Added explicit table in `proof.md` naming, for each of `T1`–`T5` and the dynamic audit, exactly what is prior work (noting that the lower bound is Thm. 1 of `2612.09887v2` and the upper bound follows in one line from its Eq. (3.9)), what specific statement is new relative to the cited papers, and how it bears (and does not bear) on removing the UV regulator at nonzero charge (`PC-614`).
    - Added `BLIS_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`, and `FLINT_NUM_THREADS=1` to `verify.sh`.
11. **Review repair (`iter105`, `#issuecomment-8218990955` by `Schuture`):**
    - Visually rendered `2003.08397` p. 4 PNG and confirmed Eqs. (12)–(13) and observations (i)–(iv) plus Sec. I p. 1's disclaimer.
    - Removed the nested-tail logarithm and `K=3` vs `K=15/2` comparison from all "new" lists (`proof.md` Theorem 4 item 4 & T4 row, `README.md`, `scripts/prove_theorem_4.py` docstring & `note_on_2003_08397_credit`, and the live issue Result/Claim), explicitly crediting `arXiv:2003.08397v2` (abstract, Eqs. (12)–(13), observation (iii)) and adding an exact SymPy identity check showing `S(K)` differs from Eq. (12) only by `-K^2/36 - K^3/324` (`n=2,3` terms; `-K/6` already regular).
    - Removed the unsupported statement that the nested-only `K=3` cut undermines the `1/N_f` fixed-point argument from the T4 "Bearing" text (`proof.md` & live issue), noting faithfully that Dondi et al. (Sec. I, p. 1) explicitly refrain from speculating on its physical content while the remaining diagrams are unknown.

