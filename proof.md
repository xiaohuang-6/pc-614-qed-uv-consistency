# Certified Partial Result on PC-614: Nonperturbative Ultraviolet Consistency of Four-Dimensional QED

**Problem:** `PC-614` (`PC-000614`), *Nonperturbative ultraviolet consistency of four-dimensional QED* (Simon Problem 14(c); card last checked `2026-12-05`; `has_checker: false`).

**Status / Scope:** Strictly a **partial result**. Whether stand-alone four-dimensional quantum electrodynamics (minimally coupled Dirac matter and an Abelian $U(1)$ gauge field in $3+1$ dimensions) possesses a rigorously constructed interacting continuum limit without a short-distance cutoff—or a complete constructive-QFT triviality proof extending Aizenman & Duminil-Copin (2021) from scalar $\phi_4^4$ to spinor-gauge QED$_4$—remains **open**. We do **not** claim to prove or refute Simon's conjecture in full generality. In particular, Nagao & Suzuki (`arXiv:2612.09887v2`, 24 Dec 2026) require Osterwalder–Schrader reflection positivity of $F_{\mu\nu}$ in a putative continuum limit (and CFT + free-Maxwell factorization for the $e_* \neq 0$ branch), rather than ruling out every conceivable non-CFT or non-factorized strong-coupling limit.

---

## Theorem 1 — Källén–Lehmann / GFERG Effective-Charge Bounds and Pauli-Term Positivity Check

*Prior work credited:* The spectral-positivity monotonicity of the effective charge goes back to Källén (1952) and Gell-Mann & Low (1954). The exact gradient-flow exact renormalization group (GFERG) identification $\beta(e_\tau) = \gamma_A e_\tau$, the unsubtracted representation Eq. (3.9) on unitary renormalized trajectories where the gauge boson propagates, the relation $\gamma_A(\tau) + \epsilon = d\ln[s D_T(s)]/d\ln s$ (with $\epsilon = (4-D)/2$, $s = \Lambda^2$), the lower bound $\gamma_A \ge -\epsilon$ (Theorem 1 & Corollary 1), and the proof that the large-$N_f$ Pauli fixed point violates spectral positivity (abstract and Eqs. (5.4)–(5.5)) are all **Nagao & Suzuki's own results** (`arXiv:2612.09887v2`, Dec 2026). The upper bound $\gamma_A \le 1 - \epsilon$ follows in **one line** from Eq. (3.9) of `arXiv:2612.09887v2` since $s\sigma^2/(s+\sigma^2)^2 \le s/(s+\sigma^2)$.

*Verification and elementary corollaries computed in `scripts/prove_theorem_1.py` (`data/results_t1.json`):*

1. **Unconditional two-sided bounds.** For any positive-measure unsubtracted transverse propagator
   $$D_T(s) = \frac{Z}{s} + \int_{0^+}^\infty \frac{\rho(\sigma^2)}{s + \sigma^2}\,d\sigma^2 \qquad (Z \ge 0,\; \rho(\sigma^2) \ge 0,\; s > 0),$$
   defining $e_{\mathrm{eff}}^2(s) := s D_T(s)$ and $\beta_{\mathrm{eff}}(s) := s \frac{d}{ds} e_{\mathrm{eff}}^2(s)$, SymPy proves pointwise from the kernel $K(s,\sigma^2) = s/(s+\sigma^2)$ that $K - s\partial_s K = s^2/(s+\sigma^2)^2 \ge 0$ and $|s\partial_s(s\partial_s K)|/(s\partial_s K) = |\sigma^2 - s|/(\sigma^2 + s) \le 1$, yielding:
   $$0 \le \beta_{\mathrm{eff}}(s) \le e_{\mathrm{eff}}^2(s) - Z \le e_{\mathrm{eff}}^2(s), \qquad -\epsilon \le \gamma_A(s) \le 1 - \epsilon \quad (0 \le \gamma_A(s) \le 1 \text{ in } D=4),$$
   $$1 \le \frac{e_{\mathrm{eff}}^2(s_2)}{e_{\mathrm{eff}}^2(s_1)} \le \frac{s_2}{s_1} \;\;(s_2 \ge s_1 > 0), \qquad \left|s\frac{d\beta_{\mathrm{eff}}}{ds}\right| \le \beta_{\mathrm{eff}}(s), \qquad (-1)^n \frac{d^n D_T}{ds^n} \ge 0 \;\;(\forall n \ge 0).$$
   Note: the upper bound $\gamma_A \le 1 - \epsilon$ requires the unsubtracted representation of `arXiv:2612.09887` Eq. (3.9); it does **not** constrain non-propagating fixed points with $e_* = 0, \gamma_A^* > 0$ (where $D_T \equiv 0$, e.g. `arXiv:2611.19778v2` Eqs. (4.3)–(4.4)).
   *(Also note the exact derivative convention in `arXiv:2612.09887` Eq. (3.14): since $s = \Lambda^2$, $d\ln(s D_T)/d\ln s = \frac{1}{2}d\ln e_\tau^2/d\ln\Lambda = d\ln e_\tau/d\ln\Lambda = \gamma_A$ in $D=4$.)*

2. **Conditional Cauchy–Schwarz logistic bound under finite bare coupling.** If in addition $e_0^2 := \lim_{s\to\infty} e_{\mathrm{eff}}^2(s) = Z + \int_{0^+}^\infty \rho(\sigma^2)\,d\sigma^2 < \infty$, letting $u = s/(s+\sigma^2) \in [0,1]$ under the probability measure $d\mu = \rho(\sigma^2)\,d\sigma^2/(e_0^2 - Z)$ gives
   $$0 \le \beta_{\mathrm{eff}}(s) \le \frac{(e_{\mathrm{eff}}^2(s) - Z)(e_0^2 - e_{\mathrm{eff}}^2(s))}{e_0^2 - Z} \le \frac{e_0^2 - Z}{4},$$
   with exact equality iff $\rho(\sigma^2) = (e_0^2 - Z)\delta(\sigma^2 - M^2)$ (checked to $<10^{-75}$ in 80-dps Arb; strictly slack on a two-pole spectrum).

3. **One-loop Uehling spectral check & unitarity-ceiling scale.** Using CODATA 2022 $\alpha^{-1} = 137.035999177$, $m_e = 0.00051099895069\,\mathrm{GeV}$, the exact 1-loop massive QED spectral integral reproduces closed-form $\hat{\Pi}(s/m^2)$ across $s/m^2 \in [0.01, 10^4]$ to relative error `9.57e-76`, yields exact IR slope $\gamma_A(s) \to e_R^2 s/(60\pi^2 m^2) = \alpha s/(15\pi m^2)$ (matching `arXiv:2612.09887v2` p. 22; ratio at $s/m^2 = 10^{-20}$ is $1.0000000000000000000$), and shows the resummed 1-loop propagator breaches $\gamma_A \le 1$ at
   $$\alpha_{\mathrm{eff}} = \frac{3\pi}{N_f}, \qquad \frac{s_{\mathrm{unit}}}{s_L} = e^{-1}, \qquad \frac{\mu_{\mathrm{unit}}}{\Lambda_L} = e^{-1/2} = 0.60653065971263342360\ldots$$
   For $N_f = 1$, $\log_{10}(\Lambda_L/\mathrm{GeV}) = 277.161435361617$ and $\log_{10}(\mu_{\mathrm{unit}}/\mathrm{GeV}) = 276.944288120665$; for $N_f = 64$, $\alpha_{\mathrm{unit}} = 0.1472621556$ and $\log_{10}(\mu_{\mathrm{unit}}/\mathrm{GeV}) = 0.87335113$.

4. **Numerical check of Nagao & Suzuki's Pauli-term positivity violation (prior result — not a contribution of this work).** The violation of spectral positivity by the large-$N_f$ Pauli fixed point—specifically that $D_T^{\mathrm{Pauli}}(s) = -1/\{s^2[1 + \ln(\mu^2/s)/\ln(\Lambda_0^2/\mu^2)]\}$ gives $s D_T(s) \to -\infty$, incompatible with $\lim_{s\to 0^+} s D_T(s) = Z \ge 0$—is **Nagao & Suzuki's own result** (`arXiv:2612.09887v2`, abstract and Eqs. (5.4)–(5.5)). We do **not** count it as a contribution of this work; we merely evaluate Eq. (5.4) numerically across $s/\mu^2 \in [10^{-24}, 10^{-1}]$ as a cross-check confirming $D_T < 0$ and $s D_T \to -\infty$ (hence violating $n=0$ Stieltjes monotonicity as well).

---

## Theorem 2 — Gies–Jaeckel (2004) All-Order $\eta_F$ Bounds, Landau-Pole Scales, and GFERG/FRG Pauli Audit

*Prior work credited:* Gies & Jaeckel (`arXiv:hep-ph/0405183`, PRL 93, 110405, 2004 — card source 2), Gies & Ziebell (`arXiv:2005.07586v3`, EPJC 80, 607, 2020 — card source 3), Göckeler et al. (`arXiv:hep-th/9712244`, PRL 80, 4119, 1998), Miransky (1985), and Nagao & Suzuki (`arXiv:2611.00559v1`, `arXiv:2611.19778v2`, `arXiv:2612.09887v2`).

*Derived and certified in `scripts/prove_theorem_2.py` (`data/results_t2.json`):*

1. **Exact properties of Gies–Jaeckel Eq. (8).** Visually verified on a 300-dpi PNG crop of `hep-ph/0405183` p. 2:
   $$I(e^2) = \frac{1}{\pi^2}\int_0^\infty ds\, s^2\, K_2(2\sqrt{s})\,\mathrm{Li}_2\!\left(e^{-\frac{4\pi^2}{e}\sqrt{\frac{3}{s}}}\right).$$
   Using $x = 2\sqrt{s}$ and the Mellin identity $\int_0^\infty x^{\mu-1} K_\nu(x)\,dx = 2^{\mu-2}\Gamma((\mu-\nu)/2)\Gamma((\mu+\nu)/2)$, SymPy proves $\int_0^\infty s^2 K_2(2\sqrt{s})\,ds = 3$ and hence $\lim_{e\to\infty} I(e^2) = \frac{3}{\pi^2}\cdot\frac{\pi^2}{6} = \frac{1}{2}$ (verified numerically to `<1e-34` via $C^\infty$ log-space $u = e^t$ `flint.arb` 32-point Gauss–Legendre with 4-vs-6 panel convergence `3e-52`). Saddle-point minimization of $f(u) = 2u + c/u$ ($c = 4\pi^2\sqrt{3}/e$) yields $u^* = \sqrt{c/2}$, $f_{\min} = 2\sqrt{2c} \propto e^{-1/2}$, proving nonperturbative flatness (all Taylor coefficients at $e = 0$ vanish), strict monotonicity $I'(e^2) > 0$, and $\frac{1}{2}\eta_F^{1\text{-loop}} < \eta_F(e^2) < \eta_F^{1\text{-loop}}$ for all $0 < e < \infty$. At physical $e = \sqrt{4\pi\alpha} = 0.30282212$, $I(e_{\mathrm{phys}}^2) = 1.62318\times 10^{-14}$; at $e = 10, 100, 1000, 10000$, $I(e^2) = 0.02558864, 0.28971566, 0.45649526, 0.49331089$.

2. **Exact 1- and 2-loop Landau poles & critical couplings.**
   - 1-loop pure-electron QED: $\log_{10}(\Lambda_L/\mathrm{GeV}) = 277.161435361617$ (within Gies–Jaeckel's $278 \pm 8$; **50.1614 decades above** Göckeler et al.'s printed $10^{227}\,\mathrm{GeV}$, which would require $\alpha^{-1} = 112.526$).
   - 2-loop exact integral (`hep-th/9712244` Eq. (5) verified via SymPy partial fractions, exponent $b_2/b_1^2 = 9/(2 N_f)$): $\log_{10}(\Lambda_L^{(2)}/\mathrm{GeV}) = 267.441979159953$ (shift `-9.7195` decades).
   - Pure 1-loop SM $U(1)_Y$ ($b_Y = 41/6$, PDG 2024 $\hat{\alpha}^{-1}(M_Z) = 127.930$, $\sin^2\hat{\theta}_W = 0.23129$, $M_Z = 91.1880\,\mathrm{GeV}$): $\log_{10}(\Lambda_{L,Y}/\mathrm{GeV}) = 41.23044430387$ (`+1.23` decades above Gies–Ziebell's quoted $\sim 10^{40}\,\mathrm{GeV}$).
   - Quenched DSE critical coupling (Miransky 1985): $e_{\mathrm{cr,qDSE}}^2 = 4\pi^2/3 = 13.1594725348$ (vs reported qFRG `14.81`, FRG `38.41`, and GFERG GNJL merging `16.8`).

3. **WTI structural audit: Wetterich FRG vs GFERG Pauli fixed points.**
   In Gies & Ziebell (`arXiv:2005.07586v3` Table II), fixed point $C$ has $\eta_\psi = -1.00, \eta_A = 0.00$, with the gauge coupling rendered relevant ($\theta_e = +1.00$) via $\eta_\psi$ entering the truncated vertex flow Eq. (6). In GFERG (`arXiv:2611.19778v2` Eq. (2.4)), exact preservation of the Ward–Takahashi identity forces $\lambda_e = -\gamma_A^*$ independently of $\gamma_\psi$. In the leading large-$N_f$ Pauli model (`2611.19778` Eqs. (3.2)–(3.4)), SymPy confirms the stability eigenvalues $\{1, 2\}$ at $\tilde{\kappa}_*^2 = -2/C_2(0) = 307.44635$ (from printed $C_2(0) = -0.0065052$) and the zero eigenvalue of the $n=1$ kinetic resonance mode ($F_{\mu\nu}\partial^2 F_{\mu\nu}$). We also confirm Gies–Ziebell Eq. (20) $46329 m_e = 23.67407\,\mathrm{GeV}$, Eq. (13) discrete $\mathbb{Z}_2\times\mathbb{Z}_2$ symmetry, and `2611.19778` Table 1 $D=4$ $C_0(0) = 1/(24\pi^2) = 0.004221716$ (vs printed `0.0042215`, relative error `-5.1e-5`).

---

## Theorem 3 — Exact 5-Loop QED $\beta$-Function Scheme Transformations and Zero/Landau-Pole Scan

*Primary sources credited & visually inspected:* Kataev & Larin (`arXiv:1205.2810v2`, Eqs. (1)–(11)) and Baikov, Chetyrkin, Kühn & Rittinger (`arXiv:1206.1284v2`, Eqs. (4.7)–(4.9), (4.22)–(4.23)).

*Derived symbolically in SymPy and evaluated at 80 dps in `scripts/prove_theorem_3.py` (`data/results_t3.json`):*

1. **Exact algebraic scheme verification (zero residuals across all 5 loops).**
   - Universal invariance of $\beta_1, \beta_2$ and exact $L=3,4,5$ transformation laws under $\bar{a} = a(1 + c_1 a + c_2 a^2 + c_3 a^3 + c_4 a^4)$, including $\beta_3 = \bar{\beta}_3 + c_1\bar{\beta}_2 + (c_1^2 - c_2)\bar{\beta}_1$.
   - Kataev–Larin Eq. (2) assembly of $\bar{\beta}_5^{\overline{\mathrm{MS}}}$ from $\bar{b}_5[\mathrm{nlbl}] + \bar{b}_5[3,\mathrm{lbl}] + \bar{b}_5[2,\mathrm{lbl}]$ and $\bar{a}_{1..4},\bar{b}_{1..3}$ reproduces Eq. (7) with **exact residual `0`**, exact cancellation of $\zeta_7$ and $\zeta_3^2$, and surviving $-\frac{13}{96}\zeta_4$.
   - $\overline{\mathrm{MS}} \to \mathrm{OS}$ conversion via $g_2, g_3, g_4$ reproduces Eq. (10) (all 15 rational, $\pi^2$, $\pi^4$, $\ln 2$, $\zeta_3$, $\zeta_5$, $\mathrm{Li}_4(1/2)$, $\mathrm{Li}_5(1/2)$ terms) with **exact residual `['0','0','0','0','0']`**.
   - $\overline{\mathrm{MS}} \to \mathrm{MOM}$ conversion via $\bar{a}_1\dots\bar{a}_4$ reproduces Eq. (11) ($\Psi_1\dots\Psi_5$) with **exact residual `['0','0','0','0','0']`** and exact cancellation of $\zeta_4$ (`0`).
   - Exact equivalence between Kataev–Larin Eqs. (7)/(11) and BCKR Eqs. (4.8)/(4.23) under $A = \alpha/(4\pi) = \frac{1}{4}(\alpha/\pi)$, and exact reduction of generic-$N_f$ BCKR Eqs. (4.7) and (4.22) at $N_f = 1$ to Eqs. (4.8) and (4.23) (`0` residual).

2. **Scheme & loop-order non-robustness of perturbative UV zeros.**
   For $N_f = 1$ (coefficients in $A = \alpha/(4\pi)$ normalization; zeros reported as $\alpha_* = 4\pi A_*$):
   - $\overline{\mathrm{MS}}$ ($\beta_5 = +1506.01789456$): 3-loop `10.2720`, 4-loop `3.0400`, **5-loop: none**.
   - $\mathrm{MOM}$ ($\Psi_5 = +1467.99770412$): 3-loop none, 4-loop `3.2098`, **5-loop: none**.
   - $\mathrm{OS}$ ($\beta_5 = -354.49068092$): 3-loop `3.8850`, 4-loop `2.4541`, **5-loop: `2.2427`** (retains a zero solely because $\beta_5^{\mathrm{OS}} < 0$).

   Across $N_f \in \{1,2,3,4,5,8,12,16,32,64\}$, **5-loop $\mathrm{MOM}$ has zero positive real zeros at every $N_f$** (and 4-loop $\mathrm{MOM}$ loses its zero for $N_f \ge 8$), while 5-loop $\overline{\mathrm{MS}}$ has none for $N_f \le 4$, a transient pair at $N_f \in \{5, 8, 12, 16\}$ (e.g., `(2.5570, 2.7529)` at $N_f=5$; `(1.1203, 2.6636)` at $N_f=16$), and again **none** at $N_f = 32, 64$ (where 4-loop $\overline{\mathrm{MS}}$ still shows `0.6540` and `0.4362`). All perturbative zeros lie in strong coupling where loop-by-loop control has failed.

---

## Theorem 4 — Large-$N_f$ QED $\beta$ Function, Branch Cut, $G_1$ Pole, and Nested $1/N_f^2$ Singularity

*Prior work credited:* Palanques-Mestre & Pascual (1984), Gracey (1996), Holdom (`arXiv:1006.2119v4`, Eqs. (1)–(11)), and Dondi, Dunne, Reichert & Sannino (`arXiv:2003.08397v2`, abstract, Sec. I p. 1, Eqs. (6)–(13), and observations (i)–(iv) on p. 4). (Distinct from accepted `PC-175` `#9714`, which focuses on SM hypercharge and 60-order Darboux/Padé reconstruction.)

*Derived and certified in `scripts/prove_theorem_4.py` (`data/results_t4.json`):*

1. **Exact 5-loop Taylor cross-check.** Cauchy integration of Holdom's $I_1(x)$ on $|x| = 0.8$ matches the exact leading-$N_f$ coefficients extracted from BCKR Eq. (4.7)—$F_1[1] = 3/4$, $F_1[2] = -11/48$, $F_1[3] = -77/1296$, $F_1[4] = 107/10368 + \zeta_3/72$—to max error `4.22e-81`.
2. **Leading simple pole & exponential zero splitting.** Exact residue at $x = 5/2$ ($A = 15/2$) is $\operatorname{Res}_{x=5/2} I_1(x) = 7/(15\pi^2) = 0.04728321903309096000714$, matching Dondi et al. Eq. (8) via $\frac{2}{3}\cdot\frac{7}{15} = \frac{14}{45}$. Two distinct Gauss–Legendre partitions yield the subtracted principal-value constant $C_0 = 0.305521678218218777487906861542$ (`quad_diff = 0.0` at 60 dps; Holdom printed `0.3056`) and zero-splitting prefactor $\frac{15}{2}e^{-15\pi^2 C_0/7} = 0.01171808997659253744410161$ (Holdom printed `0.0117`). For $N_f = 1, 2, 4, 8$, the asymptotic half-splitting $\delta A = 0.011718 e^{-15\pi^2 N_f/7}$ collapses from `7.654e-12` to `3.883e-76`.
3. **Mass-anomalous-dimension pole.** From Holdom Eq. (11), $G_1(A)$ has a simple pole at $A = 15/2$ with exact residue $-1/(2\pi^2)$, driving $\Delta_{\bar{\psi}\psi} = 3 - \gamma_m$ unboundedly negative.
4. **Numerical check of Dondi et al.'s nested $1/N_f^2$ series (prior result — not claimed as new).** Both the logarithmic branch cut $-\frac{1}{2}(1 - K/3)\ln(1 - K/3) = \frac{1}{6}(K - 3)\ln(1 - K/3)$ (finite at $K = 3$) and the comparison $K = 3 < K = 15/2$ are **Dondi, Dunne, Reichert & Sannino's own results** (`arXiv:2003.08397v2`, abstract, Eqs. (12)–(13), and observation (iii) on p. 4), and are **not counted as new**. Shifting the lower summation index of their Eq. (12) from $n = 4$ to $n = 2$ gives
   $$S(K) = -\frac{1}{2}\sum_{n=2}^\infty \frac{(K/3)^n}{n(n-1)} = -\frac{1}{2}\left[\frac{K}{3} + \left(1 - \frac{K}{3}\right)\ln\!\left(1 - \frac{K}{3}\right)\right],$$
   which differs from Eq. (12) only by the elementary low-order polynomial terms (`-K^2/36 - K^3/324` from $n = 2, 3$, with `-K/6` already regular at $K = 3$). We evaluate $S(3) = -1/2$ solely as a numerical truncation check against its 44-term partial sum (`-0.4886363636`, remainder `1/88`). Because this branch cut arises from the closed set of **nested diagrams only**, Dondi et al. (Sec. I, p. 1) explicitly refrain from speculating about its physical content while the remaining $\mathcal{O}(1/N_f^2)$ diagrams are unknown; accordingly, we draw **no conclusion** from it regarding the $1/N_f$ fixed-point argument.

---

## Theorem 5 — Borel-Summability Obstruction, Optimal Truncation, and Antoniou–Thébault (2024) Audit

*Prior work credited:* Dyson (1952), Euler & Heisenberg (1936), Schwinger (1951), Dondi et al. (`arXiv:2003.08397v2`, $t=+3$ UV renormalon), and Antoniou & Thébault (`doi:10.1007/s11229-024-04826-2`, `arXiv:2312.08045v2` — card source 4).

*Derived and certified in `scripts/prove_theorem_5.py` (`data/results_t5.json`):*

1. **Euler–Heisenberg weak-field asymptotics.** SymPy derives $c_n^{(B)} = -2^{2n} B_{2n}/[(2n)(2n-1)(2n-2)]$ (`1/45, -4/315, 8/315, -32/297, 176896/225225` for $n=2\dots 6$; reproducing $2\alpha^2/45$ at $B^4$) and proves strictly positive non-alternating electric-field coefficients $c_n^{(E)} = (-1)^n c_n^{(B)} > 0$. Optimal truncation occurs at $n^* = \lfloor \pi/(2y)\rfloor$ ($y = E/E_c$); at $y = 0.01$, $n^* = 157$, $\log_{10}|t_{n^*}| = -141.98$, tracking Schwinger's pair-production imaginary part ($\log_{10} = -140.63$).
2. **Dyson quartic toy integral.** For $Z(g) = (2\pi)^{-1/2}\int_{-\infty}^\infty e^{-x^2/2 - g x^4/4}\,dx$, SymPy verifies $a_n = (-1)^n (4n)!/[16^n (2n)! n!]$ with ratio $|a_{n+1}/a_n| \sim 4n$ and rigorous alternating-series bound $|Z(g) - S_{N^*}(g)| \le |t_{N^*+1}|$. At $g = \alpha$, $N^* = 34$, $Z(\alpha) = 0.9946920363415802$, remainder `6.316e-17` $\le$ next-term bound `1.268e-16`. In QED, the Dyson instability order $N^*_{\mathrm{Dyson}} = \lfloor 1/\alpha \rfloor = 137$ gives $\log_{10}(e^{-1/\alpha}) = -59.514$.
3. **Exact UV-renormalon / Landau-pole link.** For the leading QED UV renormalon at $t_1 = +3$ in $K = N_f\alpha/\pi$ (`arXiv:2003.08397v2` Sec. IV), SymPy proves identically $3/K = 3\pi/(N_f\alpha) = 2\ln(\Lambda_L/m_e)$: at $N_f = 1$, $N^*_{\mathrm{ren}} = 1291$ and minimum ambiguity $\sim (m_e/\Lambda_L)^2 = 10^{-560.906}$.
4. **Quantitative scoping of Antoniou & Thébault (2024).** At fixed physical $\alpha$, the Dyson and UV-renormalon floors sit **46.34** and **547.74 decades** below $(\alpha/\pi)^5 = 10^{-13.17}$ (comparable to $\delta a_e$ precision), separating practically controlled fixed-order EFT truncations from the genuinely uncontrolled mathematical limits $N \to \infty$ and $\Lambda \to \infty$ at fixed $e_R > 0$.

---

## Dynamic Primary-Source Audit Summary (`data/audit_report.json`)

Strictly `12` `checked_by_calculation` entries (**zero hardcoded booleans**) and `12` `manual_reading_only` entries. **`4` entries dynamically flagged:**
- **`AUD-01` (`hep-th/9712244` p. 1):** Printed $\Lambda_L \simeq 10^{227}\,\mathrm{GeV}$ vs computed 1-loop $10^{277.16}\,\mathrm{GeV}$ (`50.16` decades off; likely transposition `227` vs `277`).
- **`AUD-06` (`2005.07586v3` p. 1):** Printed SM $\Lambda_{\max,\mathrm{SM}} \simeq 10^{40}\,\mathrm{GeV}$ vs pure 1-loop $U(1)_Y$ $10^{41.23}\,\mathrm{GeV}$ (`+1.23` decades; scheme/input sensitivity).
- **`AUD-07` (`2612.09887v1/v2`):** **Catalogue staleness** — v1 posted `2026-12-06` (`+1` day after `PC-614` `checked: 2026-12-05`) and v2 revised `2026-12-24` (`+19` days).
- **`AUD-08` (`2611.19778v2` Table 1):** Printed $D=4$ $C_0(0) = 0.0042215$ vs exact $1/(24\pi^2) = 0.004221716$ (`-5.1e-5` relative quadrature offset).

Unflagged checks match `hep-ph/0405183` (`10^{278\pm 8}`, `I(inf)=1/2`, `e_{cr,qDSE}^2 = 13.16`), `2005.07586` (`Lambda_c = 23.67 GeV`), `2611.19778`/`2612.09887` (`kappa_tilde_*^2 = 307.4`), `1206.1284` (`1506.02`), and `1006.2119` (`C_0 = 0.3056`, `pref = 0.0117`).

---

## What Is Specifically New in Theorems 1–5 and How It Bears on PC-614

Because `PC-614` asks whether the UV regulator can be removed in stand-alone 4D QED while keeping $e_R \neq 0$, we separate **prior published results** (merely reproduced/checked) from the **specific statements new relative to the cited papers**, and state honestly how each bears—or does not bear—on removing the regulator at nonzero charge:

| Section | Prior results reproduced (NOT claimed as new) | Specific statement new relative to cited papers | Bearing on removing the UV regulator at $e_R \neq 0$ (`PC-614`) |
|---|---|---|---|
| **T1** | Lower bound $\gamma_A \ge -\epsilon$ (Thm. 1 of `2612.09887v2`); one-line upper bound $\gamma_A \le 1 - \epsilon$ from its Eq. (3.9); Uehling slope `e_R^2 s/(60 pi^2 m^2)` (`2612.09887v2` p. 22); large-$N_f$ Pauli positivity violation (**Nagao & Suzuki's own result**, `2612.09887v2` abstract & Eqs. (5.4)–(5.5)) | (a) Curvature inequality $\|s\,d\beta_{\mathrm{eff}}/ds\| \le \beta_{\mathrm{eff}}(s)$ (elementary corollary of Eq. (3.9)); (b) conditional Cauchy–Schwarz logistic envelope $0 \le \beta_{\mathrm{eff}}(s) \le (e_{\mathrm{eff}}^2 - Z)(e_0^2 - e_{\mathrm{eff}}^2)/(e_0^2 - Z) \le (e_0^2 - Z)/4$ when $e_0^2 < \infty$ (with single-pole saturation); (c) explicit resummed 1-loop unitarity-ceiling ratio $\mu_{\mathrm{unit}}/\Lambda_L = e^{-1/2}$ ($\alpha_{\mathrm{eff}} = 3\pi/N_f$) | **(b)** shows that *if* a unitary continuum limit kept both $Z = e_R^2 > 0$ and finite bare coupling $e_0^2 < \infty$, $\beta_{\mathrm{eff}}(s)$ would be uniformly bounded by $(e_0^2 - e_R^2)/4$ for all $s > 0$ (and vanish in the UV by integrability), though it does **not** exclude $e_0^2 = \infty$ or prove $e_R = 0$. **(c)** diagnoses only the failure scale of the resummed 1-loop approximation below $\Lambda_L$, not a nonperturbative no-go. |
| **T2** | `I(inf) = 1/2` and no-zero claim (`hep-ph/0405183` Eq. (8)); 2-loop $\Lambda_L$ (`hep-th/9712244` Eq. (5)); $e_{\mathrm{cr,qDSE}}^2 = 4\pi^2/3$ (Miransky 1985); `2005.07586v3` $\mathbb{Z}_2\times\mathbb{Z}_2$ & $\Lambda_c = 23.67\,\mathrm{GeV}$; `2611.19778v2` Table 1–2 & $\lambda_e = -\gamma_A^*$ | Explicit saddle-point exponent $2\sqrt{8\pi^2\sqrt{3}/e}$ establishing all-order perturbative flatness of $I(e^2)$ at $e = 0$; certified values of $I(e^2)$ across $e \in [0.3028, 10^4]$ (`3e-52` GL32 convergence); explicit 2-loop $\Lambda_L^{(2)} = 10^{267.4420}\,\mathrm{GeV}$ and pure 1-loop SM $U(1)_Y$ `10^{41.2304} GeV` benchmarks; side-by-side WTI contrast (`2005.07586v3` Eq. (6) vs `2611.19778v2` Eq. (2.4)) | Shows Gies–Jaeckel's truncation cannot cancel $\eta_F^{1\text{-loop}}$ via any finite-order perturbative expansion in $e^2$, and pinpoints why the truncated Wetterich Pauli fixed point C (`2005.07586v3`) differs structurally from exact-WTI GFERG (`2611.19778v2`). Both remain truncation-level diagnostics (superseded in generality by `2612.09887v2`'s non-truncated Theorem 1 for unitary theories). |
| **T3** | 5-loop $\overline{\mathrm{MS}}$, `OS`, and `MOM` coefficients and $\zeta_7,\zeta_3^2$ / $\zeta_4$ cancellations (`1205.2810v2`, `1206.1284v2`) | Unified 80-dps positive-real-zero scan across loops $1\text{–}5$, three schemes ($\overline{\mathrm{MS}}$, `OS`, `MOM`), and $N_f \in \{1,2,3,4,5,8,12,16,32,64\}$ (plus independent exact zero-residual cross-check of Eqs. (2)–(11) vs Eqs. (4.7)–(4.9), (4.22)–(4.23)) | Demonstrates quantitatively that finite-order perturbative UV zeros at $\alpha_* \sim O(1)$ are scheme- and loop-order-dependent truncation artifacts (5-loop `MOM` has none for all tested $N_f$; 5-loop $\overline{\mathrm{MS}}$ drops zeros for $N_f \le 4, \ge 32$; 5-loop `OS` retains `2.2427`), providing no basis for removing the cutoff at $e_R \neq 0$ (nor ruling out a nonperturbative fixed point). |
| **T4** | $F_1(A)$, residue $7/(15\pi^2)$, `0.3056`, `0.0117`, $G_1$ pole (`1006.2119v4`); $14/(45\pi^2)$, nested $b_n \sim -1/[2\cdot 3^n n(n-1)]$, **logarithmic branch cut $\frac{1}{6}(K-3)\ln(1-K/3)$ finite at $K=3$, and $K=3 < K=15/2$ comparison** (`2003.08397v2` abstract, Eqs. (11)–(13), and obs. (i), (iii)) | 81-digit Cauchy cross-check of $F_1[1..4]$ vs BCKR Eq. (4.7) (`4.22e-81`); 30-digit refinement of $C_0$ (`0.305521678218218777487906861542`, `quad_diff = 0.0`) and 25-digit prefactor (`0.01171808997659253744410161`); elementary $N=44$ partial-sum remainder check (`1/88`) on the $n\ge 2$ form of Eq. (12) (NOT claiming the logarithm or $K=3$ vs $K=15/2$ as new) | **No direct bearing on removing the regulator at $e_R \neq 0$.** Refining $C_0$ and the zero-splitting prefactor sharpens the leading-$1/N_f$ numerics only. The $K=3$ logarithmic branch cut arises from the **nested diagrams only**; Dondi et al. (`2003.08397v2` Sec. I, p. 1) explicitly refrain from speculating about its physical content while the remaining $\mathcal{O}(1/N_f^2)$ diagrams are unknown, so we draw no conclusion about the $1/N_f$ fixed-point argument. |
| **T5** | Euler–Heisenberg Bernoulli coeffs & Schwinger rate (1936/1951); Dyson quartic integral (1952); $t=+3$ UV renormalon (`2003.08397v2`) | Unified optimal-truncation comparison table across Euler–Heisenberg, Dyson quartic (`N^*=34`, `rem = 6.316e-17` at $g=\alpha$), Dyson QED (`N^*=137`, `10^{-59.514}`), and the $t=+3$ UV renormalon written explicitly as $3/K = 2\ln(\Lambda_L/m_e)$ (`N^*=1291`, `10^{-560.906}`), quantifying the `46.34` and `547.74`-decade margins below $(\alpha/\pi)^5$ | Clarifies that non-Borel-summability alone does not spoil finite-order fixed-$\alpha$ EFT predictions relative to $\delta a_e$, while confirming that removing the cutoff ($\Lambda \to \infty$) or summing $N \to \infty$ at fixed $e_R > 0$ remains strictly uncontrolled without a nonperturbative proof or construction. |
| **Audit** | Primary-source printed values | Dynamic, zero-hardcoded-boolean audit flagging `AUD-01` (`hep-th/9712244` `10^227` vs `10^277.16` GeV), `AUD-06` (`2005.07586v3` SM `10^40` vs `10^41.23` GeV), `AUD-07` (`2612.09887v1/v2` posted after `PC-614` `checked: 2026-12-05`), and `AUD-08` (`2611.19778v2` Table 1 `C_0(0)` offset) | Updates the literature record on `PC-614` directly (`2612.09887v1/v2` is the decisive post-check-date development constraining unitary Abelian UV fixed points) and flags printed numerical discrepancies that affect Landau-pole citations. |

**Bottom line on `PC-614`:** None of these new corollaries, closed-form summations, scans, or audits decides whether the cutoff can be removed while keeping $e_R \neq 0$ in full nonperturbative QED$_4$; they provide strictly bounded quantitative diagnostics and a corrected, up-to-date primary-source baseline.

---

## Independent Verification & Open Remainder

A zero-dependency ISO C++17 cross-check (`cpp/crosscheck.cpp`, compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`) independently confirms T1–T5 with zero warnings. `verify.sh` checks `PYC_COUNT=0`, `LEAK_HITS=0`, balanced math delimiters, `manifest.json` SHA-256 integrity, `-O`/`PYTHONOPTIMIZE=1` exit-`2` refusal, and `36/36` adversarial tamper rejections.

Closing `PC-614` completely requires either a rigorous nonperturbative constructive-QFT triviality proof for four-dimensional spinor-gauge QED (removing the CFT/factorization/OS-input assumptions and controlling chiral symmetry breaking and gauge fixing on a continuum limit) or an explicit unitary, Poincaré-invariant, interacting continuum construction with $e_R \neq 0$.
