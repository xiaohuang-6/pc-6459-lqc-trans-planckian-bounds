# PC-006459 Research and Verification Log

## 1. Duplicate Check
- Searched `OpenRSI-Foundation/physics-commons` (all issue states) for `PC-006459`, `PC-6459`, `6459`, `trans-Planckian`, `loop quantum gravity`, `loop quantum cosmology`, `LQC`, `Agullo`, and `Ashtekar`: **0** prior submissions for PC-006459 (matches belonged only to distinct problems such as PC-116, PC-41, PC-2475, PC-4959, PC-2438, PC-15614, PC-15610, PC-12660).
- Checked the accepted-submissions index for `6459`, `trans-planck`, `corley`, `jacobson`, `unruh`, `mukhanov`, `dressed metric`, `hybrid lqc`, `lqc`: **0** duplicates.

## 2. Primary Literature Inspection & Citation Verification
- Downloaded and inspected primary arXiv LaTeX sources for `1402.3009` (Cai & Wilson-Ewing 2014, Sec. 4), `1612.04551` (Wilson-Ewing 2017, Secs. 3.2 and 6.2 `\label{ss.planck}`), `2301.10215` (Agullo, Wang, & Wilson-Ewing 2024, Secs. 3.1–3.2 and 6.1 `\label{s.tp}`), `2402.08375` (Garay et al. 2024, Secs. I–VI, Table I, Fig. 5, `\label{AdiabCoeffZeroLQC}`, `\label{LQCscale}`), `1709.03301` (Martineau, Barrau, & Grain 2018, Sec. 3.2 `\label{Mukhanov DA}`), `1711.10861` (Elizaga Navascués, Martín de Blas, & Mena Marugán 2018, Secs. II–III `\label{h-efft2}`, `\label{d-efft2}`, `\label{hybformul}`, `\label{Vbd}`, `\label{roots}`), and `1510.08766` (Bolliet et al. 2016, Abstract and constraint algebra).
- Verified DOIs via Crossref API and checked live HTTP 200 status for arXiv URLs.
- Flagged a minor bibliographic precision note: Agullo, Wang, & Wilson-Ewing [2, Sec. 6.1] cites Brunnemann & Rideout (2008, *Class. Quantum Grav.* **25**, 065002), which studies the *volume* operator rather than directly diagonalizing a length operator.
- Caught and corrected draft section/figure labels before finalizing `proof.md` (`1612.04551` Sec. 6.2, `2301.10215` Sec. 6.1, `2402.08375` Fig. 5 and Table I) and corrected the implied $\hbar = \frac{2}{3\sqrt{3}\gamma^3}$ factor in code units ($8\pi G/3 = \rho_c = 1$).

## 3. Exploratory Solver & 4-Shard Data Audit
- Audited all 4 shards (8,192 rows) scrubbed into `audited_data.json.gz`.
- Confirmed zero non-finite entries, all `A, B, D > 0`, `max|parameter - (0.5 + shard + u)| = 5e-11`, `max|C - parameter| = 0.0`, `max|D - B/A| = 2.473e-10`.
- Independently checked 8 extremal rows via Lohner spectral-norm + Cauchy-majorant `arb` Taylor ODE integration: `max|A - A_ex| <= 1.49448e-10`, `max|B - B_ex| <= 1.85691e-10`, `max|D - D_ex| <= 2.53380e-10`.
- Documented 6 structural/physical defects (unit mismatch missing $2\pi$ so only 2,293/8,192 rows have $\lambda(0) < \ell_{\mathrm{Pl}}$; missing hybrid/DA potentials and ad hoc $v p^4$ term; unnormalized standing-wave initial data inverting the physics at `shard 0, row 1349`; non-asymptotic $t = \pm 10$ truncation; 9.6% coordinate-vs-canonical energy shift at $z_{\min}$; missing Wronskian monitoring and mislabeled `C` column).

## 4. Certified Theorems & Independent Cross-Checks
- Implemented `verify.py` using `python-flint 0.9.0` (`arb`/`acb`, 260-bit precision) with exact integer `man_exp()` outward-rounded `Decimal` intervals (`lo <= arb.lower()` and `hi >= arb.upper()` asserted on every output).
- Caught and fixed three bugs during development: (i) geometric-mean `om_ref` and segmented Lohner propagation across decaying $\omega(t)$ eliminated matrix wrapping (`wr_rad ~ 1e-26`); (ii) forwarded the `analytic` flag into `pow_an`/`sqrt` inside `acb.integral` and switched tail bounds on linear modes to exact conformal-time $O(T^{-7/3})$ bounds; (iii) corrected the `cos^(7/3)` exponent in the `I_hyb_chk`/`I_dm_chk` cross-check integrals.
- Independently cross-checked all 14 key analytic/quadrature constants (`S_hyb_s2`, `S_dm_spp`, `S_dm_s2`, `I_cj_gpp`, `I_cj_gp2`, `I_cj_hpp`, `I_cj_hp2`, `C_cj_2`, `I_DA`, `C_DA`, `S1`, `gamma_S`, `x_U_star`, `eps0_U_max`) against 40-digit `mpmath`: every single value falls strictly inside its certified `verify.py` interval.
- Verified nested interval convergence of certified finite-$k$ `hyb_lin` and `dm_cj` Bogoliubov enclosures across $T = 32, 64, 128, 256$ at $k = 2.5$.
- Fixed Lemma 3.1 and Lemma 4.1 normalization prose in `proof.md` to match `verify.py` identically.

## 5. Verification & Cleanliness
- Executed `sh verify.sh > check_output.txt` (exit `0`, ~45 s, `SUMMARY_JSON "status": "PASS"`).
- Final verification: byte-identical re-run check, external tamper tests, zero trailing whitespace, and privacy/token scan across all 8 deliverable files including decompressed `audited_data.json.gz`.

## 6. Independent Referee Remediation
- Replaced the invalid Cauchy–Schwarz factor `1 + eps1_t2^2 / 4` in Theorem 1(c) with the exact largest eigenvalue `lam_max = 1 + (eta^2 + eta*sqrt(eta^2 + 4))/2` (`eta = eps1_t2/2`) of `[[1, eta], [eta, 1 + eta^2]]` (`det = 1`), updating `verify.py`, `proof.md`, `README.md`, `check_output.txt`, and `candidate.json` (`log10|beta_k^DA|^2 >= 1.673119152, 6.158044600, 37.96993771, 742.0580004` at `lambda_0 = 10, 20, 100, 1895`).
- Applied citation/precision fixes in `proof.md`: distinguished `\label{roots}` ($y_\pm(P_\pm)$) from unlabeled hybrid $x_+$ in Thm 1(b); clarified conformal-time `(1-2x)k^2` vs cosmic-time `(1-2x)k^2/a^2` in Thm 1(c); tightened `eps_0^CJ(1895)` to `<= 1.11e-7`; replaced `"±13%–14%"` with asymmetric `"-12.6% to +14.5%"` in Thm 3(b); added `Sec. V.A` (and clarified `Table I` lists $N_{\mathrm{preinf}}, N_{\mathrm{inf}}$) in Thm 5; clarified Defect #5 applies to `v = 0, t = -10, z_min = 0.500524`.
- Cleaned `verify.py` hygiene: renamed `check_solve_cpp_row` -> `check_toy_row` and removed generic solver filename comments, fixed stale `cos^(4/3)` comment to `cos^(7/3)`, and removed the scratch derivation comment in `exact_om2_coeffs_generic`.
- Re-ran `sh verify.sh > check_output.txt`, synced `candidate.json` verbatim, confirmed `BYTE_IDENTICAL=PASS`, `0` trailing whitespace, `0` symlinks, `0` privacy/token leaks, and `108/108` strictly non-degenerate outward intervals (`lo < hi`).

## 7. Revision 1 Reviewer Remediation
- **Point 1 (Theorem 3(b) — uniform finite-$k$ Unruh tail control, envelope scoping, UV divergence):**
  - Proved the analytical uniform tail bound $K_U(T; \lambda_0, r) \le K_g + B_1(T, r) + B_2(\max(T, t_1), \lambda_0, r)$ for the actual finite-$k$ Unruh oscillator (certified $J_1 \le 7.212341436$, $J_2 \le 0.5925994286$ via elementary `[0, 0.01]` and `[14, \infty)` bounds plus `acb.integral` on `[0.01, 14]`), cross-checked pointwise and by `mpmath` quadrature at 6 parameter sets.
  - Added skew-symmetric energy-norm Grönwall comparison on `[0, T]` proving $\lim_{\lambda_0 \to \infty} |\beta_k^U(r)|^2 = |\beta_\infty^U(r)|^2$ unconditionally and certifying uniform finite-$k$ enclosures for all $\lambda_0 \ge 1895$ across $r \in \{0.5, 1.0, 2.0, 3.0\}$ (added `outward_ub_sci` to avoid float64 underflow on $\delta_T \sim 10^{-390}$ at $r = 0.5$).
  - Distinguished limiting intervals (`beta2_inf`) from finite-$k$ enclosures (`beta2_k`), proved exact cosmic-time vs. conformal-time adiabatic equivalence, renamed the modulation envelope to `io_phase_env` restricted strictly to the massless-bounce ($V = 0$) in/out phase-interference problem (noting Model A vacuum, finite-$k$, and inflationary evolution requirements), and documented the cubic divergence of $\int k^2 |\beta_k^U|^2\,dk$ (certified coefficient $b_{2,\mathrm{lb}}/(6\pi^2) \ge 7.7236573 \times 10^{-5}$ at $r = 1$) together with test-field, adiabatic in-state, and UV-cutoff assumptions.
- **Point 2 (Theorem 4 — WKB/steepest-descent labeling):**
  - Consistently labeled the common exponential rate $\gamma_S = 4S_1/\sqrt{3}$ and relative power-law prefactor $\lambda_0^{-12/5}$ as WKB/steepest-descent predictions (without controlled global large-$k$ Stokes remainder bounds), verified the exact local conformal-time singularity scalings at $t = i/3 - i\epsilon$ ($\epsilon = 10^{-10}$) in `verify.py`, and clearly separated predictions from certified finite-$k$ enclosures and Theorem 3a Visser bounds.
- **Point 3 (Theorem 1(c) — scoping to regularized $-a''/a$ equation and contracting in-state):**
  - Scoped Theorem 1(c), its Model A application in Section 6, and all summaries (`proof.md`, `README.md`, `verify.py`/`check_output.txt`, `candidate.json`) strictly to the regularized equation $v'' + ((1-2x)k^2 - a''/a)v = 0$ and the contracting positive-frequency adiabatic in-state, explicitly noting that full anomaly-free deformed-algebra perturbations require analyzing $-z''/z$, its singular points (including $\Omega = 0$), and the chosen initial and matching conditions.
- Re-ran `sh verify.sh > check_output.txt 2>&1` (exit `0`, ~45 s), synced `candidate.json` verbatim, ran external tamper tests, verified byte-exact repeatability, and passed strict privacy/hygiene scans.
