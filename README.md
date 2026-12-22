# PC-006459: Trans-Planckian Cosmological Modes in Effective LQC (Partial Result)

Honest **`partial_result`** for **PC-006459** (*Do trans-Planckian cosmological modes exist in loop quantum gravity?*).

## Scope

Whether **full non-perturbative LQG** excludes cosmological perturbation modes with physical wavelength $\lambda(t) = 2\pi a(t)/k < \ell_{\mathrm{Pl}}$ remains **open** (neither the discrete area gap nor lattice/separate-universe cell sizes settle it, and the smallest nonzero eigenvalues of the canonical length operators remain unknown; see Garay et al. 2024, Sec. VI; Agullo, Wang, and Wilson-Ewing 2024, Sec. 6.1; Wilson-Ewing 2017, Sec. 6.2; Cai and Wilson-Ewing 2014, Sec. 4).

This package establishes **five certified analytical theorems** on the evolution of trans-Planckian modes in **effective LQC** (hybrid, dressed-metric, and anomaly-free deformed-algebra schemes across linear, superluminal Corley–Jacobson, and Unruh dispersion relations), plus a **complete 4-shard audit** (8,192 rows) of the exploratory toy ODE dataset in `audited_data.json.gz`.

## Summary of Certified Results

All enclosures are certified by `python-flint 0.9.0` (`arb`/`acb`, 260-bit working precision, outward-rounded `Decimal` endpoints via exact integer `man_exp()` floor/ceiling division, Lohner spectral-norm Cauchy-majorant Taylor ODE integration, and exact analytic-flag `acb.integral` cross-checks):

| Result | Certified Statement / Bound |
|---|---|
| **Planck & bounce scales** ($\gamma = 0.2375$) | $\Delta \in [5.16932818806, 5.16932818807]\,\ell_{\mathrm{Pl}}^2$, $\rho_c \in [0.409373816478, 0.409373816479]\,m_{\mathrm{Pl}}^4$, $\kappa_{\mathrm{LQC}} \in [3.20759819730, 3.20759819731]\,m_{\mathrm{Pl}}$, $1\text{ code unit} \in [1.85190768266, 1.85190768267]\,m_{\mathrm{Pl}}$ |
| **Theorem 1** (Scheme dichotomy) | Hybrid $\Omega_{\mathrm{hyb}}^2 > 0$ always; dressed metric tachyonic iff $k < \kappa_{\mathrm{LQC}}$ with exact $S_{\mathrm{DM}}(0) = \pi/3 \in [1.0471975511965, 1.0471975511966]$; **regularized** deformed-algebra model equation ($-a''/a$ mass, contracting positive-frequency adiabatic in-state) has WKB Euclidean integral $C_{\mathrm{DA}} \in [0.79709379872095, 0.79709379872096]$ and unconditional lower bound $|\beta_k^{\mathrm{DA,reg}}|^2 \ge 10^{742.0580004}$ at $\lambda_0 = 1895$ (full $-z''/z$ requires singular-point and matching analysis) |
| **Theorem 2** (Adiabaticity bounds) | Linear $\varepsilon_0^{\mathrm{lin}} \le \frac{4}{27}\lambda_0^{-3}$; Corley–Jacobson ($m=1$) $\varepsilon_0^{\mathrm{CJ}} \le 2^{-4/3}b_1^{-1/2}\lambda_0^{-2} + \frac{4}{27}\lambda_0^{-3}$; Unruh UV limit persists at $\max \varepsilon_0^{U,\infty} \in [0.18481483409096, 0.18481483409097]$ ($x^* \in [0.25784009875733, 0.25784009875734]$); bounce 2nd-order (denom. $(f^2 + 1/3)^2$) $\varepsilon_2^{\mathrm{lin}}(0) = 6/(1 + 3\lambda_0^2)^2$ ($\to 6$ IR, $3/8$ at $\lambda_0 = 1$), Unruh UV $\varepsilon_2^U(0) \to 3/16$ ($\delta(0) \to 3/32$), CJ $\varepsilon_2^{\mathrm{CJ}}(0) = (b_1\lambda_0^4 + 2/3)/(\lambda_0^2(1 + b_1\lambda_0^2) + 1/3)^2 \sim 1/(b_1\lambda_0^4)$ (fixed $b_1 > 0$) |
| **Theorem 3** (Visser bounds & Unruh saturation) | Unconditional $|\beta_{\mathrm{hyb}}^{\mathrm{lin}}(1895)| \le 2.1770510\times 10^{-11}$ and $|\beta_{\mathrm{hyb}}^{\mathrm{CJ}}(1, 1895)| \le 6.6198700\times 10^{-7}$; Unruh UV saturation with uniform finite-$k$ tail control and Grönwall bound proves $\beta_k^U(r) \to \beta_\infty^U(r)$: at $r = 1$, limit $|\beta_\infty^U(1)|^2 \in [0.004573766780, 0.004573766985]$ and uniform finite-$k$ ($\forall \lambda_0 \ge 1895$) $|\beta_k^U(1)|^2 \in [0.004573766568, 0.004573767196]$ (massless-bounce $V=0$ in/out phase envelope `[0.8735792994, 1.144715769]`; test-field, adiabatic in-state, UV cutoff required since $\int k^2|\beta_k^U|^2\,dk$ diverges cubically) |
| **Theorem 4** (WKB/steepest-descent rate & finite-$k$ hierarchy) | Exact integral $S_1 \in [1.1202513003332, 1.1202513003333]$ gives WKB/steepest-descent rate parameter $\gamma_S = 4S_1/\sqrt{3} \in [2.5871095592297, 2.5871095592298]$ (exponential rate and relative $\lambda_0^{-12/5}$ prefactor are WKB/steepest-descent predictions without controlled large-$k$ error bounds); certified $|\beta_{\mathrm{hyb}}|^2 < |\beta_{\mathrm{DM}}|^2$ across $k \in \{2.5, 4.0, 6.0, 8.0\}$, all strictly below Theorem 3a Visser bounds |
| **Theorem 5** (Models A & B) | Model A ($N=141.30$) reaches $\lambda(0) \in [0.0010333328, 5.1666643]\,\ell_{\mathrm{Pl}}$; Model B stays $\ge 13.397\,\ell_{\mathrm{Pl}}$ (Starobinsky) and $\ge 69.064\,\ell_{\mathrm{Pl}}$ (quadratic); ultra-strong kinetic dominance ($V/\rho_c \le 6.7\times 10^{-8}$), $s_{\mathrm{hyb}}^{(s)}(0) > 0$, $\breve{s}_{\mathrm{DM}}^{(s)}(0) < 0$ |
| **4-shard audit** (8,192 rows) | RK4/serialization accurate (`max|D - D_ex| <= 2.53380e-10` on 8 extremal rows), but only **2,293/8,192 (27.99%)** have true $\lambda(0) < \ell_{\mathrm{Pl}}$, 5,819/8,192 start above $m_{\mathrm{Pl}}$ at $t = -10$, full canonical initial-energy shift $-3\dot{H}/(2\omega^2) \in [0.192123757448, 0.192123757449]$ (`19.2%`: kinetic `9.6%` + potential `-Q_0` `9.6%`) for $v = 0$ at $z_{\min}$, and unnormalized standing-wave ICs invert the physics at `shard 0, row 1349`: `D_raw = 4.3895`, `D_norm = 4.0653`, yet true $|\beta_k^{(v)}|^2 \in [0.272522, 0.292039] < |\beta_k^{(0)}|^2 \in [0.640824, 0.640902]$ (`2.19×`–`2.35×` *suppression*) |

## Files

- `proof.md` — Complete mathematical derivations, theorems, 4-shard audit report, and Crossref-verified references.
- `verify.py` — Self-contained `python-flint 0.9.0` verifier reproducing all certified bounds, ODE enclosures, and 4-shard audit checks.
- `verify.sh` — POSIX wrapper invoking `python3 -B verify.py`.
- `check_output.txt` — Exact captured stdout of `sh verify.sh` (`SUMMARY_JSON` with `"status": "PASS"`).
- `audited_data.json.gz` — Scrubbed 4-shard dataset (8,192 rows, zero private paths or identifiers).
- `candidate.json` — Machine-readable summary matching `SUMMARY_JSON` verbatim.
- `log.md` — Research, audit, and verification log.

## Reproduction

```sh
sh verify.sh
```

Expected exit code: `0`, byte-identical to `check_output.txt` (~45 s on a single CPU core with `python-flint 0.9.0`).

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
