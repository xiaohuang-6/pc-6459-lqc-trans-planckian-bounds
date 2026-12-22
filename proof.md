# Certified Analysis of Trans-Planckian Cosmological Modes in Effective LQC and 4-Shard Toy-Model Audit (PC-006459)

## Scope and Honest Status (`partial_result`)

Problem **PC-006459** asks:
1. Whether full loop quantum gravity (LQG) excludes cosmological perturbation modes whose physical wavelength $\lambda(t) = 2\pi a(t)/k$ drops below the Planck length $\ell_{\mathrm{Pl}}$; and
2. If such modes are admitted, how they evolve as $\lambda$ approaches or drops below $\ell_{\mathrm{Pl}}$, including wavelength-dependent quantum corrections beyond the homogeneous bounce density effects.

**Full-LQG exclusion remains open.** As explicitly noted in Garay, López González, Martín-Benito, and Neves [1, Sec. VI, limitations paragraph], Agullo, Wang, and Wilson-Ewing [2, Sec. 6.1 `\label{s.tp}`], Wilson-Ewing [3, Sec. 6.2 `\label{ss.planck}`], and Cai and Wilson-Ewing [4, Sec. 4], neither the discrete area gap $\Delta = 4\sqrt{3}\pi\gamma \ell_{\mathrm{Pl}}^2$ nor the minimum cell size of lattice/separate-universe treatments [5] settles whether full LQG excludes sub-Planckian wavelengths. The three principal canonical length-operator proposals—Thiemann [6], Bianchi [7], and Ma, Soo, and Yang [8]—have discrete spectra whose smallest nonzero eigenvalues remain undetermined analytically. Note also a bibliographic subtlety in [2, Sec. 6.1]: the reference cited there for numerical evidence of eigenvalues approaching zero is Brunnemann and Rideout's *volume*-operator study [9] (specifically Part II, *Class. Quantum Grav.* **25**, 065002 (2008); see Part I [9] for results), which establishes accumulation toward zero for higher-valence volume spectra rather than directly diagonalizing a length operator. Furthermore, hybrid and dressed-metric LQC treat perturbations by Fock quantization on a loop-quantized background and therefore *assume* rather than *derive* the existence of arbitrarily short wavelengths [2, Secs. 3.1–3.2, 6.1; 3, Sec. 3.2].

Accordingly, this submission claims an honest **`partial_result`**: it leaves the full non-perturbative LQG exclusion question open, and proves five self-contained, computer-certified theorems governing the *effective-LQC* evolution of trans-Planckian modes across the three standard perturbation frameworks (hybrid LQC, dressed-metric LQC, and a regularized anomaly-free deformed-algebra model equation with mass term $-a''/a$ and contracting positive-frequency adiabatic in-state) and three dispersion classes (linear, superluminal Corley–Jacobson, and Unruh), together with a complete 4-shard (8,192-row) numerical and physical audit of the exploratory toy ODE dataset (`audited_data.json.gz`).

All numerical enclosures below are produced by `verify.py` using `python-flint 0.9.0` (`arb`/`acb` ball arithmetic at 260-bit working precision), with exact outward-rounded `Decimal` endpoints extracted from `arb.lower().man_exp()` and `arb.upper().man_exp()` via exact integer floor/ceiling division. Every quoted bound satisfies strict outward containment (`lo <= exact <= hi`, with zero degenerate/inward rounding).

---

## Section 1. Conventions and Exact LQC Background Scales

We set $\hbar = c = 1$ and $m_{\mathrm{Pl}}^2 = 1/G$ (so $\ell_{\mathrm{Pl}} = t_{\mathrm{Pl}} = m_{\mathrm{Pl}}^{-1}$), matching [1, Sec. I] and [3, Sec. 1]. With Barbero–Immirzi parameter $\gamma = 0.2375$ [10, Sec. III]:
$$\Delta = 4\sqrt{3}\pi\gamma \in [5.16932818806,\, 5.16932818807]\,\ell_{\mathrm{Pl}}^2,$$
$$\rho_c = \frac{3}{8\pi G \gamma^2 \Delta} = \frac{\sqrt{3}}{32\pi^2 \gamma^3}\,m_{\mathrm{Pl}}^4 \in [0.409373816478,\, 0.409373816479]\,m_{\mathrm{Pl}}^4.$$
(The commonly rounded value $\rho_* \approx 0.41\,m_{\mathrm{Pl}}^4$ appears in [1, Sec. IV.A].)

For a spatially flat FLRW universe sourced by a free massless scalar field ($V = 0$, $p = \rho = \rho_c a^{-6}$) with bounce normalization $a(0) = 1$, the effective LQC Friedmann equation $H^2 = \frac{8\pi G}{3}\rho(1 - \rho/\rho_c)$ [1, `\label{friedeqnLQC}`; 10, `\label{LQC}`] has the exact solution [1, Sec. IV.A]:
$$a(t) = \bigl(1 + (t/t_*)^2\bigr)^{1/6}, \qquad H(t) = \frac{t}{3 t_*^2 a^6(t)}, \qquad \dot{H}(t) = \frac{t_*^2 - t^2}{3 t_*^4 a^{12}(t)}, \qquad \rho(t) = \rho_c a^{-6}(t),$$
where $t_* = (24\pi G \rho_c)^{-1/2}$. Defining $x(t) := \rho(t)/\rho_c = a(t)^{-6} = (1 + u^2)^{-1}$ with $u := t/t_*$, we have:
- $H^2 = \frac{1}{3}\kappa_{\mathrm{LQC}}^2 x(1-x)$, $\dot{H} = \kappa_{\mathrm{LQC}}^2 x(2x-1)$,
- Bounce Ricci scalar $R(0) = 6\dot{H}(0) = 48\pi G \rho_c = 2/t_*^2$,
- LQC curvature scale [1, `\label{LQCscale}`]:
  $$\kappa_{\mathrm{LQC}} = \sqrt{R(0)/6} = (\sqrt{3} t_*)^{-1} = \sqrt{8\pi G \rho_c} \in [3.20759819730,\, 3.20759819731]\,m_{\mathrm{Pl}},$$
- Maximum Hubble rate $H_{\max} = H(t_*) = (6 t_*)^{-1} = \kappa_{\mathrm{LQC}}/(2\sqrt{3})$:
  $$H_{\max}/m_{\mathrm{Pl}} \in [0.925953841333,\, 0.925953841334], \qquad H_{\max}/\kappa_{\mathrm{LQC}} \in [0.288675134594,\, 0.288675134595],$$
  $$t_*/t_{\mathrm{Pl}} \in [0.179994573408,\, 0.179994573409], \qquad \kappa_{\mathrm{LQC}}^{-1}/\ell_{\mathrm{Pl}} \in [0.311759746230,\, 0.311759746231],$$
  $$2\pi/\kappa_{\mathrm{LQC}} \in [1.95884425688,\, 1.95884425689]\,\ell_{\mathrm{Pl}}.$$

**Code-unit conversion for the exploratory solver.** Setting $8\pi G/3 = 1$ and $\rho_c = 1$ yields $t_* = 1/3$, $a(t) = (1 + 9t^2)^{1/6}$, $H(t) = 3t/(1 + 9t^2)$, $H_{\max} = 1/2$, $R(0) = 18$, and $\kappa_{\mathrm{LQC}} = \sqrt{3}$ code units. Because $1\text{ code unit} = \sqrt{8\pi G \rho_c / 3} = \kappa_{\mathrm{LQC}}/\sqrt{3}$, we obtain:
- $1\text{ code unit} \in [1.85190768266,\, 1.85190768267]\,m_{\mathrm{Pl}}$,
- $m_{\mathrm{Pl}} \in [0.539983720225,\, 0.539983720226]\text{ code units}$,
- True sub-Planckian physical wavelength $\lambda = 2\pi a/k < \ell_{\mathrm{Pl}} \iff p = k/a > 2\pi m_{\mathrm{Pl}} \in [3.39281777703,\, 3.39281777704]\text{ code units}$.

(Note that setting both $8\pi G/3 = 1$ and $\rho_c = 1$ fixes $G = 3/(8\pi)$ and $\hbar = \frac{2}{3\sqrt{3}\gamma^3} \approx 28.73$ rather than $\hbar = 1$, so the unit wavenumber $p = 1$ is neither $m_{\mathrm{Pl}}$ nor $\kappa_{\mathrm{LQC}}$ nor $2\pi m_{\mathrm{Pl}}$.)

---

## Section 2. Exact Spectral and Sign Dichotomy Across LQC Perturbation Schemes (Theorem 1)

In conformal time $d\eta = dt/a(t)$, the linear mode equations for a massless scalar (or tensor) field in the three main effective-LQC perturbation frameworks take the canonical form $v_k'' + \Omega_{\mathrm{scheme}}^2(\eta, k) v_k = 0$ (Wronskian normalization $v_k v_k'^* - v_k' v_k^* = i$). Equivalently, setting $v(\eta) = a(t)^{-1/2} w(t)$ converts any conformal-time equation $v'' + \Omega_\eta^2 v = 0$ to the cosmic-time canonical oscillator
$$\ddot{w} + \bigl(\Omega_\eta^2/a^2 - q_{\mathrm{c}}(t)\bigr) w = 0, \qquad q_{\mathrm{c}}(t) := \frac{1}{4}H^2 + \frac{1}{2}\dot{H} = \kappa_{\mathrm{LQC}}^2 \left(\frac{11}{12} x^2 - \frac{5}{12} x\right),$$
while writing $w = a^{3/2} \phi$ for a field obeying $\ddot{\phi} + 3H\dot{\phi} + \omega^2(t) \phi = 0$ gives
$$\ddot{w} + \bigl(\omega^2(t) - Q_0(t)\bigr) w = 0, \qquad Q_0(t) := \frac{9}{4}H^2 + \frac{3}{2}\dot{H} = \frac{3}{4}\kappa_{\mathrm{LQC}}^2 x(3x - 1).$$
In code units ($\kappa_{\mathrm{LQC}}^2 = 3$), $q_{\mathrm{c}} = \frac{11}{4} x^2 - \frac{5}{4} x$ and $Q_0 = \frac{9}{4} x(3x - 1) = \frac{9(2 - 9t^2)}{4(1 + 9t^2)^2}$.

**Theorem 1 (Exact Effective-LQC Scheme Dichotomy).** *Let $x = \rho/\rho_c = a^{-6} \in (0, 1]$ and $u = t/t_*$ on the spatially flat massless-scalar effective LQC bounce (with general non-negative potentials treated in part (b)).*

**(a) Hybrid LQC vs. Dressed-Metric LQC ($V = 0$).**
In conformal time [10, `\label{h-efft2}`, `\label{d-efft2}`, `\label{hmass}`, `\label{dmass}`; 1, `\label{muksaseqnLQC}`]:
$$\Omega_{\mathrm{hyb}}^2(\eta, k) = k^2 + s_{\mathrm{hyb}}(\eta), \qquad s_{\mathrm{hyb}}(\eta) = \frac{1}{3} a^2 \kappa_{\mathrm{LQC}}^2 x = \frac{1}{3}\kappa_{\mathrm{LQC}}^2 x^{2/3} > 0,$$
$$\Omega_{\mathrm{DM}}^2(\eta, k) = k^2 + s_{\mathrm{DM}}(\eta), \qquad s_{\mathrm{DM}}(\eta) = -\frac{a''}{a} = \frac{1}{3}\kappa_{\mathrm{LQC}}^2 x^{2/3}(1 - 4x).$$
Hence:
1. Their exact difference is purely the quadratic-density holonomy term:
   $$\Omega_{\mathrm{DM}}^2 - \Omega_{\mathrm{hyb}}^2 = -\frac{4}{3}\kappa_{\mathrm{LQC}}^2 x^{5/3} = -\frac{4}{3} a^2 \kappa_{\mathrm{LQC}}^2 \left(\frac{\rho}{\rho_c}\right)^2 < 0.$$
2. $\Omega_{\mathrm{hyb}}^2 > 0$ strictly for all $t \in \mathbb{R}$ and all $k \ge 0$.
3. Because $\frac{d}{dx}\bigl[\frac{1}{3}(4x^{5/3} - x^{2/3})\bigr] = \frac{2}{9}x^{-1/3}(10x - 1)$, the function $-s_{\mathrm{DM}}(\eta)$ attains a unique global maximum $\kappa_{\mathrm{LQC}}^2$ at $x = 1$ ($t = 0$) and a global minimum $-\frac{3}{5}10^{-2/3}\kappa_{\mathrm{LQC}}^2$ at $x = 1/10$ ($u = 3$). Therefore $\Omega_{\mathrm{DM}}^2$ becomes tachyonic ($\Omega_{\mathrm{DM}}^2 < 0$) *if and only if* $k < \kappa_{\mathrm{LQC}}$. For $k \to 0$, the tachyonic interval is $|u| \le \sqrt{3}$ ($x \in [1/4, 1]$) with exact elementary WKB action:
   $$S_{\mathrm{DM}}(0) = \int_{-\eta(\sqrt{3}t_*)}^{\eta(\sqrt{3}t_*)} \sqrt{\frac{a''}{a}}\,d\eta = \frac{2}{3}\int_0^{\sqrt{3}} \frac{\sqrt{3 - u^2}}{1 + u^2}\,du = \frac{\pi}{3} \in [1.0471975511965,\, 1.0471975511966].$$
4. With linear dispersion, both hybrid and dressed-metric equations are globally smooth and hyperbolic for all $k > 0$, so modes of arbitrarily short wavelength $\lambda \ll \ell_{\mathrm{Pl}}$ are mathematically admissible (their Bogoliubov excitation decays at least as $O((k/\kappa_{\mathrm{LQC}})^{-3})$ by Theorem 3a).

*Proof of $S_{\mathrm{DM}}(0) = \pi/3$.* Substitute $u = \sqrt{3}\sin\theta$, $\theta \in [0, \pi/2]$:
$$\frac{2}{3}\int_0^{\pi/2} \frac{3\cos^2\theta}{1 + 3\sin^2\theta}\,d\theta = \frac{2}{3}\int_0^{\pi/2}\left(-1 + \frac{4}{1 + 3\sin^2\theta}\right)d\theta = \frac{2}{3}\left(-\frac{\pi}{2} + 4\cdot\frac{\pi}{2\sqrt{1\cdot 4}}\right) = \frac{\pi}{3},$$
cross-checked in `verify.py` by `acb.integral`. $\square$

**(b) General non-negative bounce potentials ($V(\phi) \ge 0$, $V_{,\phi\phi}(\phi_B) \ge 0$).**
Following [10, Sec. III, `\label{hybformul}`, `\label{Vbd}`], at the bounce ($\rho = \rho_c$, $H = 0$, $a_B = 1$):
- Hybrid tensor mass $s_{\mathrm{hyb}}^{(t)}(0) = 8\pi G(\rho_c/3 - V(\phi_B))$ is positive iff $V(\phi_B) < \rho_c/3$.
- Hybrid scalar mass $s_{\mathrm{hyb}}^{(s)}(0) = s_{\mathrm{hyb}}^{(t)}(0) + \mathcal{U}_B$ is a concave quadratic in $V(\phi_B)$ with positive root $x_+ = \frac{5 + \sqrt{33 + 8\gamma^2\Delta V_{,\phi\phi}^B}}{12}\rho_c \ge \frac{5 + \sqrt{33}}{12}\rho_c \in [0.895380220544,\, 0.895380220545]\,\rho_c$ (unlabeled equation immediately preceding `\label{u}` in [10, Sec. III]; `\label{roots}` gives the dressed-metric bounding roots $y_\pm(P_\pm)$).
- Dressed-metric tensor mass $\breve{s}_{\mathrm{DM}}^{(t)}(0) = -8\pi G(\rho_c - V(\phi_B)) \le 0$ is never positive.

**(c) Regularized Deformed-Algebra Model Equation — Unconditional Exponential UV Lower Bound.**
In the anomaly-free effective-constraint approach [11, Sec. 3; 12, Introduction; 13, Sec. 3.2 `\label{Mukhanov DA}`], the constraint bracket acquires the factor $\Omega(t) = 1 - 2\rho/\rho_c = 1 - 2x$, turning negative (Euclidean signature) for $|t| < t_*$ ($x > 1/2$). **Scope of this part:** the rigorous result below applies strictly to the *regularized model equation* isolating the leading UV signature-change operator with the smooth mass term $-a''/a$,
$$v'' + \bigl((1 - 2x)k^2 - a''/a\bigr) v = 0 \iff \ddot{w} + \Omega_{\mathrm{DA}}^2(t, k)\,w = 0, \quad \Omega_{\mathrm{DA}}^2(t, k) := (1 - 2x)x^{1/3}k^2 - Q_0(t),$$
and to the **asymptotic contracting positive-frequency (adiabatic) in-state** as $t \to -\infty$ (mapped to the expanding positive-frequency adiabatic out-state as $t \to +\infty$ via Lemma 4.1). It does *not* by itself establish a lower bound for the full anomaly-free deformed-algebra scalar or tensor perturbation equations: a corresponding claim for full deformed-algebra perturbations requires separate analysis of the actual $-z''/z$ mass term (e.g., $z_T = a/\sqrt{\Omega}$ for tensor modes, which is singular at $x = 1/2$, and the full scalar Mukhanov–Sasaki variable $z_S$ in [11, 13]), the singular points of the equation (including $\Omega = 0$ at $t = \pm t_*$), and the chosen initial and junction/matching conditions across the signature-change surfaces. (Note also that [13, Sec. 3.2 `\label{Mukhanov DA}`] has leading UV term $(1-2x)k^2$ in conformal time, i.e., $(1-2x)k^2/a^2$ in cosmic time as $k \to \infty$.)

1. *WKB Euclidean action integral (for the regularized equation).* For $k \to \infty$, the Euclidean WKB action across $|t| \le t_*$ is
   $$S_{\mathrm{DA}}(k) = \int_{-t_*}^{t_*} \sqrt{2x - 1}\,\frac{k}{a(t)}\,dt = C_{\mathrm{DA}}\,\frac{k}{\kappa_{\mathrm{LQC}}}, \qquad C_{\mathrm{DA}} = \frac{2}{\sqrt{3}}\,I_{\mathrm{DA}},$$
   with $I_{\mathrm{DA}} = \int_0^1 \frac{\sqrt{1-u^2}}{(1+u^2)^{2/3}}\,du = \int_0^{\pi/2}\frac{\sin^2\theta}{(1+\cos^2\theta)^{2/3}}\,d\theta \in [0.69030347889138,\, 0.69030347889139]$, giving
   $$C_{\mathrm{DA}} \in [0.79709379872095,\, 0.79709379872096].$$

2. *Unconditional non-WKB exponential lower bound (regularized $-a''/a$ equation, contracting positive-frequency adiabatic in-state).* Work in code units ($t_* = 1/3$, $\kappa_{\mathrm{LQC}} = \sqrt{3}$, $k = \sqrt{3}\lambda_0$). Fix $u_0 = 3/5$ ($t_0 = 1/5$, $x_0 = 25/34$) and $t_2 = \sqrt{5}/3$ ($x_2 = 1/6$). For every $k > 0$:
   - On $[0, t_0]$, $2x - 1$ and $x$ are decreasing and $Q_0(x) = \frac{9}{4}x(3x-1) > 0$, so $-\Omega_{\mathrm{DA}}^2(t, k) \ge \mu^2 := \mu_0^2 k^2$ with $\mu_0 := \sqrt{(2x_0-1)x_0^{1/3}} \in [0.651724500794,\, 0.651724500795]$.
   - On $[0, t_2]$ ($x \in [1/6, 1]$), $\dot{x} < 0$, $\frac{d}{dx}[(1-2x)x^{1/3}] = \frac{1-8x}{3x^{2/3}} < 0$ (since $x \ge 1/6 > 1/8$), and $\frac{d}{dx}[-Q_0(x)] = \frac{9}{4}(1 - 6x) \le 0$. Hence $\Omega_{\mathrm{DA}}^2(t, k)$ is *strictly increasing* on $[0, t_2]$, negative at $t_*$ ($\Omega_{\mathrm{DA}}^2(t_*) = -9/16 < 0$), and positive at $\sqrt{2}t_*$ ($Q_0 = 0, 1-2x = 1/3 > 0$), so it has a unique turning point $t_r \in (t_*, \sqrt{2}t_*)$.
   - For the fundamental even and odd solutions ($w_e(0)=1, \dot{w}_e(0)=0$; $w_o(0)=0, \dot{w}_o(0)=1$), comparison with $y'' - \mu^2 y = 0$ on $[0, t_0]$ yields $w_e(t_0) \ge \cosh(\mu t_0)$, $\dot{w}_e(t_0) \ge \mu\sinh(\mu t_0)$, and $\dot{w}_o(t_0) \ge \cosh(\mu t_0)$. (Proof for $w_e$: $w_e$ remains positive because $\ddot{w}_e = (-\Omega_{\mathrm{DA}}^2)w_e \ge 0$ prevents a first zero; hence $g := w_e - \cosh(\mu t)$ satisfies $g(0)=\dot{g}(0)=0$ and $\ddot{g} - \mu^2 g = (-\Omega_{\mathrm{DA}}^2 - \mu^2)w_e \ge 0$, so variation of parameters gives $g(t) = \int_0^t \mu^{-1}\sinh(\mu(t-s))(-\Omega_{\mathrm{DA}}^2 - \mu^2)w_e(s)\,ds \ge 0$ and $\dot{g}(t) = \int_0^t \cosh(\mu(t-s))(-\Omega_{\mathrm{DA}}^2 - \mu^2)w_e(s)\,ds \ge 0$. Identically for $w_o - \mu^{-1}\sinh(\mu t)$.)
   - On $[t_0, t_r]$, $\Omega_{\mathrm{DA}}^2 \le 0$, so $\dot{w}_e(t_r) \ge \dot{w}_e(t_0) \ge \mu\sinh(\mu t_0)$ and $\dot{w}_o(t_r) \ge \dot{w}_o(t_0) \ge \cosh(\mu t_0)$.
   - On $[t_r, t_2]$, $\Omega_{\mathrm{DA}}^2 \ge 0$ and $\frac{d}{dt}\Omega_{\mathrm{DA}}^2 \ge 0$, so the energy $E(t) := \dot{w}^2 + \Omega_{\mathrm{DA}}^2 w^2$ satisfies $\dot{E}(t) = (\Omega_{\mathrm{DA}}^2)^{\bullet} w^2 \ge 0$, giving $E_e(t_2) \ge \mu^2\sinh^2(\mu t_0)$ and $E_o(t_2) \ge \cosh^2(\mu t_0)$.
   - At $t_2$, define $c := \sqrt{\Omega/2}\bigl(w + \frac{i}{\Omega}(\dot{w} + \frac{\dot{\Omega}}{2\Omega}w)\bigr)$, $\varepsilon_1(t_2) := \dot{\Omega}(t_2)/\Omega(t_2)^2 > 0$, and $\eta := \varepsilon_1(t_2)/2 > 0$. Setting $v := (\dot{w},\, \Omega w)^T$ yields the exact quadratic form
     $$2|c(t_2)|^2 = \frac{1}{\Omega(t_2)}\bigl[\dot{w}^2 + 2\eta\dot{w}(\Omega w) + (1 + \eta^2)(\Omega w)^2\bigr] = \frac{v^T M v}{\Omega(t_2)}, \qquad M := \begin{pmatrix} 1 & \eta \\ \eta & 1 + \eta^2 \end{pmatrix}.$$
     Because $\det M = 1$ and $\operatorname{tr} M = 2 + \eta^2$, the exact eigenvalues of $M$ satisfy $\lambda^2 - (2+\eta^2)\lambda + 1 = 0$, giving $\lambda_{\min}(\eta) = 1/\lambda_{\max}(\eta)$ with $\lambda_{\max}(\eta) := 1 + \frac{1}{2}\bigl(\eta^2 + \eta\sqrt{\eta^2 + 4}\bigr)$. Hence
     $$2|c(t_2)|^2 \ge \frac{E(t_2)}{\lambda_{\max}(\eta)\,\Omega(t_2)}.$$
   - On $[t_2, +\infty)$, $x \le 1/6 \implies 1 - 2x \ge 2/3$ and $-Q_0 = \frac{9}{4}x(1-3x) \ge 0$, so $\Omega_{\mathrm{DA}}^2(t) \ge \frac{2}{3}k^2 x^{1/3} > 0$. By the exact Volterra inequality of Lemma 3.1 below, $|c(+\infty)| \ge e^{-2 K_{\mathrm{tail}}^{\mathrm{DA}}(k)} |c(t_2)|$, where $K_{\mathrm{tail}}^{\mathrm{DA}}(k) = \frac{1}{2}\int_{t_2}^\infty |\delta_{\mathrm{DA}}|\Omega_{\mathrm{DA}}\,dt = O(k^{-1})$ is rigorously upper-bounded term-by-term in `verify.py`.
   - Combining with the exact parity identity $|\alpha_k|^2 = 4|c_e(+\infty)|^2 |c_o(+\infty)|^2$, $|\beta_k|^2 = |\alpha_k|^2 - 1$ (Lemma 4.1 below) yields, for all $k > 0$:
     $$|\beta_k^{\mathrm{DA,reg}}|^2 \ge \frac{e^{-8 K_{\mathrm{tail}}^{\mathrm{DA}}(k)}}{4\,\lambda_{\max}(\eta)^2}\,\frac{\mu^2}{\Omega_{\mathrm{DA}}(t_2)^2}\,\sinh^2(2\mu t_0) - 1,$$
     with certified exponent coefficient $2\mu_0 t_0 \sqrt{3} \in [0.451527979165,\, 0.451527979166]$ in units of $\lambda_0 = k/\kappa_{\mathrm{LQC}}$.

Certified evaluations of this unconditional lower bound for the regularized $-a''/a$ equation with the contracting positive-frequency adiabatic in-state:

| $\lambda_0 = k/\kappa_{\mathrm{LQC}}$ | $K_{\mathrm{tail}}^{\mathrm{DA}}$ upper bound | $\varepsilon_1(t_2)$ upper bound | $\lambda_{\max}(\eta)$ upper bound | $\log_{10}|\beta_k^{\mathrm{DA,reg}}|^2$ lower bound |
|---:|---:|---:|---:|---:|
| 10 | `0.31390763` | `0.017716251` | `1.0088975` | `>= 1.673119152` |
| 20 | `0.15578234` | `0.0088751001` | `1.0044475` | `>= 6.158044600` |
| 100 | `0.031081622` | `0.0017761087` | `1.0008885` | `>= 37.96993771` |
| 1895 (Model A UV) | `0.0016400271` | `0.000093728440` | `1.0000469` | `>= 742.0580004` |

Thus admitting arbitrarily short trans-Planckian modes in this *regularized* deformed-algebra model equation (with mass term $-a''/a$ and contracting positive-frequency adiabatic in-state) yields an unconditional Hadamard-type UV blow-up $|\beta_k^{\mathrm{DA,reg}}|^2 \ge \exp(c\,\lambda_0)$. This is qualitatively aligned with the observational exclusion reported for the full deformed-algebra framework in [12, Abstract], though extending the unconditional bound to full anomaly-free deformed-algebra perturbations requires analyzing the actual $-z''/z$ term, its singular points (including $\Omega = 0$ at $x = 1/2$), and the chosen initial and matching conditions. As heuristic WKB-exponent scalings for the regularized equation, a superluminal Corley–Jacobson dispersion $F_{\mathrm{CJ}} \sim \kappa^2/\kappa_c$ increases the Euclidean action to $O(\lambda_0^2)$, whereas a bounded Unruh dispersion $F_U \to \kappa_c$ saturates it at $O(\kappa_c/\kappa_{\mathrm{LQC}})$. $\square$

---

## Section 3. Exact First- and Second-Order Adiabaticity Bounds (Theorem 2)

For hybrid LQC with $V = 0$ and a general smooth positive dispersion relation $F(\kappa)$ ($\kappa = k/a = \lambda_0 \kappa_{\mathrm{LQC}} x^{1/6}$, $\lambda_0 := \kappa(0)/\kappa_{\mathrm{LQC}}$), setting $\kappa_c = \kappa_{\mathrm{LQC}}$ as in [1, Sec. V.B], writing $u := \kappa/\kappa_{\mathrm{LQC}}$, $f(u) := F(\kappa)/\kappa_{\mathrm{LQC}}$, and $\omega_0(\eta) = a\mathcal{W}_0 = a\kappa_{\mathrm{LQC}}\sqrt{f^2 + x/3}$, the first-order adiabaticity parameter [1, `\label{AdiabCoeffZeroLQC}`] is exact:
$$\varepsilon_0(x, \kappa) := \frac{|\omega_0'|}{\omega_0^2} = \frac{\sqrt{x(1-x)}}{\sqrt{3}\,(f^2 + x/3)^{3/2}}\left|f(f - u f') - \frac{2}{3}x\right|.$$

**Theorem 2 (Exact Adiabaticity Bounds and Second-Order Bounce Obstruction).**
1. **Linear dispersion** ($f = u$): $f(f - uf') = 0$, so for all $x \in (0, 1]$ and $\lambda_0 > 0$:
   $$\varepsilon_0^{\mathrm{lin}}(x, \lambda_0 x^{1/6}) = \frac{2}{3\sqrt{3}}\frac{x\sqrt{1-x}}{(\lambda_0^2 + x^{2/3}/3)^{3/2}} \le \frac{4}{27\,\lambda_0^3},$$
   since $\max_{x \in [0,1]} x\sqrt{1-x} = \frac{2}{3\sqrt{3}}$ (uniquely attained at $x = 2/3$). This bound is asymptotically sharp as $\lambda_0 \to \infty$.

2. **Superluminal Corley–Jacobson dispersion** ($m = 1$, $b_1 > 0$, $f = u\sqrt{1 + b_1 u^2}$ [1, Sec. III; 14]): $f(f - uf') = -b_1 u^4 < 0$, so both terms inside the absolute value have the same sign. Using $(f^2 + x/3)^{3/2} \ge (b_1 u^4)^{3/2}$ on the first term and $\ge u^3$ on the second, for all $x \in (0, 1]$, $\lambda_0 > 0$, and $b_1 > 0$:
   $$\varepsilon_0^{\mathrm{CJ}}(x, \lambda_0 x^{1/6}) \le \frac{1}{2^{4/3}\,b_1^{1/2}\,\lambda_0^2} + \frac{4}{27\,\lambda_0^3}, \qquad 2^{-4/3} \in [0.396850262992,\, 0.396850262993],$$
   since $\max_{x \in [0,1]} x^{1/6}\sqrt{1-x} = \frac{\sqrt{3}}{2^{4/3}}$ (uniquely attained at $x = 1/4$). For $m = 1, b_1 = 1$, the decay is $O(\lambda_0^{-2})$—strictly slower than linear $O(\lambda_0^{-3})$, yet still vanishing in the deep UV (for Model A's UV endpoint $\lambda_0 \approx 1895$, $\varepsilon_0^{\mathrm{CJ}} \le 1.11 \times 10^{-7}$).

3. **Unruh dispersion** ($f = \tanh u$ [1, Sec. III; 15]): As $\lambda_0 \to \infty$ at fixed $x \in (0, 1]$, $f(u) \to 1$ and $u f'(u) \to 0$ exponentially fast, yielding the $k$-independent UV limit
   $$\varepsilon_0^{U,\infty}(x) = \frac{\sqrt{x(1-x)}\,(1 - \frac{2}{3}x)}{\sqrt{3}\,(1 + x/3)^{3/2}}.$$
   Because $\frac{d^2}{dx^2}\ln\bigl(\varepsilon_0^{U,\infty}(x)^2\bigr) = -\frac{1}{x^2} - \frac{1}{(1-x)^2} - \frac{8}{(3-2x)^2} + \frac{3}{(3+x)^2} < 0$ strictly on $(0, 1)$ (as $\frac{8}{(3-2x)^2} > \frac{8}{9} > \frac{1}{3} > \frac{3}{(3+x)^2}$), $\varepsilon_0^{U,\infty}$ is strictly unimodal with a unique global maximum certified by `arb` sign-change bisection of $\frac{1}{x} - \frac{1}{1-x} - \frac{4}{3-2x} - \frac{3}{3+x} = 0$:
   $$x^* \in [0.25784009875733,\, 0.25784009875734], \qquad \max_{x \in [0,1]} \varepsilon_0^{U,\infty}(x) \in [0.18481483409096,\, 0.18481483409097].$$
   This rigorously reproduces the qualitative numerical value ("almost $0.2$") reported in [1, Sec. V.C, Fig. 5 `\label{Fig. Adiabaticiy coefficient LQC}`] and proves that the violation *persists* identically as $\lambda(0)/\ell_{\mathrm{Pl}} \to 0$.

4. **Second-order bounce adiabaticity obstruction.** Immediately after `\label{AdiabCoeffZeroLQC}`, Ref. [1, Sec. IV.C] writes that because $\varepsilon_0(0, k) = 0$ (owing to $H(0) = 0$), *"all the modes can be set up at the bounce in their adiabatic vacuum, regardless of the specific modified dispersion relation and the physical wavenumber."* However, $\dot{H}(0) = \kappa_{\mathrm{LQC}}^2$ attains its *global maximum* at $t = 0$. At the bounce, $a(0) = 1$, $H(0) = 0$, $x(0) = 1$, and $H'(0) = a(0)\dot{H}(0) = \kappa_{\mathrm{LQC}}^2$. Differentiating $\omega_0' = a^2 H \kappa_{\mathrm{LQC}}\,[f(f - u f') - \frac{2}{3}x]/\sqrt{f^2 + x/3}$ with respect to conformal time $\eta$ at $t = 0$ (all terms where the derivative does not hit $H$ vanish) gives $\omega_0''(0) = \kappa_{\mathrm{LQC}}^3\,[f(f - u f') - \frac{2}{3}]/(f^2 + \frac{1}{3})^{1/2}$. Dividing by $\omega_0(0)^3 = \kappa_{\mathrm{LQC}}^3(f^2 + \frac{1}{3})^{3/2}$ yields the exact second-order adiabaticity parameter at the bounce:
   $$\varepsilon_2(0, \kappa) := \frac{|\omega_0''(0)|}{\omega_0(0)^3} = \frac{|f(f - u f') - \frac{2}{3}|}{(f^2 + \frac{1}{3})^2}.$$
   - For **linear** dispersion ($f = \lambda_0$, $f - uf' = 0$): $\varepsilon_2^{\mathrm{lin}}(0, \kappa) = \frac{2/3}{(\lambda_0^2 + 1/3)^2} = \frac{6}{(1 + 3\lambda_0^2)^2}$, which approaches $6 > 1$ as $\lambda_0 \to 0$ and equals $\frac{3}{8} = 0.375$ at $\lambda_0 = 1$ (with signed WKB shift $\delta(0) = -\frac{3}{(1 + 3\lambda_0^2)^2} = -\frac{3}{16}$ at $\lambda_0 = 1$).
   - For **Unruh** dispersion ($\kappa_c = \kappa_{\mathrm{LQC}}$, $f = \tanh\lambda_0$): as $\lambda_0 \to \infty$, $\varepsilon_2^U(0, \kappa) \to \frac{1/3}{(4/3)^2} = \frac{3}{16} = 0.1875 > 0$, inducing a non-vanishing second-order WKB frequency shift $\delta(0) = \frac{1}{2}\omega_0''(0)/\omega_0(0)^3 \to \frac{3}{32} = 0.09375$ right at the bounce even as $\lambda(0) \to 0$.
   - For **superluminal Corley–Jacobson** ($m = 1, b_1 > 0$, $f = \lambda_0\sqrt{1 + b_1\lambda_0^2}$): $\varepsilon_2^{\mathrm{CJ}}(0, \kappa) = \frac{b_1\lambda_0^4 + 2/3}{(\lambda_0^2(1 + b_1\lambda_0^2) + 1/3)^2}$, which for fixed $b_1 > 0$ has leading UV decay $\frac{1}{b_1\lambda_0^4} + O(b_1^{-2}\lambda_0^{-6}) \to 0$ as $\lambda_0 \to \infty$ (and reduces smoothly to $\frac{6}{(1 + 3\lambda_0^2)^2}$ as $b_1 \to 0$).

   In `verify.py`, these expressions (together with $\varepsilon_0(0) = 0$, a non-bounce $\varepsilon_0$ check at $t = 0.25$, and equivalence with Lemma 3.1's $\omega^2$ formula for $\delta$) are verified by directly differentiating $\omega_0(\eta) = a\kappa_{\mathrm{LQC}}\sqrt{f(u)^2 + x/3}$ with respect to conformal time ($d/d\eta = a\,d/dt$) via exact `arb` Taylor series and cross-checked against an `arb` central difference at $t = 0$. Thus vanishing $\varepsilon_0(0, k)$ is a parity artifact of $H(0) = 0$ and does not imply adiabaticity of all modes at the bounce. $\square$

---

## Section 4. Universal Liouville–Green / Visser Bogoliubov Bounds and Unruh UV Saturation (Theorem 3)

**Lemma 3.1 (Self-contained Bogoliubov and tail bound, cf. Visser [16]).**
*Let $v(\eta)$ solve $v'' + \omega^2(\eta) v = 0$ with $C^2$ strictly positive $\omega(\eta) > 0$ on $[a, b] \subseteq \mathbb{R}$. Define the Liouville–Green phase $d\xi = \omega\,d\eta$, the error-control function*
$$\delta(\eta) := \frac{1}{2}\frac{\omega''}{\omega^3} - \frac{3}{4}\frac{(\omega')^2}{\omega^4} = \frac{(\omega^2)''}{4\omega^4} - \frac{5((\omega^2)')^2}{16\omega^6},$$
*and $K(a, b) := \frac{1}{2}\int_a^b |\delta(\eta)|\,\omega(\eta)\,d\eta < \infty$. Writing any solution as $v = (2\omega)^{-1/2}\bigl(c_+(\eta)e^{-i\xi} + c_-(\eta)e^{+i\xi}\bigr)$ with the Lagrange condition $c_+' e^{-i\xi} + c_-' e^{+i\xi} = 0$ (so $c_+ = \sqrt{\omega/2}\bigl(v + \frac{i}{\omega}(v' + \frac{\omega'}{2\omega}v)\bigr) e^{i\xi}$ exactly), the Bogoliubov coefficients between $a$ and $b$ satisfy $|\beta| \le \sinh K(a, b)$, $|\alpha| \le \cosh K(a, b)$. Moreover, for any real solution ($c_- = c_+^* =: c^*$),*
$$|c(b) - c(a)| \le \bigl(e^{2 K(a, b)} - 1\bigr)|c(a)|, \qquad |c(b)| \ge e^{-2 K(a, b)} |c(a)|.$$

*Proof.* Setting $w = \omega^{1/2} v$ yields $w_{\xi\xi} + (1 - \delta)w = 0$. The Lagrange system gives $c_+' = -\frac{i}{2}\delta(c_+ + c_- e^{2i\xi})$ and $c_-' = \frac{i}{2}\delta(c_+ e^{-2i\xi} + c_-)$, preserving $|c_+|^2 - |c_-|^2$. For the positive-frequency solution ($c_+(a) = 1, c_-(a) = 0$), writing $|c_-| = \sinh\theta, |c_+| = \cosh\theta$ yields $|\frac{d}{d\xi}|c_-|| \le \frac{1}{2}|\delta||c_+|$, i.e. $|\theta'(\xi)| \le \frac{1}{2}|\delta(\xi)|$, hence $|\beta| = |c_-(b)| \le \sinh K(a, b)$ and $|\alpha| = \sqrt{1+|\beta|^2} \le \cosh K(a, b)$. For a real solution ($|c_-| = |c_+| = |c|$), $|c_\xi| \le |\delta||c|$, so Grönwall gives $|c(\xi)| \le |c(a)| e^{2K(a,\eta)}$ and $|c(b) - c(a)| \le \int_a^b |c_\xi|\,d\xi \le (e^{2K(a,b)}-1)|c(a)|$, as well as $\frac{d}{d\xi}\ln|c| \ge -|\delta|$, giving $|c(b)| \ge e^{-2K(a,b)}|c(a)|$. $\square$

**Theorem 3 (Universal UV Bounds and Unruh UV Saturation with Uniform Finite-$k$ Control).**
*On the massless-scalar effective LQC bounce, write $K := K(-\infty, +\infty) = 2 K(0, +\infty) = \int_0^\infty |\delta|\omega\,d\eta$ (by time-reversal symmetry), $u = 1 + 9t^2$, and $\lambda_0 = k/\kappa_{\mathrm{LQC}} = k/\sqrt{3}$ (code units).*

**(a) Certified unconditional algebraic UV bounds.** Using $|\delta|\omega \le \frac{|(\omega^2)''|}{4\omega^3} + \frac{5((\omega^2)')^2}{16\omega^5}$:
1. **Hybrid LQC, linear dispersion** (all $\lambda_0 > 0$): $s_{\mathrm{hyb}}(\eta) = u^{-2/3}$, $s_{\mathrm{hyb}}'(\eta) = -12 t u^{-3/2}$ (unique extremum at $u = 3/2$), giving exact $\int_0^\infty |s_{\mathrm{hyb}}''(\eta)|\,d\eta = \frac{16}{3\sqrt{3}}$ and $S_{\mathrm{hyb},2} := \int_0^\infty s_{\mathrm{hyb}}'(\eta)^2\,d\eta = \frac{8}{3} B(3/2, 5/3) \in [0.909752812036,\, 0.909752812037]$. Thus
   $$|\beta_{\mathrm{hyb}}^{\mathrm{lin}}(\lambda_0)| \le \sinh\!\left(\frac{C_{\mathrm{hyb},3}}{\lambda_0^3} + \frac{C_{\mathrm{hyb},5}}{\lambda_0^5}\right),$$
   with $C_{\mathrm{hyb},3} = \frac{4}{27} \in [0.148148148148,\, 0.148148148149]$ and $C_{\mathrm{hyb},5} \in [0.0182377094071,\, 0.0182377094072]$. At Model A's UV endpoint $\lambda_0 = 1895$, this unconditionally certifies $|\beta_{\mathrm{hyb}}^{\mathrm{lin}}| \le 2.1770510 \times 10^{-11}$.

2. **Dressed-metric LQC, linear dispersion** (all $\lambda_0 > 1$): $s_{\mathrm{DM}}(\eta) = u^{-2/3} - 4u^{-5/3}$, $s_{\mathrm{DM}}'(\eta) = 12t u^{-5/2}(10 - u)$, and $s_{\mathrm{DM}}''(\eta) = 12 u^{-10/3}(2u^2 - 43u + 50)$ with exact inflection points $u_\pm = \frac{43 \pm \sqrt{1449}}{4}$. Thus $S_{\mathrm{DM}}'' := \int_0^\infty |s_{\mathrm{DM}}''(\eta)|\,d\eta = 2\bigl(s_{\mathrm{DM}}'(u_-) - s_{\mathrm{DM}}'(u_+)\bigr) \in [20.2494673380,\, 20.2494673381]$ and $S_{\mathrm{DM},2} := \int_0^\infty s_{\mathrm{DM}}'(\eta)^2\,d\eta = \frac{8}{3}[100 B(3/2, 11/3) - 20 B(3/2, 8/3) + B(3/2, 5/3)] \in [21.9777126697,\, 21.9777126698]$. Since $\omega_{\mathrm{DM}}^2 \ge k^2 - 3 = 3(\lambda_0^2 - 1)$ everywhere,
   $$|\beta_{\mathrm{DM}}^{\mathrm{lin}}(\lambda_0)| \le \sinh\!\left(\frac{C_{\mathrm{DM},3}}{(\lambda_0^2 - 1)^{3/2}} + \frac{C_{\mathrm{DM},5}}{(\lambda_0^2 - 1)^{5/2}}\right),$$
   with $C_{\mathrm{DM},3} \in [0.974252951547,\, 0.974252951548]$ and $C_{\mathrm{DM},5} \in [0.440584664098,\, 0.440584664099]$.

3. **Hybrid LQC, superluminal Corley–Jacobson** ($m = 1, b_1 > 0$, all $\lambda_0 > 0$): writing $\omega_\eta^2 = k^2 + \alpha_{\mathrm{CJ}} g + h$ with $\alpha_{\mathrm{CJ}} = 3 b_1 \lambda_0^4$, $g = u^{-1/3}$, $h = u^{-2/3}$, using $\omega_\eta^2 \ge \alpha_{\mathrm{CJ}} g$ and $(|g'|+|h'|/\alpha_{\mathrm{CJ}})^2 \le 2(g'^2 + h'^2/\alpha_{\mathrm{CJ}}^2)$ yields
   $$|\beta_{\mathrm{hyb}}^{\mathrm{CJ}}(b_1, \lambda_0)| \le \sinh\!\left(\frac{C_{\mathrm{CJ},2}}{b_1^{1/2}\lambda_0^2} + \frac{C_{\mathrm{CJ},6}}{b_1^{3/2}\lambda_0^6} + \frac{C_{\mathrm{CJ},10}}{b_1^{5/2}\lambda_0^{10}}\right),$$
   with $C_{\mathrm{CJ},2} \in [2.37721183658,\, 2.37721183659]$, $C_{\mathrm{CJ},6} \in [0.304866348834,\, 0.304866348835]$, and $C_{\mathrm{CJ},10} \in [0.0898301930288,\, 0.0898301930289]$ (all four constituent integrals—$I_{\mathrm{CJ},g''} \in [7.36236679572, 7.36236679573]$, $I_{\mathrm{CJ},g'^2} = \frac{2}{3}B(3/2, 1/6) \in [3.64297597183, 3.64297597184]$, $I_{\mathrm{CJ},h''} \in [6.33652806840, 6.33652806841]$, $I_{\mathrm{CJ},h'^2} = \frac{8}{3}B(3/2, 5/6) \in [2.24050260066, 2.24050260067]$—certified in `verify.py` and cross-checked to 14 digits in `mpmath`). At $\lambda_0 = 1895, b_1 = 1$, this unconditionally certifies $|\beta_{\mathrm{hyb}}^{\mathrm{CJ}}| \le 6.6198700 \times 10^{-7}$.

(All three integrals $S_{\mathrm{hyb},2}$, $S_{\mathrm{DM},2}$, and $S_1$ are cross-checked against independent `acb.integral` evaluations with exact analytic-flag forwarding and explicit endpoint tails.)

**(b) Unruh UV Saturation Theorem with Uniform Finite-$k$ Control.**
Fix $\kappa_c = r\,\kappa_{\mathrm{LQC}}$ ($r > 0$), $\lambda_0 = k/\kappa_{\mathrm{LQC}} > 0$, and $c := \lambda_0/r = k/\kappa_c$. In code units ($t_* = 1/3$, $\kappa_{\mathrm{LQC}} = \sqrt{3}$), with $x(t) = (1 + 9t^2)^{-1}$ and $z(t) := \kappa(t)/\kappa_c = c\,x(t)^{1/6}$, the actual finite-$k$ canonical cosmic-time oscillator ($v = a^{-1/2}w$, $V = 0$) is
$$\ddot{w} + \Omega_U^2(t; k, r)\,w = 0, \qquad \Omega_U^2(t; k, r) = f(t) := g(t) + h(t),$$
where $g(t) := 3r^2\tanh^2(z(t))$ and $h(t) := x - q_{\mathrm{c}} = \frac{9}{4}x - \frac{11}{4}x^2$. (For fixed $k > 0$, comparing with the conformal-time frequency $\omega_\eta = a\Omega_{\mathrm{eff}}$, $\Omega_{\mathrm{eff}} := \sqrt{g(t) + x}$, the term $H/(2\Omega_{\mathrm{eff}})$ in $v' + \frac{\omega_\eta'}{2\omega_\eta}v$ cancels identically; since $\Omega_U/\Omega_{\mathrm{eff}} = 1 + O(t^{-4/3})$, $\dot{\Omega}_U/\Omega_U^2 - \dot{\Omega}_{\mathrm{eff}}/\Omega_{\mathrm{eff}}^2 = O(t^{-2})$, and $\int_0^\infty |\Omega_U - \Omega_{\mathrm{eff}}|\,dt < \infty$, the cosmic-time and conformal-time asymptotic adiabatic in/out Bogoliubov amplitudes $|\alpha_k^U|^2, |\beta_k^U|^2$ coincide identically.)

As $\lambda_0 \to \infty$ on any compact interval $[0, T]$, $\Omega_U^2(t; k, r)$ converges uniformly to the $k$-independent limiting oscillator
$$\ddot{w} + \Omega_\infty^2(t; r)\,w = 0, \qquad \Omega_\infty^2(t; r) := 3r^2 + \frac{9}{4}x - \frac{11}{4}x^2.$$

*Step 1 (Uniform tail bound for the actual finite-$k$ Unruh oscillator).* Let $T \ge 1$ (so $x_T := (1 + 9T^2)^{-1} \le 1/10 < 9/22$ and $h(t) > 0$ strictly on $[T, \infty)$, hence $f(t) > g(t) > 0$). Using $|g''+h''| \le |g''|+|h''|$ and $(g'+h')^2 \le 2(g')^2+2(h')^2$ in Lemma 3.1 gives $K_U(T; \lambda_0, r) := \frac{1}{2}\int_T^\infty |\delta_U(t)|\,\Omega_U(t)\,dt \le K_g + K_h$, with
$$K_g := \int_T^\infty \left(\frac{|g''|}{8 g^{3/2}} + \frac{5(g')^2}{16 g^{5/2}}\right) dt, \qquad K_h := \int_T^\infty \left(\frac{|h''|}{8 f^{3/2}} + \frac{5(h')^2}{16 f^{5/2}}\right) dt.$$
Since $z' = -3txz = -\sqrt{1-x}\,\sqrt{x}\,z < 0$ and $z'' = xz(4 - 7x) \in (0, 4xz)$ on $[T, \infty)$, we have $x\,dt \le \frac{z^2}{c^3\sqrt{1-x_T}}|dz|$, $(z')^2\,dt \le \frac{z^4}{c^3}|dz|$, and $|1 - 3\tanh^2 z| \le 2$, whence changing variables $t \mapsto z \in (0, z_T]$ ($z_T := c\,x_T^{1/6}$) yields
$$K_g \le \frac{1}{r c^3}\left(\frac{1}{2\sqrt{3(1-x_T)}}\int_0^{z_T}\phi_1(z)\,dz + \frac{5}{4\sqrt{3}}\int_0^{z_T}\phi_2(z)\,dz\right),$$
where $\phi_1(z) := z^3\operatorname{sech}^2 z\,(z + 2\tanh z)/\tanh^3 z$ and $\phi_2(z) := z^4\operatorname{sech}^4 z/\tanh^3 z$. Both integrals converge on $(0, \infty)$ ($\phi_1 \sim 3z, \phi_2 \sim z$ as $z \to 0$; exponential decay as $z \to \infty$); splitting at $\delta = 0.01$ (using $\tanh z \ge z - z^3/3$) and $L = 14$ (using $\operatorname{sech} z \le 2e^{-z}$ and $\tanh z \ge \tanh L$) with `acb.integral` on $[\delta, L]$ certifies
$$J_1 := \int_0^\infty \phi_1(z)\,dz \le 7.212341436, \qquad J_2 := \int_0^\infty \phi_2(z)\,dz \le 0.5925994286.$$
For $K_h$, recall $|h'(t)| \le \frac{27}{2}x^{3/2}$ and $|h''(t)| \le c_{h''}(x_0) x^2$ ($c_{h''}(x) := \frac{243}{2} + 495x$) for $x \le x_0 \le 1/10$. Assuming $c \ge 4$, define $t_1$ by $z(t_1) = 2$, i.e., $t_1 = \frac{1}{3}\sqrt{(c/2)^6 - 1}$ ($x(t_1) = (2/c)^6 \le 1/64 < 1/10$), and set $t_B := \max(T, t_1)$:
- On $[T, t_B]$ (where $z \ge 2$, so $f > g \ge \omega_2^2 := 3r^2\tanh^2 2$), using $\int_T^\infty x^2\,dt \le (243T^3)^{-1}$ and $\int_T^\infty x^3\,dt \le (3645T^5)^{-1}$ gives
  $$K_{h,A} \le B_1(T, r) := \frac{c_{h''}(x_T)}{8\omega_2^3\cdot 243 T^3} + \frac{5\cdot(729/4)}{16\omega_2^5\cdot 3645 T^5},$$
  which is completely independent of $\lambda_0$ and decays as $O(r^{-3}T^{-3})$.
- On $[t_B, \infty)$ (where $z \le 2$, so $\tanh z \ge \frac{\tanh 2}{2}z$ and $f > g \ge \tilde{k}^2 x^{1/3}$ with $\tilde{k} := \frac{\sqrt{3}\tanh 2}{2}\lambda_0$), using $\int_{t_B}^\infty x^{3/2}\,dt \le (54t_B^2)^{-1}$ and $\int_{t_B}^\infty x^{13/6}\,dt \le \frac{3}{10\cdot 9^{13/6}t_B^{10/3}}$ gives
  $$K_{h,B} \le B_2(t_B, \lambda_0, r) := \frac{c_{h''}(x(t_B))}{432\tilde{k}^3 t_B^2} + \frac{15\cdot(729/4)}{160\cdot 9^{13/6}\tilde{k}^5 t_B^{10/3}}.$$
Hence, for all $T \ge 1$ and all $\lambda_0 \ge \Lambda_0 \ge 4r$,
$$K_U(T; \lambda_0, r) \le K_U^{\mathrm{unif}}(T, \Lambda_0, r) := \frac{r^2}{\Lambda_0^3}\left(\frac{J_1}{2\sqrt{3(1-x_T)}} + \frac{5J_2}{4\sqrt{3}}\right) + B_1(T, r) + B_2\bigl(\max(T, t_1(\Lambda_0, r)),\, \Lambda_0, r\bigr).$$
(In particular, $\sup_{\lambda_0 \ge \Lambda_0} K_U(T; \lambda_0, r) \to 0$ as $T, \Lambda_0 \to \infty$; and for every fixed finite $\lambda_0 > 0$, once $T$ is large enough that $z_T \le 2$, $K_{h,A} = 0$, $K_g = O(z_T^2) \to 0$, and $B_2 = O(\lambda_0^{-3}T^{-2}) \to 0$, so $K_U(T; \lambda_0, r) \to 0$ as $T \to \infty$.)

*Step 2 (Grönwall comparison on $[0, T]$ and proof of $\beta_k^U(r) \to \beta_\infty^U(r)$).* For all $t \in [0, T]$ and all $\lambda_0 \ge \Lambda_0$ with $z_{\min} := (\Lambda_0/r) x_T^{1/6} \ge 1$,
$$0 < \Delta\Omega^2(t) := \Omega_\infty^2(t) - \Omega_U^2(t) = 3r^2\operatorname{sech}^2(z(t)) \le \delta_T := 12r^2 e^{-2z_{\min}}.$$
Writing $Z_j := (\omega_0 w_j, \dot{w}_j)^T$ with constant $\omega_0 := \sqrt{3}r$, the system reads $\dot{Z}_j = \bigl(\begin{smallmatrix}0&\omega_0\\-\omega_0&0\end{smallmatrix}\bigr)Z_j + \bigl(\begin{smallmatrix}0&0\\-(h-\Delta\Omega^2)/\omega_0&0\end{smallmatrix}\bigr)Z_j$. The first matrix is skew-symmetric and $|h(t)| \le \frac{9}{4}x(t)$ for all $x \in (0, 1]$ (since $11x \le 18$), so $H_0 := \int_0^\infty |h(t)|\,dt \le \frac{9}{4}\cdot\frac{\pi}{6} = \frac{3\pi}{8}$. Standard Grönwall estimation yields $\|Z_j^{(\infty)}(t)\|_2 \le \|Z_j(0)\|_2 e^{H_0/\omega_0}$ and
$$\|Z_j^{(k)}(T) - Z_j^{(\infty)}(T)\|_2 \le \|Z_j(0)\|_2\,\frac{\delta_T T}{\omega_0}\exp\!\left(\frac{2H_0 + \delta_T T}{\omega_0}\right),$$
with $\|Z_e(0)\|_2 = \omega_0$, $\|Z_o(0)\|_2 = 1$, and $|g'(T)| = 6r^2\tanh(z(T))\operatorname{sech}^2(z(T))|z'(T)| \le 24r^2\sqrt{x_T}\,z_{\min}e^{-2z_{\min}}$ (as $ze^{-2z}$ decreases for $z > 1/2$). Combining Step 1 and Step 2 with Lemma 3.1 proves unconditionally that $\lim_{\lambda_0 \to \infty} |\beta_k^U(r)|^2 = |\beta_\infty^U(r)|^2$ for every fixed $r > 0$.

*Step 3 (Certified limiting intervals vs. uniform finite-$k$ enclosures for $\lambda_0 \ge 1895$).* Integrating the limiting oscillator via the Lohner + Cauchy-majorant `arb` Taylor solver on $[0, T]$ certifies the limiting value $|\beta_\infty^U(r)|^2$, and propagating the Step 1–2 bounds in `arb` separately certifies $|\beta_k^U(r)|^2$ for the **actual finite-$k$ Unruh oscillator** uniformly across all $\lambda_0 \ge 1895$ (covering Model A's UV endpoint $\lambda_0 \approx 1895.66$):

*Table 3b-i: Limiting $k \to \infty$ oscillator ($\Omega_\infty^2 = 3r^2 + \frac{9}{4}x - \frac{11}{4}x^2$).*

| $r = \kappa_c/\kappa_{\mathrm{LQC}}$ | $T$ | $K_{\mathrm{tail}}^\infty(T)$ ub | $|\beta_\infty^U(r)|^2$ certified | $|\beta_\infty^U(r)|$ certified | In/out phase envelope $[lo, hi]$ ($V=0$) |
|---:|---:|---:|---|---|---|
| 0.5 | 200 | `1.2028317e-8` | `[0.00004180192018, 0.00004180316453]` | `[0.006465440434, 0.006465536688]` | `[0.9871522614, 1.013014950]` |
| **1.0** | **400** | **`1.8794013e-10`** | **`[0.004573766780, 0.004573766985]`** | **`[0.06762962945, 0.06762963097]`** | **`[0.8735793025, 1.144715766]`** |
| 2.0 | 200 | `1.8794172e-10` | `[0.001157462971, 0.001157463074]` | `[0.03402150748, 0.03402150899]` | `[0.9342325408, 1.070397312]` |
| 3.0 | 200 | `5.5686427e-11` | `[0.0001507976605, 0.0001507976716]` | `[0.01227996989, 0.01227997034]` | `[0.9757398029, 1.024863388]` |

*Table 3b-ii: Actual finite-$k$ Unruh oscillator ($\Omega_U^2 = 3r^2\tanh^2 z + \frac{9}{4}x - \frac{11}{4}x^2$), certified uniformly for all $\lambda_0 \ge 1895$.*

| $r$ | $K_U^{\mathrm{unif}}(T, 1895, r)$ ub | $\delta_T$ ub | $\varepsilon_e$ ub | $|\beta_k^U(r)|^2$ certified ($\forall \lambda_0 \ge 1895$) | In/out phase envelope $[lo, hi]$ ($V=0$) |
|---:|---:|---:|---:|---|---|
| 0.5 | `1.3517951e-8` | `1.49010e-390` | `4.52719e-387` | `[0.00004180184313, 0.00004180324158]` | `[0.9871522495, 1.013014963]` |
| **1.0** | **`5.7857601e-10`** | **`1.53787e-154`** | **`2.39758e-151`** | **`[0.004573766568, 0.004573767196]`** | **`[0.8735792994, 1.144715769]`** |
| 2.0 | `1.6849857e-9` | `1.27428e-96` | `5.03142e-94` | `[0.001157462563, 0.001157463482]` | `[0.9342325288, 1.070397325]` |
| 3.0 | `3.3813784e-9` | `9.61109e-64` | `3.02506e-61` | `[0.0001507973338, 0.0001507979983]` | `[0.9757397762, 1.024863416]` |

*Scope of the phase envelope (massless-bounce in/out problem only).* By Lemma 4.1, the interval `[(|\alpha_k| - |\beta_k|)^2, (|\alpha_k| + |\beta_k|)^2]`—for $r = 1$, `[0.8735793025, 1.144715766]` in the limit (`[0.8735792994, 1.144715769]` uniformly for $\lambda_0 \ge 1895$), i.e., **$-12.6\%$ to $+14.5\%$**—is strictly the sharp standing-wave / phase-interference envelope of the **massless-bounce ($V = 0$) asymptotic adiabatic in-to-out scattering problem**. Translating this envelope into a primordial power-spectrum modulation for Model A is *not* established here and would require: (i) specifying and justifying the Model A initial vacuum state, (ii) verifying the finite-$k$ approximation across the full Model A window (which extends down to $\lambda_0 \approx 0.379$ at the IR end), and (iii) evolving the modes through pre-inflationary kinetic dominance, inflation ($V \neq 0$), and horizon exit.

*Divergent comoving occupation integral, cutoff, state, and test-field assumptions.* Because $|\beta_k^U(1)|^2 \ge b_{2,\mathrm{lb}} = 0.004573766568 > 0$ uniformly for all $\lambda_0 \ge 1895$, applying this positive UV occupation to an **unbounded** set of physical modes $k \in [1895\kappa_{\mathrm{LQC}}, K_{\max}]$ produces a **cubically divergent comoving particle-number integral**:
$$\frac{1}{2\pi^2}\int_{1895\kappa_{\mathrm{LQC}}}^{K_{\max}} k^2 |\beta_k^U(1)|^2\,dk \ge \frac{b_{2,\mathrm{lb}}}{6\pi^2}\bigl(K_{\max}^3 - (1895\kappa_{\mathrm{LQC}})^3\bigr) \longrightarrow +\infty \qquad (K_{\max} \to \infty),$$
with certified coefficient $b_{2,\mathrm{lb}}/(6\pi^2) \ge 7.7236573 \times 10^{-5}$. Because $\Omega_{\mathrm{eff}}(t, k) \to \kappa_c$ in the UV, the corresponding excited-particle energy density $\rho_{\mathrm{pert}}(t) = \frac{1}{2\pi^2 a^3}\int k^2 \Omega_{\mathrm{eff}}(t, k)|\beta_k^U(r)|^2\,dk$ likewise diverges cubically ($\propto \kappa_c K_{\max}^3 / (6\pi^2 a^3)$), and by Shale's theorem the Bogoliubov map between the asymptotic adiabatic in- and out-Fock vacua fails to be unitarily implementable ($\int d^3k\,|\beta_k|^2 = \infty$). Therefore the positive Unruh UV occupation is stated here strictly under three assumptions: (1) a **test-field approximation** (linear perturbations on a fixed effective-LQC background, neglecting backreaction); (2) the **asymptotic adiabatic in-vacuum** at $t \to -\infty$; and (3) a **physical UV cutoff** $K_{\max} < \infty$ (e.g., restricting to a finite observational band such as Model A's $\kappa(0) \le 6080.5\,m_{\mathrm{Pl}}$), as backreaction breaks down as $K_{\max} \to \infty$. By contrast, for linear dispersion Theorem 3a guarantees $|\beta_{\mathrm{hyb/DM}}^{\mathrm{lin}}| = O(\lambda_0^{-3})$, so both $k^2|\beta_k|^2 = O(k^{-4})$ and $k^3|\beta_k|^2 = O(k^{-3})$ are UV-integrable; for superluminal Corley–Jacobson ($m = 1$), Theorem 3a guarantees $k^2|\beta_k|^2 = O(k^{-2})$ (UV-integrable particle number density), whereas bounding the energy-density integrand $k^2 F_{\mathrm{CJ}}|\beta_k|^2 = O(1)$ requires a stronger decay estimate than Theorem 3a alone. $\square$

---

## Section 5. Exact Parity Identity, WKB/Steepest-Descent Stokes Rate, and Certified Finite-$k$ Comparison (Theorem 4)

**Lemma 4.1 (Exact $\mathrm{SU}(1,1)$ parity identity and standing-wave phase envelope).**
*For any even real oscillator $\ddot{w} + \Omega^2(t) w = 0$ ($\Omega^2(-t) = \Omega^2(t)$, $\Omega^2 > 0$ asymptotically) with even/odd fundamental solutions ($w_e(0)=1,\dot{w}_e(0)=0$; $w_o(0)=0,\dot{w}_o(0)=1$), define $u_+(t) := (2\Omega)^{-1/2} e^{-i\xi(t)}$, $u_- := u_+^*$ ($\xi(t) = \int_0^t \Omega$, $W(u_+, u_-) = i$), and $c_j := \lim_{t\to+\infty}\sqrt{\Omega/2}\bigl(w_j + \frac{i}{\Omega}(\dot{w}_j + \frac{\dot{\Omega}}{2\Omega}w_j)\bigr) e^{i\xi(t)}$. Then $2\operatorname{Im}(c_e^* c_o) = 1$, and the in-to-out Bogoliubov coefficients satisfy:*
$$|\alpha_k|^2 = 4|c_e|^2 |c_o|^2, \qquad |\beta_k|^2 = 4\bigl(\operatorname{Re}(c_e c_o^*)\bigr)^2 = |\alpha_k|^2 - 1.$$
*Moreover, for any real unit-adiabatic-action standing wave starting at $t = -T$ with arbitrary phase $\theta$, the final-to-initial adiabatic-action ratio $r_{\mathrm{sw}}(T, \theta) = |\alpha_k e^{-i\theta} + \beta_k e^{i\theta}|^2$ spans the exact sharp envelope*
$$\bigl(|\alpha_k| - |\beta_k|\bigr)^2 \le r_{\mathrm{sw}}(T, \theta) \le \bigl(|\alpha_k| + |\beta_k|\bigr)^2.$$

*Proof.* By the definition of $c_j$, as $t \to +\infty$, $w_j(t) \sim c_j u_+(t) + c_j^* u_-(t)$ (check for the free oscillator: $w_e = \cos(\Omega t) \implies c_e = \sqrt{\Omega/2}$, $w_o = \sin(\Omega t)/\Omega \implies c_o = i/\sqrt{2\Omega}$). Because $\xi$ is odd, time reversal sends $w_e \sim c_e u_- + c_e^* u_+$ and $w_o \sim -c_o u_- - c_o^* u_+$ as $t \to -\infty$. Wronskian conservation $W(w_e, w_o) = 1$ yields $(c_e c_o^* - c_e^* c_o) W(u_+, u_-) = i(c_e c_o^* - c_e^* c_o) = 2\operatorname{Im}(c_e^* c_o) = 1$. Expanding the in-vacuum solution $u_{\mathrm{in}} = A w_e + B w_o$ with $u_{\mathrm{in}} \sim u_+$ as $t \to -\infty$ gives $A c_e^* - B c_o^* = 1$ and $A c_e - B c_o = 0$ (determinant $c_e c_o^* - c_e^* c_o = -i$), whence $A = -i c_o$ and $B = -i c_e$. Evaluating at $t \to +\infty$ yields $\alpha_k = A c_e + B c_o = -2i c_e c_o$ and $\beta_k = A c_e^* + B c_o^* = -2i\operatorname{Re}(c_e c_o^*)$, so $|\alpha_k|^2 = 4|c_e|^2|c_o|^2$, $|\beta_k|^2 = 4(\operatorname{Re}(c_e c_o^*))^2$, and $|\alpha_k|^2 - |\beta_k|^2 = 4(\operatorname{Im}(c_e^* c_o))^2 = 1$. The standing-wave envelope follows immediately from $|\alpha_k e^{-i\theta} + \beta_k e^{i\theta}|^2 = |\alpha_k|^2 + |\beta_k|^2 + 2|\alpha_k||\beta_k|\cos(2\theta + \psi_k)$. $\square$

*(In `verify.py`, `beta2_from_even_odd` and `beta2_conformal_from_w` explicitly assert `wr.contains(1)` on every integration and evaluate $|\beta_k|^2 = 4(\operatorname{Re}(c_e c_o^*))^2$ and $|\alpha_k|^2 = 1 + |\beta_k|^2$ directly from this exact formula.)*

**Theorem 4 (WKB/Steepest-Descent Stokes Rate and Certified Finite-$k$ Hybrid-vs-DM Hierarchy).**
For the analytic bounce $a(t) = (1 + (t/t_*)^2)^{1/6}$, the nearest complex-time branch points lie at $t = \pm i t_*$. For linear dispersion ($\omega_t \sim k/a(t)$), the exact imaginary phase (conformal-time) integral along $t = it_* s$, $s \in [0, 1]$, is
$$\operatorname{Im}\Phi(it_*) = k\operatorname{Im}\eta(it_*) = k t_* S_1, \qquad S_1 := \int_0^1 (1 - s^2)^{-1/6}\,ds = \frac{\sqrt{\pi}\,\Gamma(5/6)}{2\,\Gamma(4/3)} \in [1.1202513003332,\, 1.1202513003333],$$
(cross-checked by `acb.integral`), defining the WKB/steepest-descent exponential decay parameter
$$\gamma_S := \frac{4 S_1}{\sqrt{3}} \in [2.5871095592297,\, 2.5871095592298].$$
Expanding near $t = i t_*$ from below along the imaginary axis ($t = it_* - i\epsilon$, $\eta - i\eta_* = -i\delta$, with $t_* = 1/3$ in code units so $u = 6\epsilon - 9\epsilon^2$ and $\delta = \frac{6^{5/6}}{5}\epsilon^{5/6}(1 + O(\epsilon))$) gives the exact local conformal-time singularity behavior (verified numerically in `arb` at $\epsilon = 10^{-10}$):
$$s_{\mathrm{hyb}}(\eta) = u^{-2/3} = \bigl(5i(\eta - i\eta_*)\bigr)^{-4/5}\bigl(1 + O((\eta - i\eta_*)^{6/5})\bigr), \qquad s_{\mathrm{DM}}(\eta) = -\frac{a''}{a} = \frac{4}{25}(\eta - i\eta_*)^{-2}\bigl(1 + O((\eta - i\eta_*)^{6/5})\bigr).$$

*Explicit scoping (WKB / steepest-descent predictions vs. proved bounds).* The common exponential decay law $|\beta_k|^2 \propto \exp(-\gamma_S \lambda_0)$ and the relative power-law prefactor suppression of hybrid relative to dressed-metric LQC ($\propto \lambda_0^{-12/5}$, suggested by scaling of the first Born integral of $(\eta - i\eta_*)^{-4/5}$ versus the scale-free double pole $\frac{4}{25}(\eta - i\eta_*)^{-2}$) are **WKB / steepest-descent predictions**: we do *not* provide a controlled global complex-$\eta$ Stokes-line asymptotic derivation (including leading non-cancelling Stokes contributions and rigorous large-$k$ remainder bounds) in this work.

What is *rigorously certified* here (in addition to the exact values of $S_1$, $\gamma_S$, and the local singularity scalings above, and Theorem 3a's unconditional Visser upper bounds) is the finite-$k$ hierarchy below, obtained by segmented Lohner + Cauchy-majorant `arb` integrations on $[0, 128]$ with exact conformal-time analytical tail bounds (`exact_lin_K_tail_eta`, valid since $u(128) \ge 37$):

| $k$ (code) | $\lambda_0 = k/\sqrt{3}$ | $|\beta_{\mathrm{hyb}}|^2$ certified | Visser ub ($\mathrm{hyb}$) | $|\beta_{\mathrm{DM}}|^2$ certified | Visser ub ($\mathrm{DM}$) | $e^{-\gamma_S \lambda_0}$ (WKB pred.) |
|---:|---:|---|---:|---|---:|---:|
| 2.5 | `1.443375672..` | `[0.00070745000, 0.00070754240]` | `0.0027250605` | `[0.043983796, 0.043984541]` | `2.4169997` | `0.023892970..` |
| 4.0 | `2.309401076..` | `[0.000028030722, 0.000028035211]` | `0.00015143950` | `[0.0042871327, 0.0042871885]` | `0.014294117` | `0.0025423317..` |
| 6.0 | `3.464101615..` | `[5.8361375e-7, 5.8380566e-7]` | `0.000012963307` | `[0.00020431255, 0.00020431615]` | `0.00077316453` | `0.00012818828..` |
| 8.0 | `4.618802153..` | `[1.5480847e-8, 1.5494036e-8]` | `0.0000022867277` | `[0.0000099880125, 0.0000099883475]` | `0.00011798891` | `0.0000064634507..` |

Every certified value strictly obeys Theorem 3a's unconditional Visser upper bound and confirms $|\beta_{\mathrm{hyb}}|^2 < |\beta_{\mathrm{DM}}|^2$ across $k \in \{2.5, 4.0, 6.0, 8.0\}$, consistent with the WKB/steepest-descent predictions.

---

## Section 6. Certified Scale Mapping for Models A and B (Theorem 5)

Using $\ell_{\mathrm{Pl}} = 1.616255 \times 10^{-35}\,\mathrm{m}$, $1\,\mathrm{Mpc} = 3.0856775814913673 \times 10^{22}\,\mathrm{m}$, and the CMB observable window $\kappa_{\mathrm{today}} \in [10^{-4},\, 0.5]\,\mathrm{Mpc}^{-1}$ [1, Sec. V.B], $\kappa(0) = \kappa_{\mathrm{today}} e^N$ and $\lambda(0) = 2\pi/\kappa(0)$ yield:

| Model [1, Secs. V.A, V.B, V.D; Table I lists $N_{\mathrm{preinf}}, N_{\mathrm{inf}}$] | $N$ | $\kappa(0)/m_{\mathrm{Pl}}$ range | $\kappa(0)/\kappa_{\mathrm{LQC}}$ range | $\lambda(0)/\ell_{\mathrm{Pl}}$ range |
|---|---:|---|---|---|
| Model A (Ashtekar–Gupt [17]) | 141.30 | `[1.2161009, 6080.5048]` | `[0.37913132, 1895.6567]` | `[0.0010333328, 5.1666643]` |
| Model B, Starobinsky [18] | 131.83 | `[9.3799578e-5, 0.46899790]` | `[2.9242932e-5, 0.14621467]` | `[13.397043, 66985.220]` |
| Model B, Quadratic [18] | 130.19 | `[1.8195246e-5, 0.090976231]` | `[5.6725453e-6, 0.028362727]` | `[69.064031, 345320.16]` |

This matches the rounded endpoints quoted in [1, Sec. V.B] (`[1.2, 6.1e3] m_Pl` for Model A; `[9.3e-5, 0.47] m_Pl` for Model B Starobinsky) and confirms that Model B stays safely sub-Planckian under both $\kappa < \kappa_{\mathrm{LQC}}$ and $\lambda > \ell_{\mathrm{Pl}}$ conventions, whereas Model A spans sub-wavelength ($\lambda(0) \approx 5.17\,\ell_{\mathrm{Pl}}$ at its IR end, where $\kappa(0) < \kappa_{\mathrm{LQC}}$) to deeply trans-Planckian ($\lambda(0) \approx 1.03\times 10^{-3}\,\ell_{\mathrm{Pl}}$, $\lambda_0 \approx 1895.66$ at its UV end). At Model A's UV scale ($\lambda_0 \ge 1895$), in the massless-bounce ($V = 0$) test-field problem with the asymptotic adiabatic in-state: (i) Theorem 3b certifies persistent Unruh UV occupation $|\beta_k^U(1)|^2 \in [0.004573766568, 0.004573767196]$ for $\kappa_c = \kappa_{\mathrm{LQC}}$ (its phase envelope `[0.8735792994, 1.144715769]` applies to the massless-bounce in/out phase problem only—not directly to Model A's inflationary power spectrum without justifying the Model A vacuum, finite-$k$ behavior across the window, and inflationary evolution—and extending the positive occupation to unbounded $k$ gives a cubically divergent $\int k^2 |\beta_k^U|^2\,dk$ requiring a UV cutoff); and (ii) Theorem 1c certifies $|\beta_k^{\mathrm{DA,reg}}|^2 \ge 10^{742.0580004}$ at $\lambda_0 = 1895$ strictly for the *regularized* deformed-algebra equation with mass term $-a''/a$ and contracting positive-frequency adiabatic in-state (a corresponding claim for full anomaly-free deformed-algebra perturbations requires separate analysis of the actual $-z''/z$ term, its singular points, and the chosen initial and matching conditions).

At the bounce ($\gamma = 0.2375$), evaluating Theorem 1b for Starobinsky ($V_0 = 1.77 \times 10^{-13}\,m_{\mathrm{Pl}}^4$, $\phi(0) = -1.42, -1.46\,m_{\mathrm{Pl}}$) and quadratic ($m = 1.21 \times 10^{-6}\,m_{\mathrm{Pl}}$, $\phi(0) = 1.033, 0.94\,m_{\mathrm{Pl}}$) potentials certifies ultra-strong kinetic dominance ($V/\rho_c \le 6.7 \times 10^{-8}$), $V_{,\phi\phi}(0) > 0$, strictly positive hybrid scalar masses ($s_{\mathrm{hyb}}^{(s)}(0) \in [3.4295620,\, 3.4295674]\,m_{\mathrm{Pl}}^2$), and strictly negative dressed-metric scalar masses ($\breve{s}_{\mathrm{DM}}^{(s)}(0) \in [-10.288687,\, -10.288674]\,m_{\mathrm{Pl}}^2$, independent of the sign ambiguity of $\sqrt{\mathfrak{f}}$ in [10, `\label{Vbd}`]).

---

## Section 7. Complete 4-Shard Data Audit (`audited_data.json.gz`, 8,192 Rows)

The exploratory solver integrates
$$\ddot{\phi}_1 + 3H\dot{\phi}_1 + p^2\phi_1 = 0, \qquad \ddot{\phi}_2 + 3H\dot{\phi}_2 + p^2(1 + v p^2)\phi_2 = 0, \qquad p(t) = \frac{z}{(1 + 9t^2)^{1/6}},$$
from $t = -10$ to $t = +10$ using 32,768 classical RK4 steps with $z = 0.5 + \mathrm{shard} + u \in [0.5, 4.5)$, $v \in [0, 1)$, and real initial data $\phi_j(-10) = 1, \dot{\phi}_j(-10) = 0$, outputting $A = E_1(+10)$, $B = E_2(+10)$, $C = z$, $D = B/A$ (where $E_j = \dot{\phi}_j^2 + \omega_j^2\phi_j^2$) at 11 significant digits.

**Numerical integrity check.** Across all 4 shards (8,192 rows, 0 non-finite, all $A, B, D > 0$):
- `max|parameter - (0.5 + shard + u)| = 5e-11`, `max|C - parameter| = 0.0`, `max|D - B/A| = 2.473e-10` (all consistent with 11-digit serialization).
- Certified Lohner + Cauchy-majorant `arb` integration on 8 extremal rows (`min_z`, `max_z`, `max_om0`, `max_D`, `min_r1`, `max_r1`, `min_r2`, `max_r2`) bounds the combined RK4 + serialization error by `max|A - A_ex| <= 1.49448e-10`, `max|B - B_ex| <= 1.85691e-10`, `max|D - D_ex| <= 2.53380e-10`. Thus the ODE integration itself is accurate to $\sim 10^{-10}$.

**Six structural and physical defects identified and quantified:**
1. **Unit-convention mismatch and missing $2\pi$.** Using code units $8\pi G/3 = \rho_c = 1$, the counts of rows exceeding each physical threshold are:

   | Threshold (code units) | $p(0) = z > \text{thr}$ | $p(-10) = z/901^{1/6} > \text{thr}$ |
   |---|---:|---:|
   | $m_{\mathrm{Pl}}$ (`0.53998`) | 8,100 / 8,192 (98.88%) | 5,819 / 8,192 (71.03%) |
   | Code unit `1.0` | 7,141 / 8,192 (87.17%) | 2,893 / 8,192 (35.31%) |
   | $\kappa_{\mathrm{LQC}} = \sqrt{3}$ (`1.73205`) | 5,693 / 8,192 (69.49%) | 0 / 8,192 (0.00%) |
   | $2\pi m_{\mathrm{Pl}}$ (`3.39282`, true $\lambda(0) < \ell_{\mathrm{Pl}}$) | **2,293 / 8,192 (27.99%)** | 0 / 8,192 (0.00%) |

   Only 27.99% of rows actually have sub-Planckian physical wavelength $\lambda(0) < \ell_{\mathrm{Pl}}$ at the bounce.

2. **Missing LQG perturbation potentials and ad hoc dispersion.** For $v = 0$, the equation coincides with dressed-metric tensor perturbations ($s_{\mathrm{DM}}^{(t)} = -a''/a$), not hybrid LQC ($s_{\mathrm{hyb}}^{(t)} = +\frac{1}{3}a^2\kappa_{\mathrm{LQC}}^2 x$) and not deformed-algebra LQC ($\Omega = 1 - 2x$). The $v p^4$ term ($v > 0$) is a phenomenological superluminal $m = 1$ Corley–Jacobson law with no LQG derivation; subluminal ($v < 0$) and bounded Unruh dispersions are absent.

3. **Unnormalized standing-wave initial data reversing the physical sign.** Because $\phi_j(-10) = 1, \dot{\phi}_j(-10) = 0$ fixes $\phi$ rather than the adiabatic action $E_j/\omega_j$, the raw ratio $D = B/A$ (`[0.29261776504, 4.3894872417]`) contains a trivial initial-energy factor $1 + v p(-10)^2 \in [1.0000184467,\, 3.0622758935]$. Even after dividing this out, $D_{\mathrm{norm}} = D/(1 + v p(-10)^2) \in [0.2527264589,\, 4.0653398027]$ is dominated by standing-wave phase interference ($r_1 = E_1(10)/E_1(-10) \in [0.2337905514,\, 9.0644871533]$, $r_2 \in [0.2384988951,\, 8.8722647425]$).
   **Certified reversal on the global maximum-$D$ row** (`shard 0, row 1349, z = 0.89760703226, v = 0.95583188444`):
   - Raw output: `D = 4.3894872417`, `D_norm = 4.0653398027` (an apparent 4× amplification by the modified dispersion).
   - Certified true Bogoliubov particle production (`verify.py`):
     - $v = 0$: $|\beta_k^{(0)}|^2 \in [0.640824,\, 0.640902]$, phase envelope $[0.230768,\, 4.33281]$;
     - $v = 0.95583$: $|\beta_k^{(v)}|^2 \in [0.272522,\, 0.292039]$, phase envelope $[0.344974,\, 2.81262]$;
     - True suppression ratio $|\beta_k^{(0)}|^2 / |\beta_k^{(v)}|^2 \in [2.19431,\, 2.35174]$.
   The apparent 4.07× enhancement is purely a destructive-interference dip of the $v = 0$ standing wave; the superluminal dispersion actually *suppresses* particle production by more than a factor of 2.19×.

4. **Non-asymptotic symmetric truncation ($t = \pm 10$).** $a(\pm 10) = 901^{1/6} \approx 3.108$, giving only $\sim 3.1\times$ redshift from the bounce; 71.03% of rows start with $p(-10) > m_{\mathrm{Pl}}$ (35.31% with $p(-10) > 1$ code unit).

5. **Coordinate vs. canonical energy shift.** For the rescaled canonical oscillator $w = a^{3/2}\phi$ of Section 2 obeying $\ddot{w} + (\omega^2 - Q_0)w = 0$ with $Q_0 = \frac{9}{4}H^2 + \frac{3}{2}\dot{H}$, the canonical energy per comoving volume is
   $$\frac{E_w}{a^3} = \left(\dot{\phi} + \frac{3}{2}H\phi\right)^2 + (\omega^2 - Q_0)\phi^2 = E_\phi + 3H\phi\dot{\phi} - \frac{3}{2}\dot{H}\phi^2.$$
   The output diagnostic $E_\phi = \dot{\phi}^2 + \omega^2\phi^2$ omits both the canonical velocity shift $\frac{3}{2}H\phi$ and the $-Q_0\phi^2$ potential term. At the stated initial data $\phi(-10) = 1, \dot{\phi}(-10) = 0$ (where $E_\phi(-10) = \omega(-10)^2$), the full relative shift is $-\frac{3\dot{H}(-10)}{2\omega(-10)^2}$. For the linear mode ($v = 0$) at $t = -10$ and $z_{\min} = 0.50052400128$ (`shard 0, row 447`; $H(-10) = -\frac{30}{901}$, $\dot{H}(-10) = -\frac{2697}{901^2}$, $Q_0(-10) = -\frac{4041}{2\cdot 901^2}$), this full relative shift is `[0.192123757448, 0.192123757449]` ($\approx 0.19212375745$, i.e., **19.2%**), decomposing into the kinetic contribution $\frac{9H(-10)^2}{4\omega(-10)^2} \in [0.0961687328718,\, 0.0961687328719]$ ($\approx 0.09616873287$, 9.6%) and the potential $-Q_0$ contribution $-\frac{Q_0(-10)}{\omega(-10)^2} \in [0.0959550245765,\, 0.0959550245766]$ (9.6%). (Evaluated with each row's actual $v \ge 0$, the largest full shift occurs at `shard 0, row 1057` with $z = 0.50145756638, v = 0.36029882123$: `[0.189630254373, 0.189630254374]`, i.e., 19.0%.)

6. **Absence of Wronskian monitoring and metadata mislabeling.** Non-symplectic RK4 monitors neither Wronskian nor adiabatic invariants, and the exploratory README labels column `C` as "peak physical wavenumber" (it stores comoving $k = z$, which equals $p(0)$ only because $a(0) = 1$).

---

## References

1. L. J. Garay, M. López González, M. Martín-Benito, and R. B. Neves, *Adiabatic approach to the trans-Planckian problem in loop quantum cosmology*, Phys. Rev. D **109**, 123534 (2024), doi:[10.1103/PhysRevD.109.123534](https://doi.org/10.1103/PhysRevD.109.123534), [arXiv:2402.08375](https://arxiv.org/abs/2402.08375).
2. I. Agullo, A. Wang, and E. Wilson-Ewing, *Loop Quantum Cosmology: Relation Between Theory and Observations*, in *Handbook of Quantum Gravity* (Springer, 2024), pp. 4039–4084, doi:[10.1007/978-981-99-7681-2_103](https://doi.org/10.1007/978-981-99-7681-2_103), [arXiv:2301.10215](https://arxiv.org/abs/2301.10215).
3. E. Wilson-Ewing, *Testing loop quantum cosmology*, C. R. Physique **18**, 207–225 (2017), doi:[10.1016/j.crhy.2017.02.004](https://doi.org/10.1016/j.crhy.2017.02.004), [arXiv:1612.04551](https://arxiv.org/abs/1612.04551).
4. Y.-F. Cai and E. Wilson-Ewing, *Non-singular bounce scenarios in loop quantum cosmology and the effective field description*, JCAP **03** (2014) 026, doi:[10.1088/1475-7516/2014/03/026](https://doi.org/10.1088/1475-7516/2014/03/026), [arXiv:1402.3009](https://arxiv.org/abs/1402.3009).
5. E. Wilson-Ewing, *Separate universes in loop quantum cosmology: Framework and applications*, Int. J. Mod. Phys. D **25**, 1642002 (2016), doi:[10.1142/S0218271816420025](https://doi.org/10.1142/S0218271816420025).
6. T. Thiemann, *A length operator for canonical quantum gravity*, J. Math. Phys. **39**, 3372–3392 (1998), doi:[10.1063/1.532445](https://doi.org/10.1063/1.532445), [arXiv:gr-qc/9606092](https://arxiv.org/abs/gr-qc/9606092).
7. E. Bianchi, *The length operator in Loop Quantum Gravity*, Nucl. Phys. B **807**, 591–624 (2009), doi:[10.1016/j.nuclphysb.2008.08.013](https://doi.org/10.1016/j.nuclphysb.2008.08.013), [arXiv:0806.4710](https://arxiv.org/abs/0806.4710).
8. Y. Ma, C. Soo, and J. Yang, *New length operator for loop quantum gravity*, Phys. Rev. D **81**, 124026 (2010), doi:[10.1103/PhysRevD.81.124026](https://doi.org/10.1103/PhysRevD.81.124026), [arXiv:1004.1063](https://arxiv.org/abs/1004.1063).
9. J. Brunnemann and D. Rideout, *Properties of the volume operator in loop quantum gravity: I. Results*, Class. Quantum Grav. **25**, 065001 (2008), doi:[10.1088/0264-9381/25/6/065001](https://doi.org/10.1088/0264-9381/25/6/065001), [arXiv:0706.0469](https://arxiv.org/abs/0706.0469).
10. B. Elizaga Navascués, D. Martín de Blas, and G. A. Mena Marugán, *Time-dependent mass of cosmological perturbations in the hybrid and dressed metric approaches to loop quantum cosmology*, Phys. Rev. D **97**, 043523 (2018), doi:[10.1103/PhysRevD.97.043523](https://doi.org/10.1103/PhysRevD.97.043523), [arXiv:1711.10861](https://arxiv.org/abs/1711.10861).
11. T. Cailleteau, J. Mielczarek, A. Barrau, and J. Grain, *Anomaly-free scalar perturbations with holonomy corrections in loop quantum cosmology*, Class. Quantum Grav. **29**, 095010 (2012), doi:[10.1088/0264-9381/29/9/095010](https://doi.org/10.1088/0264-9381/29/9/095010), [arXiv:1111.3535](https://arxiv.org/abs/1111.3535).
12. B. Bolliet, A. Barrau, J. Grain, and S. Schander, *Observational exclusion of a consistent loop quantum cosmology scenario*, Phys. Rev. D **93**, 124011 (2016), doi:[10.1103/PhysRevD.93.124011](https://doi.org/10.1103/PhysRevD.93.124011), [arXiv:1510.08766](https://arxiv.org/abs/1510.08766).
13. K. Martineau, A. Barrau, and J. Grain, *A first step towards the inflationary trans-Planckian problem treatment in Loop Quantum Cosmology*, Int. J. Mod. Phys. D **27**, 1850067 (2018), doi:[10.1142/S0218271818500670](https://doi.org/10.1142/S0218271818500670), [arXiv:1709.03301](https://arxiv.org/abs/1709.03301).
14. S. Corley and T. Jacobson, *Hawking spectrum and high frequency dispersion*, Phys. Rev. D **54**, 1568–1586 (1996), doi:[10.1103/PhysRevD.54.1568](https://doi.org/10.1103/PhysRevD.54.1568).
15. W. G. Unruh, *Sonic analogue of black holes and the effects of high frequencies on black hole evaporation*, Phys. Rev. D **51**, 2827–2838 (1995), doi:[10.1103/PhysRevD.51.2827](https://doi.org/10.1103/PhysRevD.51.2827).
16. M. Visser, *Some general bounds for one-dimensional scattering*, Phys. Rev. A **59**, 427–438 (1999), doi:[10.1103/PhysRevA.59.427](https://doi.org/10.1103/PhysRevA.59.427), [arXiv:quant-ph/9901030](https://arxiv.org/abs/quant-ph/9901030).
17. A. Ashtekar and B. Gupt, *Quantum gravity in the sky: interplay between fundamental theory and observations*, Class. Quantum Grav. **34**, 014002 (2017), doi:[10.1088/1361-6382/34/1/014002](https://doi.org/10.1088/1361-6382/34/1/014002).
18. M. Martín-Benito, R. B. Neves, and J. Olmedo, *Alleviation of anomalies from the nonoscillatory vacuum in loop quantum cosmology*, Phys. Rev. D **108**, 103508 (2023), doi:[10.1103/PhysRevD.108.103508](https://doi.org/10.1103/PhysRevD.108.103508).
19. I. Agullo, A. Ashtekar, and W. Nelson, *The pre-inflationary dynamics of loop quantum cosmology: confronting quantum gravity with observations*, Class. Quantum Grav. **30**, 085014 (2013), doi:[10.1088/0264-9381/30/8/085014](https://doi.org/10.1088/0264-9381/30/8/085014), [arXiv:1302.0254](https://arxiv.org/abs/1302.0254).
20. I. Agullo, A. Ashtekar, and W. Nelson, *Extension of the quantum theory of cosmological perturbations to the Planck era*, Phys. Rev. D **87**, 043507 (2013), doi:[10.1103/PhysRevD.87.043507](https://doi.org/10.1103/PhysRevD.87.043507), [arXiv:1211.1354](https://arxiv.org/abs/1211.1354).
21. M. Fernández-Méndez, G. A. Mena Marugán, and J. Olmedo, *Hybrid quantization of an inflationary universe*, Phys. Rev. D **86**, 024003 (2012), doi:[10.1103/PhysRevD.86.024003](https://doi.org/10.1103/PhysRevD.86.024003).
22. J. Martin and R. H. Brandenberger, *Trans-Planckian problem of inflationary cosmology*, Phys. Rev. D **63**, 123501 (2001), doi:[10.1103/PhysRevD.63.123501](https://doi.org/10.1103/PhysRevD.63.123501).
23. J. C. Niemeyer and R. Parentani, *Trans-Planckian dispersion and scale invariance of inflationary perturbations*, Phys. Rev. D **64**, 101301 (2001), doi:[10.1103/PhysRevD.64.101301](https://doi.org/10.1103/PhysRevD.64.101301).
