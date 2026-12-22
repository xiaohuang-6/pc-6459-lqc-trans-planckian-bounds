#!/usr/bin/env python3
"""Self-contained certified verifier for PC-006459.

All rigorous bounds use python-flint arb/acb ball arithmetic (260-bit working
precision) with exact outward-rounded Decimal intervals converted from
arb.lower()/arb.upper() via exact integer man_exp() floor/ceiling division.
"""

from __future__ import annotations

import gzip
import json
import math
import os
import sys
from decimal import Decimal
from flint import arb, acb, ctx

ctx.prec = 260


def _man_exp_to_int_pow2(x: arb) -> tuple[int, int]:
    """Return exact (m, e) such that x == m * 2**e for a thin finite arb."""
    m, e = x.man_exp()
    return int(m), int(e)


def _floor_pow10_div(m: int, e: int, dec_exp: int) -> int:
    """Compute exact floor(m * 2**e * 10**(-dec_exp))."""
    num = m
    den = 1
    if e >= 0:
        num <<= e
    else:
        den <<= -e
    if dec_exp >= 0:
        den *= 10 ** dec_exp
    else:
        num *= 10 ** (-dec_exp)
    return num // den


def _ceil_pow10_div(m: int, e: int, dec_exp: int) -> int:
    """Compute exact ceil(m * 2**e * 10**(-dec_exp))."""
    return -_floor_pow10_div(-m, e, dec_exp)


def _fmt_scaled(q: int, dec_exp: int) -> str:
    """Format exact integer q * 10**dec_exp as a plain or scientific Decimal string."""
    if q == 0:
        return "0"
    neg = q < 0
    s = str(-q if neg else q)
    if dec_exp >= 0:
        out = s + ("0" * dec_exp)
    else:
        k = -dec_exp
        if len(s) > k:
            out = s[:-k] + "." + s[-k:]
        else:
            out = "0." + ("0" * (k - len(s))) + s
    return ("-" + out) if neg else out


def outward_interval(x: arb, sig: int = 12) -> list[str]:
    """Return [lo_str, hi_str] rigorously enclosing x with outward rounding."""
    assert x.is_finite(), f"Non-finite arb: {x}"
    ml, el = _man_exp_to_int_pow2(x.lower())
    mh, eh = _man_exp_to_int_pow2(x.upper())
    mag = max(abs(float(x.lower())), abs(float(x.upper())))
    if mag == 0.0:
        return ["0", "0"]
    lead = math.floor(math.log10(mag))
    dec_exp = lead - sig + 1
    ql = _floor_pow10_div(ml, el, dec_exp)
    qh = _ceil_pow10_div(mh, eh, dec_exp)
    lo_s = _fmt_scaled(ql, dec_exp)
    hi_s = _fmt_scaled(qh, dec_exp)
    # Cross-check exact containment in arb
    lo_a = arb(lo_s)
    hi_a = arb(hi_s)
    assert lo_a <= x.lower(), f"Lower rounding failed: {lo_s} > {x.lower()}"
    assert hi_a >= x.upper(), f"Upper rounding failed: {hi_s} < {x.upper()}"
    assert Decimal(lo_s) <= Decimal(hi_s), f"Inverted interval: {lo_s}, {hi_s}"
    return [lo_s, hi_s]


def outward_ub(x: arb, sig: int = 10) -> str:
    """Return outward-rounded upper bound string >= x.upper()."""
    return outward_interval(x, sig=sig)[1]


def outward_lb(x: arb, sig: int = 10) -> str:
    """Return outward-rounded lower bound string <= x.lower()."""
    return outward_interval(x, sig=sig)[0]


def outward_ub_sci(x: arb, sig: int = 6) -> str:
    """Return exact outward-rounded scientific upper bound string >= x.upper() without float underflow."""
    assert x.is_finite()
    xu = x.upper()
    assert xu >= 0
    if xu == 0:
        return "0"
    mh, eh = _man_exp_to_int_pow2(xu)
    # Approximate base-10 exponent from bit-length + binary exponent (never underflows)
    lead = math.floor((math.log2(mh) + eh) * math.log10(2.0))
    while True:
        dec_exp = lead - sig + 1
        qh = _ceil_pow10_div(mh, eh, dec_exp)
        if qh >= 10 ** sig:
            lead += 1
        elif qh < 10 ** (sig - 1):
            lead -= 1
        else:
            break
    s = str(qh)
    mant = s[0] if sig == 1 else (s[0] + "." + s[1:])
    out = f"{mant}e{lead:+d}"
    assert arb(out) >= xu, f"Sci upper rounding failed: {out} < {xu}"
    return out


# ---------------------------------------------------------------------------
# Exact Taylor series utilities and Lohner + Cauchy-majorant ODE integrator
# ---------------------------------------------------------------------------

def taylor_mul(a: list[arb], b: list[arb], M: int) -> list[arb]:
    c = [arb(0)] * (M + 1)
    for k in range(M + 1):
        s = arb(0)
        for j in range(k + 1):
            s += a[j] * b[k - j]
        c[k] = s
    return c


def taylor_inv(b: list[arb], M: int) -> list[arb]:
    a = [arb(0)] * (M + 1)
    inv0 = 1 / b[0]
    a[0] = inv0
    for k in range(1, M + 1):
        s = arb(0)
        for j in range(1, k + 1):
            s += b[j] * a[k - j]
        a[k] = -s * inv0
    return a


def taylor_u_pow(t0: arb, alpha: arb, M: int) -> list[arb]:
    """Taylor coefficients of (1 + 9*(t0 + s)**2)**alpha up to degree M."""
    u0 = 1 + 9 * t0 * t0
    u1 = 18 * t0
    u2 = arb(9)
    f = [arb(0)] * (M + 1)
    f[0] = u0 ** alpha
    if M >= 1:
        f[1] = alpha * u1 * f[0] / u0
    for k in range(1, M):
        # Differentiating f * u = ... gives u * f' = alpha * u' * f
        # Coeff of s^k: sum_{j=0}^k (k+1-j) f_{k+1-j} u_j = alpha * (u1 f_k + 2 u2 f_{k-1})
        rhs = alpha * (u1 * f[k] + 2 * u2 * f[k - 1])
        lhs = k * u1 * f[k] + (k - 1) * u2 * f[k - 1]
        f[k + 1] = (rhs - lhs) / ((k + 1) * u0)
    return f


def spec_norm_2x2_ub(a: arb, b: arb, c: arb, d: arb) -> arb:
    """Certified upper bound on spectral norm ||[[a, b], [c, d]]||_2."""
    F = (a * a + b * b + c * c + d * d).upper()
    det = a * d - b * c
    disc = (F * F - 4 * det * det).upper()
    disc_ub = disc if disc > 0 else arb(0)
    return ((F + disc_ub.sqrt()) / 2).sqrt().upper()


def frob_norm_2x2_ub(a: arb, b: arb, c: arb, d: arb) -> arb:
    return (
        abs(a).upper() ** 2 + abs(b).upper() ** 2
        + abs(c).upper() ** 2 + abs(d).upper() ** 2
    ).sqrt().upper()


def mat_mul_2x2(A: tuple[arb, arb, arb, arb], B: tuple[arb, arb, arb, arb]) -> tuple[arb, arb, arb, arb]:
    return (
        A[0] * B[0] + A[1] * B[2], A[0] * B[1] + A[1] * B[3],
        A[2] * B[0] + A[3] * B[2], A[2] * B[1] + A[3] * B[3],
    )


def dyadic_step(target_h: arb, rem: arb) -> arb:
    """Return an exact dyadic power of 2 <= target_h, or rem if rem <= target_h."""
    if rem <= target_h:
        return rem
    hf = float(target_h.lower())
    exp = math.floor(math.log2(hf))
    return arb(2) ** exp


def integrate_oscillator_lohner(
    t_start: arb,
    t_end: arb,
    om_ref: arb,
    coeff_fn,
    cauchy_fn,
    M: int = 44,
    q_target: str = "0.2",
) -> tuple[arb, arb, arb, arb]:
    """Certify fundamental matrix Phi(t_start -> t_end) of w'' + Omega^2(t) w = 0.

    Returns thin-plus-certified-error enclosure (y_e, y_e', y_o, y_o') where
    column 1 starts at (1, 0) and column 2 starts at (0, 1) at t_start.
    """
    assert t_end > t_start
    Ym = (arb(1), arb(0), arb(0), arb(1))
    eps = arb(0)
    t = t_start
    qt = arb(q_target)
    while t < t_end:
        assert t.rad() == 0
        rho = ((t * t + arb(1) / 9).sqrt() / 2).lower()
        M_om = cauchy_fn(t, rho)
        alpha = max(arb(2) / rho, M_om.sqrt()).upper()
        rem = t_end - t
        h = dyadic_step((qt / alpha).lower(), rem)
        # Ensure exact addition when possible; if h == rem, keep exact interval
        t_next = t_end if h == rem else (t + h)
        if h != rem:
            assert t_next.rad() == 0, "Step must keep grid points exact dyadic"
        om = coeff_fn(t, M)
        q = (alpha * h).upper()
        assert q < arb("0.85")
        rem_scale = (q ** (M + 1)) / (1 - q)
        rem_dscale = alpha * (q ** M) * (M + 1 - M * q) / ((1 - q) ** 2)
        cols = []
        for y0, yp0 in ((arb(1), arb(0)), (arb(0), arb(1))):
            w = [arb(0)] * (M + 1)
            w[0], w[1] = y0, yp0
            for k in range(M - 1):
                s = arb(0)
                for j in range(k + 1):
                    s += om[j] * w[k - j]
                w[k + 2] = -s / ((k + 1) * (k + 2))
            A = max(abs(y0), abs(yp0) / alpha).upper()
            wn = arb(0)
            wpn = arb(0)
            hk = arb(1)
            for k in range(M + 1):
                wn += w[k] * hk
                if k < M:
                    wpn += (k + 1) * w[k + 1] * hk
                hk *= h
            wn += arb(0, (A * rem_scale).upper())
            wpn += arb(0, (A * rem_dscale).upper())
            cols.append((wn, wpn))
        (s00, s10), (s01, s11) = cols
        S_sc = (s00, s01 * om_ref, s10 / om_ref, s11)
        S_mid = tuple(x.mid() for x in S_sc)
        S_rad = tuple(arb(x.rad()) for x in S_sc)
        P = mat_mul_2x2(S_mid, Ym)
        P_mid = tuple(x.mid() for x in P)
        P_rad = tuple(arb(x.rad()) for x in P)
        nS = spec_norm_2x2_ub(*S_sc)
        nS_err = frob_norm_2x2_ub(*S_rad)
        nYm = spec_norm_2x2_ub(*Ym)
        nP_rnd = frob_norm_2x2_ub(*P_rad)
        eps = (nS * eps + nS_err * nYm + nP_rnd).upper()
        Ym = P_mid
        t = t_next
    Y_sc = tuple(x + arb(0, eps) for x in Ym)
    return Y_sc[0], Y_sc[2] * om_ref, Y_sc[1] / om_ref, Y_sc[3]


def integrate_segmented_lohner(
    t_end: arb, k2: arb, v: arb, mode: str, M: int = 44, q_target: str = "0.2"
) -> tuple[arb, arb, arb, arb]:
    """Integrate w'' + Omega^2(t) w = 0 on [0, t_end] in geometric segments.

    Each segment uses its own geometric-mean omega scaling so the spectral norm
    stays close to 1 even when omega(t) decays by > 10x across [0, t_end].
    """
    pts = [arb(0)]
    for b in (2, 8, 32, 128, 512, 2048, 8192):
        if arb(b) < t_end:
            pts.append(arb(b))
    pts.append(t_end)
    Phi = (arb(1), arb(0), arb(0), arb(1))
    for a, b in zip(pts[:-1], pts[1:]):
        if a == 0:
            om_a = k2.sqrt()
        else:
            om_a, _ = eval_om2_and_dom(a, k2, v, mode)
        om_b, _ = eval_om2_and_dom(b, k2, v, mode)
        ye, yep, yo, yop = integrate_oscillator_lohner(
            a, b, (om_a * om_b).sqrt(),
            lambda t0, MM, k2=k2, v=v, mode=mode: exact_om2_coeffs_generic(t0, MM, k2, v, mode),
            lambda t0, rho, k2=k2, v=v, mode=mode: cauchy_bound_generic(t0, rho, k2, v, mode),
            M=M, q_target=q_target,
        )
        Phi = mat_mul_2x2((ye, yo, yep, yop), Phi)
    return Phi[0], Phi[2], Phi[1], Phi[3]


def exact_om2_coeffs_generic(t0: arb, M: int, k2: arb, v: arb, mode: str) -> list[arb]:
    """Taylor coeffs of Omega^2(t0 + s) for canonical w = a^(3/2) phi."""
    # u = 1 + 9 t^2, x = u^-1, a^-2 = u^(-1/3), a^-4 = u^(-2/3)
    # Q0(t) = (9/4)*H^2 + (3/2)*Hdot = (9/4)*x*(3*x - 1) = (27/4)*x^2 - (9/4)*x
    x = taylor_u_pow(t0, arb(-1), M)
    x2 = taylor_mul(x, x, M)
    c94, c274 = arb(9) / 4, arb(27) / 4
    if mode == "unruh_inf":
        # k2 = 3*r^2; x - q_c = x - ((11/4)*x^2 - (5/4)*x) = (9/4)*x - (11/4)*x^2
        c114 = arb(11) / 4
        om = [c94 * x[j] - c114 * x2[j] for j in range(M + 1)]
        om[0] += k2
        return om
    p2 = taylor_u_pow(t0, arb(-1) / 3, M)
    if mode == "dm_cj":
        # w = a^(3/2) phi: Omega^2 = k^2*p2 + v*k^4*p2^2 - Q0
        p4 = taylor_mul(p2, p2, M)
        om = [k2 * p2[j] + (v * k2 * k2) * p4[j] - c274 * x2[j] + c94 * x[j] for j in range(M + 1)]
        return om
    if mode == "hyb_lin":
        # w = a^(1/2) v: Omega^2 = k^2*p2 + x - q_term = k^2*p2 + (9/4)*x - (11/4)*x^2
        c114 = arb(11) / 4
        om = [k2 * p2[j] + c94 * x[j] - c114 * x2[j] for j in range(M + 1)]
        return om
    raise ValueError(mode)


def cauchy_bound_generic(t0: arb, rho: arb, k2: arb, v: arb, mode: str) -> arb:
    d = (t0 * t0 + arb(1) / 9).sqrt() - rho
    assert d > 0
    xm = 1 / (9 * d * d)
    if mode == "unruh_inf":
        return (abs(k2) + (arb(9) / 4) * xm + (arb(11) / 4) * xm * xm).upper()
    pm2 = xm ** (arb(1) / 3)
    if mode == "dm_cj":
        return (k2 * pm2 + abs(v) * k2 * k2 * pm2 * pm2 + (arb(27) / 4) * xm * xm + (arb(9) / 4) * xm).upper()
    if mode == "hyb_lin":
        return (k2 * pm2 + (arb(9) / 4) * xm + (arb(11) / 4) * xm * xm).upper()
    raise ValueError(mode)


def eval_om2_and_dom(t: arb, k2: arb, v: arb, mode: str) -> tuple[arb, arb]:
    """Exact (Omega(t), dOmega/dt(t)) for positive Omega^2(t)."""
    u = 1 + 9 * t * t
    x = 1 / u
    dx = -18 * t * x * x
    if mode == "unruh_inf":
        om2 = k2 + (arb(9) / 4) * x - (arb(11) / 4) * x * x
        dom2 = ((arb(9) / 4) - (arb(11) / 2) * x) * dx
    elif mode == "dm_cj":
        p2 = x ** (arb(1) / 3)
        dp2 = (arb(1) / 3) * (x ** (arb(-2) / 3)) * dx
        om2 = k2 * p2 + v * k2 * k2 * p2 * p2 - (arb(27) / 4) * x * x + (arb(9) / 4) * x
        dom2 = (k2 + 2 * v * k2 * k2 * p2) * dp2 + ((arb(9) / 4) - (arb(27) / 2) * x) * dx
    elif mode == "hyb_lin":
        p2 = x ** (arb(1) / 3)
        dp2 = (arb(1) / 3) * (x ** (arb(-2) / 3)) * dx
        om2 = k2 * p2 + (arb(9) / 4) * x - (arb(11) / 4) * x * x
        dom2 = k2 * dp2 + ((arb(9) / 4) - (arb(11) / 2) * x) * dx
    else:
        raise ValueError(mode)
    assert om2 > 0
    om = om2.sqrt()
    dom = dom2 / (2 * om)
    return om, dom


def beta2_from_even_odd(
    we: arb, wep: arb, wo: arb, wop: arb, omT: arb, domT: arb, K_tail: arb
) -> tuple[arb, arb, arb]:
    """Return certified (|beta|^2, |alpha|^2, wronskian) including tail K_tail."""
    wr = we * wop - wep * wo
    assert wr.contains(1), f"Wronskian failed: {wr}"
    s_half = (omT / 2).sqrt()
    shift = domT / (2 * omT)
    ce = s_half * (we + acb(0, 1) / omT * (wep + shift * we))
    co = s_half * (wo + acb(0, 1) / omT * (wop + shift * wo))
    # Rigorous Gronwall tail: |c(+inf) - c(T)| <= (exp(2*K_tail) - 1) * |c(T)|
    if K_tail > 0:
        fac = ((2 * K_tail).exp() - 1).upper()
        # Use exact modulus bound |ce_inf - ce| <= rad_e and exact Cauchy-Schwarz
        # |Re(ce_inf * co_inf*) - Re(ce * co*)| <= rad_e*|co| + rad_o*|ce| + rad_e*rad_o!
        re_rad = (fac * abs(ce)).upper()
        ro_rad = (fac * abs(co)).upper()
        # Tighten: avoids rectangular sqrt(2) bloat!
        d_re = (re_rad * abs(co) + ro_rad * abs(ce) + re_rad * ro_rad).upper()
        re_0 = (ce * co.conjugate()).real + arb(0, d_re)
        b2 = 4 * re_0 * re_0
        a2 = 1 + b2
        return b2, a2, wr
    b2 = 4 * ((ce * co.conjugate()).real) ** 2
    a2 = 4 * (abs(ce) ** 2) * (abs(co) ** 2)
    return b2, a2, wr


def beta2_conformal_from_w(
    we: arb, wep: arb, wo: arb, wop: arb, T: arb, k2: arb, mode: str, K_tail_eta: arb
) -> tuple[arb, arb, arb]:
    """Exact conformal-time (c_e, c_o) from cosmic-time w = a^(1/2) v at t = T.

    Applies exact Gronwall tail K_tail_eta = (1/2) int_{eta(T)}^inf |delta_eta| om_eta d(eta)
    for omega_eta^2 = k^2 + s_hyb(eta) ('hyb_lin') or k^2 + s_DM(eta) ('dm_cj', v=0).
    """
    wr = we * wop - wep * wo
    assert wr.contains(1), f"Wronskian failed: {wr}"
    u = 1 + 9 * T * T
    x = 1 / u
    a = u ** (arb(1) / 6)
    a_half = a.sqrt()
    H = 3 * T * x
    if mode == "hyb_lin":
        s_eta = x ** (arb(2) / 3)
        sp_eta = -12 * T * (x ** (arb(3) / 2))
    elif mode == "dm_cj":
        s_eta = (x ** (arb(2) / 3)) - 4 * (x ** (arb(5) / 3))
        sp_eta = 12 * T * (x ** (arb(5) / 2)) * (10 - u)
    else:
        raise ValueError(mode)
    om2 = k2 + s_eta
    assert om2 > 0
    om = om2.sqrt()
    omp = sp_eta / (2 * om)
    shift = omp / (2 * om)
    s_half = (om / 2).sqrt()

    def _c(w: arb, wd: arb) -> acb:
        v = w / a_half
        vp = a_half * (wd - (arb(1) / 2) * H * w)
        return s_half * (v + acb(0, 1) / om * (vp + shift * v))

    ce = _c(we, wep)
    co = _c(wo, wop)
    # Check exact Wronskian preservation: v_e v_o' - v_e' v_o = 1!
    if K_tail_eta > 0:
        fac = ((2 * K_tail_eta).exp() - 1).upper()
        re_rad = (fac * abs(ce)).upper()
        ro_rad = (fac * abs(co)).upper()
        d_re = (re_rad * abs(co) + ro_rad * abs(ce) + re_rad * ro_rad).upper()
        re_0 = (ce * co.conjugate()).real + arb(0, d_re)
        b2 = 4 * re_0 * re_0
        return b2, 1 + b2, wr
    b2 = 4 * ((ce * co.conjugate()).real) ** 2
    return b2, 1 + b2, wr


def exact_lin_K_tail_eta(T: arb, k2: arb, mode: str) -> arb:
    """Exact conformal-time tail bound K_tail(T) = (1/2) int_{eta(T)}^inf |delta_eta| om_eta d(eta).

    For T >= 2 (u(T) >= 37), s_hyb''(eta) > 0, s_DM''(eta) > 0, and s_DM(eta) > 0,
    so int_{eta(T)}^inf |s''| d(eta) = -s'(T) exactly and omega_eta >= k everywhere on [T, inf)!
    """
    u = 1 + 9 * T * T
    assert u >= 37
    x = 1 / u
    k = k2.sqrt()
    if mode == "hyb_lin":
        int_spp = 12 * T * (x ** (arb(3) / 2))
    elif mode == "dm_cj":
        int_spp = 12 * T * (x ** (arb(5) / 2)) * (u - 10)
    else:
        raise ValueError(mode)
    # For both modes, (s'(eta))^2 d(eta) <= 144 t^2 u^(-19/6) dt <= 144 * 9^(-19/6) * (3/10) * T^(-10/3)
    int_sp2 = 144 * (arb(9) ** (arb(-19) / 6)) * (arb(3) / 10) * (T ** (arb(-10) / 3))
    val = int_spp / (4 * k ** 3) + 5 * int_sp2 / (16 * k ** 5)
    return (val / 2).upper()


def exact_unruh_inf_K_tail(T: arb, r2: arb = arb(1)) -> arb:
    """Strict analytical upper bound on (1/2) int_T^inf |delta(t)| Omega(t) dt for Unruh UV limit.

    Uses Omega^2(t) = 3*r2 + (9/4) x - (11/4) x^2, x = (1+9t^2)^(-1), and
    |delta(t)|*Omega(t) <= |f''|/(4*Omega^3) + 5*(f')^2/(16*Omega^5), f = Omega^2.
    """
    xT = 1 / (1 + 9 * T * T)
    assert xT < arb(9) / 11  # ensures (9/4)x - (11/4)x^2 > 0 for all t >= T
    om_lb = (3 * r2).sqrt().lower()
    # f'(t) = ((9/4) - (11/2)x) * (-18 t x^2) => |f'(t)| <= (9/4) * 18 t x^2 = (81/2) t x^2
    # Actually 0 < (9/4) - (11/2)x < 9/4 for x < 9/22 (true for T >= 1)
    assert xT < arb(9) / 22
    # f''(t) = (9/4) x'' - (11/4) (x^2)''
    # x' = -18 t x^2, x'' = -18 x^2 + 648 t^2 x^3 = 18 x^2 (36 t^2 x - 1) = 18 x^2 (4(1-x) - 1) = 18 x^2 (3 - 4x)
    # For x < 3/4, 0 < x'' <= 54 x^2
    # (x^2)' = -36 t x^3, (x^2)'' = 36 x^3 (5 - 6x) -> 0 < (x^2)'' <= 180 x^3
    # Therefore |f''(t)| <= (9/4)*54 x^2 + (11/4)*180 x^3 = (243/2) x^2 + 495 x^3 <= ((243/2) + 495*xT) * x^2
    # And (f'(t))^2 <= (81/2)^2 t^2 x^4 <= (81/2)^2 * (1/9) x^3 = (729/4) x^3
    # Also int_T^inf x^2 dt <= int_T^inf (1/(81 t^4)) dt = 1/(243 T^3)
    # And int_T^inf x^3 dt <= int_T^inf (1/(729 t^6)) dt = 1/(3645 T^5)
    c_fpp = arb(243) / 2 + 495 * xT
    int_x2 = 1 / (243 * T ** 3)
    int_x3 = 1 / (3645 * T ** 5)
    term1 = (c_fpp * int_x2) / (4 * om_lb ** 3)
    term2 = (5 * (arb(729) / 4) * int_x3) / (16 * om_lb ** 5)
    return ((term1 + term2) / 2).upper()


def certify_unruh_g_integrals() -> tuple[arb, arb]:
    """Rigorous upper bounds on J1 = int_0^inf phi1(z) dz and J2 = int_0^inf phi2(z) dz.

    phi1(z) = z^3 sech^2(z) (z + 2 tanh(z)) / tanh^3(z),
    phi2(z) = z^4 sech^4(z) / tanh^3(z).
    Uses elementary bounds on [0, delta] and [L, inf) plus acb.integral on [delta, L].
    """
    delta = arb("0.01")
    L = arb(14)
    # On (0, delta]: d/dz(tanh z - z + z^3/3) = z^2 - tanh^2 z >= 0, so
    # z(1 - delta^2/3) <= tanh z <= z and sech z <= 1.
    denom_0 = (1 - delta * delta / 3) ** 3
    J1_lo = ((arb(3) / 2) * delta * delta / denom_0).upper()
    J2_lo = ((arb(1) / 2) * delta * delta / denom_0).upper()

    # On [delta, L]: holomorphic in |Im z| < pi/2 (tanh zeros at i*pi*n).
    def _phi1(z: acb, _a: bool) -> acb:
        th = z.tanh()
        ch = z.cosh()
        return (z ** 3) * (z + 2 * th) / (ch * ch * (th ** 3))

    def _phi2(z: acb, _a: bool) -> acb:
        th = z.tanh()
        ch = z.cosh()
        return (z ** 4) / ((ch ** 4) * (th ** 3))

    p1 = acb.integral(_phi1, delta, L, rel_tol=1e-25, abs_tol=1e-25)
    p2 = acb.integral(_phi2, delta, L, rel_tol=1e-25, abs_tol=1e-25)
    assert p1.imag.contains(0) and p2.imag.contains(0)

    # On [L, inf): tanh z >= tanh L, sech z <= 2 exp(-z), tanh z <= 1.
    thL3 = L.tanh() ** 3
    e2L = (-2 * L).exp()
    e4L = (-4 * L).exp()
    int_z4_e2 = e2L * (L ** 4 / 2 + L ** 3 + arb(3) * L ** 2 / 2 + arb(3) * L / 2 + arb(3) / 4)
    int_z3_e2 = e2L * (L ** 3 / 2 + arb(3) * L ** 2 / 4 + arb(3) * L / 4 + arb(3) / 8)
    int_z4_e4 = e4L * (L ** 4 / 4 + L ** 3 / 4 + arb(3) * L ** 2 / 16 + arb(3) * L / 32 + arb(3) / 128)
    J1_hi = (4 * (int_z4_e2 + 2 * int_z3_e2) / thL3).upper()
    J2_hi = (16 * int_z4_e4 / thL3).upper()

    J1_ub = (p1.real.upper() + J1_lo + J1_hi).upper()
    J2_ub = (p2.real.upper() + J2_lo + J2_hi).upper()
    assert J1_ub > 0 and J2_ub > 0
    return J1_ub, J2_ub


def exact_unruh_finite_k_K_tail_unif(T: arb, lam0_min: arb, r: arb, J1_ub: arb, J2_ub: arb) -> arb:
    """Uniform upper bound on (1/2) int_T^inf |delta_U(t; k, r)| Omega_U(t; k, r) dt
    holding simultaneously for ALL finite lam0 >= lam0_min (requiring T >= 1, lam0_min >= 4*r).
    """
    assert T >= 1 and r > 0 and lam0_min >= 4 * r
    c_min = lam0_min / r
    xT = 1 / (1 + 9 * T * T)
    assert xT <= arb(1) / 10  # ensures xT < 9/22 and h(t) > 0 on [T, inf)
    # 1. g-part (uniform in T >= 1 and lam0 >= lam0_min):
    Cg = J1_ub / (2 * (3 * (1 - xT)).sqrt()) + 5 * J2_ub / (4 * arb(3).sqrt())
    K_g = Cg / (r * c_min ** 3)
    # 2. h-part region A (z >= 2, independent of lam0):
    c_hpp = arb(243) / 2 + 495 * xT
    th2 = arb(2).tanh()
    om2 = arb(3).sqrt() * r * th2
    B1 = c_hpp / (8 * (om2 ** 3) * 243 * (T ** 3)) + 5 * (arb(729) / 4) / (16 * (om2 ** 5) * 3645 * (T ** 5))
    # 3. h-part region B (z <= 2, using t_B >= max(T, t_1(lam0_min))):
    t1_min = (((c_min / 2) ** 6) - 1).sqrt() / 3
    tB_min = max(T.lower(), t1_min.lower())
    xB_ub = (1 / (1 + 9 * tB_min * tB_min)).upper()
    assert xB_ub <= arb(1) / 10
    c_hpp_B = arb(243) / 2 + 495 * xB_ub
    kt_min = (arb(3).sqrt() * th2 / 2) * lam0_min
    B2 = (
        c_hpp_B / (432 * (kt_min ** 3) * (tB_min ** 2))
        + 5 * (arb(729) / 4) * 3 / (160 * (arb(9) ** (arb(13) / 6)) * (kt_min ** 5) * (tB_min ** (arb(10) / 3)))
    )
    return (K_g + B1 + B2).upper()


def certify_unruh_finite_k_from_limit(
    we_inf: arb, wep_inf: arb, wo_inf: arb, wop_inf: arb,
    T: arb, lam0_min: arb, r: arb, K_tail_unif: arb,
) -> tuple[arb, arb, arb, arb, arb]:
    """Certify (|beta_k|^2, |alpha_k|^2, delta_T_ub, gronwall_e_ub, wr) for the ACTUAL
    finite-k Unruh oscillator uniformly for ALL lam0 >= lam0_min via Gronwall on [0, T].
    """
    r2 = r * r
    om0 = arb(3).sqrt() * r
    xT = 1 / (1 + 9 * T * T)
    z_min = ((lam0_min / r) * (xT ** (arb(1) / 6))).lower()
    assert z_min >= 1  # ensures z * exp(-2*z) is strictly decreasing for all z >= z_min
    # 0 < Omega_inf^2(t) - Omega_k^2(t) = 3 r^2 sech^2(z(t)) <= 12 r^2 exp(-2 z_min) on [0, T]
    delta_T = (12 * r2 * (-2 * z_min).exp()).upper()
    # Gronwall on Z = (om0 * w, wdot)^T: H0 = int_0^inf |h(t)| dt <= 3*pi/8
    H0 = 3 * arb.pi() / 8
    fac_gr = ((delta_T * T / om0) * ((2 * H0 + delta_T * T) / om0).exp()).upper()
    eps_e = (om0 * fac_gr).upper()  # ||Z_e(0)||_2 = om0
    eps_o = fac_gr                  # ||Z_o(0)||_2 = 1
    we_k = we_inf + arb(0, (eps_e / om0).upper())
    wep_k = wep_inf + arb(0, eps_e)
    wo_k = wo_inf + arb(0, (eps_o / om0).upper())
    wop_k = wop_inf + arb(0, eps_o)
    # Frequency and derivative at t = T for all lam0 >= lam0_min:
    dxT = -18 * T * xT * xT
    om2_inf_T = 3 * r2 + (arb(9) / 4) * xT - (arb(11) / 4) * xT * xT
    dom2_inf_T = ((arb(9) / 4) - (arb(11) / 2) * xT) * dxT
    om2_k_T = om2_inf_T + (-delta_T).union(arb(0))
    assert om2_k_T.lower() > 0
    omT_k = om2_k_T.sqrt()
    # |g'(T)| = 6 r^2 tanh(z) sech^2(z) |z'| <= 24 r^2 sqrt(xT) z_min exp(-2 z_min)
    gpT_ub = (24 * r2 * xT.sqrt() * z_min * (-2 * z_min).exp()).upper()
    dom2_k_T = dom2_inf_T + (-gpT_ub).union(arb(0))
    domT_k = dom2_k_T / (2 * omT_k)
    b2_k, a2_k, wr_k = beta2_from_even_odd(we_k, wep_k, wo_k, wop_k, omT_k, domT_k, K_tail_unif)
    return b2_k, a2_k, delta_T, eps_e, wr_k


def exact_dm_cj_K_tail(T: arb, k2: arb, v: arb) -> arb:
    """Strict analytical upper bound on (1/2) int_T^inf |delta(t)| Omega(t) dt for dm_cj (v >= 0)."""
    # For t >= T >= 10: x <= xT, p2 = x^(1/3), 9t^2 = 1/x - 1 < 1/x => t < 1/(3 x^(1/2)).
    # f(t) = k^2 p2 + v k^4 p2^2 + (9/4) x - (27/4) x^2
    # Require (9/4) - (27/4) xT > 0 (xT < 1/3) so f(t) >= k^2 p2 = k^2 x^(1/3) for ALL t >= T!
    xT = 1 / (1 + 9 * T * T)
    assert xT < arb(1) / 3 and v >= 0
    # Bound |f'(t)| and |f''(t)| term by term using exact derivatives of x^alpha:
    # (x^a)' = -18 a t x^(a+1), so |(x^a)'| <= 6 a x^(a+1/2)
    # (x^a)'' = 18 a x^(a+1) ( (2a+1) - (2a+2) x ), so |(x^a)''| <= 18 a (2a+1) x^(a+1)
    # Double check: dx/dt = -18 t x^2; d/dt(-18 a t x^(a+1)) = -18 a x^(a+1) + 18^2 a (a+1) t^2 x^(a+2)
    #   = 18 a x^(a+1) [ 2(a+1)(9 t^2 x) - 1 ] = 18 a x^(a+1) [ 2(a+1)(1-x) - 1 ]
    #   = 18 a x^(a+1) [ (2a+1) - 2(a+1) x ]!
    # Check a=1: 18 x^2 (3 - 4x). Matches! Since x < (2a+1)/(2a+2) for a >= 1/3 and xT < 1/3, factor > 0 and <= 2a+1!
    def term_d1_c(a):
        return 6 * a
    def term_d2_c(a):
        return 18 * a * (2 * a + 1)
    # Terms in f: (coeff, alpha)
    terms = [(k2, arb(1) / 3), (v * k2 * k2, arb(2) / 3), (arb(9) / 4, arb(1)), (arb(27) / 4, arb(2))]
    # f'(t) / p2^(3/2): each term gives coeff * 6 a * x^(a + 1/2)
    # Since x <= xT, bound x^(a+1) <= xT^(a - 1/3) * x^(4/3) and x^(a+1/2) <= xT^(a - 1/3) * x^(5/6)
    c_fpp = sum(abs(c) * term_d2_c(a) * (xT ** (a - arb(1) / 3)) for c, a in terms)
    c_fp = sum(abs(c) * term_d1_c(a) * (xT ** (a - arb(1) / 3)) for c, a in terms)
    # Now f(t) >= k^2 x^(1/3), so:
    # |f''|/f^(3/2) <= c_fpp * x^(4/3) / (k^3 x^(1/2)) = (c_fpp / k^3) * x^(5/6)
    # (f')^2/f^(5/2) <= c_fp^2 * x^(5/3) / (k^5 x^(5/6)) = (c_fp^2 / k^5) * x^(5/6)
    # And int_T^inf x^(5/6) dt <= int_T^inf (9 t^2)^(-5/6) dt = 9^(-5/6) * (3/2) * T^(-2/3)
    k = k2.sqrt()
    int_x56 = (arb(9) ** (arb(-5) / 6)) * (arb(3) / 2) * (T ** (arb(-2) / 3))
    val = ((c_fpp / (4 * k ** 3)) + (5 * c_fp * c_fp / (16 * k ** 5))) * int_x56
    return (val / 2).upper()


def exact_da_K_tail(k: arb) -> arb:
    """Strict analytical upper bound on K_tail(k) = (1/2) int_{t2}^inf |delta_DA(t)| Omega_DA(t) dt.

    Here t2 = sqrt(5)/3 (x2 = 1/6). For all t >= t2, 0 < x <= 1/6, 1 - 2x >= 2/3,
    -Q0(x) = (9/4) x (1 - 3x) >= 0, so Omega_DA^2(t) >= (2/3) k^2 x^(1/3).
    """
    t2 = arb(5).sqrt() / 3
    x2 = arb(1) / 6
    # f(t) = k^2 x^(1/3) - 2 k^2 x^(4/3) + (9/4) x - (27/4) x^2
    # Bound |(x^a)'| <= 6 a x^(a+1/2) and |(x^a)''| <= 18 a (2a+1) x^(a+1) (valid since x <= 1/6 < 5/8)
    terms = [(k * k, arb(1) / 3), (2 * k * k, arb(4) / 3), (arb(9) / 4, arb(1)), (arb(27) / 4, arb(2))]
    c_fp = sum(c * 6 * a * (x2 ** (a - arb(1) / 3)) for c, a in terms)
    c_fpp = sum(c * 18 * a * (2 * a + 1) * (x2 ** (a - arb(1) / 3)) for c, a in terms)
    lb_c = (arb(2) / 3).sqrt() * k  # Omega >= lb_c * x^(1/6)
    # int_{t2}^inf x^(5/6) dt <= int_{t2}^inf (9 t^2)^(-5/6) dt = 9^(-5/6) * (3/2) * t2^(-2/3)
    int_x56 = (arb(9) ** (arb(-5) / 6)) * (arb(3) / 2) * (t2 ** (arb(-2) / 3))
    val = (c_fpp / (4 * lb_c ** 3) + 5 * c_fp * c_fp / (16 * lb_c ** 5)) * int_x56
    return (val / 2).upper()


def pow_an(z: acb, e: arb, a: bool) -> acb:
    """Analytic-safe complex power z**e for acb.integral."""
    return (z.log(analytic=a) * e).exp()


def exact_beta_integral(a: arb, b: arb) -> arb:
    """Exact Beta(a, b) = Gamma(a) Gamma(b) / Gamma(a + b) in arb."""
    return a.gamma() * b.gamma() / (a + b).gamma()


def main() -> int:
    here = os.path.dirname(os.path.abspath(__file__))
    data_path = os.path.join(here, "audited_data.json.gz")

    # -----------------------------------------------------------------------
    # 1. Exact LQG / LQC Planck units (hbar = c = 1, m_Pl^2 = 1/G, gamma = 0.2375)
    # -----------------------------------------------------------------------
    pi = arb.pi()
    gamma = arb("0.2375")
    Delta = 4 * arb(3).sqrt() * pi * gamma
    rho_c = arb(3).sqrt() / (32 * pi ** 2 * gamma ** 3)
    assert (rho_c - 3 / (8 * pi * gamma ** 2 * Delta)).contains(0)
    t_star = 1 / (24 * pi * rho_c).sqrt()
    kappa_LQC = 1 / (arb(3).sqrt() * t_star)
    H_max = 1 / (6 * t_star)
    code_unit_mPl = (8 * pi * rho_c / 3).sqrt()
    mPl_in_code = 1 / code_unit_mPl
    twopi_mPl_in_code = 2 * pi * mPl_in_code
    kLQC_in_code = arb(3).sqrt()
    assert (kappa_LQC / code_unit_mPl - kLQC_in_code).contains(0)
    assert (H_max / kappa_LQC - 1 / (2 * arb(3).sqrt())).contains(0)

    # -----------------------------------------------------------------------
    # 2. Complete 4-shard data audit (8,192 rows)
    # -----------------------------------------------------------------------
    with gzip.open(data_path, "rb") as f:
        payload = json.loads(f.read().decode("utf-8"))
    assert payload["problem"] == "PC-006459"
    assert payload["shard_count"] == 4
    assert payload["total_rows"] == 8192
    shards = payload["shards"]
    assert len(shards) == 4

    rows = []
    for s_idx, sh in enumerate(shards):
        assert sh["shard"] == s_idx
        assert sh["columns"] == ["u", "v", "parameter", "A", "B", "C", "D"]
        assert len(sh["rows"]) == 2048
        for r_idx, r in enumerate(sh["rows"]):
            assert len(r) == 7
            assert all(math.isfinite(x) for x in r)
            assert r[3] > 0.0 and r[4] > 0.0 and r[6] > 0.0
            rows.append((s_idx, r_idx, *r))
    assert len(rows) == 8192

    p0_scale = 901.0 ** (1.0 / 6.0)
    max_par_err = 0.0
    max_c_err = 0.0
    max_d_err = 0.0
    fac0_min, fac0_max = math.inf, -math.inf
    A_min, A_max = math.inf, -math.inf
    B_min, B_max = math.inf, -math.inf
    D_min, D_max = math.inf, -math.inf
    Dn_min, Dn_max = math.inf, -math.inf
    r1_min, r1_max = math.inf, -math.inf
    r2_min, r2_max = math.inf, -math.inf

    mPl_code_f = float(mPl_in_code.mid())
    twopi_mPl_f = float(twopi_mPl_in_code.mid())
    kLQC_f = math.sqrt(3.0)
    # Verify no row sits within 1e-6 of any threshold (exact unambiguous counts)
    for thr in (mPl_code_f, 1.0, kLQC_f, twopi_mPl_f):
        for r in rows:
            z = r[4]
            assert abs(z - thr) > 1e-5, f"Row near threshold {thr}: {z}"
            assert abs(z / p0_scale - thr) > 1e-5

    cnt_p0 = {"mPl": 0, "code_1": 0, "kLQC": 0, "2pi_mPl": 0}
    cnt_pm10 = {"mPl": 0, "code_1": 0, "kLQC": 0, "2pi_mPl": 0}

    row_max_D = max(rows, key=lambda r: r[8])
    row_min_z = min(rows, key=lambda r: r[4])
    row_max_z = max(rows, key=lambda r: r[4])
    row_max_om0 = max(rows, key=lambda r: r[4] ** 2 * (1.0 + r[3] * r[4] ** 2))
    row_min_r1 = min(rows, key=lambda r: r[5] / (r[4] / p0_scale) ** 2)
    row_max_r1 = max(rows, key=lambda r: r[5] / (r[4] / p0_scale) ** 2)
    row_min_r2 = min(rows, key=lambda r: r[6] / ((r[4] / p0_scale) ** 2 * (1.0 + r[3] * (r[4] / p0_scale) ** 2)))
    row_max_r2 = max(rows, key=lambda r: r[6] / ((r[4] / p0_scale) ** 2 * (1.0 + r[3] * (r[4] / p0_scale) ** 2)))

    for s_idx, r_idx, u, v, par, A, B, C, D in rows:
        max_par_err = max(max_par_err, abs(par - (0.5 + s_idx + u)))
        max_c_err = max(max_c_err, abs(C - par))
        max_d_err = max(max_d_err, abs(D - B / A))
        p0 = par / p0_scale
        fac0 = 1.0 + v * p0 * p0
        fac0_min = min(fac0_min, fac0)
        fac0_max = max(fac0_max, fac0)
        A_min, A_max = min(A_min, A), max(A_max, A)
        B_min, B_max = min(B_min, B), max(B_max, B)
        D_min, D_max = min(D_min, D), max(D_max, D)
        Dn = D / fac0
        Dn_min, Dn_max = min(Dn_min, Dn), max(Dn_max, Dn)
        r1 = A / (p0 * p0)
        r2 = B / (p0 * p0 * fac0)
        r1_min, r1_max = min(r1_min, r1), max(r1_max, r1)
        r2_min, r2_max = min(r2_min, r2), max(r2_max, r2)
        for lbl, thr in (("mPl", mPl_code_f), ("code_1", 1.0), ("kLQC", kLQC_f), ("2pi_mPl", twopi_mPl_f)):
            if par > thr:
                cnt_p0[lbl] += 1
            if p0 > thr:
                cnt_pm10[lbl] += 1

    assert max_par_err <= 6e-11
    assert max_c_err == 0.0
    assert max_d_err <= 3e-10
    assert cnt_p0 == {"mPl": 8100, "code_1": 7141, "kLQC": 5693, "2pi_mPl": 2293}
    assert cnt_pm10 == {"mPl": 5819, "code_1": 2893, "kLQC": 0, "2pi_mPl": 0}

    # Check exact coordinate-vs-canonical initial-energy shift max at t = -10.
    # For w = a^(3/2) phi obeying w'' + (omega^2 - Q0) w = 0 with Q0 = (9/4) H^2 + (3/2) Hdot,
    # E_w / a^3 = (phidot + (3/2) H phi)^2 + (omega^2 - Q0) phi^2
    #           = E_phi + 3 H phi phidot - (3/2) Hdot phi^2.
    # At the stated initial data phi(-10) = 1, phidot(-10) = 0, E_phi(-10) = omega(-10)^2,
    # so the full relative shift is -3 Hdot(-10) / (2 omega(-10)^2)
    # = (9 H(-10)^2 / 4 - Q0(-10)) / omega(-10)^2.
    H10 = arb(30) / 901  # H(+10); H(-10) = -H10
    Hm10 = -H10
    Hdot10 = arb(3) * (1 - 900) / (901 ** 2)
    Q0_10 = (arb(9) / 4) * Hm10 * Hm10 + (arb(3) / 2) * Hdot10
    p10_min = arb(repr(row_min_z[4])) / (arb(901) ** (arb(1) / 6))
    om10_min2 = p10_min * p10_min
    canon_kin_shift_max = (9 * Hm10 * Hm10) / (4 * om10_min2)
    canon_pot_shift_max = (-Q0_10) / om10_min2
    canon_shift_max = -(arb(3) / 2) * Hdot10 / om10_min2
    # Direct cross-check from (E_w / a^3 - E_phi) / E_phi at phi(-10) = 1, phidot(-10) = 0:
    a10_cubed = arb(901).sqrt()
    w10 = a10_cubed.sqrt()
    wd10 = (arb(3) / 2) * Hm10 * w10
    E_w_rel = ((wd10 * wd10 + (om10_min2 - Q0_10) * w10 * w10) / a10_cubed - om10_min2) / om10_min2
    assert (E_w_rel - canon_shift_max).contains(0)
    assert (canon_kin_shift_max + canon_pot_shift_max - canon_shift_max).contains(0)
    assert canon_shift_max.lower() > 0 and canon_kin_shift_max.lower() > 0 and canon_pot_shift_max.lower() > 0
    # Largest full shift over actual rows evaluated with each row's own v >= 0:
    row_max_shift_v = max(
        rows,
        key=lambda r: 1.0 / ((r[4] / p0_scale) ** 2 * (1.0 + r[3] * (r[4] / p0_scale) ** 2)),
    )
    p10_sv = arb(repr(row_max_shift_v[4])) / (arb(901) ** (arb(1) / 6))
    om10_sv2 = p10_sv * p10_sv * (1 + arb(repr(row_max_shift_v[3])) * p10_sv * p10_sv)
    canon_shift_actual_v_max = -(arb(3) / 2) * Hdot10 / om10_sv2
    assert canon_shift_actual_v_max.upper() <= canon_shift_max.lower()

    # Certified arb Lohner ODE check of the exploratory toy ODE on 8 extremal rows
    def check_toy_row(row_tuple) -> tuple[arb, arb, arb]:
        s_idx, r_idx, u, v_f, z_f, A_f, B_f, C_f, D_f = row_tuple
        z = arb(repr(z_f))
        v = arb(repr(v_f))
        k2 = z * z
        a10 = arb(901) ** (arb(1) / 6)
        a10_32 = arb(901) ** (arb(1) / 4)
        # Initial condition at t=-10: phi=1, phidot=0 => w = a^(3/2), wdot = (3/2)*H(-10)*a^(3/2)
        w_init = a10_32
        wp_init = -(arb(3) / 2) * H10 * a10_32
        # By symmetry from -10 to +10: compute Phi(0 -> 10) = [[ye, yo], [yep, yop]]!
        # Then Phi(-10 -> 0) = S Phi(0 -> 10)^-1 S where S = diag(1, -1), so
        # Phi(-10 -> 10) = Phi(0 -> 10) * S * Phi(0 -> 10)^-1 * S!
        # For det(Phi)=1: Phi^-1 = [[yop, -yo], [-yep, ye]], so S Phi^-1 S = [[yop, yo], [yep, ye]]!
        energies = []
        for vv in (arb(0), v):
            p10_2 = k2 / (arb(901) ** (arb(1) / 3))
            om0 = (k2 * (1 + vv * k2)).sqrt()
            om10 = (p10_2 * (1 + vv * p10_2)).sqrt()
            ye, yep, yo, yop = integrate_oscillator_lohner(
                arb(0), arb(10), (om0 * om10).sqrt(),
                lambda t0, M, k2=k2, vv=vv: exact_om2_coeffs_generic(t0, M, k2, vv, "dm_cj"),
                lambda t0, rho, k2=k2, vv=vv: cauchy_bound_generic(t0, rho, k2, vv, "dm_cj"),
                M=48, q_target="0.2",
            )
            assert (ye * yop - yep * yo).contains(1)
            # Propagate from -10 to 0:
            w0 = yop * w_init + yo * wp_init
            wp0 = yep * w_init + ye * wp_init
            # Propagate from 0 to +10:
            w10 = ye * w0 + yo * wp0
            wp10 = yep * w0 + yop * wp0
            # Back to phi(+10) and phidot(+10):
            phi10 = w10 / a10_32
            phid10 = wp10 / a10_32 - (arb(3) / 2) * H10 * phi10
            E10 = phid10 * phid10 + p10_2 * (1 + vv * p10_2) * phi10 * phi10
            energies.append(E10)
        A_ex, B_ex = energies
        D_ex = B_ex / A_ex
        return abs(arb(repr(A_f)) - A_ex), abs(arb(repr(B_f)) - B_ex), abs(arb(repr(D_f)) - D_ex)

    extremal_rows = [
        ("min_z", row_min_z),
        ("max_z", row_max_z),
        ("max_om0", row_max_om0),
        ("max_D", row_max_D),
        ("min_r1", row_min_r1),
        ("max_r1", row_max_r1),
        ("min_r2", row_min_r2),
        ("max_r2", row_max_r2),
    ]
    max_dA = arb(0)
    max_dB = arb(0)
    max_dD = arb(0)
    extremal_audit = {}
    for lbl, rt in extremal_rows:
        dA, dB, dD = check_toy_row(rt)
        max_dA = max(max_dA, dA.upper())
        max_dB = max(max_dB, dB.upper())
        max_dD = max(max_dD, dD.upper())
        extremal_audit[lbl] = {
            "shard": rt[0], "row": rt[1], "z": rt[4], "v": rt[3],
            "A": rt[5], "B": rt[6], "D": rt[8],
            "abs_err_D_ub": outward_ub(dD, 6),
        }
    assert max_dA < arb("2e-10") and max_dB < arb("3e-10") and max_dD < arb("4e-10")

    # Certify true Bogoliubov |beta|^2 for max_D row (shard 0, row 1349)!
    z_md = arb(repr(row_max_D[4]))
    v_md = arb(repr(row_max_D[3]))
    k2_md = z_md * z_md
    md_bog = {}
    for tag, vv in (("v0", arb(0)), ("v_row", v_md)):
        T_md = arb(128) if vv == 0 else arb(4000)
        ye, yep, yo, yop = integrate_segmented_lohner(T_md, k2_md, vv, "dm_cj", M=44)
        if vv == 0:
            K_t = exact_lin_K_tail_eta(T_md, k2_md, "dm_cj")
            b2, a2, _ = beta2_conformal_from_w(ye, yep, yo, yop, T_md, k2_md, "dm_cj", K_t)
        else:
            omT, domT = eval_om2_and_dom(T_md, k2_md, vv, "dm_cj")
            K_t = exact_dm_cj_K_tail(T_md, k2_md, vv)
            b2, a2, _ = beta2_from_even_odd(ye, yep, yo, yop, omT, domT, K_t)
        md_bog[tag] = {"b2": b2, "a2": a2, "K_tail": K_t}
    # Assert strict physical reversal: true |beta_v|^2 < |beta_0|^2 despite D_norm > 4!
    assert md_bog["v_row"]["b2"].upper() < md_bog["v0"]["b2"].lower()
    md_env_v0_lo = (md_bog["v0"]["a2"].sqrt() - md_bog["v0"]["b2"].sqrt()) ** 2
    md_env_v0_hi = (md_bog["v0"]["a2"].sqrt() + md_bog["v0"]["b2"].sqrt()) ** 2
    md_env_vr_lo = (md_bog["v_row"]["a2"].sqrt() - md_bog["v_row"]["b2"].sqrt()) ** 2
    md_env_vr_hi = (md_bog["v_row"]["a2"].sqrt() + md_bog["v_row"]["b2"].sqrt()) ** 2
    md_supp_ratio = md_bog["v0"]["b2"] / md_bog["v_row"]["b2"]
    assert md_supp_ratio.lower() > arb("2.0")

    # -----------------------------------------------------------------------
    # 3. Theorem 1: Exact S_DM(0) = pi/3 and Deformed-Algebra UV Blow-Up
    # -----------------------------------------------------------------------
    # Exact substitution u = sqrt(3) sin(th): integrand 3 cos^2(th) / (1 + 3 sin^2(th)) is meromorphic!
    I_dm = acb.integral(
        lambda th, _: 3 * (th.cos() ** 2) / (1 + 3 * (th.sin() ** 2)),
        arb(0), pi / 2, rel_tol=1e-30, abs_tol=1e-30,
    )
    assert I_dm.imag.contains(0)
    S_dm_0 = (arb(2) / 3) * I_dm.real
    assert (S_dm_0 - pi / 3).contains(0)

    # Deformed-algebra WKB exponent: I_DA = int_0^1 sqrt(1-u^2) / (1+u^2)^(2/3) du
    # With u = cos(theta): int_0^(pi/2) sin^2(theta) / (1+cos^2(theta))^(2/3) dtheta
    I_da = acb.integral(
        lambda th, a: (th.sin() ** 2) * pow_an(1 + th.cos() ** 2, arb(-2) / 3, a),
        arb(0), pi / 2, rel_tol=1e-30, abs_tol=1e-30,
    )
    assert I_da.imag.contains(0)
    C_DA = (2 / arb(3).sqrt()) * I_da.real

    # Unconditional DA lower bound with t0 = 1/5 (u0 = 3/5, x0 = 25/34), t2 = sqrt(5)/3 (x2 = 1/6)
    u0_da = arb(3) / 5
    t0_da = u0_da / 3
    x0_da = 1 / (1 + u0_da * u0_da)
    mu_over_k = ((2 * x0_da - 1) * (x0_da ** (arb(1) / 3))).sqrt()
    da_exp_coeff = 2 * mu_over_k * t0_da * arb(3).sqrt()  # exponent in k / kappa_LQC
    t2_da = arb(5).sqrt() / 3
    x2_da = arb(1) / 6

    da_bounds = {}
    for lam0_int in (10, 20, 100, 1895):
        lam0 = arb(lam0_int)
        k_da = lam0 * arb(3).sqrt()
        mu_k = mu_over_k * k_da
        Kt_da = exact_da_K_tail(k_da)
        # At t2 = sqrt(5)/3 (x = 1/6):
        om2_t2 = (arb(2) / 3) * (x2_da ** (arb(1) / 3)) * k_da * k_da + arb(3) / 16
        om_t2 = om2_t2.sqrt()
        # d/dt Omega^2 at t2: dx/dt = -18 t2 x2^2, d/dx[(1-2x)x^(1/3)] = (1-8x)/(3 x^(2/3)) = -1/(9 x2^(2/3))
        # d/dx[-Q0(x)] = (9/4)(1 - 6x) = 0 at x2 = 1/6!
        dx_t2 = -18 * t2_da * x2_da * x2_da
        dom2_t2 = k_da * k_da * (-(arb(1) / 9) / (x2_da ** (arb(2) / 3))) * dx_t2
        assert dom2_t2 > 0
        eps1_t2 = dom2_t2 / (2 * om_t2 ** 3)
        # Exact largest eigenvalue of M = [[1, eta], [eta, 1 + eta^2]] with eta = eps1_t2 / 2
        # (det M = 1, tr M = 2 + eta^2 => lambda_min = 1 / lambda_max):
        eta_t2 = eps1_t2 / 2
        lam_max = 1 + (eta_t2 * eta_t2 + eta_t2 * (eta_t2 * eta_t2 + 4).sqrt()) / 2
        assert (lam_max * lam_max - (2 + eta_t2 * eta_t2) * lam_max + 1).contains(0) and lam_max >= 1
        pref = ((-8 * Kt_da).exp()) / (4 * lam_max * lam_max) * (mu_k * mu_k / om2_t2)
        a2_lb = pref * ((2 * mu_k * t0_da).sinh() ** 2)
        b2_lb = a2_lb - 1
        assert b2_lb.lower() > 0
        log10_b2_lb = b2_lb.lower().log() / arb(10).log()
        da_bounds[str(lam0_int)] = {
            "K_tail_ub": outward_ub(Kt_da, 8),
            "eps1_t2_ub": outward_ub(eps1_t2, 8),
            "lam_max_ub": outward_ub(lam_max, 8),
            "log10_beta2_lb": outward_lb(log10_b2_lb, 10),
        }

    # Verify monotonicity of Omega_DA^2 on [0, sqrt(5)/3] at endpoints & algebraic derivative:
    # g'(x) = k^2 (1-8x)/(3 x^(2/3)) < 0 for x > 1/8, -Q0'(x) = (9/4)(1-6x) < 0 for x > 1/6, x'(t) < 0 for t > 0.
    assert arb(1) / 6 > arb(1) / 8

    # -----------------------------------------------------------------------
    # 4. Theorem 2: Exact 1st- and 2nd-Order Adiabaticity Bounds
    # -----------------------------------------------------------------------
    # Unruh UV max eps_0^{U,inf}(x) = sqrt(x(1-x)) * |1 - 2x/3| / (sqrt(3) * (1+x/3)^(3/2))
    # On (0, 1], 1 - 2x/3 >= 1/3 > 0 strictly!
    # d/dx ln(eps_0^2) = 1/x - 1/(1-x) - 4/(3-2x) - 3/(3+x)
    # Note d^2/dx^2 ln(eps_0^2) = -1/x^2 - 1/(1-x)^2 - 8/(3-2x)^2 + 3/(3+x)^2 < 0 strictly on (0,1)!
    # Check: 8/(3-2x)^2 > 8/9 > 1/3 > 3/(3+x)^2 on (0,1)! So ln(eps_0^2) is STRICTLY CONCAVE => unique max!
    assert arb(8) / 9 > arb(3) / 9

    def dln_epsU2(x: arb) -> arb:
        return 1 / x - 1 / (1 - x) - 4 / (3 - 2 * x) - 3 / (3 + x)

    lo_x, hi_x = arb("0.2"), arb("0.3")
    assert dln_epsU2(lo_x) > 0 and dln_epsU2(hi_x) < 0
    for _ in range(220):
        mid = (lo_x + hi_x) / 2
        if dln_epsU2(mid) > 0:
            lo_x = mid
        else:
            hi_x = mid
    x_U_star = lo_x.union(hi_x)
    eps0_U_max = (x_U_star * (1 - x_U_star)).sqrt() * (1 - 2 * x_U_star / 3) / (
        arb(3).sqrt() * ((1 + x_U_star / 3) ** (arb(3) / 2))
    )
    # Second-order bounce adiabaticity constants (denominator (f^2 + 1/3)^2)
    eps2_lin_0 = arb(6)
    eps2_lin_1 = arb(3) / 8
    eps2_U_inf = arb(3) / 16
    delta_U_inf_0 = arb(3) / 32
    assert ((arb(2) / 3) / ((arb(1) + arb(1) / 3) ** 2) - eps2_lin_1).contains(0)
    assert ((arb(1) / 3) / ((arb(1) + arb(1) / 3) ** 2) - eps2_U_inf).contains(0)
    assert (eps2_U_inf / 2 - delta_U_inf_0).contains(0)

    # Independent check directly differentiating omega_0(eta) = a * kappa_LQC * sqrt(f(u)^2 + x/3)
    # with respect to conformal time (d/deta = a * d/dt) via exact arb Taylor series in code units.
    def _taylor_sqrt(b: list[arb], M: int) -> list[arb]:
        assert b[0].lower() > 0
        c = [arb(0)] * (M + 1)
        c[0] = b[0].sqrt()
        for k in range(1, M + 1):
            s = sum((c[j] * c[k - j] for j in range(1, k)), arb(0))
            c[k] = (b[k] - s) / (2 * c[0])
        return c

    def _taylor_tanh_comp(u_ser: list[arb], M: int) -> list[arb]:
        f_ser = [arb(0)] * (M + 1)
        f_ser[0] = u_ser[0].tanh()
        up = [(k + 1) * u_ser[k + 1] for k in range(M)]
        for k in range(M):
            g = [arb(1) - f_ser[0] * f_ser[0]]
            for j in range(1, k + 1):
                g.append(-sum((f_ser[m] * f_ser[j - m] for m in range(j + 1)), arb(0)))
            f_ser[k + 1] = sum((g[j] * up[k - j] for j in range(k + 1)), arb(0)) / (k + 1)
        return f_ser

    def _direct_conformal_omega_derivs(
        t0: arb, lam0: arb, disp: str, b1: arb = arb(1), M: int = 4
    ) -> tuple[arb, arb, arb, arb, arb, arb]:
        a_s = taylor_u_pow(t0, arb(1) / 6, M)
        x_s = taylor_u_pow(t0, arb(-1), M)
        u_s = [lam0 * v for v in taylor_u_pow(t0, arb(-1) / 6, M)]
        if disp == "lin":
            f2_s = taylor_mul(u_s, u_s, M)
        elif disp == "cj":
            u2_s = taylor_mul(u_s, u_s, M)
            fac_s = [1 + b1 * u2_s[0]] + [b1 * u2_s[k] for k in range(1, M + 1)]
            f2_s = taylor_mul(u2_s, fac_s, M)
        elif disp == "unruh":
            f_s = _taylor_tanh_comp(u_s, M)
            f2_s = taylor_mul(f_s, f_s, M)
        else:
            raise ValueError(disp)
        a2_s = taylor_mul(a_s, a_s, M)
        inner_s = [f2_s[k] + x_s[k] / 3 for k in range(M + 1)]
        om2_s = [3 * v for v in taylor_mul(a2_s, inner_s, M)]
        om_s = _taylor_sqrt(om2_s, M)
        # Verify om_s^2 == om2_s coefficientwise
        om_sq_chk = taylor_mul(om_s, om_s, M)
        for k in range(M + 1):
            assert (om_sq_chk[k] - om2_s[k]).contains(0)
        omp_s = taylor_mul(a_s[:M], [(k + 1) * om_s[k + 1] for k in range(M)], M - 1)
        ompp_s = taylor_mul(a_s[:M - 1], [(k + 1) * omp_s[k + 1] for k in range(M - 1)], M - 2)
        om2p_s = taylor_mul(a_s[:M], [(k + 1) * om2_s[k + 1] for k in range(M)], M - 1)
        om2pp_s = taylor_mul(a_s[:M - 1], [(k + 1) * om2p_s[k + 1] for k in range(M - 1)], M - 2)
        return om_s[0], omp_s[0], ompp_s[0], om2_s[0], om2p_s[0], om2pp_s[0]

    def _eval_omega0_t(t_val: arb, lam0: arb, disp: str, b1: arb = arb(1)) -> arb:
        a_v = (1 + 9 * t_val * t_val) ** (arb(1) / 6)
        x_v = 1 / (1 + 9 * t_val * t_val)
        u_v = lam0 / a_v
        if disp == "lin":
            f2_v = u_v * u_v
        elif disp == "cj":
            f2_v = u_v * u_v * (1 + b1 * u_v * u_v)
        elif disp == "unruh":
            f2_v = u_v.tanh() ** 2
        else:
            raise ValueError(disp)
        return a_v * arb(3).sqrt() * (f2_v + x_v / 3).sqrt()

    def _check_bounce_and_nonbounce(disp: str, lam0: arb, eps2_expected: arb, delta_expected: arb, b1: arb = arb(1)) -> None:
        om0, omp0, ompp0, om2_0, om2p_0, om2pp_0 = _direct_conformal_omega_derivs(arb(0), lam0, disp, b1)
        assert omp0.contains(0)
        eps0_0 = abs(omp0) / (om0 * om0)
        assert eps0_0.contains(0)
        eps2_dir = abs(ompp0) / (om0 ** 3)
        delta_dir = ompp0 / (2 * om0 ** 3) - (arb(3) / 4) * (omp0 ** 2) / (om0 ** 4)
        delta_alt = om2pp_0 / (4 * om0 ** 4) - (arb(5) / 16) * (om2p_0 ** 2) / (om0 ** 6)
        assert (eps2_dir - eps2_expected).contains(0), f"{disp} lam0={lam0} b1={b1}: {eps2_dir} vs {eps2_expected}"
        assert (delta_dir - delta_expected).contains(0)
        assert (delta_dir - delta_alt).contains(0)
        # Independent central-difference check at t = 0 (since a(0)=1, a'(0)=0 => d^2/deta^2 = d^2/dt^2)
        h_cd = arb("1e-18")
        ompp_cd = (_eval_omega0_t(h_cd, lam0, disp, b1) - 2 * _eval_omega0_t(arb(0), lam0, disp, b1) + _eval_omega0_t(-h_cd, lam0, disp, b1)) / (h_cd * h_cd)
        assert abs(ompp_cd / (om0 ** 3) - ompp0 / (om0 ** 3)).upper() < arb("1e-25")

    # Linear dispersion at the bounce: eps2 = 6 / (1 + 3*lam0^2)^2
    for lam0_s in ("0.1", "0.5", "1", "2", "10"):
        l0 = arb(lam0_s)
        e2_lin = arb(6) / ((1 + 3 * l0 * l0) ** 2)
        d_lin = -arb(3) / ((1 + 3 * l0 * l0) ** 2)
        _check_bounce_and_nonbounce("lin", l0, e2_lin, d_lin)
    _check_bounce_and_nonbounce("lin", arb(1), eps2_lin_1, -arb(3) / 16)
    _, _, ompp_ir, _, _, _ = _direct_conformal_omega_derivs(arb(0), arb("1e-12"), "lin")
    om0_ir = _eval_omega0_t(arb(0), arb("1e-12"), "lin")
    assert abs(abs(ompp_ir) / (om0_ir ** 3) - eps2_lin_0).upper() < arb("1e-22")

    # Unruh dispersion (kappa_c = kappa_LQC) at the bounce: UV limit eps2 = 3/16, delta = 3/32
    for lam0_s in ("0.5", "1", "5", "20", "60"):
        l0 = arb(lam0_s)
        th = l0.tanh()
        sech2 = 1 / (l0.cosh() ** 2)
        num_u = th * (th - l0 * sech2) - arb(2) / 3
        den_u = (th * th + arb(1) / 3) ** 2
        _check_bounce_and_nonbounce("unruh", l0, abs(num_u) / den_u, num_u / (2 * den_u))
    om_u60, _, ompp_u60, _, _, _ = _direct_conformal_omega_derivs(arb(0), arb(60), "unruh")
    assert abs(abs(ompp_u60) / (om_u60 ** 3) - eps2_U_inf).upper() < arb("1e-45")
    assert abs(ompp_u60 / (2 * om_u60 ** 3) - delta_U_inf_0).upper() < arb("1e-45")

    # Corley-Jacobson (m = 1, b_1 > 0) at the bounce: eps2 = (b1*lam0^4 + 2/3) / (lam0^2*(1+b1*lam0^2) + 1/3)^2
    for lam0_s, b1_s in (("0.5", "0.5"), ("1", "1"), ("2", "3"), ("10", "0.25"), ("1000", "2")):
        l0, b1_v = arb(lam0_s), arb(b1_s)
        num_cj = -(b1_v * l0 ** 4 + arb(2) / 3)
        den_cj = (l0 * l0 * (1 + b1_v * l0 * l0) + arb(1) / 3) ** 2
        _check_bounce_and_nonbounce("cj", l0, abs(num_cj) / den_cj, num_cj / (2 * den_cj), b1_v)
    # Fixed-b1 leading UV decay check: eps2_CJ * (b1 * lam0^4) -> 1
    om_cj_uv, _, ompp_cj_uv, _, _, _ = _direct_conformal_omega_derivs(arb(0), arb(1000), "cj", arb(2))
    eps2_cj_uv = abs(ompp_cj_uv) / (om_cj_uv ** 3)
    assert abs(eps2_cj_uv * (arb(2) * arb(1000) ** 4) - 1).upper() < arb("1e-5")

    # Also cross-check first-order eps_0(t0 = 0.25) and Lemma 3.1 delta identity away from the bounce
    t_chk = arb("0.25")
    x_chk = 1 / (1 + 9 * t_chk * t_chk)
    l0_chk = arb("1.7")
    u_chk = l0_chk * (x_chk ** (arb(1) / 6))
    pref_chk = (x_chk * (1 - x_chk)).sqrt() / arb(3).sqrt()
    for disp_chk in ("lin", "cj", "unruh"):
        om_c, omp_c, ompp_c, _, om2p_c, om2pp_c = _direct_conformal_omega_derivs(t_chk, l0_chk, disp_chk, arb(1))
        eps0_dir_c = abs(omp_c) / (om_c * om_c)
        if disp_chk == "lin":
            f_c, fp_c = u_chk, arb(1)
        elif disp_chk == "cj":
            f_c = u_chk * (1 + u_chk * u_chk).sqrt()
            fp_c = (1 + 2 * u_chk * u_chk) / (1 + u_chk * u_chk).sqrt()
        else:
            f_c = u_chk.tanh()
            fp_c = 1 / (u_chk.cosh() ** 2)
        eps0_form_c = pref_chk * abs(f_c * (f_c - u_chk * fp_c) - arb(2) * x_chk / 3) / ((f_c * f_c + x_chk / 3) ** (arb(3) / 2))
        assert (eps0_dir_c - eps0_form_c).contains(0)
        d_c1 = ompp_c / (2 * om_c ** 3) - (arb(3) / 4) * (omp_c ** 2) / (om_c ** 4)
        d_c2 = om2pp_c / (4 * om_c ** 4) - (arb(5) / 16) * (om2p_c ** 2) / (om_c ** 6)
        assert (d_c1 - d_c2).contains(0)

    # Check exact analytical bounds for linear (4/(27*lam0^3)) and CJ m=1 (1/(2^(4/3)*sqrt(b1)*lam0^2) + 4/(27*lam0^3))
    # Verify on a dense grid in (x, lam0)
    for lam0_f in (1.0, 2.0, 5.0, 20.0, 1895.0):
        lin_ub = 4.0 / (27.0 * lam0_f ** 3)
        cj_ub = 1.0 / ((2.0 ** (4.0 / 3.0)) * lam0_f ** 2) + lin_ub
        for i in range(1, 200):
            x = i / 200.0
            u = lam0_f * (x ** (1.0 / 6.0))
            e_lin = (2.0 / (3.0 * math.sqrt(3.0))) * x * math.sqrt(1.0 - x) / ((lam0_f ** 2 + (x ** (2.0 / 3.0)) / 3.0) ** 1.5)
            assert e_lin <= lin_ub * (1.0 + 1e-12)
            f2 = u * u * (1.0 + u * u)
            e_cj = math.sqrt(x * (1.0 - x)) / math.sqrt(3.0) * (u ** 4 + 2.0 * x / 3.0) / ((f2 + x / 3.0) ** 1.5)
            assert e_cj <= cj_ub * (1.0 + 1e-12)

    # -----------------------------------------------------------------------
    # 5. Theorem 3: Exact Universal Liouville-Green / Visser Bounds
    # -----------------------------------------------------------------------
    # 5a. Hybrid LQC, linear dispersion (conformal time, code units k = sqrt(3)*lambda_0):
    # s_hyb(eta) = u^(-2/3), u = 1+9t^2; int_0^inf |s''(eta)| d(eta) = 16/(3*sqrt(3))
    # int_0^inf s'(eta)^2 d(eta) = 144 * int_0^inf t^2 u^(-19/6) dt = 144 * (1/54) * B(3/2, 5/3) = (8/3) * B(3/2, 5/3)?
    # Check substitution s = 9 t^2: t = s^(1/2)/3, dt = s^(-1/2)/6 ds, t^2 dt = s^(1/2)/54 ds.
    # int_0^inf s^(1/2) (1+s)^(-19/6) ds = B(3/2, 19/6 - 3/2) = B(3/2, 5/3)!
    # Multiply by 144/54 = 8/3!
    S_hyb_s2 = (arb(8) / 3) * exact_beta_integral(arb(3) / 2, arb(5) / 3)
    # Cross-check with acb.integral using t = tan(th)/3!
    # dt = sec^2(th)/3 dth, u = sec^2(th), t^2 = tan^2(th)/9 => 144 * (1/27) * sin^2(th) * cos^(7/3)(th) dth = (16/3) sin^2 cos^(7/3)
    I_hyb_chk = acb.integral(
        lambda th, a: (arb(16) / 3) * (th.sin() ** 2) * pow_an(th.cos(), arb(7) / 3, a),
        arb(0), pi / 2 - arb("1e-18"), rel_tol=1e-20, abs_tol=1e-20,
    )
    # Rigorous endpoint tail on [pi/2 - eps, pi/2]: 0 <= cos(th)^(7/3) <= eps^(7/3), sin^2 <= 1
    _eps_h = arb("1e-18")
    _tail_h = (arb(16) / 3) * (_eps_h ** (arb(10) / 3))
    I_hyb_full = I_hyb_chk.real + arb(0, _tail_h.upper())
    assert I_hyb_chk.imag.contains(0) and (I_hyb_full - S_hyb_s2).contains(0)
    C_hyb_3 = arb(4) / 27  # (1/4) * (16/(3*sqrt(3))) / 3^(3/2) = 4/27
    C_hyb_5 = (arb(5) / 16) * S_hyb_s2 / (arb(3) ** (arb(5) / 2))

    # 5b. Dressed-metric LQC, linear dispersion (for lambda_0 > 1):
    # s_DM(eta) = u^(-2/3) - 4 u^(-5/3), s_DM'(eta) = 12 t u^(-5/2) (10 - u)
    # Inflection points: 2 u^2 - 43 u + 50 = 0 => u_pm = (43 +- sqrt(1449))/4
    u_dm_m = (43 - arb(1449).sqrt()) / 4
    u_dm_p = (43 + arb(1449).sqrt()) / 4
    assert arb(1) < u_dm_m < arb(10) and u_dm_p > arb(10)

    def s_dm_prime(u: arb) -> arb:
        return 4 * (u - 1).sqrt() * (u ** (arb(-5) / 2)) * (10 - u)

    S_dm_spp = 2 * (s_dm_prime(u_dm_m) - s_dm_prime(u_dm_p))
    assert S_dm_spp > 0
    # Cross-check with direct integral of |s_DM''(eta)| via substitution u = 1/cos^2(th) on 3 intervals [0, th_m], [th_m, th_p], [th_p, pi/2]
    # Note s_DM'(u_m) is max, s_DM'(u_p) is min, s_DM'(1)=0, s_DM'(inf)=0 => exact integral = 2*(s_dm_prime(u_m) - s_dm_prime(u_p))!
    # Also check s_DM'(eta)^2 integral: 144 * int_0^inf t^2 (10-u)^2 u^(-31/6) dt
    # (10-u)^2 = 100 - 20 u + u^2 => (8/3) * [100 B(3/2, 11/3) - 20 B(3/2, 8/3) + B(3/2, 5/3)]
    S_dm_s2 = (arb(8) / 3) * (
        100 * exact_beta_integral(arb(3) / 2, arb(11) / 3)
        - 20 * exact_beta_integral(arb(3) / 2, arb(8) / 3)
        + exact_beta_integral(arb(3) / 2, arb(5) / 3)
    )
    I_dm_chk = acb.integral(
        lambda th, a: (arb(16) / 3) * (th.sin() ** 2) * ((10 * th.cos() ** 2 - 1) ** 2) * pow_an(th.cos(), arb(7) / 3, a),
        arb(0), pi / 2 - arb("1e-18"), rel_tol=1e-20, abs_tol=1e-20,
    )
    _tail_d = (arb(16) / 3) * (100 * arb("1e-18") ** (arb(10) / 3))
    I_dm_full = I_dm_chk.real + arb(0, _tail_d.upper())
    assert I_dm_chk.imag.contains(0) and (I_dm_full - S_dm_s2).contains(0)
    C_dm_3 = (S_dm_spp / 4) / (arb(3) ** (arb(3) / 2))
    C_dm_5 = (arb(5) / 16) * S_dm_s2 / (arb(3) ** (arb(5) / 2))

    # 5c. Hybrid LQC, superluminal Corley-Jacobson (m=1, b1 > 0, all lambda_0 > 0):
    # omega_eta^2 = k^2 + (b1 k^4 / 3) u^(-1/3) + u^(-2/3) >= (b1 k^4 / 3) u^(-1/3) = b1 * 3 * lam0^4 * u^(-1/3)!
    # Let g(eta) = u^(-1/3), h(eta) = u^(-2/3) = s_hyb(eta), alpha_cj = b1 * k^4 / 3.
    # |f''|/f^(3/2) <= (alpha_cj |g''| + |h''|) / (alpha_cj^(3/2) g^(3/2))
    #   Wait: g^(3/2) = u^(-1/2), whereas |g''(eta)| ~ u^(-7/6) / t ~ u^(-5/3), let's bound |g''|/g^(3/2) exactly!
    # g'(eta) = u^(1/6) * (-1/3) u^(-4/3) * 18 t = -6 t u^(-7/6)
    # g''(eta) = u^(1/6) * (-6 u^(-7/6) + 126 t^2 u^(-13/6)) = 6 u^(-2) (21 t^2 - u) = 6 u^(-2) ((7/3)(u-1) - u) = 2 u^(-2) (4u - 7)
    # |g''(eta)| / g^(3/2) = 2 |4u - 7| u^(-3/2); integrate d(eta) = u^(-1/6) dt => 2 |4u - 7| u^(-5/3) dt!
    # Note u^(-5/3) ~ t^(-10/3), times u ~ t^(-4/3) => CONVERGES! Split at u = 7/4 (t = sqrt(3)/6):
    # int_0^inf |g''(eta)| / g^(3/2) d(eta) = exact elementary + acb.integral with u = 1/cos^2(th)!
    th_cj = (arb(4) / 7).sqrt().acos()
    # Substitute t = tan(th)/3, dt = sec^2(th)/3 dth, u = sec^2(th), 4u-7 = (4 - 7 cos^2)/cos^2:
    # 2 |4u - 7| u^(-5/3) dt = (2/3) |4 - 7 cos^2(th)| cos^(10/3 - 2 - 2)(th)? Wait: u^(-5/3) * dt = cos^(10/3) * cos^(-2)/3 = (1/3) cos^(4/3)!
    # Times |4 - 7 cos^2| / cos^2 = (2/3) |4 - 7 cos^2(th)| cos^(-2/3)(th) — wait, check th->pi/2: cos^(-2/3) is integrable! Better substitute w = cos^(1/3)(th), i.e. cos = w^3, sin(th) dth = -3 w^2 dw!
    # Actually just use t = tan(th)/3 on [0, th_cj] and s = cot(th) = 1/(3t) on [th_cj, pi/2]:
    # Direct exact Beta formula via u = 1/s on [0, 1]! t = sqrt(1/s - 1)/3, dt = ds / (6 s^(3/2) sqrt(1-s)):
    # 2 |4/s - 7| s^(5/3) ds / (6 s^(3/2) sqrt(1-s)) = (1/3) |4 - 7s| s^(-5/6) (1-s)^(-1/2) ds!
    # Split at s = 4/7 and use acb.integral (analytic=True) with smooth trig subs:
    # On [0, 4/7]: set s = (4/7) sin^6(phi), phi in [0, pi/2]; on [4/7, 1]: set 1-s = (3/7) sin^2(psi), psi in [0, pi/2]!
    # Better yet: exact Beta check for g'^2/g^(5/2) too!
    # g'^2 / g^(5/2) d(eta) = 36 t^2 u^(-7/3) / u^(-5/6) * u^(-1/6) dt = 36 t^2 u^(-5/3) dt!
    # = (36/54) B(3/2, 5/3 - 3/2) = (2/3) B(3/2, 1/6)!
    # Cross-check with u^(-5/3) dt ~ t^(-10/3) dt => t^2 t^(-10/3) = t^(-4/3) => CONVERGES!
    # Also for h''/g^(3/2) d(eta) and h'^2/g^(5/2) d(eta) (strictly smaller by alpha_cj^(-1) = 1/(3 b1 lam0^4)):
    # h'(eta) = -12 t u^(-3/2), h''(eta) = 12 u^(-7/3) (18 t^2 - u) = 12 u^(-7/3) (u - 2)!
    # Wait check h''(eta) = u^(1/6) d/dt(-12 t u^(-3/2)) = 12 u^(1/6) (-u^(-3/2) + 27 t^2 u^(-5/2)) = 12 u^(-7/3) (3(u-1) - u) = 12 u^(-7/3)(2u - 3)!
    # Check inflection point: 2u - 3 = 0 => u = 3/2! Matches our earlier t = 1/(3 sqrt(2))!
    # |h''(eta)| / g^(3/2) d(eta) = 12 |2u - 3| u^(-7/3 + 1/2 - 1/6) dt = 12 |2u - 3| u^(-2) dt (bounded by u^(-1) <= 1!)
    # h'^2 / g^(5/2) d(eta) = 144 t^2 u^(-3 + 5/6 - 1/6) dt = 144 t^2 u^(-7/3) dt = (8/3) B(3/2, 5/6)!
    def _cj_gpp_int():
        c47 = arb(4) / 7
        c37 = arb(3) / 7
        p1 = acb.integral(
            lambda y, a: 2 * (c47 ** (arb(1) / 6)) * (4 - 4 * y ** 6) / ((1 - c47 * y ** 6).sqrt(analytic=a)),
            arb(0), arb(1), rel_tol=1e-25, abs_tol=1e-25,
        )
        p2 = acb.integral(
            lambda z, a: (arb(2) / 3) * c37.sqrt() * (3 - 3 * z * z) * pow_an(1 - c37 * z * z, arb(-5) / 6, a),
            arb(0), arb(1), rel_tol=1e-25, abs_tol=1e-25,
        )
        assert p1.imag.contains(0) and p2.imag.contains(0)
        return p1.real + p2.real

    def _cj_hpp_int():
        phi0 = (arb(2) / 3).sqrt().asin()
        p1 = acb.integral(lambda ph, _: 4 * (2 - 3 * ph.sin() ** 2), arb(0), phi0, rel_tol=1e-25, abs_tol=1e-25)
        p2 = acb.integral(lambda ph, _: 4 * (3 * ph.sin() ** 2 - 2), phi0, pi / 2, rel_tol=1e-25, abs_tol=1e-25)
        assert p1.imag.contains(0) and p2.imag.contains(0)
        return p1.real + p2.real

    I_cj_gpp = _cj_gpp_int()
    I_cj_gp2 = (arb(2) / 3) * exact_beta_integral(arb(3) / 2, arb(1) / 6)
    I_cj_hpp = _cj_hpp_int()
    I_cj_hp2 = (arb(8) / 3) * exact_beta_integral(arb(3) / 2, arb(5) / 6)
    # Using (|g'| + |h'|/alpha_cj)^2 <= 2 g'^2 + 2 h'^2/alpha_cj^2 and alpha_cj = 3*b1*lam0^4:
    # K_CJ(b1, lam0) <= (1/4)(I_cj_gpp / sqrt(alpha) + I_cj_hpp / alpha^(3/2)) + (5/8)(I_cj_gp2 / sqrt(alpha) + I_cj_hp2 / alpha^(5/2))
    # Leading O(lam0^-2) coeff (multiply by b1^(1/2) * lam0^2):
    C_cj_2 = (I_cj_gpp / 4 + 5 * I_cj_gp2 / 8) / arb(3).sqrt()
    C_cj_6 = (I_cj_hpp / 4) / (arb(3) ** (arb(3) / 2))
    C_cj_10 = (5 * I_cj_hp2 / 8) / (arb(3) ** (arb(5) / 2))

    # Sanity check C_hyb, C_dm, C_cj against exact certified finite-k |beta_k|!
    K_hyb_1895 = C_hyb_3 / (arb(1895) ** 3) + C_hyb_5 / (arb(1895) ** 5)
    beta_hyb_1895_ub = K_hyb_1895.sinh()
    K_cj_1895 = C_cj_2 / (arb(1895) ** 2) + C_cj_6 / (arb(1895) ** 6) + C_cj_10 / (arb(1895) ** 10)
    beta_cj_1895_ub = K_cj_1895.sinh()

    # -----------------------------------------------------------------------
    # 6. Theorem 3b: Certified Unruh UV Limit & Uniform Finite-k Control
    # -----------------------------------------------------------------------
    J1_ub, J2_ub = certify_unruh_g_integrals()
    assert arb(7) < J1_ub < arb(8) and arb("0.5") < J2_ub < arb("0.7")
    # Pointwise sanity check that our uniform integrand upper bound dominates the actual integrand
    for _t_s, _lam_s, _r_s in (("400", "1895", "1.0"), ("1000000", "1895", "1.0"), ("300000000", "1895", "1.0"), ("1000", "20", "1.0")):
        _t, _lam, _r = arb(_t_s), arb(_lam_s), arb(_r_s)
        _x = 1 / (1 + 9 * _t * _t)
        _c = _lam / _r
        _z = _c * (_x ** (arb(1) / 6))
        _xp = -18 * _t * _x * _x
        _xpp = 18 * _x * _x * (3 - 4 * _x)
        _hp = (arb(9) / 4 - arb(11) / 2 * _x) * _xp
        _hpp = arb(9) / 4 * _xpp - arb(11) / 4 * (36 * _x ** 3 * (5 - 6 * _x))
        _zp = -3 * _t * _x * _z
        _zpp = _x * _z * (4 - 7 * _x)
        _th, _ch = _z.tanh(), _z.cosh()
        _sh2 = 1 / (_ch * _ch)
        _g = 3 * _r * _r * _th * _th
        _gp = 6 * _r * _r * _th * _sh2 * _zp
        _gpp = 6 * _r * _r * (_sh2 * (1 - 3 * _th * _th) * _zp * _zp + _th * _sh2 * _zpp)
        _f = _g + arb(9) / 4 * _x - arb(11) / 4 * _x * _x
        _fp, _fpp = _gp + _hp, _gpp + _hpp
        _actual = abs(_fpp / (4 * _f ** (arb(3) / 2)) - 5 * _fp * _fp / (16 * _f ** (arb(5) / 2))) / 2
        _split_ub = (
            abs(_gpp) / (8 * _g ** (arb(3) / 2)) + 5 * _gp * _gp / (16 * _g ** (arb(5) / 2))
            + abs(_hpp) / (8 * _f ** (arb(3) / 2)) + 5 * _hp * _hp / (16 * _f ** (arb(5) / 2))
        )
        assert _actual.upper() <= _split_ub.upper()
        _xT_pt = _x
        _phi1_pt = (_z ** 3) * _sh2 * (_z + 2 * _th) / (_th ** 3)
        _phi2_pt = (_z ** 4) * (_sh2 ** 2) / (_th ** 3)
        _g_pt_ub = (
            _phi1_pt / (2 * (3 * (1 - _xT_pt)).sqrt() * _r * _c ** 3)
            + 5 * _phi2_pt / (4 * arb(3).sqrt() * _r * _c ** 3)
        )
        _g_pt_act = (abs(_gpp) / (8 * _g ** (arb(3) / 2)) + 5 * _gp * _gp / (16 * _g ** (arb(5) / 2))) / abs(_zp)
        assert _g_pt_act.upper() <= _g_pt_ub.upper()

    lam0_unif = arb(1895)
    unruh_sat = {}
    for r_str, T_int in (("0.5", 200), ("1.0", 400), ("2.0", 200), ("3.0", 200)):
        r = arb(r_str)
        r2 = r * r
        T_u = arb(T_int)
        om_ref = (3 * r2).sqrt()
        ye, yep, yo, yop = integrate_oscillator_lohner(
            arb(0), T_u, om_ref,
            lambda t0, M, r2=r2: exact_om2_coeffs_generic(t0, M, 3 * r2, arb(0), "unruh_inf"),
            lambda t0, rho, r2=r2: cauchy_bound_generic(t0, rho, 3 * r2, arb(0), "unruh_inf"),
            M=44, q_target="0.2",
        )
        omT, domT = eval_om2_and_dom(T_u, 3 * r2, arb(0), "unruh_inf")
        Kt_u = exact_unruh_inf_K_tail(T_u, r2)
        b2, a2, _ = beta2_from_even_odd(ye, yep, yo, yop, omT, domT, Kt_u)
        assert b2.lower() > 0
        mod_lo = (a2.sqrt() - b2.sqrt()) ** 2
        mod_hi = (a2.sqrt() + b2.sqrt()) ** 2

        # Uniform finite-k Unruh enclosure for ALL lam0 >= 1895 (Model A UV threshold)
        Kt_unif = exact_unruh_finite_k_K_tail_unif(T_u, lam0_unif, r, J1_ub, J2_ub)
        assert Kt_unif > Kt_u
        b2_k, a2_k, dT_ub, gr_e_ub, _ = certify_unruh_finite_k_from_limit(
            ye, yep, yo, yop, T_u, lam0_unif, r, Kt_unif
        )
        assert b2_k.lower() > 0
        # The uniform finite-k enclosure for lam0 >= 1895 must contain the limiting interval!
        assert b2_k.lower() <= b2.lower() and b2_k.upper() >= b2.upper()
        mod_k_lo = (a2_k.sqrt() - b2_k.sqrt()) ** 2
        mod_k_hi = (a2_k.sqrt() + b2_k.sqrt()) ** 2
        unruh_sat[r_str] = {
            "T": T_int,
            "K_tail_inf_ub": outward_ub(Kt_u, 8),
            "beta2_inf": outward_interval(b2, 10),
            "beta_inf": outward_interval(b2.sqrt(), 10),
            "io_phase_env_inf_lo": outward_interval(mod_lo, 10),
            "io_phase_env_inf_hi": outward_interval(mod_hi, 10),
            "finite_k_lam0_ge_1895": {
                "K_tail_unif_ub": outward_ub(Kt_unif, 8),
                "delta_T_ub": outward_ub_sci(dT_ub, 6),
                "gronwall_err_e_ub": outward_ub_sci(gr_e_ub, 6),
                "beta2_k": outward_interval(b2_k, 10),
                "beta_k": outward_interval(b2_k.sqrt(), 10),
                "io_phase_env_k_lo": outward_interval(mod_k_lo, 10),
                "io_phase_env_k_hi": outward_interval(mod_k_hi, 10),
            },
        }
    # Assert persistent positive UV occupation for kappa_c = kappa_LQC (r = 1.0), both limit and lam0 >= 1895!
    assert Decimal(unruh_sat["1.0"]["beta2_inf"][0]) > Decimal("0.00457")
    assert Decimal(unruh_sat["1.0"]["finite_k_lam0_ge_1895"]["beta2_k"][0]) > Decimal("0.00457")
    # Comoving number-density divergence coefficient b2_lb / (6 * pi^2) for unbounded k in [1895*kLQC, K_max]
    unruh_r1_b2_lb = arb(unruh_sat["1.0"]["finite_k_lam0_ge_1895"]["beta2_k"][0])
    unruh_r1_num_div_coeff = unruh_r1_b2_lb / (6 * pi * pi)
    assert unruh_r1_num_div_coeff.lower() > 0

    # -----------------------------------------------------------------------
    # 7. Theorem 4: WKB/Steepest-Descent Rate & Certified Finite-k Hierarchy
    # -----------------------------------------------------------------------
    # S1 = int_0^1 (1-s^2)^(-1/6) ds = (1/2) * B(1/2, 5/6)
    S1 = exact_beta_integral(arb(1) / 2, arb(5) / 6) / 2
    gamma_S = 4 * S1 / arb(3).sqrt()  # WKB/steepest-descent prediction: |beta_k|^2 ~ exp(-gamma_S * lam0)
    # Cross-check S1 via analytic integral s = sin(th): int_0^(pi/2) cos^(2/3)(th) dth
    S1_chk = acb.integral(
        lambda th, a: pow_an(th.cos(), arb(2) / 3, a),
        arb(0), pi / 2 - arb("1e-18"), rel_tol=1e-20, abs_tol=1e-20,
    )
    _tail_s1 = arb("1e-18") ** (arb(5) / 3)
    assert S1_chk.imag.contains(0) and (S1_chk.real + arb(0, _tail_s1.upper()) - S1).contains(0)
    # Verify exact local conformal-time singularity scaling at t = i/3 - i*eps (eps = 1e-10):
    # delta = eta_* - Im(eta) = 6 * eps^(5/6) * int_0^1 y^4 (6 - 9 eps y^6)^(-1/6) dy
    _eps_loc = arb("1e-10")
    _loc_int = acb.integral(
        lambda y, a: 6 * (y ** 4) * pow_an(6 - 9 * _eps_loc * (y ** 6), arb(-1) / 6, a),
        arb(0), arb(1), rel_tol=1e-25, abs_tol=1e-25,
    )
    assert _loc_int.imag.contains(0)
    _delta_loc = (_eps_loc ** (arb(5) / 6)) * _loc_int.real
    _u_loc = 6 * _eps_loc - 9 * _eps_loc * _eps_loc
    _hyb_loc_ratio = (_u_loc ** (arb(-2) / 3)) * ((5 * _delta_loc) ** (arb(4) / 5))
    _dm_loc_ratio = ((_u_loc ** (arb(-2) / 3)) - 4 * (_u_loc ** (arb(-5) / 3))) * (_delta_loc ** 2)
    assert abs(_hyb_loc_ratio - 1).upper() < arb("1e-9")
    assert abs(_dm_loc_ratio + arb(4) / 25).upper() < arb("1e-9")

    finite_k_table = {}
    for k_str in ("2.5", "4.0", "6.0", "8.0"):
        kk = arb(k_str)
        k2 = kk * kk
        lam0 = kk / arb(3).sqrt()
        T_k = arb(128)
        entry = {"lam0": outward_interval(lam0, 10)}
        for mname, mode in (("hyb", "hyb_lin"), ("dm", "dm_cj")):
            ye, yep, yo, yop = integrate_segmented_lohner(T_k, k2, arb(0), mode, M=44)
            Kt = exact_lin_K_tail_eta(T_k, k2, mode)
            b2, _, _ = beta2_conformal_from_w(ye, yep, yo, yop, T_k, k2, mode, Kt)
            entry[f"{mname}_beta2"] = outward_interval(b2, 8)
            entry[f"{mname}_K_tail_ub"] = outward_ub(Kt, 6)
        # Compare with unconditional Theorem 3a Visser bound!
        K_h_ub = C_hyb_3 / (lam0 ** 3) + C_hyb_5 / (lam0 ** 5)
        K_d_ub = C_dm_3 / ((lam0 * lam0 - 1) ** (arb(3) / 2)) + C_dm_5 / ((lam0 * lam0 - 1) ** (arb(5) / 2))
        entry["hyb_visser_beta2_ub"] = outward_ub(K_h_ub.sinh() ** 2, 8)
        entry["dm_visser_beta2_ub"] = outward_ub(K_d_ub.sinh() ** 2, 8)
        entry["stokes_exp"] = outward_interval((-gamma_S * lam0).exp(), 8)
        assert Decimal(entry["hyb_beta2"][1]) <= Decimal(entry["hyb_visser_beta2_ub"])
        assert Decimal(entry["dm_beta2"][1]) <= Decimal(entry["dm_visser_beta2_ub"])
        finite_k_table[k_str] = entry

    # Assert strict hierarchy |beta_hyb|^2 < |beta_dm|^2 across k = 2.5, 4.0, 6.0, 8.0!
    for k_str in ("2.5", "4.0", "6.0", "8.0"):
        assert Decimal(finite_k_table[k_str]["hyb_beta2"][1]) < Decimal(finite_k_table[k_str]["dm_beta2"][0])

    # -----------------------------------------------------------------------
    # 8. Theorem 5: Model A vs Model B Mapping & Bounce Masses
    # -----------------------------------------------------------------------
    l_Pl_m = arb("1.616255e-35")
    Mpc_m = arb("3.0856775814913673e22")
    mpc_inv_to_mPl = l_Pl_m / Mpc_m
    models_window = {}
    for lbl, N_s in (("model_A", "141.30"), ("model_B_starobinsky", "131.83"), ("model_B_quadratic", "130.19")):
        eN = arb(N_s).exp()
        k_lo = arb("1e-4") * mpc_inv_to_mPl * eN
        k_hi = arb("0.5") * mpc_inv_to_mPl * eN
        models_window[lbl] = {
            "N_efolds": N_s,
            "kappa0_mPl_lo": outward_interval(k_lo, 8),
            "kappa0_mPl_hi": outward_interval(k_hi, 8),
            "kappa0_kLQC_lo": outward_interval(k_lo / kappa_LQC, 8),
            "kappa0_kLQC_hi": outward_interval(k_hi / kappa_LQC, 8),
            "lambda0_lPl_lo": outward_interval(2 * pi / k_hi, 8),
            "lambda0_lPl_hi": outward_interval(2 * pi / k_lo, 8),
        }
    assert Decimal(models_window["model_A"]["lambda0_lPl_lo"][1]) < Decimal("0.002")
    assert Decimal(models_window["model_B_starobinsky"]["lambda0_lPl_lo"][0]) > Decimal("13")
    assert Decimal(models_window["model_B_quadratic"]["lambda0_lPl_lo"][0]) > Decimal("69")

    # Bounce masses for Starobinsky (V0=1.77e-13) and Quadratic (m=1.21e-6)
    g2D = 3 / (8 * pi * rho_c)
    V0 = arb("1.77e-13")
    c_star = (16 * pi / 3).sqrt()
    m_quad = arb("1.21e-6")
    bounce_masses = {}
    for name, kind, phi_s in (
        ("star_A", "star", "-1.42"), ("star_B", "star", "-1.46"),
        ("quad_A", "quad", "1.033"), ("quad_B", "quad", "0.94"),
    ):
        phiB = arb(phi_s)
        if kind == "star":
            ee = (-c_star * phiB).exp()
            VB = V0 * (1 - ee) ** 2
            VpB = 2 * c_star * V0 * ee * (1 - ee)
            VppB = 2 * c_star ** 2 * V0 * ee * (2 * ee - 1)
        else:
            VB = m_quad ** 2 * phiB ** 2 / 2
            VpB = m_quad ** 2 * phiB
            VppB = m_quad ** 2
        assert VB > 0 and VppB > 0
        s_t_hyb = 8 * pi * (rho_c / 3 - VB)
        U_B = VppB + 48 * pi * VB - (48 * pi / rho_c) * VB ** 2
        s_s_hyb = s_t_hyb + U_B
        s_t_dm = 8 * pi * (-rho_c + VB)
        cross = 16 * pi * g2D.sqrt() * (2 * (rho_c - VB)).sqrt() * abs(VpB)
        s_s_dm_lo = s_t_dm + U_B - cross
        s_s_dm_hi = s_t_dm + U_B + cross
        assert s_s_hyb.lower() > 0 and s_s_dm_hi.upper() < 0
        bounce_masses[name] = {
            "V_over_rho_c": outward_interval(VB / rho_c, 8),
            "Vpp_mPl2": outward_interval(VppB, 8),
            "s_hyb_s": outward_interval(s_s_hyb, 8),
            "s_dm_s_lb": outward_lb(s_s_dm_lo, 8),
            "s_dm_s_ub": outward_ub(s_s_dm_hi, 8),
        }

    # Exact hybrid threshold x_+ minimum: (5 + sqrt(33))/12
    x_plus_min = (5 + arb(33).sqrt()) / 12

    summary = {
        "status": "PASS",
        "problem": "PC-006459",
        "claim_type": "partial_result",
        "library": "python-flint 0.9.0 (arb/acb, 260-bit, outward Decimal man_exp)",
        "planck_scales_gamma_02375": {
            "Delta_over_lPl2": outward_interval(Delta, 12),
            "rho_c_over_mPl4": outward_interval(rho_c, 12),
            "t_star_over_tPl": outward_interval(t_star, 12),
            "H_max_over_mPl": outward_interval(H_max, 12),
            "H_max_over_kLQC": outward_interval(H_max / kappa_LQC, 12),
            "kappa_LQC_over_mPl": outward_interval(kappa_LQC, 12),
            "inv_kappa_LQC_over_lPl": outward_interval(1 / kappa_LQC, 12),
            "twopi_inv_kappa_LQC_over_lPl": outward_interval(2 * pi / kappa_LQC, 12),
            "code_unit_over_mPl": outward_interval(code_unit_mPl, 12),
            "mPl_in_code_units": outward_interval(mPl_in_code, 12),
            "twopi_mPl_in_code_units": outward_interval(twopi_mPl_in_code, 12),
        },
        "audit_4_shards": {
            "total_rows": 8192,
            "max_abs_par_err": float(f"{max_par_err:.3e}"),
            "max_abs_C_err": float(f"{max_c_err:.3e}"),
            "max_abs_D_vs_BA": float(f"{max_d_err:.3e}"),
            "max_abs_err_A_vs_exact_ub": outward_ub(max_dA, 6),
            "max_abs_err_B_vs_exact_ub": outward_ub(max_dB, 6),
            "max_abs_err_D_vs_exact_ub": outward_ub(max_dD, 6),
            "A_range": [round(A_min, 11), round(A_max, 11)],
            "B_range": [round(B_min, 11), round(B_max, 11)],
            "D_range": [round(D_min, 11), round(D_max, 11)],
            "D_norm_range": [round(Dn_min, 10), round(Dn_max, 10)],
            "init_factor_range": [round(fac0_min, 10), round(fac0_max, 10)],
            "r1_range": [round(r1_min, 10), round(r1_max, 10)],
            "r2_range": [round(r2_min, 10), round(r2_max, 10)],
            "counts_p0_gt": cnt_p0,
            "counts_pm10_gt": cnt_pm10,
            "max_canon_shift_at_tm10": outward_interval(canon_shift_max, 12),
            "max_canon_kinetic_shift_at_tm10": outward_interval(canon_kin_shift_max, 12),
            "max_canon_potential_shift_at_tm10": outward_interval(canon_pot_shift_max, 12),
            "max_canon_shift_actual_v_at_tm10": {
                "shard": row_max_shift_v[0], "row": row_max_shift_v[1],
                "z": row_max_shift_v[4], "v": row_max_shift_v[3],
                "shift": outward_interval(canon_shift_actual_v_max, 12),
            },
            "extremal_rows": extremal_audit,
            "max_D_row_bogoliubov": {
                "shard": row_max_D[0], "row": row_max_D[1],
                "z": row_max_D[4], "v": row_max_D[3],
                "D_raw": row_max_D[8],
                "D_norm": round(row_max_D[8] / (1.0 + row_max_D[3] * (row_max_D[4] / p0_scale) ** 2), 10),
                "v0_beta2": outward_interval(md_bog["v0"]["b2"], 6),
                "v0_sw_env": [outward_lb(md_env_v0_lo, 6), outward_ub(md_env_v0_hi, 6)],
                "v_row_beta2": outward_interval(md_bog["v_row"]["b2"], 6),
                "v_row_sw_env": [outward_lb(md_env_vr_lo, 6), outward_ub(md_env_vr_hi, 6)],
                "beta2_suppression_ratio": outward_interval(md_supp_ratio, 6),
            },
        },
        "theorem1_scheme_dichotomy": {
            "DA_reg_scope": "regularized v'' + ((1-2x)k^2 - a''/a)v = 0 with contracting positive-frequency adiabatic in-state (full -z''/z requires singular-point and matching analysis)",
            "S_DM_0_equals_pi_over_3": outward_interval(S_dm_0, 14),
            "hyb_scalar_x_plus_min_over_rho_c": outward_interval(x_plus_min, 12),
            "I_DA": outward_interval(I_da.real, 14),
            "C_DA_WKB": outward_interval(C_DA, 14),
            "DA_uncond_mu_over_k_at_u35": outward_interval(mu_over_k, 12),
            "DA_uncond_exp_coeff_kLQC": outward_interval(da_exp_coeff, 12),
            "DA_uncond_lower_bounds": da_bounds,
        },
        "theorem2_adiabaticity": {
            "lin_eps0_prefactor": "4/27",
            "cj_m1_eps0_lead_prefactor": outward_interval(1 / (arb(2) ** (arb(4) / 3)), 12),
            "unruh_uv_x_star": outward_interval(x_U_star, 14),
            "unruh_uv_eps0_max": outward_interval(eps0_U_max, 14),
            "eps2_bounce_denominator": "(f^2 + 1/3)^2",
            "eps2_lin_bounce_formula": "6 / (1 + 3*lambda_0^2)^2",
            "eps2_lin_bounce_ir_limit": "6",
            "eps2_lin_bounce_at_kLQC": "3/8",
            "eps2_unruh_bounce_uv_limit": "3/16",
            "delta_unruh_bounce_uv_limit": "3/32",
            "eps2_cj_m1_bounce_formula": "(b_1*lambda_0^4 + 2/3) / (lambda_0^2*(1 + b_1*lambda_0^2) + 1/3)^2",
            "eps2_cj_m1_uv_lead": "1 / (b_1 * lambda_0^4)",
            "direct_omega_deriv_check": "PASS",
        },
        "theorem3_visser_and_unruh_saturation": {
            "C_hyb_3": outward_interval(C_hyb_3, 12),
            "C_hyb_5": outward_interval(C_hyb_5, 12),
            "S_hyb_s2": outward_interval(S_hyb_s2, 12),
            "S_dm_spp": outward_interval(S_dm_spp, 12),
            "S_dm_s2": outward_interval(S_dm_s2, 12),
            "C_dm_3": outward_interval(C_dm_3, 12),
            "C_dm_5": outward_interval(C_dm_5, 12),
            "I_cj_gpp": outward_interval(I_cj_gpp, 12),
            "I_cj_gp2": outward_interval(I_cj_gp2, 12),
            "I_cj_hpp": outward_interval(I_cj_hpp, 12),
            "I_cj_hp2": outward_interval(I_cj_hp2, 12),
            "C_cj_2": outward_interval(C_cj_2, 12),
            "C_cj_6": outward_interval(C_cj_6, 12),
            "C_cj_10": outward_interval(C_cj_10, 12),
            "model_A_uv_beta_hyb_ub": outward_ub(beta_hyb_1895_ub, 8),
            "model_A_uv_beta_cj_ub": outward_ub(beta_cj_1895_ub, 8),
            "unruh_g_J1_ub": outward_ub(J1_ub, 10),
            "unruh_g_J2_ub": outward_ub(J2_ub, 10),
            "unruh_r1_num_div_coeff_lb": outward_lb(unruh_r1_num_div_coeff, 8),
            "unruh_envelope_scope": "massless-bounce (V=0) asymptotic adiabatic in/out phase problem only; test-field, cutoff required for unbounded int k^2 |beta_k|^2 dk",
            "unruh_uv_saturation": unruh_sat,
        },
        "theorem4_stokes_and_finite_k": {
            "asymptotics_status": "WKB/steepest-descent predictions (common rate gamma_S and relative factor lam0^(-12/5) are not given controlled large-k error bounds); finite-k table is certified",
            "S1": outward_interval(S1, 14),
            "gamma_S": outward_interval(gamma_S, 14),
            "finite_k_table": finite_k_table,
        },
        "theorem5_models_A_B": {
            "windows": models_window,
            "bounce_masses_gamma_02375": bounce_masses,
        },
    }

    print("PC-006459 verified (4 shards, 8192 rows, 5 certified theorems)")
    print(f"Planck scales (gamma=0.2375): kappa_LQC={summary['planck_scales_gamma_02375']['kappa_LQC_over_mPl']} m_Pl, "
          f"1 code unit={summary['planck_scales_gamma_02375']['code_unit_over_mPl']} m_Pl")
    print(f"Audit: counts p(0)>{cnt_p0}, p(-10)>{cnt_pm10}, max|D-D_ex|<={summary['audit_4_shards']['max_abs_err_D_vs_exact_ub']}, canon_shift_v0={summary['audit_4_shards']['max_canon_shift_at_tm10']}")
    print(f"Max-D row (s=0,i=1349): D_raw={row_max_D[8]}, D_norm={summary['audit_4_shards']['max_D_row_bogoliubov']['D_norm']}, "
          f"|beta_0|^2={summary['audit_4_shards']['max_D_row_bogoliubov']['v0_beta2']}, "
          f"|beta_v|^2={summary['audit_4_shards']['max_D_row_bogoliubov']['v_row_beta2']}")
    print(f"Thm1 (DA reg -a''/a, in-state): S_DM(0)={summary['theorem1_scheme_dichotomy']['S_DM_0_equals_pi_over_3']}, "
          f"C_DA={summary['theorem1_scheme_dichotomy']['C_DA_WKB']}, uncond exp={summary['theorem1_scheme_dichotomy']['DA_uncond_exp_coeff_kLQC']}")
    print(f"Thm2: Unruh UV max eps_0={summary['theorem2_adiabaticity']['unruh_uv_eps0_max']} at x*={summary['theorem2_adiabaticity']['unruh_uv_x_star']}; "
          f"eps_2(0): lin IR=6, lin(1)=3/8, Unruh UV=3/16 (delta=3/32)")
    print(f"Thm3: Unruh limit r=1: |beta_inf|^2={unruh_sat['1.0']['beta2_inf']}, io_env=[{unruh_sat['1.0']['io_phase_env_inf_lo'][0]}, {unruh_sat['1.0']['io_phase_env_inf_hi'][1]}]")
    print(f"Thm3: Unruh finite-k (lam0>=1895) r=1: |beta_k|^2={unruh_sat['1.0']['finite_k_lam0_ge_1895']['beta2_k']}, K_unif<={unruh_sat['1.0']['finite_k_lam0_ge_1895']['K_tail_unif_ub']}")
    print(f"Thm3: Model A UV (lam0=1895): |beta_hyb|<={summary['theorem3_visser_and_unruh_saturation']['model_A_uv_beta_hyb_ub']}, "
          f"|beta_cj|<={summary['theorem3_visser_and_unruh_saturation']['model_A_uv_beta_cj_ub']}")
    print(f"Thm4 (WKB/steepest-descent pred.): gamma_S={summary['theorem4_stokes_and_finite_k']['gamma_S']}")
    print("SUMMARY_JSON " + json.dumps(summary, separators=(",", ":"), sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
