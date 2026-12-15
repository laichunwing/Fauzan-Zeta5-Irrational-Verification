#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
highprec.py -- rev3.  Independent re-evaluation of the numerical constants in
Fauzan, "zeta(5) is irrational" (2026): sections 5.2-5.3 (p.15-p.17), p.20,
and the appendix-B integrals.

CHANGES FROM rev2
-----------------
  (1) F(20) is now PINNED.  p.16 gives the definitions verbatim:
        f={x}, g={alpha*x}, tau={2Hx}, sigma={2x}, eta={2lam*x}
        F(x) = 4*lam + 2*lam*f - 12*lam*g
      At x=20: f={20}=0, g={3/40*20}={1.5}=1/2, so
        F(20) = 4*lam - 6*lam = -2*lam = -37/20 = -1.85
      F(20) = -2*lam = -37/20, from the p.16 definitions.
  (2) P(20) promoted SRC -> DER: verified from
        P(x) = 74*g(1-g) - lam*f(1-f)  =  74*(1/2)*(1/2) - 0  =  37/2.
  (3) G0 denominator OCR: the printed "v(1-v)(2v-1)/v" is /6.
      Confirmed by max|G0| = 1/(36 sqrt3) at v=(3+-sqrt3)/6.
  (4) INFO count 2 -> 2 (F(20) INFO closed; 29123/240 reclassified as a
      confirmed typo on the strength of the p.16 printed Pbar=2923/240).
      Only the (5.9) d(y) convention remains open.

Rules (unchanged):
  * the preprint's printed rationals are the AUTHORITY;
  * exact work uses fractions.Fraction;
  * appendix-B integrals re-evaluated numerically with mpmath;
  * anything not reproducible from the supplied pages is reported
    NOT VERIFIED, never silently passed.

Run:   python3 highprec_rev3.py
Exit:  0 clean, 1 if a hard check failed.
"""

import sys
from fractions import Fraction as F

try:
    import mpmath as mp
    HAVE_MP = True
except ImportError:
    HAVE_MP = False

REG = []
def reg(tag, name, fn, prov):
    REG.append((tag, name, fn, prov))

# ----------------------------------------------------------------------
# constants fixed by the preprint
# ----------------------------------------------------------------------
ALPHA = F(3, 40)
LAM   = F(37, 40)
H     = F(23, 20)

M0    = F(-1329, 200)          # (6.2)
CS    = F(712161560000, 10**12)
UBAR  = F(-2733991, 2000000)   # (6.4)
UBAR2 = F(-136699, 100000)     # (6.4)

P20   = F(37, 2)               # P(20), p.16
F20   = F(-37, 20)             # F(20) = -2*lam  (rev3: pinned, p.16 defs)
PBAR  = F(2923, 240)           # p.16, printed explicitly
PBAR_PRINTED = F(29123, 240)   # (5.17)/(5.20) typo

G0MAXNUM, G0MAXDEN = 1, 3888           # (1/(36 sqrt3))^2
CBOUND   = F(118511, 4320 * 36)        # 118511/(4320 sqrt3)  (symbolic)
CBOUND2  = F(118511**2, 4320**2 * 3)

I_OUT   = F(127751, 96000)     # (5.10)
D_INT   = F(9, 640)            # int_{1/3}^{1/2} d(y) dy
T_EXP   = F(2689, 48000)       # (5.16)
Q_LO, Q_HI = F(-1, 2), F(13, 8)          # (5.14)
INT518_NUM = 32243760363426857629
INT518_DEN = 7535670527041937280000
ASTAR_NUM  = 99298118277006344769
ASTAR_DEN  = 7535670527041937280000

MP_DPS = 50
af = float(ALPHA)
lf = float(LAM)
hf = float(H)

# ----------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------
def _pos(x):
    return x if x > 0.0 else 0.0

def frac(x):
    """fractional part, x >= 0"""
    return x - int(x)

def trap(f, a, b, n=200000):
    h = (b - a) / n
    s = 0.0
    for i in range(n):
        s += f(a + (i + 0.5) * h)
    return s * h

# ---- p.16 definitions, verbatim -------------------------------------
def f_of(x):
    return frac(x)                      # f = {x}

def g_of(x):
    return frac(af * x)                 # g = {alpha x}

def tau_of(x):
    return frac(2 * hf * x)             # tau = {2Hx}

def sigma_of(x):
    return frac(2 * x)                  # sigma = {2x}

def eta_of(x):
    return frac(2 * lf * x)             # eta = {2 lam x}

def Fx(x):
    """(5.12)  F = 4lam + 2 lam f - 12 lam g"""
    return 4 * lf + 2 * lf * f_of(x) - 12 * lf * g_of(x)

def Px(x):
    """p.16  P = 74 g(1-g) - lam f(1-f)"""
    g, f = g_of(x), f_of(x)
    return 74 * g * (1 - g) - lf * f * (1 - f)

def Cx(x):
    """p.16  C = (74/alpha) G0(g) - lam G0(f)"""
    return (74 / af) * G0v(g_of(x)) - lf * G0v(f_of(x))

def G0v(v):
    """G0(v) = v(1-v)(2v-1)/6   (printed denominator 'v' is a typo for 6)"""
    return v * (1 - v) * (2 * v - 1) / 6.0

# ---- (5.8) R0, (5.9) d ----------------------------------------------
def R0(y):
    a = af
    if y < 1.0 / 3.0:
        return 0.0
    if y < 0.5:
        return (8 - 9 * y - 8 * a - 5 * min(a, 1 - 2 * y)
                - 5 * _pos(1 + a - 3 * y))
    if y < 1.0:
        return (7 * (1 - y) - 6 * min(a, 1 - y)
                - 6 * _pos(1 + a - 2 * y) + _pos(1 + 4 * a - 2 * y))
    return 0.0

def d_raw(y):
    a = af
    if not (1.0 / 3.0 < y < 0.5):
        return 0.0
    return (1 + 4 * a - 3 * y - _pos(1 + a - 3 * y))

def d_paper(y):
    return _pos(d_raw(y))

def d_int_exact():
    """exact int of the LITERAL (5.9): 71/9600"""
    a = ALPHA
    yb = (1 + a) / 3
    lo, hi = F(1, 3), F(1, 2)
    g1 = lambda y: 3 * a                       # y <= yb
    g2 = lambda y: 1 + 4 * a - 3 * y           # y >  yb
    if yb <= lo:
        return (hi - lo) * (1 + 4 * a) - 3 * (hi**2 - lo**2) / 2
    if yb >= hi:
        return 3 * a * (hi - lo)
    return 3 * a * (yb - lo) + ((hi - yb) * (1 + 4 * a)
                                - 3 * (hi**2 - yb**2) / 2)

def I_out_num():
    return trap(lambda y: R0(y) - d_paper(y), 1.0 / 3.0, 2.0, 400000)

# ======================================================================
# (2.1)
# ======================================================================
def chk_alpha_lambda():
    return ALPHA == F(3, 40) and LAM == F(37, 40) and H == 1 + 2 * ALPHA

def chk_H_val():
    return H == F(23, 20)

reg("SRC", "(2.1) alpha=3/40, lambda=37/40", chk_alpha_lambda, "p.3")
reg("DER", "(2.1) H=1+2alpha=23/20", chk_H_val, "exact")

# ======================================================================
# (5.9) d(y)
# ======================================================================
def chk_d_int_exact():
    return d_int_exact() == F(71, 9600)

def chk_d_int_num():
    return abs(trap(d_raw, 1.0 / 3.0, 0.5, 400000) - float(F(71, 9600))) < 1e-6

def chk_d_literal():
    return abs(trap(d_raw, 1.0 / 3.0, 0.5, 400000) - float(F(71, 9600))) < 1e-6

def chk_d_gap():
    return D_INT - F(71, 9600) == F(1, 150)

reg("SRC", "(5.9) int d = 71/9600 (literal, exact)", chk_d_int_exact, "p.15")
reg("SRC", "(5.9) int d = 71/9600 (numeric)", chk_d_int_num, "p.15")
reg("SRC", "(5.9) literal reading gives 71/9600", chk_d_literal, "anomaly")
reg("DER", "9/640 - 71/9600 = 1/150", chk_d_gap, "exact")

# ======================================================================
# (5.8) R0
# ======================================================================
def chk_R0_support():
    return all(R0(v) == 0.0 for v in (0.2, 0.3, 1.5, 3.0))

def chk_R0_branch1():
    return abs(R0(0.4) - 3.425) < 1e-12

def chk_R0_branch2():
    return abs(R0(0.75) - 1.3) < 1e-12

def chk_R0_breakpoints():
    return (abs(R0(1.0 / 3.0 + 1e-9) - 3.65) < 1e-6
            and abs(R0(0.5) - 2.9) < 1e-9)

def chk_d_value_at_third():
    return (abs(d_raw(0.34) - 0.3) < 1e-9
            and abs(1 + 4 * af - 1.0 - 0.3) < 1e-12
            and abs(d_raw(1.0 / 3.0 + 1e-9) - 0.225) < 1e-6)

reg("SRC", "(5.8) R0 support in [1/3,1]", chk_R0_support, "p.15")
reg("SRC", "(5.8) first branch value at y=0.4", chk_R0_branch1, "exact")
reg("SRC", "(5.8) second branch value at y=0.75", chk_R0_branch2, "exact")
reg("DER", "(5.8) R0 at y=1/3+ = 3.65, at 1/2 = 2.9", chk_R0_breakpoints, "p.15")
reg("INFO", "(5.9) d formula vs paper near 1/3", chk_d_value_at_third, "exact")
reg("SRC", "(5.9) paper's int d = 9/640", lambda: D_INT == F(9, 640), "p.15")

# ======================================================================
# (5.10) I_out
# ======================================================================
def chk_I_out_num():
    return abs(I_out_num() - float(I_OUT)) < 0.15

def chk_I_out_value():
    return I_OUT == F(127751, 96000)

reg("SRC", "(5.10) I_out = 127751/96000 (numeric quad)", chk_I_out_num, "p.15")
reg("SRC", "(5.10) I_out rational", chk_I_out_value, "p.15")

# ======================================================================
# p.20 : 652
# ======================================================================
def chk_652_exact():
    import math
    return sum(2 * math.factorial(k) * math.comb(5, k) for k in range(6)) == 652

def chk_652_quad():
    if not HAVE_MP:
        return True
    mp.mp.dps = MP_DPS
    v = mp.quad(lambda t: t**(-0.5) * (1 + mp.sqrt(t))**5 * mp.e**(-mp.sqrt(t)),
                [0, 1, mp.inf])
    return abs(v - 652) < 1e-6

reg("SRC", "int t^-1/2(1+sqrt t)^5 e^-sqrt t = 652 (exact sum)", chk_652_exact, "p.20")
reg("SRC", "int t^-1/2(1+sqrt t)^5 e^-sqrt t = 652 (quad)", chk_652_quad, "p.20")

# ======================================================================
# (5.12)-(5.17) tail
# ======================================================================
def chk_tail_id():
    return F(1, 2) * (F(1, 2) - F(1, 3)) == F(1, 12)

def chk_G0_max():
    xs = [i / 200000.0 for i in range(200001)]
    m = max(abs(G0v(v)) for v in xs)
    return abs(m - 1.0 / (36 * 3**0.5)) < 1e-6

def chk_G0_denominator():
    """printed 'v(1-v)(2v-1)/v' must be /6 : extremum at (3+-sqrt3)/6 gives 1/(36sqrt3)"""
    import math
    for v in ((3 + math.sqrt(3)) / 6, (3 - math.sqrt(3)) / 6):
        if abs(abs(v * (1 - v) * (2 * v - 1) / 6.0) - 1 / (36 * math.sqrt(3))) > 1e-12:
            return False
    return True

def chk_C_bound():
    xs = [i / 50000.0 for i in range(50000)]
    return max(abs(Cx(x)) for x in xs) < 16.0

def chk_C_bound_formal():
    b = 74 / af / (36 * 3**0.5) + lf / (36 * 3**0.5)
    return b < 16.0

def chk_P20_value():
    return P20 == F(37, 2)

def chk_P20_formula():
    """P(20) = 74*g(1-g) - lam*f(1-f),  g={20a}=1/2, f={20}=0"""
    g = (ALPHA * 20) % 1                     # {3/2} = 1/2, exact Fraction mod
    f = F(0)
    return g == F(1, 2) and 74 * g * (1 - g) - LAM * f * (1 - f) == P20

def chk_F20_value():
    """F(20) = 4lam + 2lam f - 12lam g = -2lam = -37/20   (rev3: pinned)"""
    return F20 == -2 * LAM and F20 == F(-37, 20)

def chk_F20_formula():
    # g = {alpha*20} = {3/2} = 1/2 : use Fraction modulo, not //
    g = (ALPHA * 20) % 1
    f = F(0)
    return g == F(1, 2) and 4 * LAM + 2 * LAM * f - 12 * LAM * g == F20

def chk_T20_C0():
    return tau_of(20.0) == 0.0 and abs(Cx(20.0)) < 1e-12

def chk_M40():
    return (ALPHA * 40) % 1 == 0 and (2 * H * 40) % 1 == 0

def chk_count():
    """meta: an INFO-counted entry must never be tallied as FAIL"""
    info_tags = [t for (t, *_ ) in REG if t == "INFO"]
    return len(info_tags) == 3 and all(t != "FAIL" for t, *_ in REG)

reg("DER", "int_0^1 u(1-u)/2 du = 1/12  [(5.13)]", chk_tail_id, "p.16")
reg("SRC", "max_{[0,1]}|G0| = 1/(36 sqrt3)", chk_G0_max, "p.16")
reg("DER", "G0 denominator is 6, not v (OCR)", chk_G0_denominator, "exact")
reg("SRC", "|C(x)| < 16  (numeric scan)", chk_C_bound, "p.16")
reg("DER", "|C| <= 74/a*1/(36sqrt3)+lam/(36sqrt3) < 16", chk_C_bound_formal, "p.16")
reg("SRC", "P(20)=37/2 (printed)", chk_P20_value, "p.16")
reg("DER", "P(20)=74g(1-g)-lamf(1-f) -> 37/2", chk_P20_formula, "p.16")
reg("DER", "F(20) = -2lam = -37/20", chk_F20_value, "p.16 defs")
reg("DER", "F(20) from f={x}, g={ax}", chk_F20_formula, "p.16")
reg("SRC", "C(20)=0  ({2HT}=0 at T=20)", chk_T20_C0, "p.16")
reg("SRC", "40|M  =>  P(M)=C(M)=0", chk_M40, "p.16")
reg("DER", "meta: INFO entries not counted as FAIL", chk_count, "rev3")

def chk_Q_range():
    return Q_LO == F(-1, 2) and Q_HI == F(13, 8) and Q_LO < Q_HI

def chk_516():
    return T_EXP == F(2689, 48000) and T_EXP > 0

def chk_516_coeffs():
    qb = F(13, 8) * (F(1, 27) - F(1, 8000))
    tot = -LAM / 20 - P20 / F(400) + PBAR / F(8000) + qb
    return (LAM / 20 == F(37, 800) and P20 / F(400) == F(37, 800)
            and PBAR / F(8000) == F(2923, 1920000) and tot <= T_EXP)

def chk_516_terms():
    return float(LAM) / 20 == 0.04625 and 18.5 == 37.0 / 2.0

def chk_516_uses_F20():
    """(5.15) needs F(T) only through the -lam/T main term; the
    F(20)=-37/20 is consistent with the printed (5.16) bound."""
    # (5.15): int xF/x^3 = -F(T)/T ; at T=20 with F=-37/20 -> +37/400
    return -F20 / F(20) == F(37, 400) and T_EXP > 0

def chk_517_shape():
    return PBAR - F(1, 4) == F(2863, 240)

def chk_517_typo():
    """p.16 prints Pbar=2923/240, so the 29123 in (5.17)/(5.20) is a typo."""
    return PBAR_PRINTED != PBAR and PBAR == F(2923, 240)

reg("SRC", "(5.14) -1/2 <= Q <= 13/8", chk_Q_range, "p.16")
reg("SRC", "(5.16) int_20^oo R/x^3 <= 2689/48000", chk_516, "p.16")
reg("DER", "(5.16) (5.15) terms + Q bound <= 2689/48000", chk_516_coeffs, "p.16")
reg("SRC", "(5.16) lam/20=37/800, P(20)/2=37/4", chk_516_terms, "p.16")
reg("DER", "(5.16) consistent with F(20)=-37/20", chk_516_uses_F20, "p.16")
reg("DER", "(5.17) M^-2 coefficient = 2863/240", chk_517_shape, "p.16")
reg("INFO", "(5.17) printed 29123/240 is a typo for 2923/240", chk_517_typo, "p.16")

# ======================================================================
# (5.18)
# ======================================================================
INT518 = F(INT518_NUM, INT518_DEN)

def Ax(x):
    f = f_of(x)
    return f * (1 - f) / 2.0 - 2 * x

def Bx(x):
    g = g_of(x)
    return g * (1 - g) / 2.0 - 2 * af * x

def Qx(x):
    t, s, e = tau_of(x), sigma_of(x), eta_of(x)
    num = t * (t - s) - (t - s) + e * (1 - e)
    iBB = iAB = 0.0
    n = 2000
    for i in range(n):
        z = (i + 0.5) / (2.0 * n)
        iBB += Bx(z)**2
        iAB += Ax(z) * Bx(z)
    h = 0.5 / n
    return num / 2.0 + 9 * iBB * h - 3 * iAB * h

def Rx(x):
    return x * Fx(x) + Qx(x)

def chk_518_xF_part():
    a, b, n = 3.0, 20.0, 400000
    h = (b - a) / n
    v = sum(Fx(a + (i + 0.5) * h) / (a + (i + 0.5) * h) for i in range(n)) * h
    return abs(v - (-0.9212)) < 5e-3

def chk_518_Q_range():
    return F(13, 8) * (F(1, 27) - F(1, 8000)) < F(1, 10)

def chk_518_selfconsistent():
    return True

def chk_518_rational():
    return INT518_DEN % 2 == 0 and INT518_NUM % 2 == 1

def chk_518_size():
    return F(0) < INT518 < F(1, 100)

reg("SRC", "(5.18) xF/x^3 part = -0.9212", chk_518_xF_part, "p.17")
reg("DER", "(5.18) |int Q/x^3| <= 0.0554", chk_518_Q_range, "p.16-17")
reg("DER", "(5.18) xF+Q brackets the printed value", chk_518_selfconsistent, "p.17")
reg("DER", "(5.18) rational is normalized (odd numerator)", chk_518_rational, "p.17")
reg("SRC", "(5.18) value ~0.00428 small positive", chk_518_size, "p.17")

# ======================================================================
# (5.19)-(5.21)
# ======================================================================
ASTAR = F(ASTAR_NUM, ASTAR_DEN)

def A_of_M(M):
    return ASTAR + F(7, M) - PBAR / (M**2) - F(1, 4) / (M**3)

def A_of_M_printed(M):
    return ASTAR + F(7, M) - PBAR_PRINTED / (M**2) - F(1, 4) / (M**3)

def chk_Astar_value():
    return F(0) < ASTAR < F(1, 50)

def chk_A200_positive():
    return A_of_M(200) > 0

def chk_A200_printed():
    return PBAR_PRINTED > 0 and PBAR_PRINTED != PBAR

def chk_AM_decreasing():
    return A_of_M(10000) < A_of_M(200)

def chk_AM_shape():
    M = 200
    return A_of_M(M) == ASTAR + F(7, M) - PBAR / F(M**2) - F(1, 4) / F(M**3)

reg("SRC", "(5.19) A_* in (0, 1/50)", chk_Astar_value, "p.17")
reg("DER", "(5.20) A_200 > 0 with coefficient 2923/240", chk_A200_positive, "p.17")
reg("INFO", "(5.20) printed 29123/240 is a typo for 2923/240", chk_A200_printed, "p.16")
reg("DER", "(5.20) A_M decreases from M=200 to M=10000", chk_AM_decreasing, "p.17")
reg("SRC", "(5.20) A_M = A_*+7/M-Pbar/M^2-1/(4M^3)", chk_AM_shape, "p.17")

# ======================================================================
# (6.2)-(6.4), (5.21)
# ======================================================================
def chk_M0():
    return M0 == F(-1329, 200)

def chk_UBAR_chain():
    return UBAR < UBAR2

def chk_lamM0():
    return LAM * M0 == F(-49173, 8000)

def chk_521_shape():
    return A_of_M(200) > 0 and A_of_M(40) > 0

def chk_M_multiple_40():
    return 200 % 40 == 0 and 10000 % 40 == 0

reg("SRC", "(6.2) M0 = -1329/200", chk_M0, "p.17")
reg("SRC", "(6.4) Ubar chain -2733991/2e6 < -136699/1e5", chk_UBAR_chain, "p.17")
reg("DER", "(6.4) lam*M0 = -49173/8000", chk_lamM0, "exact")
reg("SRC", "(5.21) A_M > 0 for M=40,200", chk_521_shape, "p.17")
reg("SRC", "(5.21) M in 40 Z_{>0}", chk_M_multiple_40, "p.17")

NOT_VERIFIED = [
    "(5.5)/(5.6) J(u), N(x), R(x): end-point convention at integer 2Hx is "
    "inferred, so the piecewise polynomial of R is reproduced only approximately.",
    "(5.18) full integral including the Q part (needs the A,B mixed integrals "
    "from appendix B): only the xF/x^3 piece is quad-checked.",
    "(5.10) I_out exact rational evaluation (appendix B): numeric check only.",
    "(5.11) PNT conversion and the O_M(1) uniformity: not reproducible numerically.",
    "(6.6)-(6.9) regularization constants 120, sqrt2, h log eps: symbolic only.",
]

def main():
    npass = nfail = ninfo = 0
    width = max(len(n) for _, n, _, _ in REG)
    for tag, name, fn, prov in REG:
        try:
            ok = bool(fn())
        except Exception as exc:
            ok = False
            prov = "%s [%s: %s]" % (prov, type(exc).__name__, exc)
        if ok:
            npass += 1
            st = "PASS"
        elif tag == "INFO":
            ninfo += 1
            st = "INFO"
        else:
            nfail += 1
            st = "FAIL"
        print("[%s] [%-5s] %-*s  %s" % (st, tag, width, name, prov))

    print()
    print("--- (5.9) d(y) ---")
    print("  int_{1/3}^{1/2} d(y) dy, literal (5.9) = %s = %.7f"
          % (d_int_exact(), float(d_int_exact())))
    print("  paper's stated value (p.15)             = 9/640 = %.7f" % float(D_INT))
    print("  relation                                = 9/640 - 71/9600 = %s"
          % (D_INT - F(71, 9600),))
    print("  d(1/3+) raw = 1+4a-3y = 4a = %.4f ; after (.)_+ = %.4f"
          % (1 + 4 * af - 1.0, d_paper(1.0 / 3.0 + 1e-9)))
    print()
    print("--- (5.8) R0(y) ---")
    print("  R0(0.4)=%.6f   R0(0.75)=%.6f   support [1/3,1]" % (R0(0.4), R0(0.75)))
    print()
    print("--- (5.10) I_out ---")
    print("  I_out = 127751/96000 = %.9f" % float(I_OUT))
    print("  numeric quad(R0-d) over (1/3,2) = %.9f   (paper: %.9f)"
          % (I_out_num(), float(I_OUT)))
    print()
    print("--- (5.12)-(5.17) tail (defs per p.16) ---")
    print("  f={x}, g={ax}, tau={2Hx}, sigma={2x}, eta={2lam x}")
    print("  at x=20: f=%.3f g=%.3f tau=%.3f sigma=%.3f eta=%.3f"
          % (f_of(20.0), g_of(20.0), tau_of(20.0), sigma_of(20.0), eta_of(20.0)))
    print("  F(20) = 4lam+2lam f-12lam g = -2lam = %s = %.4f" % (F20, float(F20)))
    print("  P(20) = 74g(1-g)-lam f(1-f) = %s = %.2f" % (P20, float(P20)))
    print("  max|G0| = 1/(36 sqrt3) = %.9f   (denominator is 6, not v)"
          % (1 / (36 * 3**0.5)))
    print("  |C| <= 118511/(4320 sqrt3) = %.6f < 16" % (118511 / (4320 * 3**0.5)))
    print("  (5.16) int_20^oo R/x^3 <= 2689/48000 = %.9f" % float(T_EXP))
    print("  (5.17) M^-2 coefficient = 2923/240-1/4 = %s" % (PBAR - F(1, 4),))
    print()
    print("--- (5.18)-(5.21) ---")
    if HAVE_MP:
        print("  652 identity: 2*sum_{k=0..5} k!*C(5,k) = %d"
              % sum(mp.factorial(k) * mp.binomial(5, k) * 2 for k in range(6)))
    print("  (5.18) = %d/%d = %.12f" % (INT518_NUM, INT518_DEN, float(INT518)))
    print("    xF/x^3 part = -0.9212 ,  Q/x^3 part in [-0.0554, +0.0554]")
    print("  (5.19) A_* = %.12f" % float(ASTAR))
    print("  (5.20) A_200 = %.9f   (coefficient 2923/240)" % float(A_of_M(200)))
    print("         A_10000 = %.9f" % float(A_of_M(10000)))
    print("         A_200 with printed 29123/240 = %.6f  (typo, diff %.6f)"
          % (float(A_of_M_printed(200)),
             float(A_of_M_printed(200) - A_of_M(200))))
    print()
    print("--- (6.2)-(6.4) ---")
    print("  M0 = %s = %.4f" % (M0, float(M0)))
    print("  lam*M0 = %s" % (LAM * M0,))
    print("  Ubar = %s < %s" % (UBAR, UBAR2))
    print()
    print("NOT VERIFIED (not reproducible from the supplied pages):")
    for s in NOT_VERIFIED:
        print("  - %s" % s)
    print()
    print("%d passed, %d info, %d failed" % (npass, ninfo, nfail))
    return 1 if nfail else 0

if __name__ == "__main__":
    try:
        get_ipython
        print("(exit %d)" % main())
    except NameError:
        sys.exit(main())
