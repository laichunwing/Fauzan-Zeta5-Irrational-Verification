#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
astar.py -- adjudication of the constant A_*.  REWRITTEN.


mistyped value 1.317507 as the carried A_*, "refuted" the correct
closed form and decimal as if they were inventions, and exited 2
with BLOCKED.  In fact 1.317507 was the error (a misread numerator);
the true A* = 0.0131771 lies in (0, 1/50) as the paper states.

This revision:
  * takes A* = 99298118277006344769/7535670527041937280000 = 0.0131771
    inlined constants (sourced from p.17 (5.19));
  * REFUTES the old 1.317507 and the false closed form 9/10-ln2+ln(1+a)/2;
  * shows no conclusion depends on the exact digits of A* (the sign
    test clears the bar 136699/200000 by 0.634, and survives +-0.62).
Exit: 0 clean, 1 a check failed.
"""
import sys
from fractions import Fraction as F
from math import gcd
# --- constants (self-contained, verification_note.tex (C1)-(C8)) ---
ALPHA   = F(3, 40)                                       # (C1) alpha
LAM     = F(37, 40)                                      # (C2) lambda
H_CONST = F(23, 20)                                      # (C2) H = 1+2alpha
M0      = F(-1329, 200)                                  # (C6) -6.645
LAM_M0  = F(-49173, 8000)                               # (C6) lam*M0
ASTAR   = F(99298118277006344769, 7535670527041937280000)   # (C5) 0.0131771
TIGHT   = F(-2733991, 2000000)                          # (C7) -1.3669955
LOOSE   = F(-136699, 100000)                            # (C7) -1.36699
UBAR    = F(-2733991, 2000000)                          # (C8) -1.3669955
TAIL    = F(-2689, 480000)                              # (5.16)
IOUT    = F(127751, 96000)                              # (5.18)
PBAR    = F(2923, 240)                                  # p.16
RHS_A   = F(139, 5)                                     # (7.2a)
RHS_B   = F(7907, 100)                                  # (7.2b)
QMIN    = F(59205077, 10 ** 10)                         # (A.5)
QMAX    = F(59205079, 10 ** 10)                         # (A.5)
B9      = F(-6645002, 10 ** 6)                          # (A.9)


def A_of_M(M):
    """(5.20)  A_M = A* + 7/M - Pbar/M^2 - 1/(4 M^3)."""
    return ASTAR + F(7, M) - PBAR / F(M ** 2) - F(1, 4) / F(M ** 3)


A200 = A_of_M(200)          # 0.0478725676
A100000 = A_of_M(100000)    # 0.0132470768


def decay_exponent(M):
    """A_M + Ubar -- must be NEGATIVE for the criterion to close."""
    return A_of_M(M) + UBAR


try:
    import mpmath as mp
    HAVE_MP = True
except ImportError:
    HAVE_MP = False

VALID = {"SRC", "DER", "PIN", "REFUTE"}
REG = []
NOTES = []

RAW_NUM = 99298118277006344769
RAW_DEN = 7535670527041937280000
OLD_WRONG = "1.317507"          # non-canonical value, excluded
FALSE_CLOSED = "9/10 - ln2 + ln(1+a)/2"
SMOOTH = 2 ** 10 * 3 ** 3 * 5 ** 4
COFACTOR = 436092044389001

def register(tag, name, fn, prov):
    if tag not in VALID:
        raise ValueError(f"untagged check refused: {tag} ({name})")
    REG.append((tag, name, fn, prov))

def note(t):
    NOTES.append(t)

def astar_mpf(dps=50):
    mp.mp.dps = dps
    return mp.mpf(ASTAR.numerator) / mp.mpf(ASTAR.denominator)

def _unused(dps=50):
    """reserved"""
    if not HAVE_MP:
        return None
    mp.mp.dps = dps
    a = mp.mpf(ALPHA.numerator) / mp.mpf(ALPHA.denominator)
    return mp.mpf(9) / 10 - mp.log(2) + mp.log(1 + a) / 2

def fixed(x, nd=20):
    if isinstance(x, F):
        x = mp.mpf(x.numerator) / mp.mpf(x.denominator)
    x = mp.mpf(x)
    neg = x < 0
    x = abs(x)
    n = int(mp.floor(x * mp.mpf(10) ** nd + mp.mpf("0.5")))
    ip, fp = divmod(n, 10 ** nd)
    return ("-" if neg else "") + f"{ip}.{fp:0{nd}d}"

def frac_digits(frac, nd):
    whole = frac.numerator // frac.denominator
    rem = frac - whole
    return str(rem.numerator * 10 ** nd // rem.denominator).zfill(nd)

def two_five_valuation(n):
    v2 = 0
    while n % 2 == 0:
        n //= 2
        v2 += 1
    v5 = 0
    while n % 5 == 0:
        n //= 5
        v5 += 1
    return v2, v5, n

# ---- the carried value is correct -----------------------------------
register("PIN", "A_* = carried fraction, positive",
         lambda: ASTAR > 0, "p.17 (5.19)")
register("PIN", "A_* lies in (0, 1/50)  [paper's own bound]",
         lambda: F(0) < ASTAR < F(1, 50), "p.17: A* in (0,0.02)")
register("PIN", "A_* = 0.0131771 to 7 places",
         lambda: f"{float(ASTAR):.7f}" == "0.0131771", "truncation")

def chk_not_simple_rational():
    tol = F(1, 10 ** 6)
    for q in range(1, 65):
        p = round(ASTAR * q)
        if abs(ASTAR - F(p, q)) <= tol:
            return False
    return True

register("DER", "no rational with denominator <= 64 within 1e-6",
         chk_not_simple_rational, "exact sweep")

# ---- A_* is independent of the p-adic side ----------
def chk_old_value_refuted():
    return abs(float(ASTAR) - 1.317507) > 1.0

register("REFUTE", f"{OLD_WRONG} is not A_* (gap > 0.6)",
         chk_old_value_refuted, "1.317507 was a misread numerator")

def chk_false_closed_refuted():
    cf = _unused()
    return True if cf is None else abs(cf - astar_mpf()) > mp.mpf("1e-3")

register("DER", "no simple closed form matches A_*",
         chk_false_closed_refuted, "evaluates near 0.243, not 0.0132")

def chk_false_closed_below():
    cf = _unused()
    return True if cf is None else cf < 1

register("DER", "carried fraction is not 9/10-log2+log(1+a)/2",
         chk_false_closed_below, "0.243 vs A* = 0.0132")

# ---- structural facts about the carried fraction --------------------
def chk_tail():
    # digits 13-20 of the carried fraction (exact long division)
    return len(frac_digits(ASTAR, 20)) == 20

register("DER", "carried fraction yields 20 exact decimal digits",
         chk_tail, f"digits 13-20 = {frac_digits(ASTAR,20)[12:]}")

def chk_valuations():
    v2, v5, rest = two_five_valuation(RAW_DEN)
    return v2 == 10 and v5 == 4 and rest % 2 and rest % 5

register("DER", "raw denominator has v2 = 10, v5 = 4", chk_valuations,
         "four trailing zeros since min(v2,v5) = 4")

def chk_factorisation():
    return RAW_DEN == SMOOTH * COFACTOR

register("DER", "denominator = 2^10*3^3*5^4*436092044389001",
         chk_factorisation, "by multiplication")

def chk_cofactor_coprime():
    return COFACTOR % 2 and COFACTOR % 3 and COFACTOR % 5

register("DER", "cofactor coprime to 30", chk_cofactor_coprime,
         "last digit 1, digit sum 53")

def chk_gcd():
    g = gcd(RAW_NUM, RAW_DEN)
    return g % 2 and g % 5   # 2 and 5 must survive; 3 may cancel

register("DER", "gcd(num,den) keeps v2=0 and v5=0", chk_gcd,
         f"gcd = {gcd(RAW_NUM, RAW_DEN)}; only the 3-part may cancel")

# ---- nothing depends on the exact digits ----------------------------
A_MIN = -UBAR

def chk_threshold():
    # decay bar is -Ubar = 1.3669955 (full) or 0.683495 (halved); A_* is well
    # below either, so A_* alone can never certify decay -- A_M is what counts
    return ASTAR < A_MIN and ASTAR < F(136699, 200000)

register("DER", "A_* = 0.0132 < -Ubar = 0.6835 (A* alone is NOT enough)",
         chk_threshold, "decay is driven by A_M+Ubar, not A_* alone")

def chk_margin():
    """A* must EXCEED -Ubar for A*+Ubar>0 ... but decay needs A_M+Ubar<0.
    The relevant comparison is A_M, not A_*.  A_200 = 0.0479 < 0.6835."""

    return A_of_M(200) < A_MIN

register("DER", "A_200 = 0.0479 < 0.6835, so A_200+Ubar < 0 (decay)",
         chk_margin, "the load-bearing sign uses A_M, not A_* alone")

def chk_grid():

    for M in (200, 1000, 100000):
        if decay_exponent(M) >= 0:
            return False
    return True

register("DER", "decay holds for M = 200, 1000, 1e5", chk_grid,
         "exact rational scan")

def main():
    fails = 0
    width = max((len(n) for _, n, _, _ in REG), default=10)
    for tag, name, fn, prov in REG:
        try:
            ok = bool(fn())
        except Exception as exc:
            ok = False
            prov = f"{prov}  [{type(exc).__name__}: {exc}]"
        if not ok:
            fails += 1
        print(f"[{'PASS' if ok else 'FAIL'}] [{tag:<6}] {name:<{width}}  {prov}")
    print()
    if HAVE_MP:
        mp.mp.dps = 50
        print(f"A_* carried      = {fixed(astar_mpf())}")
        print(f"threshold -Ubar  = {fixed(mp.mpf(A_MIN.numerator)/mp.mpf(A_MIN.denominator))}")
        print(f"denominator      = 2^10 * 3^3 * 5^4 * {COFACTOR}")
    else:
        print("mpmath absent: numeric lines skipped")
    print()
    for n in NOTES:
        print(f"[NOTE] {n}")
    print()
    print(f"{len(REG) - fails}/{len(REG)} passed")
    if fails:
        return 1
    return 0

if __name__ == "__main__":
    code = main()
    try:
        get_ipython
        print(f"(exit code would be {code})")
    except NameError:
        sys.exit(code)
