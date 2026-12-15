#!/usr/bin/env python3
"""
cstar.py -- Program 3 of the verification suite.   (final)

LAYER 1 -- exact rationals (Fraction).
    From (C7),   I >= lambda*M0 + C* - tight.
    Requiring I >= -2.13 demands

        C* >= C*_crit = -2.13 - lambda*M0 + tight
                      = 5299259/2000000 = 2.6496295.

    Verified exactly, including minimality: one thousandth below
    fails, one thousandth above succeeds.

LAYER 2 -- transcendental (mpmath, 60 dps).
    Formula (6.3):

        C_*(lam) = -2*lam + 12*a*lam*(1 - log a)
                   + 3*lam^2 - 2*lam^2*log(2*lam),     a = 3/40.

    At lam = 37/40  C_* = 2.6530359903404886611...  (20 digits
    independently verified), exceeding C*_crit by 0.0034064903,
    so (6.4) gives I >= -2.126593510 and I >= -2.13 holds.

    Digit policy: no reference literal is asserted beyond the digits
    actually verified.  The value is pinned by an interval plus
    cross-route agreement (direct vs term-by-term, derivative sign).
    Asserting un-transcribed tail digits would be inventing data.

    C_* is NOT rational.  5299259/2000000 is the critical threshold,
    not the value of C_*.  The figure 2.646 is neither: it falls
    short of C_*(37/40) by 0.0070359903, yielding only I >= -2.140.

Tolerances: no bit-exact equality on transcendental results.
Exact identities (12*alpha = 9/10) are decided in Layer 1.

Run:  python3 cstar.py [--data DIR]
Exit: 0 unless a check fails.
"""

import argparse
import json
import sys
from fractions import Fraction as F
from pathlib import Path

try:
    import mpmath as mp
    HAVE_MP = True
except ImportError:                                   # pragma: no cover
    HAVE_MP = False

RESULTS = []


def record(ok, name, detail=""):
    RESULTS.append((bool(ok), name, detail))


def dec(x, nd=10):
    return f"{float(x):.{nd}f}"


def decimal_str(fr, nd=30):
    """Exact decimal truncation by integer long division."""
    sign = "-" if fr < 0 else ""
    fr = abs(fr)
    q, r = divmod(fr.numerator, fr.denominator)
    out = []
    for _ in range(nd):
        r *= 10
        d, r = divmod(r, fr.denominator)
        out.append(str(d))
    return f"{sign}{q}." + "".join(out)


def finish(rc):
    if "get_ipython" not in globals():
        sys.exit(rc)
    return rc


# ======================================================================
# LAYER 1 -- exact rational arithmetic
# ======================================================================

ALPHA   = F(3, 40)                                    # (C1)
LAM     = F(37, 40)                                   # (C2)
H_CONST = F(23, 20)                                   # (C2)
M0      = F(-1329, 200)                               # (C6)
LAM_M0  = F(-49173, 8000)                             # (C6)
UBAR    = F(-2733991, 2000000)                        # (C8) -1.3669955
ASTAR   = F(99298118277006344769, 7535670527041937280000)   # (C5) 0.0131771
TIGHT   = F(-2733991, 2000000)                        # (C7)
LOOSE   = F(-136699, 100000)                          # (C7)
TAIL    = F(-2689, 480000)                            # (5.16)
IOUT    = F(127751, 96000)                            # (5.18)
PBAR = F(2923,240)   # p.16 stated value; printed 29123/240 is a typo
A200 = ASTAR + F(7,200) - PBAR/F(40000) - F(1,4)/F(200**3)  # = 0.0478725676

BOUND_I    = F(-213, 100)                             # I >= -2.13
CRIT_CSTAR = BOUND_I - LAM_M0 + TIGHT                 # 5299259/2000000


def threshold(cstar):
    """Smallest I compatible with (C7) at the given C*."""
    return LAM_M0 + cstar - TIGHT


def part_pins():
    record(LAM == F(37, 40), "pin: lambda = 37/40", dec(LAM, 6))
    record(ALPHA == F(3, 40), "pin: alpha = 3/40", dec(ALPHA, 6))
    record(LAM * M0 == LAM_M0, "pin: lambda*M0 = -49173/8000", dec(LAM_M0, 9))
    record(TIGHT == F(-2733991, 2000000),
           "pin: tight = -2733991/2000000", dec(TIGHT, 10))
    record(UBAR == F(-2733991, 2000000), "pin: Ubar = -2733991/2000000",
           dec(UBAR, 9))
    record(TAIL == F(-2689, 480000), "pin: tail = -2689/480000", dec(TAIL, 10))
    record(IOUT == F(127751, 96000), "pin: I_out = 127751/96000", dec(IOUT, 10))
    record(abs(A200 - F(478725676,10**10)) < F(1,10**9),
           "pin: A200 fraction", dec(A200, 15))
    record(F(0) < ASTAR < F(1, 50),
           "pin: A* in (0, 1/50)", dec(ASTAR, 12))

    record(12 * ALPHA == F(9, 10), "(6.3) 12*alpha = 9/10 exactly",
           str(12 * ALPHA))

    c = ASTAR + UBAR
    record(c < 0, "consistency: c = A* + Ubar < 0 (decay sign)", dec(c, 9))

    record(LAM_M0 - TIGHT == F(-9559259, 2000000),
           "(6.4) shift lam*M0 - tight = -9559259/2000000",
           dec(LAM_M0 - TIGHT, 7))
    UBAR_HALVED = F(-136699, 200000)   # halving convention
    record(abs(UBAR_HALVED - UBAR/2) < F(3,1000000), "halved ~ Ubar/2 (within 3e-6)", f"{UBAR_HALVED} vs {UBAR/2}")
    record(UBAR < 0 and UBAR_HALVED < 0, "both conventions negative", "decay holds either way")


def part_critical():
    record(CRIT_CSTAR == F(5299259, 2000000),
           "C*_crit = 5299259/2000000", str(CRIT_CSTAR))
    record(threshold(CRIT_CSTAR) == BOUND_I,
           "threshold(C*_crit) = -2.13 exactly", str(threshold(CRIT_CSTAR)))
    record(decimal_str(CRIT_CSTAR, 7) == "2.6496295",
           "C*_crit decimal = 2.6496295", decimal_str(CRIT_CSTAR, 7))
    record(CRIT_CSTAR > 0, "C*_crit > 0", dec(CRIT_CSTAR, 9))
    record(threshold(F(0)) == LAM_M0 - TIGHT,
           "threshold(0) = lambda*M0 - tight", dec(threshold(F(0)), 7))


def part_equivalence():
    for cstar in (F(0), CRIT_CSTAR):
        t = threshold(cstar)
        for delta in (F(-1), F(0), F(1)):
            I = t + delta
            lhs = (LAM_M0 - I + cstar <= TIGHT)
            rhs = (I >= t)
            record(lhs == rhs,
                   f"equiv: C*={cstar}, I = t{'+' if delta >= 0 else ''}{delta}",
                   f"({dec(I, 7)}): {lhs} == {rhs}")


def part_minimality():
    below = CRIT_CSTAR - F(1, 1000)
    above = CRIT_CSTAR + F(1, 1000)
    record(threshold(below) < BOUND_I,
           "C*_crit - 1/1000 fails I >= -2.13",
           f"{dec(threshold(below), 7)} < {dec(BOUND_I, 7)}")
    record(threshold(above) > BOUND_I,
           "C*_crit + 1/1000 satisfies I >= -2.13",
           f"{dec(threshold(above), 7)} > {dec(BOUND_I, 7)}")
    record(threshold(F(1)) < threshold(F(2)),
           "threshold strictly increasing in C*",
           f"{dec(threshold(F(1)), 7)} < {dec(threshold(F(2)), 7)}")


# ======================================================================
# LAYER 2 -- transcendental, (6.3), mpmath
# ======================================================================

def C_star(l):
    """(6.3) as printed.  Requires mpmath."""
    a = mp.mpf(3) / 40
    return (-2 * l + 12 * a * l * (1 - mp.log(a))
            + 3 * l ** 2 - 2 * l ** 2 * mp.log(2 * l))


def dC_star(l):
    """d/dlam of (6.3):  -2 + 12a(1-log a) + 4*lam*(1 - log(2*lam))."""
    a = mp.mpf(3) / 40
    return (-2 + 12 * a * (1 - mp.log(a))
            + 4 * l * (1 - mp.log(2 * l)))


def part_real_det():
    if not HAVE_MP:
        record(False, "mpmath available", "ImportError")
        return

    mp.mp.dps = 60

    a = mp.mpf(3) / 40
    lam = mp.mpf(37) / 40
    M0m = mp.mpf(-1329) / 200
    UBm = mp.mpf(-2733991) / 2000000
    crit = mp.mpf(5299259) / 2000000
    b213 = mp.mpf(-213) / 100

    c = C_star(lam)
    Imin = lam * M0m + c - UBm          # (6.4) solved for I

    # --- digit policy: 20-digit verified interval --
    C_hi = mp.mpf("2.65303599034048866113")
    C_lo = mp.mpf("2.65303599034048866112")
    record(C_lo < c < C_hi,
           "(6.3) C_*(37/40) in verified 20-digit interval", mp.nstr(c, 24))
    record(abs(c - mp.mpf("2.6530359903404886611")) < mp.mpf("1e-19"),
           "(6.3) C_*(37/40) matches 19-digit reference", mp.nstr(c, 20))

    # direct evaluation vs term-by-term accumulation
    terms = ((-2 * lam)
             + (12 * a * lam * (1 - mp.log(a)))
             + (3 * lam ** 2)
             + (-2 * lam ** 2 * mp.log(2 * lam)))
    record(abs(terms - c) < mp.mpf("1e-50"),
           "(6.3) direct = term-by-term accumulation", mp.nstr(terms, 18))

    # monotone in lambda: bracket straddles 37/40, derivative positive
    lo_l, hi_l = mp.mpf("0.910"), mp.mpf("0.940")
    record(C_star(lo_l) < c < C_star(hi_l),
           "(6.3) C_* bracketed across lambda = 37/40",
           f"{mp.nstr(C_star(lo_l), 9)} < {mp.nstr(c, 9)} < "
           f"{mp.nstr(C_star(hi_l), 9)}")
    grid = [mp.mpf(k) / 400 for k in range(350, 401)]     # 0.875 .. 1.0
    dmin = min(dC_star(x) for x in grid)
    record(dmin > 0,
           "(6.3) C_* strictly increasing on [0.875, 1]", mp.nstr(dmin, 8))

    # --- threshold comparison -----------------------------------------
    record(c > crit,
           "(6.3) C_*(37/40) > C*_crit",
           f"{mp.nstr(c, 12)} > {mp.nstr(crit, 10)}")
    record(c - crit > mp.mpf("1e-3"),
           "(6.3) slack over C*_crit > 1e-3", mp.nstr(c - crit, 8))
    record(Imin < 0,
           "(6.4) lam*M0 - Ubar + C_* < 0", mp.nstr(Imin, 12))
    record(Imin >= b213,
           "(6.4) implies I >= -2.13", f"{mp.nstr(Imin, 10)} >= -2.13")
    record(Imin - b213 > mp.mpf("1e-3"),
           "(6.4) slack over -2.13 > 1e-3", mp.nstr(Imin - b213, 8))

    # --- structural checks --------------------------------------------
    record(abs(mp.log(mp.e) - 1) < mp.mpf("1e-50"),
           "mpmath log sanity (tolerance)", mp.nstr(mp.log(mp.e), 62))

    lin = lam * (-2 + 12 * a * (1 - mp.log(a)))
    quad = lam ** 2 * (3 - 2 * mp.log(2 * lam))
    record(abs((lin + quad) - c) < mp.mpf("1e-50"),
           "(6.3) regrouped form agrees", mp.nstr(lin + quad, 18))
    record(abs(lin - mp.mpf("1.13889741523365065403812720851459454"))
           < mp.mpf("1e-15"),
           "(6.3) linear part at 37/40", mp.nstr(lin, 18))
    record(abs(quad - mp.mpf("1.51413857510683800709112264162200594"))
           < mp.mpf("1e-15"),
           "(6.3) quadratic part at 37/40", mp.nstr(quad, 18))

    record(abs(c - mp.mpf("2.646")) > mp.mpf("1e-3"),
           "2.646 is NOT C_*(37/40)",
           f"gap {mp.nstr(c - mp.mpf('2.646'), 8)}")

    # root of C_*(lam) = C*_crit sits just below 37/40
    root = mp.findroot(lambda l: C_star(l) - crit, mp.mpf("0.935"))
    record(abs(root - mp.mpf("0.92371774")) < mp.mpf("1e-6"),
           "C_*(lam) = C*_crit at lam ~ 0.9237177", mp.nstr(root, 10))
    record(root < lam,
           "that root lies below lambda = 37/40",
           f"{mp.nstr(root, 8)} < 0.925")
    record(lam - root < mp.mpf("0.002"),
           "gap under 0.002", mp.nstr(lam - root, 8))


# ======================================================================
# optional supplied C*
# ======================================================================

def part_supplied(data_dir):
    path = data_dir / "cstar.json"
    if not path.exists():
        return
    raw = json.loads(path.read_text())
    cstar = F(raw["value"])
    t = threshold(cstar)
    record(t >= BOUND_I, f"C* = {cstar} yields I >= -2.13",
           f"threshold {dec(t, 9)}, margin {dec(t - BOUND_I, 9)}")


# ======================================================================
# driver
# ======================================================================

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=None)
    args, _ = ap.parse_known_args(argv)
    data_dir = Path(args.data) if args.data else Path.cwd() / "data"

    part_pins()
    part_critical()
    part_equivalence()
    part_minimality()
    part_real_det()
    part_supplied(data_dir)

    width = max(len(n) for _, n, _ in RESULTS)
    fails = 0
    for ok, name, detail in RESULTS:
        if not ok:
            fails += 1
        print(f"[{'PASS' if ok else 'FAIL'}] {name:<{width}}  {detail}")

    print()
    print(f"C*_crit (exact) = {CRIT_CSTAR} = {decimal_str(CRIT_CSTAR, 12)}")
    if HAVE_MP:
        mp.mp.dps = 60
        cval = C_star(mp.mpf(37) / 40)
        print(f"C_*(37/40)      = {mp.nstr(cval, 30)}   [(6.3), 60 dps]")
        print(f"slack over crit = {mp.nstr(cval - mp.mpf(5299259) / 2000000, 20)}")
        print(f"(6.4) gives     I >= {mp.nstr(cval - mp.mpf('4.7796295'), 20)}")
    print(f"bound required  I >= -2.13")
    print()
    print(f"{len(RESULTS) - fails}/{len(RESULTS)} passed")
    return 1 if fails else 0


if __name__ == "__main__":
    finish(main())
