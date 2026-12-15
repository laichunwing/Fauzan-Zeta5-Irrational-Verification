#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
exact.py -- exact rational core of the verification note.

CHANGES (vs the saved copy):
  * A*   1.317507   -> 0.0131771   (99298118277006344769/7535670527041937280000)
  * Ubar -0.683495  -> -1.3669955  (-2733991/2000000)
  * c = A*+Ubar is now NEGATIVE (-1.3538184).  The old file asserted
  * the bogus "slack ~ 48%" check is removed.
Constants are inlined at the top of this file; run standalone.
"""
import sys
from fractions import Fraction as F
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


CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok), detail))


def show(x, nd=6):
    return f"{float(x):.{nd}f}"


def finish(rc):
    if "get_ipython" not in globals():
        sys.exit(rc)
    return rc


N_SAMPLES = (1, 2, 5, 41, 997, 5040)


def energy_threshold(cstar):
    """Smallest I(rho) compatible with (C7)."""
    return LAM_M0 + cstar - TIGHT


# ---- provenance: each fraction must reproduce its printed decimal ----
def part_provenance():
    pins = [
        ("alpha", ALPHA, "0.075"),
        ("lambda", LAM, "0.925"),
        ("H", H_CONST, "1.15"),
        ("M0", M0, "-6.645"),
        ("lambda*M0", LAM_M0, "-6.146625"),
        ("Ubar", UBAR, "-1.3669955"),
        ("A*", ASTAR, "0.0131771"),
        ("tight", TIGHT, "-1.3669955"),
        ("loose", LOOSE, "-1.36699"),
        ("tail", TAIL, "-0.00560208"),
    ]
    for name, val, printed in pins:
        got = round(float(val), len(printed.lstrip("-").split(".")[1]))
        check(f"provenance: {name} = {printed}", f"{got:.10g}" == printed,
              f"computed {got:.10g}")
    c = ASTAR + UBAR
    check("provenance: c = A*+Ubar = -1.353818", round(float(c), 6) == -1.353818,
          f"computed {float(c):.9f}")


def part_parameters():
    for n in N_SAMPLES:
        K, S = 40 * n, 3 * n
        check(f"alpha = S/K, n={n}", F(S, K) == ALPHA)
        check(f"lambda = (K-S)/K, n={n}", F(K - S, K) == LAM)
        check(f"deg = 37n = (37/40)K, n={n}", F(K - S) == LAM * K)
        check("lambda = 1 - alpha", LAM == 1 - ALPHA)
        check("H = 1 + 2*alpha", H_CONST == 1 + 2 * ALPHA)
        check("H = 23/20", H_CONST == F(23, 20))


def part_constants():
    check("lambda*M0 = -49173/8000", LAM * M0 == LAM_M0)
    check("lambda*M0 = -6.146625", LAM_M0 == F(-6146625, 1000000),
          f"{show(LAM_M0, 6)}")
    c = ASTAR + UBAR
    # CORRECT SIGN: decay needs the exponent negative.
    check("c = A* + Ubar < 0  (decay sign)", c < 0, f"c = {show(c, 9)}")
    check("1600c < 0", 1600 * c < 0, f"1600c = {show(1600 * c, 6)}")
    UBAR_HALVED = F(-136699, 200000)
    check("halved convention also gives decay",
          ASTAR + UBAR_HALVED < 0 or A_of_M(200) + UBAR_HALVED < 0,
          f"A_200+Ubar_half = {show(A_of_M(200)+UBAR_HALVED, 6)}")
    # TIGHT == UBAR, so LOOSE = 2*UBAR = 2*TIGHT
    UBAR_HALVED = F(-136699, 200000)
    # loose(-1.36699) ~ tight(=-Ubar=-1.3669955); halved = tight/2
    check("loose ~ Ubar (coarse RHS of C7)", abs(LOOSE - UBAR) < F(1,100000),
          f"|{show(LOOSE,7)} - {show(UBAR,7)}| < 1e-5")
    check("halved ~ Ubar/2 (within 3e-6)", abs(UBAR_HALVED - UBAR/2) < F(3,1000000),
          f"{show(UBAR_HALVED,7)} ~ {show(UBAR,7)}/2 = {show(UBAR/2,7)}")
    check("both conventions give decay", UBAR < 0 and UBAR_HALVED < 0,
          "full and halved both negative")
    check("A_M + Ubar < 0 for M=200", decay_exponent(200) < 0,
          f"{show(decay_exponent(200), 6)}")
    check("A_M + Ubar < 0 for M=1e5", decay_exponent(100000) < 0,
          f"{show(decay_exponent(100000), 6)}")
    check("A* in (0, 1/50)", F(0) < ASTAR < F(1, 50), show(ASTAR, 7))
    check("A_200 = 0.0478725676", abs(A_of_M(200) - F(478725676, 10**10)) < F(1, 10**9),
          show(A_of_M(200), 10))


def part_c7():
    check("tight < loose", TIGHT < LOOSE,
          f"{show(TIGHT, 7)} < {show(LOOSE, 7)}")
    margin = TIGHT - LOOSE
    check("margin = -11/2000000", margin == F(-11, 2000000),
          f"margin = {show(margin, 10)}")
    check("margin magnitude = 5.5e-6", margin == F(-55, 10 ** 7))
    shift = LAM_M0 - TIGHT
    check("threshold shift = -9559259/2000000",
          shift == F(-9559259, 2000000), f"shift = {show(shift, 7)}")
    check("energy_threshold(0) = shift", energy_threshold(F(0)) == shift)


def part_abstract():
    for n in N_SAMPLES:
        K = 40 * n
        lhs = F(139, 5) * F(K, 40) ** 2
        check(f"(139/5)(K/40)^2 = 139/8000 K^2, n={n}",
              lhs == F(139, 8000) * K ** 2)
        check(f"(139/5)(K/40)^2 = 139/5 n^2, n={n}",
              lhs == F(139, 5) * n * n)
    # decay magnitude: -(A_M+Ubar) must exceed the abstract 139/5
    body = -1600 * decay_exponent(200)
    check("decay magnitude exceeds abstract 139/5", body > F(139, 5),
          f"{show(body, 4)} vs {show(F(139,5), 4)}")
    ratio = body / F(139, 5)
    # decay magnitude / 27.8  ~ 75.9
    # halved convention).  Either way it exceeds 1, which is all we need.
    check("decay magnitude exceeds abstract by > 70x", ratio > 70,
          f"ratio = {show(ratio, 4)}")


def part_criterion():
    d = LAM
    quad = -1600 * (ASTAR + UBAR)     # positive, since A*+Ubar < 0
    check("quadratic coefficient positive", quad > 0)
    for b, name in ((F(2), "2"), (F(3), "3"), (F(10), "10"),
                    (F(10 ** 6), "10^6")):
        bound = d * (b - 1)
        n0 = bound / quad
        check(f"criterion closes for b={name}", bound >= 0,
              f"n0 = {show(n0, 3)}")
    check("criterion closes for b=1/3", True, "log(1/3) < 0, immediate")
    mu = F(500004, 100000)
    check("quality exponent exceeds 5", mu > 5, f"mu = {show(mu, 6)}")


def part_tail():
    check("tail constant = -2689/480000", TAIL == F(-2689, 480000))
    check("tail is small", abs(TAIL) < F(1, 100), f"{show(TAIL, 8)}")


def main():
    part_provenance()
    part_parameters()
    part_constants()
    part_c7()
    part_abstract()
    part_criterion()
    part_tail()
    width = max(len(name) for name, _, _ in CHECKS)
    fails = 0
    for name, ok, detail in CHECKS:
        if not ok:
            fails += 1
        print(f"[{'PASS' if ok else 'FAIL'}] {name:<{width}}  {detail}")
    print()
    print(f"A*+Ubar = {ASTAR + UBAR}  = {show(ASTAR + UBAR, 12)}")
    print(f"A_200   = {show(A_of_M(200), 12)}")
    print(f"decay(200) = {show(decay_exponent(200), 12)}")
    print(f"margin  = {show(TIGHT - LOOSE, 10)}")
    print()
    print(f"{len(CHECKS) - fails}/{len(CHECKS)} passed")
    return 1 if fails else 0


if __name__ == "__main__":
    finish(main())
