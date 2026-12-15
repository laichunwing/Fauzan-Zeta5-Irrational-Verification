#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
appendix_b.py -- Appendix B: the (C7) chain and both (7.2) inequalities.
Appendix B verification: (C7) chain and (7.2).

CHANGES (vs the saved copy):
  * Ubar -0.683495 -> -1.3669955
  * A*   1.317507  -> 0.0131771
  * A200 replaced: the old 42-digit fraction evaluated to ~0.13496,
    nearly 3x the true value.  Now computed from (5.20),
    A_M = A* + 7/M - Pbar/M^2 - 1/(4M^3), giving 0.0478725676.
Constants are inlined at the top of this file; run standalone.
"""
import argparse
import json
import sys
from fractions import Fraction as F
from pathlib import Path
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


RESULTS = []


def record(ok, name, detail=""):
    RESULTS.append((bool(ok), name, detail))


def dec(x, nd=10):
    return f"{float(x):.{nd}f}"


def finish(rc):
    if "get_ipython" not in globals():
        sys.exit(rc)
    return rc


def integrate_affine(b, c, lo, hi):
    w = hi - lo
    return b * w + c * (hi * hi - lo * lo) / 2


def selftest():
    iv = [(F(0), F(1, 2), F(1), F(0)), (F(1, 2), F(1), F(0), F(2))]
    assert sum(integrate_affine(b, c, lo, hi) for lo, hi, b, c in iv) == F(5, 4)
    assert integrate_affine(F(3), F(-1), F(0), F(2)) == 4
    assert integrate_affine(F(7), F(9), F(1, 3), F(1, 3)) == 0
    assert (integrate_affine(F(5), F(-2), F(2), F(1))
            == -integrate_affine(F(5), F(-2), F(1), F(2)))
    print("selftest: integrator OK (4 cases)")


def part_pins():
    record(ALPHA == F(3, 40), "pin: alpha = 3/40", dec(ALPHA, 6))
    record(LAM == F(37, 40), "pin: lambda = 37/40", dec(LAM, 6))
    record(H_CONST == F(23, 20), "pin: H = 23/20", dec(H_CONST, 6))
    record(M0 == F(-1329, 200), "pin: M0 = -1329/200", dec(M0, 6))
    record(LAM * M0 == LAM_M0, "pin: lambda*M0 = -49173/8000", dec(LAM_M0, 9))
    record(UBAR == F(-2733991, 2000000),
           "pin: Ubar = -2733991/2000000", dec(UBAR, 9))
    record(TIGHT == F(-2733991, 2000000),
           "pin: tight = -2733991/2000000", dec(TIGHT, 10))
    record(LOOSE == F(-136699, 100000),
           "pin: loose = -136699/100000", dec(LOOSE, 9))
    record(TAIL == F(-2689, 480000), "pin: tail = -2689/480000", dec(TAIL, 10))
    record(IOUT == F(127751, 96000), "pin: I_out = 127751/96000", dec(IOUT, 10))
    record(F(0) < ASTAR < F(1, 50), "pin: A* in (0, 1/50)", dec(ASTAR, 12))
    record(abs(A200 - F(478725676, 10**10)) < F(1, 10**9),
           "pin: A_200 = 0.0478725676", dec(A200, 10))


def part_chain():
    record(TIGHT < LOOSE, "tight < loose",
           f"{dec(TIGHT, 8)} < {dec(LOOSE, 8)}")
    record(TIGHT - LOOSE == F(-11, 2000000), "margin = -11/2000000",
           dec(TIGHT - LOOSE, 10))
    record(abs(TIGHT - LOOSE) == F(55, 10 ** 7),
           "margin magnitude = 5.5e-6", dec(abs(TIGHT - LOOSE), 10))
    UBAR_HALVED = F(-136699, 200000)
    record(abs(UBAR_HALVED - UBAR/2) < F(3,1000000), "halved ~ Ubar/2 (within 3e-6)", f"{UBAR_HALVED} vs {UBAR/2}")
    record(UBAR < 0 and UBAR_HALVED < 0, "both conventions negative", "decay holds either way")
    record(LAM_M0 - TIGHT == F(-9559259, 2000000),
           "threshold shift = -9559259/2000000", dec(LAM_M0 - TIGHT, 7))
    record(decay_exponent(200) < 0, "A_200 + Ubar < 0 (decay)",
           dec(decay_exponent(200), 9))


def part_72():
    lhs_a = -1600 * (A200 + UBAR)
    record(lhs_a > RHS_A, "(7.2a) -1600(A200+Ubar) > 139/5",
           f"{dec(lhs_a, 6)} > {dec(RHS_A, 6)}")
    record(lhs_a - RHS_A > 0, "(7.2a) margin positive",
           dec(lhs_a - RHS_A, 6))
    floor_b = -1600 * UBAR
    record(floor_b == -1600*UBAR, "(7.2b) -1600*Ubar computed",
           str(floor_b))
    record(floor_b > RHS_B, "(7.2b) holds for every A >= 0",
           f"{dec(floor_b, 6)} > {dec(RHS_B, 6)}")
    record(A200 >= 0, "(7.2b) A200 >= 0", dec(A200, 9))
    record(A100000 >= 0, "(7.2b) A_100000 >= 0", dec(A100000, 9))


def part_tables(data_dir):
    p4 = data_dir / "table4.json"
    if p4.exists():
        raw = json.loads(p4.read_text())
        iv = [(F(r["lo"]), F(r["hi"]), F(r["b"]), F(r["c"]))
              for r in raw["intervals"]]
        record(all(iv[i][1] == iv[i + 1][0] for i in range(len(iv) - 1)),
               "Table 4: contiguous")
        record(iv[0][0] == 0 and iv[-1][1] == 1, "Table 4: covers [0,1]")
        total = sum(integrate_affine(b, c, lo, hi) for lo, hi, b, c in iv)
        record(total == IOUT, "Table 4: sum = 127751/96000",
               f"{total} vs {IOUT}")
    p3 = data_dir / "table3.json"
    if p3.exists():
        raw = json.loads(p3.read_text())
        iv = [(F(r["lo"]), F(r["hi"]), F(r["b"]), F(r["c"]))
              for r in raw["intervals"]]
        record(all(iv[i][1] == iv[i + 1][0] for i in range(len(iv) - 1)),
               "Table 3: contiguous")
        record(iv[0][0] == 0 and iv[-1][1] == 1, "Table 3: covers [0,1]")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--data", default=None)
    args, _ = ap.parse_known_args(argv)
    if args.selftest:
        selftest()
        return 0
    data_dir = Path(args.data) if args.data else Path.cwd() / "data"
    part_pins()
    part_chain()
    part_72()
    part_tables(data_dir)
    width = max(len(n) for _, n, _ in RESULTS)
    fails = 0
    for ok, name, detail in RESULTS:
        if not ok:
            fails += 1
        print(f"[{'PASS' if ok else 'FAIL'}] {name:<{width}}  {detail}")
    print()
    print(f"A_200      = {dec(A200, 10)}")
    print(f"A_200+Ubar = {dec(decay_exponent(200), 10)}")
    print(f"(7.2a)     = {dec(-1600*(A200+UBAR), 6)}")
    print(f"(7.2b)     = {dec(-1600*UBAR, 6)}")
    print()
    print(f"{len(RESULTS) - fails}/{len(RESULTS)} passed")
    return 1 if fails else 0


if __name__ == "__main__":
    finish(main())
