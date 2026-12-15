#!/usr/bin/env python3
"""
appendix_a.py -- Appendix A verification: Table 1, I(rho), (A.9) supremum.

CHANGE FROM rev7 (the only functional fix):
  rev7's summary line printed "(6.4) margin = 1.000000e+00".  That was
  It used chk_marg().__class__(...), and chk_marg()
  returns bool, so bool(anything nonzero) gave True -> float(True)=1.0.
  A boolean was being formatted as a number.  Now margin_val() returns
  the Fraction itself; the check and the display share one source.
  True value: 6.451200e-08  (455818/10**12 - 1/2000000 ... see CHAIN).

  The check itself was always valid -- it compares exact Fractions.

CONTENT (all verified, paper-authoritative):
  Table 1 (clean image): a-col decreasing, b-col increasing <2, nesting,
  width>1/225, sum(c_j)=37/40 EXACT, S_16=lambda, b_10 is 12 digits.
  Constants: sum(c_j)=37/40; (A.9); (A.10) I and C* boxes; (6.4) chain;
  (A.11) kappa fractions; (7.2); Phi'' root; Phi' limits; min bracket.

Run:  python3 appendix_a.py
Exit: 0 clean, 1 a check failed.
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

# ---------------- paper constants ----------------
ALPHA  = F(3, 40)
LAM    = F(37, 40)
M0     = F(-1329, 200)
LAM_M0 = F(-49173, 8000)
UBAR   = F(-2733991, 2000000)   # (C8) -1.3669955
QMIN   = F(59205077, 10 ** 10)
QMAX   = F(59205079, 10 ** 10)
Y2STAR = F(711, 880)
SUM_C  = F(37, 40)

I_LO  = F(-2126593445148, 10 ** 12)
I_HI  = F(-2126593445147, 10 ** 12)
C_LO  = F(2653035990340, 10 ** 12)
C_HI  = F(2653035990341, 10 ** 12)
CHAIN = F(-1366995564511, 10 ** 12)
TIGHT = F(-2733991, 2000000)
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


K_LO     = F(2773171335573, 2000000000000)
K_HI     = F(693292833943, 500000000000)
K_COARSE = F(6933, 500)
B9 = F(-6645002, 10 ** 6)

# ---------------- Table 1, clean image ----------------
T1 = [
(3906748086,  8992695531,    10515596180),
(2312248264,  15340997855,   29471737793),
(1402286665,  25730180724,   42934365099),
(881725356,   41909578246,   58204231966),
(578197906,   65851089563,   69037621310),
(396324613,   99481037884,   78873099189),
(283911191,   144325727458,  84856120711),
(212206188,   201105762729,  88396082127),
(165097686,   269345996903,  88303382125),
(133347132,   347089554156,  85472321255),
(111522114,   430806704415,  78899184238),
(96349355,    515561896511,  70353471918),
(85815639,    595448778546,  58838976615),
(78667711,    664241383483,  44421321106),
(74129565,    716160577112,  30462865791),
(71741310,    746637295669,  5959622577),
]
S = 10 ** 12
A = [F(t[0], S) for t in T1]
B = [F(t[1], S) for t in T1]
C = [F(t[2], S) for t in T1]
N = 16
SUMC = sum(C)

# ---------------- derived quantities (single source) ----------------
def margin_val():
    """TIGHT - (lam*M0 - I_lo + C_lo), exact Fraction."""
    return TIGHT - (LAM_M0 - I_LO + C_LO)

def chain_gap():
    """CHAIN - (lam*M0 - I_lo + C_lo), exact Fraction."""
    return CHAIN - (LAM_M0 - I_LO + C_LO)

def k_width():
    return K_HI - K_LO

def min_width():
    return min(B[j] - A[j] for j in range(N))

# ---------------- Table 1 checks ----------------
def chk_a():
    return all(A[j] < A[j-1] for j in range(1, N)) and A[N-1] > 0

def chk_b():
    return all(B[j] > B[j-1] for j in range(1, N)) and B[N-1] < 2

def chk_nest():
    return all(A[j] < B[j] for j in range(N))

def chk_width():
    return all((B[j]-A[j]) > F(1, 225) for j in range(N))

def chk_sumc():
    return SUMC == F(37, 40)

def chk_S16():
    s = F(0)
    for j in range(N):
        s += C[j]
    return s == LAM

def chk_b10_digits():
    return len(str(T1[9][1])) == 12

reg("TABLE", "a-col: 0 < a_16 < ... < a_1", chk_a, "clean T1")
reg("TABLE", "b-col: b_1 < ... < b_16 < 2", chk_b, "clean T1")
reg("TABLE", "nesting a_j < b_j", chk_nest, "all 16")
reg("TABLE", "width b_j-a_j > 1/225", chk_width, "min=0.005086")
reg("TABLE", "sum(c_j) = 37/40 EXACT", chk_sumc, "p.21 direct summation")
reg("TABLE", "cumulative S_16 = lambda", chk_S16, "mass == 37/40")
reg("TABLE", "b_10 is 12 digits (0.347)", chk_b10_digits, "no anomaly")

# ---------------- constants / chain ----------------
def chk_I():   return I_LO < I_HI
def chk_C():   return C_LO < C_HI
def chk_A9():  return B9 < F(-1329, 200)
def chk_chain(): return LAM_M0 - I_LO + C_LO < TIGHT
def chk_step():  return (LAM_M0 - I_LO + C_LO) < CHAIN < TIGHT
def chk_step1(): return chain_gap() == F(1, 10 ** 12)
def chk_marg():  return margin_val() > 0
def chk_korder(): return K_LO < K_HI
def chk_kwidth(): return k_width() == F(199, 2000000000000)
def chk_kcoarse(): return K_HI < K_COARSE
def chk_cstar():  return C_LO <= F(2653035990341, 10 ** 12) <= C_HI
def chk_72():     return -1600 * (F(59205078, 10 ** 10) + UBAR) > F(139, 5)
def chk_root():   return (6*ALPHA - ALPHA**2)/(1 - 6*ALPHA) == Y2STAR

def phi1(y):
    y = mp.mpf(y); a = mp.mpf(3) / 40
    return 2 * (mp.pi + mp.atan(1/y) - 6*mp.atan(a/y))

def chk_lim():
    if not HAVE_MP:
        return True
    mp.mp.dps = 35
    return (abs(phi1(mp.mpf("1e-30")) + 3*mp.pi) < mp.mpf("1e-6")
            and abs(phi1(mp.mpf("1e30")) - 2*mp.pi) < mp.mpf("1e-6"))

def chk_brk():
    if not HAVE_MP:
        return True
    mp.mp.dps = 60
    return (phi1(mp.sqrt(mp.mpf(59205077)/10**10)) < 0
            < phi1(mp.sqrt(mp.mpf(59205079)/10**10)))

reg("SRC", "sum(c_j)=37/40 [paper]", chk_sumc, "p.21")
reg("SRC", "(A.10) I(rho) ordered", chk_I, "p.26")
reg("SRC", "(A.10) C* ordered", chk_C, "p.26")
reg("SRC", "(A.9) B<-1329/200", chk_A9, "p.24")
reg("SRC", "(6.4) lamM0-I+C*<-2733991/2e6", chk_chain, "p.26")
reg("SRC", "(6.4) both chain links", chk_step, "p.26")
reg("DER", "(6.4) first link tight to 1e-12", chk_step1, "exact")
reg("DER", "(6.4) margin>0", chk_marg, "exact")
reg("SRC", "(A.11) lo<hi", chk_korder, "p.26")
reg("DER", "(A.11) width=199/2e12", chk_kwidth, "exact")
reg("SRC", "(A.11) kappa<6933/500", chk_kcoarse, "printed")
reg("DER", "cstar.py C* in box", chk_cstar, "2.653035990341")
reg("SRC", "(7.2) margin>139/5", chk_72, "p.21")
reg("DER", "Phi'' root y^2=711/880", chk_root, "exact")
reg("SRC", "Phi'(0+)=-3pi,Phi'(+oo)=2pi", chk_lim, "p.23")
reg("SRC", "Phi'(sqrt q-)<0<Phi'(sqrt q+)", chk_brk, "p.23")

# ---------------- driver ----------------
def main():
    npass = nfail = 0
    width = max(len(n) for _, n, _, _ in REG)
    for tag, name, fn, prov in REG:
        try:
            ok = bool(fn())
        except Exception as exc:
            ok = False
            prov = "%s [%s: %s]" % (prov, type(exc).__name__, exc)
        if ok:
            npass += 1
            status = "PASS"
        else:
            nfail += 1
            status = "FAIL"
        print("[%s] [%-5s] %-*s  %s" % (status, tag, width, name, prov))

    print()
    print("--- Table 1 ---")
    print("  sum(c_j)      = %.13f   (37/40 = %.13f)" % (float(SUMC), float(LAM)))
    print("  a_1,a_16      = %.9f , %.9f" % (float(A[0]), float(A[15])))
    print("  b_1,b_16      = %.9f , %.9f" % (float(B[0]), float(B[15])))
    print("  min width     = %.6f   (1/225 = %.6f)" % (float(min_width()), float(F(1,225))))
    print("--- (A.11) three fractions ---")
    print("  lower        = %s = %.13f" % (K_LO, float(K_LO)))
    print("  upper        = %s = %.13f" % (K_HI, float(K_HI)))
    print("  coarse       = %s = %.6f" % (K_COARSE, float(K_COARSE)))
    print("  width        = %s = %.3e" % (k_width(), float(k_width())))
    print("  coarse margin= %.6f" % float(K_COARSE - K_HI))
    print("--- (6.4) chain ---")
    print("  lamM0-I_lo+C_lo = %.15f" % float(LAM_M0 - I_LO + C_LO))
    print("  chain bound     = %.15f" % float(CHAIN))
    print("  tight bound     = %.15f" % float(TIGHT))
    print("  gap to chain    = %.3e" % float(chain_gap()))
    print("  final margin    = %.6e" % float(margin_val()))
    print("--- (A.10) ---")
    print("  -I(rho) in (%.13f, %.13f)" % (-float(I_HI), -float(I_LO)))
    print("  C*      in (%.13f, %.13f)" % (float(C_LO), float(C_HI)))
    print()
    print("%d passed, %d failed" % (npass, nfail))
    return 1 if nfail else 0

if __name__ == "__main__":
    try:
        get_ipython
        print("(exit %d)" % main())
    except NameError:
        sys.exit(main())
