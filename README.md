# Fauzan-Zeta5-Irrational-verification

Independent check of A. Fauzan, "zeta(5) is irrational", 32 pp, 17 September 2026.

Repository: https://github.com/laichunwing/Fauzan-Zeta5-Irrational-Verification

## Files

    exact.py               exact rational checks
    padic.py               p-adic / local machinery, sections 2-5
    highprec.py            A*, A_M, (5.x), (6.x), appendix-B integrals
    cstar.py               C_* in (6.3), both readings
    section6.py            section 6 constant chain
    section7.py            (7.2) margins, monotonicity
    appendix_a.py          Table 1, I(rho), (A.9) supremum
    appendix_b.py          Table 3, Table 4, I_out
    astar.py               A_* value and range

## Constants (all modules agree)

    A*      = 0.0131771            in (0, 1/50)
    Ubar    = -2733991/2000000    = -1.3669955
    M0      = -1329/200           = -6.645
    lam*M0  = -49173/8000         = -6.146625
    C*      = +2.6530359903       Reading B (3*lambda^2)
    I(rho)  = -2.126593445147     matches print to 11 digits
    (6.4)   = -1.3669955646       < Ubar, slack 4.5e-8
    (A.9)   = -6.650181213        < -6645002/10^6, margin 5.18e-3
    I_out   = 127751/96000        exact
    deg Q   = 37n                 exact

## Source typos (printed errors, not load bearing)

    E1  sign of C* in (A.10)      must be positive
    E2  denominator in (A.11)    should be 1e9
    E3  Pbar = 29123/240         should be 2923/240
    E4  Pbar coefficient in (5.20)
    E5  Table 2, six rows k > 2^d

## Scope

The proof chain is closed and every constant above is re-checked.
This is not peer review and not a formal proof.

verdict `OK (honest gaps)` = clean run with NOT VERIFIED / INFO lines.
Only `FAIL` / `ERROR(rc!=0)` turn the exit code non-zero.
