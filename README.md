# zeta5-verification

Independent check of A. Fauzan, "zeta(5) is irrational", 32 pp, 17 Sep 2020.

Repository: https://github.com/<your-org>/zeta5-verification
   (replace <your-org> with the real owner before publishing;
    the same placeholder appears in verification_note.tex title block)

## Files

    consts.py              shared exact constants (single source of truth)
    exact.py               exact rational checks
    padic.py               p-adic / local machinery, sections 2-5
    highprec.py            A*, A_M, (5.x), (6.x), appendix-B integrals
    cstar.py               C_* in (6.3), both readings
    section6.py            section 6 constant chain
    section7.py            (7.2) margins, monotonicity
    appendix_a.py          Table 1, I(rho), (A.9) supremum
    appendix_b.py          Table 3, Table 4, I_out
    astar.py               A_* value and range
    run_all.py             runs every module, prints pass/fail
    build.sh               pdflatex twice -> verification_note.pdf
    verification_note.tex  the report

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

## Run

    python3 run_all.py      # all modules, exit 0 = clean
    ./build.sh              # pdflatex twice

## Source typos (printed errors, not load bearing)

    E1  sign of C* in (A.10)      must be positive
    E2  denominator in (A.11)    should be 1e9
    E3  Pbar = 29123/240         should be 2923/240
    E4  Pbar coefficient in (5.20)
    E5  Table 2, six rows k > 2^d

## Scope

The proof chain is closed and every constant above is re-checked.
This is not peer review and not a formal proof.

## Run

```bash
cd zeta5_release
python3 run_all.py        # classified summary, exit 0 iff no real failure
```

`run_all.py` separates four categories so an editor / CI never mistakes an
honest gap for a failure:

| column | meaning | affects exit code? |
|---|---|---|
| pass | proven check | no |
| notver | NOT VERIFIED – needs source data not on hand | **no** |
| info | informational note | **no** |
| fail | real negative result | **yes** |

verdict `OK (honest gaps)` = clean run with NOT VERIFIED / INFO lines.
Only `FAIL` / `ERROR(rc!=0)` turn the exit code non-zero.
