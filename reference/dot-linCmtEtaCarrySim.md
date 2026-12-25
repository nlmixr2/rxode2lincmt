# Drive linCmtB()'s eta-space carry on one synthetic subject (test hook)

Solves the subject as
[`.linCmtHostSim()`](https://nlmixr2.github.io/rxode2lincmt/reference/dot-linCmtHostSim.md)
does (linCmtB(), AD Jacobian), then runs each pass of `passes` back to
back on the same subject, each re-running every record as rxode2's
output pass does and driving the carry with that pass's direction
layout. Only nonzero inputs are set, as the generated model does.

## Usage

``` r
.linCmtEtaCarrySim(
  t,
  doseCmt,
  doseAmt,
  doseRate,
  theta,
  ncmt,
  oral0,
  trans,
  passes
)
```

## Arguments

- t:

  record times (sorted)

- doseCmt:

  linCmt state receiving the record's dose (0 = depot when oral, else
  central), or -1 for an observation

- doseAmt:

  bolus amount (0 for none)

- doseRate:

  infusion rate change at the record (0 for none)

- theta:

  numeric matrix, one row of (p1, v1, p2, p3, p4, p5, ka) per record

- ncmt:

  number of compartments

- oral0:

  1 for a depot, else 0

- trans:

  parameterization code

- passes:

  list of direction layouts, each a list with `G` (7 \* 16, element
  `k*16 + a` is dp_k/deta_a for slot k of (p1, v1, p2, p3, p4, p5, ka at
  2\*ncmt)), `GG` (7 \* 16 \* 16, element `(k*16 + a)*16 + b` is
  d2p_k/deta_a deta_b; only `a <= b` is read) and optionally `F` (4
  \* 16) and `FF` (4 \* 16 \* 16), the same for each compartment's
  bioavailability. Each may instead hold one such block per record,
  record-major.

## Value

list with `val` (solve pass value per record) and `passes`, per pass a
list of `C1` (records x 16, dC/deta_a) and `C2` (records x 256, column
`a*16 + b` is d2C/deta_a deta_b); `inSolve` is the same list for the
first layout, driven by the solve's own calc_lhs pass
