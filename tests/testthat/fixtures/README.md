# Test fixtures

## closed_form_mpmath.txt

High-precision reference values for the 1-3 compartment closed forms: the
central concentration, its first and second parameter derivatives, computed
from a matrix exponential of the compartment generator in mpmath at 60
digits.  One case per line:

`kind;params;t;ii;dur;value;grad;hess upper triangle (row-major);peripheral concentrations`

with a 100-unit dose, parameters `(CL, V[, Q, V2[, Q3, V3]][, KA])`.

Copied unchanged from FeRx (`ferx-core/tests/data/closed_form_mpmath.txt`,
commit 22d3184a00de59e2aa51f28327f06be00e4a45ef), MIT License,
Copyright (c) 2026 the FeRx core developer team.

## band_taylor_ref.txt

Reference values for rows of a step after a dose, in the confluence bands
(a short step, ka close to the elimination rate): the central concentration
and its derivatives in the parameters (CL, V, Q, V2, Q3, V3, KA, those the
model has) at 80 digits, from the Taylor series of the matrix exponential of
the compartment generator carried through a forward-mode dual number.  Made by
`band_taylor_ref.py` (standard library only).  One case per line:

`ncmt,oral,infusion;CL,V,Q,V2,Q3,V3,KA;t1;t2;value(t1);grad(t1);value(t2);grad(t2)`

with a bolus of 100 into the depot (or central) or an infusion of rate 50 into
the central compartment from time 0.

## coinciding_rates_ref.txt

Reference values where the rates of the compartment system coincide, nearly
coincide (relative distance 1e-1 to 1e-16), are 0, belong to negative micro
constants (real or complex) or lie far apart, and for one model in four time
units: the central concentration with its gradient and
Hessian at 90 digits, from the Taylor series of the matrix exponential on
numbers that carry both derivatives.  Made by `coinciding_rates_ref.py`
(standard library only); the last 150 are random models with constants of both
signs (fixed seed).  One case per line:

`ncmt,oral,trans,kind;parameters;t;value;grad;hess upper triangle (row-major)`

kind 0: from the amounts 100, 50, 25, ...; 1: infusion of rate 50 into the
central compartment; 2: steady state of a dose of 100 every 12, then t; 3:
steady state of an infusion of rate 50 for 2 every 12, then t.

## dose_lanes_ref.txt

Reference values for `linCmtAdjObs()` with estimated f(), alag(), rate() and
dur(): the central amount with its first and second derivatives in the slots and
the dose lanes, at 50 digits, on the close-rate grid (zero, equal and nearly
equal rates, both sides of the switch to double-double).  Made by
`dose_lanes_ref.py` (standard library only), which simulates the records one by
one on numbers that carry their derivatives.  The first lines give the record
sequences and the values of the dose parameters; then one case per line:

`ncmt,oral,trans,sequence,compartment;lane values;lanes;value per observation;grad (observation x lane, row-major);weighted Hessian upper triangle;weighted gradient of the Hessian`

## dose_lanes_ss_ref.txt

As `dose_lanes_ref.txt`, for a steady-state record: boluses, infusions shorter
and longer than the interval, constant infusions, `ss = 1` and `ss = 2`, and a
lag longer than the interval.  Made by `dose_lanes_ss_ref.py`, which solves the
periodic state as a fixed point and uses the simulator of `dose_lanes_ref.py`.
