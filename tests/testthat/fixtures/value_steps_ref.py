#!/usr/bin/env python3
# Regenerates value_steps_ref.txt: all amounts after one step (test-valueSteps.R) at 90 digits, from the
# Taylor series of the matrix exponential (coinciding_rates_ref.py).  Micro constants, both sides of the
# limits of the value formulas, short and long steps, rates far slower than the step, depot and central
# infusions and steady states.
# usage: python3 value_steps_ref.py > value_steps_ref.txt
import random
from coinciding_rates_ref import Dm, J, flow, solve

def case(ncmt, oral, kind, k, dt, y0=None, rate=None, tau=0., tinf=0.):
    """k = k10, k12, k21, k13, k31, ka.  kind 0: a step from y0; 2: steady state of a rate (depot, central)
    for tinf every tau; 3: steady state of 100 into the first compartment every tau"""
    J.n = 0
    m, c = ncmt + oral, oral
    k10, k12, k21, k13, k31, ka = [J(repr(x)) for x in k]
    A = [[J(0) for _ in range(m)] for _ in range(m)]
    A[c][c] = -(k10 + k12 + k13)
    if ncmt > 1: A[c][c + 1], A[c + 1][c], A[c + 1][c + 1] = k21, k12, -k21
    if ncmt > 2: A[c][c + 2], A[c + 2][c], A[c + 2][c + 2] = k31, k13, -k31
    if oral: A[0][0], A[c][0] = -ka, ka
    y0 = y0 or [0.] * m
    rate = rate or [0.] * (1 + oral)
    zero = [J(0)] * m
    b = [J(0)] * m
    for i, r in enumerate(rate): b[i] = J(repr(r))
    y = [J(repr(x)) for x in y0]
    if kind > 1:
        T, ti = Dm(repr(tau)), Dm(repr(tinf))
        z = [J(100 if i == 0 else 0) for i in range(m)] if kind == 3 else \
            flow(A, zero, flow(A, b, zero, ti), T - ti)
        P = [flow(A, zero, [J(int(i == j)) for i in range(m)], T) for j in range(m)]
        y = solve([[J(int(i == j)) - P[j][i] for j in range(m)] for i in range(m)], z)
        y = flow(A, zero, y, Dm(repr(dt)))
    else:
        y = flow(A, b, y, Dm(repr(dt)))
    j = lambda x: ",".join(repr(float(v)) for v in x)
    print(";".join(["%d,%d,%d" % (ncmt, oral, kind), j(k), j([dt, tau, tinf]), j(y0), j(rate),
                    ",".join("%.20e" % x.v for x in y)]), flush=True)

def main():
    # the cases of the two reviews of the first version
    for s in (2.5e-9, 2.5e-12):
        case(3, 0, 0, [1., 1., s, 1., .8 * s, 0.], 1., [100., 0., 0.])
    case(2, 1, 0, [1e-10, 1., 1., 0., 0., 1e-10], 1., rate=[1., 0.])
    case(2, 1, 2, [1., 1., 1e-17, 0., 0., 1e-17], 0., rate=[1., 0.], tau=1., tinf=1.)
    case(2, 1, 0, [1e-17, 5e-18, 1e-17, 0., 0., 1.], 1., [0., 0., 1e17])
    case(2, 0, 0, [1., .5, 1., 0., 0., 0.], 1e-12, rate=[1e12])
    case(3, 0, 0, [1., 1., 1., 1., 1., 0.], 9e-18, [0., 1., 0.])
    case(1, 0, 0, [1e-309, 0., 0., 0., 0., 0.], 1., rate=[1.])
    case(1, 0, 0, [1e-309, 0., 0., 0., 0., 0.], 0., rate=[1.])
    case(1, 0, 0, [1e-200, 0., 0., 0., 0., 0.], 1e-125, rate=[1e125])
    # two usual models and one with a fast absorption: steps on both sides of fast * t = 1 and gap * t = 0.1
    two = [.1, .075, .05, 0., 0.]
    three = [.1, .075, .05, .025, .01]
    for ncmt, kk in ((1, [.1, 0., 0., 0., 0.]), (2, two), (3, three)):
        for ka in (1., 4.):
            for oral in (0, 1):
                if ka > 1. and not oral: continue
                m = ncmt + oral
                k = kk + [ka if oral else 0.]
                y = [100. / 2 ** i for i in range(m)]
                for dt in (1e-6, .01, .11, .13, .2499, .2501, .999, 1.001, 4., 5.5, 12., 100.):
                    case(ncmt, oral, 0, k, dt, y)
                    case(ncmt, oral, 0, k, dt, rate=[0.] * oral + [50.])
                    if oral: case(ncmt, oral, 0, k, dt, rate=[50., 0.])
                for dt in (0., .5, 30.):
                    case(ncmt, oral, 3, k, dt, tau=12.)
                    case(ncmt, oral, 2, k, dt, rate=[0.] * oral + [50.], tau=12., tinf=2.)
                    if oral: case(ncmt, oral, 2, k, dt, rate=[50., 0.], tau=12., tinf=2.)
    # random rates over eight orders of magnitude
    r = random.Random(20261224)
    for i in range(150):
        ncmt, oral = 1 + i % 3, (i // 3) % 2
        k = [10 ** r.uniform(-6, 1) for _ in range(5)]
        k = k[:2 * ncmt - 1] + [0.] * (6 - 2 * ncmt) + [10 ** r.uniform(-3, 1) if oral else 0.]
        dt = 10 ** r.uniform(-4, 1.5)
        how = i % 4
        case(ncmt, oral, 0, k, dt, [100.] * (ncmt + oral) if how == 0 else None,
             None if how == 0 else [50.] + [0.] * oral if how == 1 else [0.] * oral + [50.] if how == 2 else
             [50.] * (1 + oral))

if __name__ == "__main__":
    main()
