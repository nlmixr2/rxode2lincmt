#!/usr/bin/env python3
# Regenerates coinciding_rates_ref.txt: the central concentration with its gradient and Hessian in the
# parameters at 90 digits where the rates of the compartment system coincide, nearly coincide, are 0, or
# lie far apart.  The matrix exponential is a Taylor series over steps with |A| h < 16, on numbers that carry
# their first and second derivatives; no rate is ever computed.
# usage: python3 coinciding_rates_ref.py > coinciding_rates_ref.txt
import random
from decimal import Decimal as Dm, getcontext
getcontext().prec = 90

class J:
    """a value with the gradient g and the Hessian h (upper triangle) in n parameters"""
    n = 0
    def __init__(s, v, g=None, h=None):
        s.v = Dm(v)
        s.g = g or [Dm(0)] * J.n
        s.h = h or [Dm(0)] * (J.n * (J.n + 1) // 2)
    def __add__(s, o):
        return J(s.v + o.v, [a + b for a, b in zip(s.g, o.g)], [a + b for a, b in zip(s.h, o.h)])
    def scale(s, c):
        return J(s.v * c, [a * c for a in s.g], [a * c for a in s.h])
    def __neg__(s): return s.scale(Dm(-1))
    def __sub__(s, o): return s + (-o)
    def __mul__(s, o):
        h, q = [], 0
        for i in range(J.n):
            for j in range(i, J.n):
                h.append(s.h[q] * o.v + s.v * o.h[q] + s.g[i] * o.g[j] + s.g[j] * o.g[i])
                q += 1
        return J(s.v * o.v, [a * o.v + s.v * b for a, b in zip(s.g, o.g)], h)
    def inv(s):
        r = 1 / s.v
        h, q = [], 0
        for i in range(J.n):
            for j in range(i, J.n):
                h.append(-r * r * s.h[q] + 2 * r * r * r * s.g[i] * s.g[j])
                q += 1
        return J(r, [-r * r * a for a in s.g], h)
    def __truediv__(s, o): return s * o.inv()

def micros(ncmt, trans, p):
    """v, k10, k12, k21, k13, k31"""
    z = J(0)
    if trans == 1:
        k = [p[0] / p[1], z, z, z, z]
        if ncmt > 1: k[1:3] = [p[2] / p[1], p[2] / p[3]]
        if ncmt > 2: k[3:5] = [p[4] / p[1], p[4] / p[5]]
        return [p[1]] + k
    if trans == 2:
        return [p[1], p[0]] + (p[2:2 * ncmt] + [z] * 4)[:4]
    a, b, bb = p[0], p[2], p[3]           # trans 11: alpha, 1 / A, beta, B
    v = (p[1].inv() + bb).inv()
    k21 = (p[1].inv() * b + bb * a) * v
    k10 = a * b / k21
    return [v, k10, a + b - k21 - k10, k21, z, z]

def flow(A, b, y, t):
    """y' = A y + b over t"""
    n = len(y)
    if t == 0: return y
    r = max(abs(x.v) for row in A for x in row) * 2 * t
    steps = int(r / 16) + 1
    h = t / steps
    for _ in range(steps):
        term, out = y, y
        for it in range(1, 170):
            nt = []
            for i in range(n):
                s = b[i] if it == 1 else J(0)
                for k in range(n):
                    if A[i][k] is not None and (A[i][k].v != 0 or any(A[i][k].g)): s = s + A[i][k] * term[k]
                nt.append(s.scale(h / it))
            term = nt
            out = [o + s for o, s in zip(out, term)]
        y = out
    return y

def solve(M, b):
    n = len(b)
    for c in range(n):
        r = max(range(c, n), key=lambda i: abs(M[i][c].v))
        M[c], M[r], b[c], b[r] = M[r], M[c], b[r], b[c]
        for i in range(n):
            if i != c:
                f = M[i][c] / M[c][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
                b[i] = b[i] - f * b[c]
    return [b[i] / M[i][i] for i in range(n)]

def case(ncmt, oral, trans, kind, th, dt):
    """kind 0: amounts 100, 50, 25, .. at the start; 1: rate 50 into central; 2: steady state of 100 every 12;
    3: steady state of rate 50 for 2 every 12"""
    J.n = 2 * ncmt + oral
    unit = lambda i: [Dm(int(i == j)) for j in range(J.n)]
    p = [J(repr(x), unit(i)) for i, x in enumerate(th)]
    v, k10, k12, k21, k13, k31 = micros(ncmt, trans, p)
    m, c = ncmt + oral, oral
    A = [[J(0) for _ in range(m)] for _ in range(m)]
    A[c][c] = -(k10 + k12 + k13)
    if ncmt > 1: A[c][c + 1], A[c + 1][c], A[c + 1][c + 1] = k21, k12, -k21
    if ncmt > 2: A[c][c + 2], A[c + 2][c], A[c + 2][c + 2] = k31, k13, -k31
    if oral: A[0][0], A[c][0] = -p[-1], p[-1]
    zero, rate = [J(0)] * m, [J(50 if i == c else 0) for i in range(m)]
    dt = Dm(repr(dt))
    y = [J(Dm(100) / 2 ** i) for i in range(m)] if kind == 0 else zero
    if kind > 1:
        z = [J(100 if i == 0 else 0) for i in range(m)] if kind == 2 else \
            flow(A, zero, flow(A, rate, zero, Dm(2)), Dm(10))
        P = [flow(A, zero, [J(int(i == j)) for i in range(m)], Dm(12)) for j in range(m)]
        y = solve([[J(int(i == j)) - P[j][i] for j in range(m)] for i in range(m)], z)
    y = flow(A, rate if kind == 1 or kind == 3 else zero, y, dt)
    r = y[c] / v
    f = lambda x: "%.20e" % x
    print(";".join(["%d,%d,%d,%d" % (ncmt, oral, trans, kind), ",".join(repr(x) for x in th), repr(float(dt)),
                    f(r.v), ",".join(f(x) for x in r.g), ",".join(f(x) for x in r.h)]), flush=True)

def main():
    sets = []
    for e in (0, 1e-1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-13, 1e-16):
        sets += [(2, 2, [.3, 20., 0., .3 * (1 + e)]),                       # k near k21 without exchange
                 (2, 2, [.3, 20., .3 * e, .3]),                             # the same through k12
                 (3, 2, [.3, 20., .3 * e, .3, .05, 1.1]),                   # the slow pair
                 (3, 2, [2., 20., .3 * e, 2. * (1 + e), .002, .01]),        # the fast pair
                 (3, 2, [.3, 20., .3 * e, .3 * (1 + e), .1 * e, .3])]       # all three
        if e: sets += [(3, 1, [2., 20., 3. * e, 40., e, 50.])]              # no peripheral exchange
    sets += [(2, 11, [.3, 20., .3, .02]), (2, 11, [.3, 20., .3 * (1 + 1e-6), .02]),
             (2, 1, [2., 20., 0., 40.]), (2, 1, [0., 20., 0., 40.]), (3, 1, [2., 20., 0., 40., 0., 50.]),
             (3, 1, [0., 20., 0., 40., 3., 50.]), (3, 1, [0., 20., 0., 40., 0., 50.]),
             (3, 1, [2., 20., 3., 40., 0., 50.]), (3, 1, [2., 20., 3., 30., 1., 10.]),
             (2, 2, [.3, 20., -.02, .4]), (2, 2, [.3, 20., -.05, .3])]      # complex rates
    for i, (ncmt, trans, th) in enumerate(sets):
        nograd = any(x == 0 for x in th)     # no steady state with an exchange or an elimination of 0
        case(ncmt, 0, trans, 0, th, 2.)
        case(ncmt, 1, trans, i % 2, th + [th[0] / th[1] if trans == 1 and th[0] > 0 else .3], 5.)
        if not nograd: case(ncmt, i % 2, trans, 2 + (i // 2) % 2, th + [1.1] * (i % 2), 1.)
    # the late phase of widely separated rates, and a depot that is long empty
    for th, dt in (([20., 3., 30., 20., .05, 500., 5.], 200.), ([20., 3., 30., 20., .05, 500., 50.], 40.),
                   ([10., 5., 20., 30., 5., 1000., 2.], 500.)):
        case(3, 1, 1, 0, th, dt)
    case(2, 1, 1, 0, [2., 20., 3., 40., 300.], 24.)
    signed_units()
    random_signs()

def signed_units():
    """negative micro constants (real and complex rates); one model in four time units; a close fast pair, late"""
    for th in ([.22, 20., -.005, .26, .05, .2], [.3, 20., -.01, .4, .1, .2], [-.05, 20., .2, .4, .1, .2],
               [.3, 20., .1, -.05, .1, .2], [.3, 20., .1, .4, .2, -.02], [.3, 20., -1e-12, .3, .05, 1.1]):
        case(3, 0, 2, 0, th, 5.)
        case(3, 1, 2, 1, th + [.7], 2.)
    for u in (1., 24., 86400., 1. / 365.):                   # a unit is 1 / u days
        case(3, 1, 1, 0, [20. / u, 30., 10. / u, 60., 2. / u, 900., 5. / u], 3. * u)
        case(3, 0, 1, 0, [20. / u, 30., 10. / u, 60., 2. / u, 900.], 83. * u)
        case(2, 1, 1, 0, [20. / u, 30., 10. / u, 60., 1.1 / u], 3. * u)
    case(3, 0, 2, 0, [2., 20., .05, 1.8, .01, .002], 40.)

def decays(ncmt, k10, k12=0., k21=1., k13=0., k31=0.):
    """no growing rate (Routh and Hurwitz): only then there is a steady state"""
    if ncmt == 1: return k10 > 0
    if ncmt == 2: return k10 + k12 + k21 > 0 and k10 * k21 > 0
    a, c = k10 + k12 + k21 + k13 + k31, k10 * k21 * k31
    return a > 0 and c > 0 and a * (k10 * (k21 + k31) + k21 * k31 + k12 * k31 + k13 * k21) > c

def random_signs():
    """micro constants of both signs, 1 to 3 compartments: rates that are positive, negative, 0 or complex"""
    case(2, 0, 2, 0, [.06305, 20., -1.37666, .08049], 2.98)                  # two growing rates
    case(2, 1, 2, 0, [-.3, 20., .01, -.2, .5], 5.)
    for e in (.1, 1e-2, 1e-4, 1e-8):                                         # a complex pair next to the real rate
        case(3, 0, 2, 0, [.20999, 20., -2.38983, 2.48229, .77028, 1.93682 * (1 + e)], .419)
    case(3, 0, 2, 0, [1.1158, 20., -.92472, .0089646, 0., .05], 4.)          # k13 = 0 and k31 the slowest rate
    case(2, 0, 2, 0, [3e-9, 20., -1e-10, 4e-9], 3e8)                         # any time unit
    r = random.Random(20261223)
    for i in range(150):
        ncmt, oral = 1 + min(i % 5, 2), i % 2
        k = [round((-1 if r.random() < .4 else 1) * 10 ** r.uniform(-1.5, .5), 4) for _ in range(2 * ncmt - 1)]
        if i % 11 == 10: k[r.randrange(len(k))] = 0.
        th = k[:1] + [20.] + k[1:] + ([round(10 ** r.uniform(-1, .5), 4)] if oral else [])
        ss = i % 3 == 2 and decays(ncmt, *k)
        case(ncmt, oral, 2, r.choice((2, 3)) if ss else i % 2, th, round(10 ** r.uniform(-1, .7), 3))

if __name__ == "__main__":
    main()
