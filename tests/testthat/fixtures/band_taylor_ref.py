#!/usr/bin/env python3
# Regenerates band_taylor_ref.txt: the central concentration and its parameter
# derivatives at 80 digits, from the Taylor series of the matrix exponential of
# the compartment generator carried through a forward-mode dual number (no
# rate differences, so no cancellation at any step or any ka/k10 gap).
# usage: python3 band_taylor_ref.py > band_taylor_ref.txt
import sys
from decimal import Decimal as Dm, getcontext
getcontext().prec = 80

class D:
    def __init__(s, v, d=0):
        s.v = Dm(v); s.d = Dm(d)
    def __add__(s, o):
        o = o if isinstance(o, D) else D(o)
        return D(s.v + o.v, s.d + o.d)
    __radd__ = __add__
    def __neg__(s): return D(-s.v, -s.d)
    def __sub__(s, o): return s + (-(o if isinstance(o, D) else D(o)))
    def __mul__(s, o):
        o = o if isinstance(o, D) else D(o)
        return D(s.v * o.v, s.v * o.d + s.d * o.v)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, D) else D(o)
        return D(s.v / o.v, (s.d * o.v - s.v * o.d) / (o.v * o.v))

def generator(ncmt, oral, p, ka):
    m = ncmt + oral
    A = [[D(0) for _ in range(m)] for _ in range(m)]
    c = oral
    CL, V = p[0], p[1]
    A[c][c] = -(CL / V)
    for k in range(1, ncmt):
        Q, Vp = p[2 * k], p[2 * k + 1]
        q = c + k
        A[c][c] = A[c][c] - Q / V
        A[q][c] = Q / V
        A[c][q] = Q / Vp
        A[q][q] = -(Q / Vp)
    if oral:
        A[0][0] = -ka
        A[c][0] = ka
    return A

def conc(ncmt, oral, thetas, j, inf, T):
    # thetas: CL, V, Q, Vp, Q2, Vp2, ka; j: index differentiated (or None)
    th = [D(x, 1 if (j is not None and i == j) else 0) for i, x in enumerate(thetas)]
    m = ncmt + oral
    A = generator(ncmt, oral, th[:2 * ncmt], th[6])
    n = m + 1
    M = [[A[i][k] if (i < m and k < m) else D(0) for k in range(n)] for i in range(n)]
    z = [D(0) for _ in range(n)]
    if inf:
        M[oral][m] = D(50)        # infusion into central
        z[m] = D(1)
    else:
        z[0] = D(100)             # bolus into depot (oral) or central
    Tt = D(T)
    term = z[:]; out = z[:]
    for it in range(1, 70):
        nt = [D(0) for _ in range(n)]
        for i in range(n):
            s = D(0)
            for k in range(n):
                s = s + M[i][k] * term[k]
            nt[i] = s * Tt / D(it)
        term = nt
        out = [out[i] + term[i] for i in range(n)]
    return out[oral] / th[1]

def main():
    dts = [1e-12, 1e-9, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1]
    gaps = [0.0, 1e-8, 1e-4, 1e-2, 1e-1]
    sets = {1: [2.0, 20.0, 0, 0, 0, 0], 2: [2.0, 20.0, 3.0, 40.0, 0, 0],
            3: [2.0, 20.0, 3.0, 40.0, 1.0, 80.0]}
    t1 = 0.05
    for ncmt in (1, 2, 3):
        for oral in (0, 1):
            for inf in (0, 1):
                for gap in (gaps if oral else [0.0]):
                    for dt in dts:
                        ka = 0.1 * (1 + gap) if oral else 0.0
                        th = sets[ncmt] + [ka]
                        idx = list(range(2 * ncmt)) + ([6] if oral else [])
                        T = t1 + dt
                        res = []
                        for tt in (t1, T):
                            val = conc(ncmt, oral, th, None, inf, tt).v
                            gr = [conc(ncmt, oral, th, j, inf, tt).d for j in idx]
                            res.append((val, gr))
                        f = lambda x: "%.30e" % x
                        print(";".join([
                            "%d,%d,%d" % (ncmt, oral, inf),
                            ",".join(repr(x) for x in th),
                            repr(t1), repr(T),
                            f(res[0][0]), ",".join(f(g) for g in res[0][1]),
                            f(res[1][0]), ",".join(f(g) for g in res[1][1])]))
main()
