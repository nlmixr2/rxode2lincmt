#!/usr/bin/env python3
# Regenerates dose_lanes_ref.txt: the central amount of linCmtAdjObs() with estimated f(), alag(), rate() and dur(),
# with its first and second derivatives in the slots and the dose lanes, at 50 digits.  The records are simulated one
# by one on numbers that carry their derivatives; an event's time and an infusion's length are such numbers.  No rate
# of the system is ever computed and there is no jump rule.  Standard library only.
# usage: python3 dose_lanes_ref.py > dose_lanes_ref.txt
from decimal import Decimal as Dm, getcontext
getcontext().prec = 50

class J:
    """a value with the gradient g {i: v} and the Hessian h {(i, j): v}, i <= j"""
    __slots__ = ("v", "g", "h")
    def __init__(s, v, g=None, h=None):
        s.v = v if isinstance(v, Dm) else Dm(v)
        s.g = g or {}
        s.h = h or {}
    def __add__(s, o):
        g, h = dict(s.g), dict(s.h)
        for k, a in o.g.items(): g[k] = g.get(k, 0) + a
        for k, a in o.h.items(): h[k] = h.get(k, 0) + a
        return J(s.v + o.v, g, h)
    def scale(s, c):
        return J(s.v * c, {k: a * c for k, a in s.g.items()}, {k: a * c for k, a in s.h.items()})
    def __sub__(s, o): return s + o.scale(-1)
    def __mul__(s, o):
        g = {k: a * o.v for k, a in s.g.items()}
        for k, a in o.g.items(): g[k] = g.get(k, 0) + s.v * a
        h = {k: a * o.v for k, a in s.h.items()}
        for k, a in o.h.items(): h[k] = h.get(k, 0) + s.v * a
        for i, a in s.g.items():
            for j, b in o.g.items():
                k = (i, j) if i <= j else (j, i)
                h[k] = h.get(k, 0) + (2 * a * b if i == j else a * b)
        return J(s.v * o.v, g, h)
    def __truediv__(s, o):
        r = 1 / o.v
        h = {k: -r * r * a for k, a in o.h.items()}
        for i, a in o.g.items():
            for j, b in o.g.items():
                if i <= j: h[(i, j)] = h.get((i, j), 0) + 2 * r * r * r * a * b
        return s * J(r, {k: -r * r * a for k, a in o.g.items()}, h)
    def zero(s):
        return s.v == 0 and not any(s.g.values()) and not any(s.h.values())
    def size(s):
        return max([abs(s.v)] + [abs(a) for a in s.g.values()] + [abs(a) for a in s.h.values()])

ZERO, ONE = J(0), J(1)

def matmul(a, b):
    return [[sum((x * b[k][j] for k, x in enumerate(row) if not (x.zero() or b[k][j].zero())), ZERO)
             for j in range(len(b[0]))] for row in a]

def matadd(a, b):
    return [[x + y for x, y in zip(r, q)] for r, q in zip(a, b)]

class Model:
    """K of the mammillary system from its micro constants; P = exp(K h), Q = int_0^h exp(K s) ds"""
    def __init__(s, ncmt, oral, k10, ex, ka):
        n = ncmt + oral
        c = oral
        s.n = n
        K = [[ZERO] * n for _ in range(n)]
        if oral:
            K[0][0] = ZERO - ka
            K[1][0] = ka
        K[c][c] = K[c][c] - k10
        for p, (kout, kin) in enumerate(ex):
            i = c + 1 + p
            K[c][c] = K[c][c] - kout
            K[c][i] = kin
            K[i][c] = kout
            K[i][i] = ZERO - kin
        s.K = K
        s.cache = {}

    def prop(s, h):
        if h not in s.cache:
            n = s.n
            top = max(abs(x.v) for row in s.K for x in row) * 2 * h
            half = 0
            while top > 1:
                top /= 2
                half += 1
            d = h / (Dm(2) ** half)
            Kd = [[x.scale(d) for x in row] for row in s.K]
            eye = [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]
            term, P, Q = eye, eye, [[x.scale(d) for x in row] for row in eye]
            for it in range(1, 80):
                term = [[x.scale(Dm(1) / it) for x in row] for row in matmul(Kd, term)]
                P = matadd(P, term)
                Q = matadd(Q, [[x.scale(d / (it + 1)) for x in row] for row in term])
                if max(x.size() for row in term for x in row) < Dm("1e-44"): break
            for _ in range(half):
                Q = matadd(Q, matmul(P, Q))
                P = matmul(P, P)
            s.cache[h] = (P, Q)
        return s.cache[h]

    def deriv(s, y, b):
        return [r[0] + bi for r, bi in zip(matmul(s.K, [[v] for v in y]), b)]

    def flow(s, y, b, t):
        """y over the time t (a J): to t.v by the propagator, then the Taylor terms of the rest (its cube is 0)"""
        if t.v != 0:
            P, Q = s.prop(t.v)
            y = [r[0] + q[0] for r, q in zip(matmul(P, [[v] for v in y]), matmul(Q, [[v] for v in b]))]
        dt = J(0, t.g, t.h)
        if dt.zero(): return y
        f = s.deriv(y, b)
        ff = s.deriv(f, [ZERO] * s.n)
        half = (dt * dt).scale(Dm("0.5"))
        return [v + dt * a + half * c for v, a, c in zip(y, f, ff)]

def infusion(typ, f, a, length, rate, dur):
    """the rate and the length of an infusion record (its amount a, its length as written)"""
    if typ == "fixedRate": return a, f * J(Dm(length))
    if typ == "fixedDur": return f * a, J(Dm(length))
    if typ == "modelRate": return rate, f * a / rate
    return f * a / dur, dur

def events_of(records, val):
    """(time, kind, cmt, J, id of the record) of each record, unsorted"""
    events = []                        # (time, kind, cmt, J, id of the infusion)
    for no, (time, typ, cmt, amt, length) in enumerate(records):
        f, lag, rate, dur = val[cmt]
        t0 = J(Dm(time))
        if typ in ("reset", "off"):
            events.append((t0, typ, cmt, None, no))
            continue
        t = t0 + lag
        a = J(Dm(amt))
        if typ in ("bolus", "replace", "mult"):
            events.append((t, typ, cmt, f * a, no))
            continue
        r, L = infusion(typ, f, a, length, rate, dur)
        events.append((t, "start", cmt, r, no))
        events.append((t + L, "stop", cmt, r, no))
    return events

def simulate(model, oral, events, obs):
    """the central amount at each time of obs.  An event "ss" adds (or with adds false puts) the amounts of a
    periodic state and replaces the running infusions by those of its regimen"""
    events.sort(key=lambda e: e[0].v)
    times = sorted([e[0].v for e in events] + [Dm(o) for o in obs])
    meet = [float(a) for a, b in zip(times, times[1:]) if b - a < Dm("1e-6")]
    assert not meet, "two times meet at %s, no derivative" % meet
    n = model.n
    y, running, off, now, out = [ZERO] * n, {}, set(), ZERO, []

    def advance(to):
        nonlocal y, now
        b = [ZERO] * n
        for cmt, r in running.values(): b[cmt] = b[cmt] + r
        if off:                        # a turned-off compartment does not flow and the others see it empty
            assert all(cmt not in off for cmt, _ in running.values())
            K = model.K
            model.K = [[ZERO if i in off or j in off else K[i][j] for j in range(n)] for i in range(n)]
            # the others still lose what flows into it
            for i in range(n):
                if i not in off: model.K[i][i] = K[i][i]
            cache, model.cache = model.cache, {}
            y = model.flow(y, b, to - now)
            model.K, model.cache = K, cache
        else:
            y = model.flow(y, b, to - now)
        now = to

    queue = list(events)
    for o in obs:
        while queue and queue[0][0].v < Dm(o):
            t, kind, cmt, x, no = queue.pop(0)
            advance(t)
            if kind == "bolus":
                y[cmt] = y[cmt] + x
                off.discard(cmt)
            elif kind == "replace":
                y[cmt] = x
                off.discard(cmt)
            elif kind == "mult":
                y[cmt] = y[cmt] * x
                off.discard(cmt)
            elif kind == "start":
                running[no] = (cmt, x)
                off.discard(cmt)
            elif kind == "stop":
                running.pop(no, None)
            elif kind == "ss":
                amounts, infusions, adds = x
                y = [v + w for v, w in zip(y, amounts)] if adds else list(amounts)
                running = dict(infusions)      # rxode2 ends the running infusions, with ss = 2 too
                off.discard(cmt)
            elif kind == "off":
                y[cmt] = ZERO
                off.add(cmt)
                running = {k: v for k, v in running.items() if v[0] != cmt}
            else:
                y, running, off = [ZERO] * n, {}, set()
        advance(J(Dm(o)))
        out.append(y[oral])
    return out

# name: (observation times, records).  cmt "c" is the compartment the sequence doses
SEQS = {
    "infusions": ([".5", "2.3", "4.1", "7.7", "9.6", "14.6"],
                  [("0", "modelRate", "c", "60", "0"), ("1", "modelDur", "c", "80", "0"),
                   ("2.2", "fixedDur", "c", "9", "4"), ("3", "fixedRate", "c", "15", "3"),
                   ("8", "bolus", "c", "50", "0")]),
    "records": (["1.1", "3.6", "5.3", "7.7", "9.6", "11.4", "14.6"],
                [("0", "bolus", "c", "100", "0"), ("2", "modelRate", "c", "80", "0"),
                 ("4.5", "mult", "c", "0.6", "0"), ("7", "replace", "c", "30", "0"), ("9", "off", "c", "0", "0"),
                 ("10", "modelDur", "c", "60", "0"), ("12.2", "reset", 0, "0", "0"),
                 ("13", "bolus", "c", "50", "0")]),
    # both compartments, then the depot goes on while central is turned off
    "both": (["1.1", "2.9", "4.4", "6.1", "7.7", "9.6", "12.7"],
             [("0", "modelDur", 0, "60", "0"), ("1", "modelRate", 1, "60", "0"), ("2", "bolus", 0, "100", "0"),
              ("3", "fixedRate", 1, "15", "3"), ("7", "off", 1, "0", "0"), ("8", "bolus", 0, "40", "0"),
              ("11", "bolus", 1, "60", "0")]),
}
# f, alag, rate, dur of the depot (or the central compartment of an iv model) and of central after a depot
VAL = [(".7", ".35", "21", "1.7"), (".8", ".25", "17", "2.1")]

def resolve(name, oral, into):
    """the records of a sequence; into: the compartment "c" stands for"""
    return [(t, typ, into if c == "c" else c, a, L) for t, typ, c, a, L in SEQS[name][1]]

def setup(ncmt, oral, trans, th, dosed, values=VAL):
    """model, val[cmt] (f, lag, rate, dur), lanes (the slots, then those of every compartment dosed) and their values"""
    ns = 2 * ncmt + oral
    lanes = list(range(ns)) + [7 + 4 * c + k for c in dosed for k in range(4)]
    var = lambda v, i: J(Dm(v), {i: Dm(1)})
    p = [var(x, i) for i, x in enumerate(th)]
    val = [[J(Dm(x)) for x in row] for row in values[:1 + oral]]
    x = [Dm(t) for t in th]
    e = ns
    for c in dosed:
        for k in range(4):
            val[c][k] = var(values[c][k], e)
            x.append(Dm(values[c][k]))
            e += 1
    ka = p[ns - 1] if oral else None
    if trans == 1:                     # CL, V, Q, V2, Q3, V3
        k10 = p[0] / p[1]
        ex = [(p[2 * i] / p[1], p[2 * i] / p[2 * i + 1]) for i in range(1, ncmt)]
    else:                              # k, v, k12, k21, k13, k31
        k10 = p[0]
        ex = [(p[2 * i], p[2 * i + 1]) for i in range(1, ncmt)]
    return Model(ncmt, oral, k10, ex, ka), val, lanes, x

def emit(head, x, lanes, y):
    """one line: the case, lane values, lanes, y per observation, its gradient, weighted Hessian and weighted gradient"""
    m, nobs = len(lanes), len(y)
    # the weights of the test: exact in binary
    wH = [1 + Dm(o % 3) / 4 for o in range(nobs)]
    wA = [[1 + Dm((o + 2 * s) % 5) / 8 for s in range(m)] for o in range(nobs)]
    H = {(i, j): sum(w * v.h.get((i, j), 0) for w, v in zip(wH, y)) for i in range(m) for j in range(i, m)}
    sym = lambda v, i, j: v.h.get((i, j) if i <= j else (j, i), 0)
    P = [sum(wA[o][s] * sym(y[o], s, r) for o in range(nobs) for s in range(m)) for r in range(m)]
    f = lambda a: ",".join("%.16g" % float(v) for v in a)
    print(";".join([
        head, f(x), ",".join(str(lane) for lane in lanes),
        f(v.v for v in y), f(v.g.get(i, 0) for v in y for i in range(m)),
        f(H[(i, j)] for i in range(m) for j in range(i, m)), f(P)]), flush=True)

def case(ncmt, oral, trans, th, name, into):
    records = resolve(name, oral, into)
    dosed = sorted({c for _, typ, c, _, _ in records if typ not in ("reset", "off")})
    model, val, lanes, x = setup(ncmt, oral, trans, th, dosed)
    y = simulate(model, oral, events_of(records, val), SEQS[name][0])
    emit("%d,%d,%d,%s,%d" % (ncmt, oral, trans, name, into), x, lanes, y)

# rates of the k, v, k12, k21, k13, k31 parameterization that meet as g -> 0
def shapes(g):
    k = Dm("0.3")
    return [(2, [k, 20, 0, k * (1 + g)]),                              # k21 next to k10, no way there
            (2, [k, 20, k * g, k]),                                    # the two rates of an exchange that vanishes
            (3, [k, 20, k * g, k, Dm("0.05"), Dm("1.1")]),
            (3, [k, 20, k * g, k, Dm("0.2") * g, k])]                  # all three

def main():
    print("# seq;name;observation times;time,type,cmt,amt,len|...  (cmt -1: the one the case doses)")
    for name, (obs, records) in SEQS.items():
        print("seq;%s;%s;%s" % (name, ",".join(obs), "|".join(
            ",".join([t, typ, "-1" if c == "c" else str(c), a, L]) for t, typ, c, a, L in records)))
    print("val;" + ";".join(",".join(v) for v in VAL))
    # oral, ka (None: none), sequence, dosed compartment
    variants = [(0, None, "infusions", 0), (1, "1.3", "records", 0), (1, "0.3", "infusions", 1),
                (0, None, "records", 0), (1, "1.3", "both", 0), (1, "0.3", "records", 1),
                (1, "1.3", "infusions", 0), (1, "0.3", "both", 0)]
    # 5e-4 and 7e-4: the two sides of the switch to double-double (rates 5 % apart) of the shapes with k12 = k g
    gaps = ["0", "1e-14", "1e-10", "1e-7", "1e-5", "5e-4", "7e-4", "1e-2"]
    for gi, g in enumerate(gaps):
        for si, (ncmt, th) in enumerate(shapes(Dm(g))):
            for extra in (0, 4):
                oral, ka, name, into = variants[(gi + si + extra) % 8]
                case(ncmt, oral, 2, th + ([ka] if oral else []), name, into)
    # ka next to the rate of one compartment
    for g in ("0", "1e-8", "1e-3"):
        for name, into in (("records", 0), ("infusions", 0)):
            case(1, 1, 2, ["0.3", 20, Dm("0.3") * (1 + Dm(g))], name, into)
    # rates far apart, in clearances and volumes
    th = ["2.1", "21", "3.3", "43", "0.9", "61"]
    for ncmt in (1, 2, 3):
        case(ncmt, 1, 1, th[:2 * ncmt] + ["1.3"], "both", 0)
        case(ncmt, 0, 1, th[:2 * ncmt], "records", 0)

if __name__ == "__main__":
    main()
