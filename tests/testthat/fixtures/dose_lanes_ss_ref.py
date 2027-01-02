#!/usr/bin/env python3
# Regenerates dose_lanes_ss_ref.txt: as dose_lanes_ref.py, for a steady-state dose.  The periodic state is the fixed
# point of one interval, solved on numbers that carry their derivatives; the doses and stops still to come are events
# like all others.  Standard library only.
# usage: python3 dose_lanes_ss_ref.py > dose_lanes_ss_ref.txt
from dose_lanes_ref import Dm, J, ZERO, ONE, VAL, events_of, simulate, setup, emit, shapes

T = "5"                                # the time of the steady-state record
OBS = ["5.1", "5.9", "8.3", "11.7", "17.2", "19.4", "23.5"]
# what runs or stays from time 0 in the same compartment (not with a lag beyond T): 1 a bolus, 2 an infusion that is on at T
BOLUS = "50"
RATE, LEN = "15", "11"
# type, amt (of a fixed infusion: its rate), len
KINDS = {"bolus": ("bolus", "100", "0"), "fixedRate": ("fixedRate", "15", "3"), "fixedDur": ("fixedDur", "9", "4"),
         "modelRate": ("modelRate", "60", "0"), "modelDur": ("modelDur", "80", "0"),
         "constFixed": ("fixedRate", "15", "0"), "constModel": ("modelRate", "0", "0")}

def solve(M, b):
    n = len(b)
    M = [row[:] for row in M]
    b = b[:]
    for c in range(n):
        r = max(range(c, n), key=lambda i: abs(M[i][c].v))
        M[c], M[r], b[c], b[r] = M[r], M[c], b[r], b[c]
        for i in range(n):
            if i != c and not M[i][c].zero():
                f = M[i][c] / M[c][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
                b[i] = b[i] - f * b[c]
    return [b[i] / M[i][i] for i in range(n)]

def infusion(typ, amt, length, val):
    """the rate and the length of an infusion"""
    f, _, rate, dur = val
    a = J(Dm(amt))
    if typ == "fixedRate": return a, f * J(Dm(length))
    if typ == "fixedDur": return f * a, J(Dm(length))
    if typ == "modelRate": return rate, f * a / rate
    return f * a / dur, dur

def steady(model, kind, cmt, val, ii, adds):
    """the events of a steady-state record at T of doses every ii into cmt (ii 0: a constant infusion)"""
    typ, amt, length = KINDS[kind]
    n, t0, lag = model.n, J(Dm(T)), val[cmt][1]
    zero = [ZERO] * n
    unit = lambda v: [v if i == cmt else ZERO for i in range(n)]
    if ii == "0":                      # K x + b = 0; the infusion ends at the record, at its lagged time
        r = val[cmt][2] if typ == "modelRate" else J(Dm(amt))
        x = solve(model.K, unit(ZERO - r))
        return [(t0 + lag, "ss", cmt, (x, {}, adds), "ss")]
    period = J(Dm(ii))
    later = int(lag.v / period.v)      # whole intervals in the lag
    a = lag - J(later * period.v)      # where in an interval the doses fall
    f = val[cmt][0]
    events, running = [], {}
    if typ == "bolus":
        dose = f * J(Dm(amt))
        forced = model.flow(unit(dose), zero, period - a)
    else:
        r, L = infusion(typ, amt, length, val[cmt])
        forced = zero
        j = 0
        while a.v - j * period.v + L.v > 0:      # the infusion that starts at a - j ii, the part of it in [0, ii]
            start = a - J(j * period.v)
            stop = start + L
            if j > 0:                            # running at T
                running["past%d" % j] = (cmt, r)
                events.append((t0 + stop, "stop", cmt, r, "past%d" % j))
            s0 = start if start.v > 0 else ZERO
            s1 = stop if stop.v < period.v else period
            if s1.v > s0.v:
                z = model.flow(zero, unit(r), s1 - s0)
                forced = [u + v for u, v in zip(forced, model.flow(z, zero, period - s1))]
            j += 1
    cols = [model.flow([ONE if i == c else ZERO for i in range(n)], zero, period) for c in range(n)]
    x = solve([[(ONE if i == c else ZERO) - cols[c][i] for c in range(n)] for i in range(n)], forced)
    events.append((t0, "ss", cmt, (x, running, adds), "ss"))
    for j in range(later + 1):         # the doses up to the lag, the record's own last
        at = t0 + a + J(j * period.v)
        if typ == "bolus":
            events.append((at, "bolus", cmt, dose, "due%d" % j))
        else:
            events.append((at, "start", cmt, r, "due%d" % j))
            events.append((at + L, "stop", cmt, r, "due%d" % j))
    return events

def case(ncmt, oral, trans, th, kind, into, ii, adds, lag, prior):
    values = [list(v) for v in VAL]
    if lag: values[into][1] = lag
    model, val, lanes, x = setup(ncmt, oral, trans, th, [into], values)
    prior = 0 if lag and Dm(lag) >= Dm(T) else prior   # it would still be on its way at T
    before = [[], [("0", "bolus", into, BOLUS, "0")], [("0", "fixedRate", into, RATE, LEN)]][prior]
    events = events_of(before, val) + steady(model, kind, into, val, ii, adds)
    y = simulate(model, oral, events, OBS)
    emit("%d,%d,%d,%s,%d,%s,%d,%d" % (ncmt, oral, trans, kind, into, ii, adds, prior), x, lanes, y)

def main():
    print("# the case: ncmt,oral,trans,kind,compartment,ii,adds (ss = 2),prior (1 bolus, 2 infusion)")
    print("times;%s;%s;%s;%s;%s" % (T, ",".join(OBS), BOLUS, RATE, LEN))
    for name, (typ, amt, length) in KINDS.items():
        print("kind;%s;%s;%s;%s" % (name, typ, amt, length))
    print("val;" + ";".join(",".join(v) for v in VAL))
    # kind, ii, ss = 2 (a constant infusion is never one), lag (None: that of VAL), prior; 1.6 and 1.5 are shorter than
    # the infusion, 0.9 than half of it (two earlier ones run at T), 4.4 and 13.4 are lags longer than ii
    variants = [("bolus", "12", False, None, 1), ("modelRate", "12", False, None, 2), ("modelDur", "12", True, None, 2),
                ("fixedRate", "12", False, None, 1), ("fixedDur", "12", True, None, 1),
                ("constModel", "0", False, None, 2), ("modelRate", "1.6", False, None, 1),
                ("bolus", "12", True, None, 2), ("modelDur", "1.5", False, None, 1),
                ("constFixed", "0", False, None, 1), ("bolus", "12", False, "13.4", 0),
                ("modelRate", "4", True, "4.4", 1),
                ("modelRate", "0.9", False, None, 1)]
    # oral, ka, compartment dosed
    models = [(0, None, 0), (1, "1.3", 0), (1, "0.3", 1), (1, "1.3", 1), (1, "0.3", 0)]
    gaps = ["0", "1e-14", "1e-10", "1e-7", "1e-5", "5e-4", "7e-4", "1e-2"]
    i = 0
    for g in gaps:
        for ncmt, th in shapes(Dm(g)):
            for _ in range(2):
                oral, ka, into = models[i % len(models)]
                case(ncmt, oral, 2, th + ([ka] if oral else []), variants[i % len(variants)][0], into,
                     *variants[i % len(variants)][1:])
                i += 1
    # ka next to the rate of one compartment
    for g in ("0", "1e-8", "1e-3"):
        for kind, *rest in variants[:2]:
            case(1, 1, 2, ["0.3", 20, Dm("0.3") * (1 + Dm(g))], kind, 0, *rest)
    # rates far apart, in clearances and volumes: every variant
    th = ["2.1", "21", "3.3", "43", "0.9", "61"]
    for i, (kind, *rest) in enumerate(variants):
        ncmt, (oral, ka, into) = 1 + i % 3, models[i % len(models)]
        case(ncmt, oral, 1, th[:2 * ncmt] + ([ka] if oral else []), kind, into, *rest)

if __name__ == "__main__":
    main()
