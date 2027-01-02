#ifndef __LINCMTADJDOSE_H__
#define __LINCMTADJDOSE_H__
// The dosing records of one subject as a list of events and steps, and the one jump rule for all of them (doseJump()).
// An estimated f(), alag(), rate() or dur() is a lane next to the slots of the kernel
// (its kind and compartment, laneDose()).  When that parameter's derivative differs between the doses (a covariate or
// an occasion on alag(), an additive term), the lanes are directions instead, and each dosing record gives the weights
// d parameter / d direction (DoseBuild::weights()).
// One event moves the amounts and the infusion rates b at the time t:
//   x+ = (1 - drop) x- + d e_cmt,   b+ = b- + r,   with d, drop, r and t functions of the lanes of its compartment;
// between two events the amounts follow x' = K x + b, so a lane also enters through b while an infusion runs.
// A steady state is an event too (DoseSs): it adds the periodic state x = M x + r of one interval of its regimen, whose
// starts and stops are events and steps like all others.
#include "linCmtKernel.h"
#include "linCmtTape.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace lck {
  // lane codes >= LANE_DOSE: LANE_DOSE + 4 * compartment + kind
  enum { LANE_DOSE = 7, OBS_MAXQ = LANE_DOSE + 16 };
  // the most directions of a weighted list (DoseBuild::weights()), at least the 16 lanes of an unweighted one
  enum { DOSE_DIRS = 16 };
  enum { DOSE_F = 0, DOSE_LAG, DOSE_RATE, DOSE_DUR };
  inline int laneDose(int cmt, int kind) { return LANE_DOSE + 4 * cmt + kind; }

  // a dosing record: at, the segment it comes before; amt: the amount (bolus, replace, multiply, modeled rate or
  // duration) before f(), or the rate of a fixed infusion before f(); rate: the rate of a modeled infusion; on: the
  // start of the infusion a STOP ends (-1: none is running)
  struct DoseRec {
    enum { BOLUS, REPLACE, MULT, OFF, RESET, FIXED_RATE, FIXED_DUR, MODEL_RATE, MODEL_DUR, STOP, ON, ZERO_DUR,
           STEADY, PUSHED };                            // a steady state; a record that is part of one
    int at, type, cmt;
    double amt, rate;
    int on;
    double f = NAN;                                     // the f() the solve applied to it (NaN: not told)
    double time = NAN;                                  // when the solve has it (NaN: not told)
  };
  // What r does to the amount x of its compartment, x+ = keep x + d, given its f(): linear in f, for any number type
  template <class T> void doseMap(const DoseRec& r, const T& f, T& keep, T& d) {
    keep = T(1.0); d = T(0.0);
    switch (r.type) {
    case DoseRec::REPLACE: keep = T(0.0);
      // fall through
    case DoseRec::BOLUS: case DoseRec::ZERO_DUR: d = f * r.amt; break;
    case DoseRec::MULT: keep = f * r.amt; break;
    case DoseRec::OFF: keep = T(0.0);
      // fall through
    case DoseRec::ON: d = T(r.amt); break;              // an initial amount, or nothing
    }
  }
  // a steady state: equal doses r at (the time of its record) + lag - k ii, k = 0, 1, ...
  struct SsDose {
    DoseRec r;
    double ii = 0.0, lag = 0.0, len = 0.0;              // len: of an infusion; 0: a bolus
    // lagged: the record's own dose is a later record of the table; adds: to what is there (ss = 2)
    bool lagged = false, constant = false, adds = false;
    int reps = 0;                                       // > 0: the solve stopped after that many intervals
  };
  // two times that are one but for rounding
  inline bool sameTime(double a, double b) { return std::fabs(a - b) <= 1e-10 * (1.0 + std::fabs(a)); }
  struct DoseEv {
    int cmt = 0, n = 0, rec = -1;                       // rec: DoseRec::at
    double time = 0.0;                                  // on the solve's clock (DoseBuild::tell())
    int lane[DOSE_DIRS] = {0};                          // the lanes that move this event
    double d = 0.0, drop[4] = {0.0, 0.0, 0.0, 0.0};
    // first derivatives: time, d and the kept share 1 - drop
    double t1[DOSE_DIRS] = {0.0}, d1[DOSE_DIRS] = {0.0}, m1[DOSE_DIRS] = {0.0};
    double t2[4][4] = {{0.0}};                          // second derivatives of the time (d, drop linear), n <= 4
    int b0 = 0, b1 = 0;                                 // the rates before and after (DoseSeq::rate)
    bool drops = false;                                 // any drop
    bool zeroDur = false;                               // a modeled infusion of length 0 (DoseRec::ZERO_DUR)
    int idle = 0;                                       // no infusion runs behind it (bit 0 into the depot, 1 central)
    int off0 = 0, off1 = 0;                             // turned off before and after (bit 0 depot, 1 central; STILL)
  };
  enum { STILL = 4 };                                   // nothing flows
  // a steady state (ss: its number, -1 without), the events [e0, e1), then a step of dt at rates b
  struct DoseSeg { double dt = 0.0; int b = 0, e0 = 0, e1 = 0, ss = -1, off = 0; };
  // A constant infusion is steady over an interval of any length; over a short one a compartment without exchange
  // (q = 0) stays as empty as it is
  constexpr double CONSTANT_II = 1e-12;
  // The periodic state of an interval of length ii, the steps [c0, c1) of DoseSeq::cyc, taken on by the steps [c1, c2)
  // (none in a list with dose lanes), is added to the amounts; what it replaces has been dropped before.  arrive: the
  // event that moves it in time (-1: none).  reps > 0: rxode2 made that many intervals from the amounts the record
  // found, after the steps [lead, c0), and stopped; they give the state then (and with replaces what the record found
  // goes after that)
  struct DoseSs {
    double ii = 0.0;
    int lead = 0, c0 = 0, c1 = 0, c2 = 0, arrive = -1;
    int reps = 0;
    bool replaces = false, constant = false, depot = false;  // depot: central is off, nothing but the depot
  };

  struct DoseSeq {
    int mk = 0, m = 0;                                  // kernel lanes (first), all lanes
    std::vector<DoseSeg> seg, cyc;                      // cyc: the intervals of the steady states
    std::vector<DoseEv> ev;
    std::vector<DoseSs> ss;
    bool iterated = false;                              // rxode2 came to one of them by iteration, to its tolerance
    // sets of rates: value, lanes, pairs of lanes; each (depot, central)
    std::vector<double> rb;
    size_t width() const { return 2 * (size_t)(1 + (m - mk) + (m - mk) * (m - mk)); }
    const double *rate(int i) const { return &rb[(size_t)i * width()]; }
    static bool any(const double *r) { return r[0] != 0.0 || r[1] != 0.0; }
    static const double *r1(const double *b, int z) { return b + 2 * (1 + z); }
    const double *r2(const double *b, int z, int y) const { return b + 2 * (1 + (m - mk) * (1 + z) + y); }
  };

  // the records of a solve without an estimated dose parameter (their doses and rates hold f(), lag and length): events
  // without lanes.  row[k]: the step that record k ends with
  class RecSeq {
    DoseSeq& q;
    void event(int cmt, double d, const double *drop = nullptr) {
      q.ev.emplace_back();
      DoseEv& e = q.ev.back();
      e.cmt = cmt; e.d = d; e.drops = drop != nullptr;
      if (drop) std::copy(drop, drop + 4, e.drop);
    }
    // the events so far that no step has yet, then dt at the rates (depot, central)
    void step(double dt, double rd, double rc, int off, std::vector<DoseSeg>& to) {
      DoseSeg s;
      s.dt = dt; s.b = (int)(q.rb.size() / 2); s.off = off & 3; s.e0 = first; s.e1 = first = (int)q.ev.size();
      s.ss = ss; ss = -1;
      q.rb.push_back(rd); q.rb.push_back(rc);
      to.push_back(s);
    }
    void stage(const Stage& s, int cmt, int off, std::vector<DoseSeg>& to) {
      if (s.d != 0.0) event(cmt, s.d);
      step(s.dt, s.b[0], s.b[1], off, to);
    }
    // the interval of a closed form: a bolus; an infusion, with those of it that always overlap; a constant one
    static std::vector<Stage> closed(const Rec& r) {
      if (r.ss == 1) return {Stage{r.tau, {0.0, 0.0}, r.amt}};
      if (r.ss == 3) return {Stage{CONSTANT_II, {r.rd, r.rc}, 0.0}};
      const double n = r.tau > 0.0 && r.tinf > r.tau ? std::floor(r.tinf / r.tau) : 0.0, rest = r.tinf - n * r.tau;
      return {Stage{rest, {(n + 1.0) * r.rd, (n + 1.0) * r.rc}, 0.0},
              Stage{std::max(r.tau - rest, 0.0), {n * r.rd, n * r.rc}, 0.0}};
    }
    // the steady state of r and the way from there to its record; what it replaces goes first
    void steady(const Rec& r) {
      static const double all[4] = {1.0, 1.0, 1.0, 1.0};
      const bool iterated = !r.cyc.empty(), keeps = r.carry || r.reps > 0;
      if (!keeps || hasDrop(r)) event(r.cmt, 0.0, keeps ? r.drop : all);
      step(0.0, 0.0, 0.0, 0, q.seg);
      ss = cycle(r, iterated);
    }
    // its periodic state and the way from there
    int cycle(const Rec& r, bool iterated) {
      DoseSs k;
      k.constant = r.ss == 3 && !iterated;
      k.ii = k.constant ? CONSTANT_II : r.tau;
      k.depot = r.off == OFF_SS;
      k.reps = r.reps;
      k.replaces = r.reps > 0 && !r.carry;
      k.lead = (int)q.cyc.size();
      for (const Stage& s : r.lead) stage(s, r.cmt, 0, q.cyc);
      k.c0 = (int)q.cyc.size();
      for (const Stage& s : iterated ? r.cyc : closed(r)) stage(s, r.cmt, 0, q.cyc);
      k.c1 = (int)q.cyc.size();
      if (r.ss == 1 && !iterated) event(r.cmt, r.amt);  // the closed form is the state right after the bolus
      for (const Stage& s : r.tail) stage(s, r.cmt, r.off, q.cyc);
      if (first < (int)q.ev.size()) step(0.0, 0.0, 0.0, 0, q.cyc);
      k.c2 = (int)q.cyc.size();
      q.ss.push_back(k);
      return (int)q.ss.size() - 1;
    }
    int first = 0, ss = -1;

  public:
    RecSeq(const std::vector<Rec>& R, int nSlot, DoseSeq& s, std::vector<int>& row) : q(s) {
      q.mk = q.m = nSlot;
      q.seg.clear(); q.cyc.clear(); q.ev.clear(); q.ss.clear(); q.rb.clear();
      row.resize(R.size());
      for (size_t k = 0; k < R.size(); ++k) {
        const Rec& r = R[k];
        if (r.ss != 0) {
          steady(r);
        } else {
          if (hasDrop(r) || r.amt != 0.0) event(r.cmt, r.amt, hasDrop(r) ? r.drop : nullptr);
          for (int i = 0; i < TAPE_N; ++i) if (r.more[i] != 0.0) event(i, r.more[i]);
        }
        step(r.dt, r.rd, r.rc, r.off, q.seg);
        row[k] = (int)q.seg.size() - 1;
      }
    }
  };

  // x+(t) = D x-(t) + d at the time t of the event; at a fixed time next to it, with f the flow on either side,
  //   T_s+ = D (T_s- + t_s f-) + D_s x- + d_s - t_s f+
  // o: the coordinates of an amount vector X (flow, hold, drop, add1, amount, axpy); T: its derivatives in the m lanes.
  // A turned-off compartment does not flow, and the others see it empty (hold() zeroes its coordinates).
  // One set of parameters serves both sides: a covariate changes them at a time of the data (rxode2 keeps the data time
  // of a lagged dose as a record), never at the moving time of an event.
  template <class X, class Ops> X flowOff(const Ops& o, X x, const double *b, int off) {
    if (off) o.hold(off, x);
    X f = o.flow(x, b);
    if (off) o.hold(off, f);
    return f;
  }
  template <class X, class Ops>
  void doseJump(const DoseEv& e, const double *b0, const double *b1, int m, X& x, X *T, const Ops& o) {
    if (e.n == 0) {                                     // no estimated parameter moves it: D x + d alone
      if (e.drops) for (int s = 0; s < m; ++s) o.drop(e, T[s]);
      if (e.drops) o.drop(e, x);
      if (e.d != 0.0) o.add1(e.d, e.cmt, x);
      return;
    }
    const X x0 = x;
    const X f0 = flowOff(o, x, b0, e.off0);
    for (int i = 0; i < e.n; ++i) o.axpy(e.t1[i], f0, T[e.lane[i]]);
    o.drop(e, x);
    o.add1(e.d, e.cmt, x);
    const X f1 = flowOff(o, x, b1, e.off1);
    for (int s = 0; s < m; ++s) o.drop(e, T[s]);
    for (int i = 0; i < e.n; ++i) {
      X& t = T[e.lane[i]];
      o.add1(e.d1[i] + e.m1[i] * o.amount(e.cmt, x0), e.cmt, t);
      o.axpy(-e.t1[i], f1, t);
    }
  }

  class DoseBuild {
    DoseSeq& q;
    const int oral;
    bool has[4][4];                                     // [compartment][kind] is estimated
    double val[4][4];
    const int nz;                                       // dose lanes, or directions
    std::vector<double> w;                              // [compartment][kind][nz]: d parameter / d lane
    // w: the weights of the record that started the infusion
    struct Inf { bool on = false; int cmt = 0; double r = 0.0, r1[4], r2[4][4], t1[4], t2[4][4], t0 = 0.0, F = 1.0;
                 std::vector<double> w;
                 int reread = -1;                        // a modeled infusion: DOSE_RATE or DOSE_DUR
                 double n = 1.0, every = 0.0; };         // n equal ones, t0 the oldest's, the next `every` later
    std::vector<Inf> inf;                               // per record: the infusion it started
    int cur = 0;                                        // the running rates
    double clock = 0.0;
    double shift = 0.0;                                 // the solve's clock less this one (tell())
    int held = 0;                                       // turned-off compartments (DoseEv::off0)
    int first = 0, ssNext = -1;                         // of the next step: its first event, its steady state
    // the starts and stops of steady states still to come: r at the time `at` and n - 1 more, ii apart
    struct Due { double at, len; DoseRec r; double ii, n; };
    std::vector<Due> due;
    int bit(int cmt) const { return oral && cmt == 0 ? 1 : (cmt == oral ? 2 : 0); }
    // relative: the lanes of f(), rate() and dur() are derivatives in the logarithm, each dose with its own value, so a
    // parameter that changes between the doses by a factor needs no more than its relative derivative
    const bool relative;

    static int lead(const int *lane, int m) {           // the kernel's lanes
      int k = 0;
      while (k < m && lane[k] < LANE_DOSE) ++k;
      return k;
    }
    const double *weightsOf(int cmt) const { return w.data() + (size_t)(4 * nz) * cmt; }
    // the sum over the four kinds of v times their weight in direction z; false: none moves with z
    bool along(const double *wc, int z, const double *v, double& out) const {
      bool any = false;
      out = 0.0;
      for (int i = 0; i < 4; ++i) {
        const double a = wc[(size_t)i * nz + z];
        if (a == 0.0) continue;
        any = true;
        out += a * v[i];
      }
      return any;
    }
    double along2(const double *wc, int z, int y, const double (*v)[4]) const {
      double row[4], out = 0.0;
      for (int i = 0; i < 4; ++i) along(wc, y, v[i], row[i]);
      along(wc, z, row, out);
      return out;
    }

    // one more set of rates, the running one plus sign times the infusion
    void addRate(const Inf& f, double sign) {
      const size_t width = q.width();
      const std::vector<double> old(q.rate(cur), q.rate(cur) + width);
      cur = (int)(q.rb.size() / width);
      q.rb.insert(q.rb.end(), old.begin(), old.end());
      double *b = &q.rb[(size_t)cur * width];
      const int c = oral && f.cmt == 0 ? 0 : 1;
      b[c] += sign * f.r;
      for (int z = 0; z < nz; ++z) {
        double v = 0.0;
        if (!along(f.w.data(), z, f.r1, v)) continue;
        b[2 * (1 + z) + c] += sign * v;
        for (int y = 0; y < nz; ++y) b[2 * (1 + nz * (1 + z) + y) + c] += sign * along2(f.w.data(), z, y, f.r2);
      }
    }
    // the rate and the length of an infusion as functions of (f, lag, rate, dur)
    Inf start(const DoseRec& r) const {
      Inf f;
      f.on = true; f.cmt = r.cmt; f.t0 = clock; f.F = val[r.cmt][DOSE_F];
      f.w.assign(weightsOf(r.cmt), weightsOf(r.cmt) + 4 * nz);
      std::fill(f.r1, f.r1 + 4, 0.0); std::fill(&f.r2[0][0], &f.r2[0][0] + 16, 0.0);
      std::fill(f.t1, f.t1 + 4, 0.0); std::fill(&f.t2[0][0], &f.t2[0][0] + 16, 0.0);
      f.t1[DOSE_LAG] = 1.0;
      const double F = val[r.cmt][DOSE_F], R = r.rate, D = val[r.cmt][DOSE_DUR];
      if (r.type == DoseRec::FIXED_RATE) f.r = r.amt;   // the length f (table's length): see stop()
      if (r.type == DoseRec::FIXED_DUR) { f.r = F * r.amt; f.r1[DOSE_F] = r.amt; }
      if (r.type == DoseRec::MODEL_RATE) {              // length f amt / rate
        f.reread = DOSE_RATE;
        f.r = R; f.r1[DOSE_RATE] = 1.0;
        f.t1[DOSE_F] = r.amt / R; f.t1[DOSE_RATE] = -F * r.amt / (R * R);
        f.t2[DOSE_F][DOSE_RATE] = f.t2[DOSE_RATE][DOSE_F] = -r.amt / (R * R);
        f.t2[DOSE_RATE][DOSE_RATE] = 2.0 * F * r.amt / (R * R * R);
      }
      if (r.type == DoseRec::MODEL_DUR) {               // rate f amt / dur
        f.reread = DOSE_DUR;
        f.r = R; f.t1[DOSE_DUR] = 1.0;
        const double dr = has[r.cmt][DOSE_DUR] ? r.amt / D : R / F;
        f.r1[DOSE_F] = dr; f.r1[DOSE_DUR] = -R / D;
        f.r2[DOSE_F][DOSE_DUR] = f.r2[DOSE_DUR][DOSE_F] = -dr / D;
        f.r2[DOSE_DUR][DOSE_DUR] = 2.0 * R / (D * D);
      }
      if (relative) {                                   // first order only
        const double by[4] = {F, 1.0, R, D};
        for (int i = 0; i < 4; ++i) { f.r1[i] *= by[i]; f.t1[i] *= by[i]; }
      }
      return f;
    }
    // the derivatives per kind as those of the lanes; wc: the weights of the record's compartment
    void lanes(DoseEv& e, const double *wc, const double *t1, const double (*t2)[4], const double *d1,
               const double *m1) const {
      for (int z = 0; z < nz; ++z) {
        double t = 0.0, d = 0.0, m = 0.0;
        if (!along(wc, z, t1, t)) continue;
        along(wc, z, d1, d); along(wc, z, m1, m);
        const int k = e.n++;
        e.lane[k] = q.mk + z;
        e.t1[k] = t; e.d1[k] = d; e.m1[k] = m;
      }
      if (!t2 || e.n > 4) return;
      for (int k = 0; k < e.n; ++k)
        for (int l = 0; l < e.n; ++l) e.t2[k][l] = along2(wc, e.lane[k] - q.mk, e.lane[l] - q.mk, t2);
    }
    // the f() record r got in the solve, and the length of a modeled duration, which it gives
    void applied(const DoseRec& r) {
      if (std::isnan(r.f) || r.type == DoseRec::STOP) return;
      val[r.cmt][DOSE_F] = r.f;
      if (r.type == DoseRec::MODEL_DUR) val[r.cmt][DOSE_DUR] = r.f * r.amt / r.rate;
    }
    void off(int cmt) {                                 // the infusions into cmt (-1: all) end without a stop
      for (Inf& f : inf) if (f.on && (cmt < 0 || f.cmt == cmt)) { addRate(f, -f.n); f.on = false; }
    }
    int idle() const {
      int bits = 3;
      for (const Inf& f : inf) if (f.on) bits &= oral && f.cmt == 0 ? ~1 : ~2;
      return bits;
    }
    // the compartments on and off after record r
    void turn(const DoseRec& r) {
      if (r.type == DoseRec::OFF) held |= bit(r.cmt);
      else if (r.type == DoseRec::RESET) held = 0;              // rxode2 turns every compartment on at a reset
      else if (r.type != DoseRec::STOP) held &= ~bit(r.cmt);    // and a dose its own
    }
    // what of a stop's time depends on the solved length of the infusion of type (relative: in the logarithms)
    void stopTimes(Inf& f, int type, double F) const {
      const double len = clock - f.t0;
      if (type == DoseRec::FIXED_RATE) f.t1[DOSE_F] = len / (relative ? 1.0 : F);
      if (type != DoseRec::MODEL_RATE) return;          // length f amt / rate, f() possibly fixed, without a lane
      f.t1[DOSE_RATE] = relative ? -len : -len / f.r;
      f.t2[DOSE_RATE][DOSE_RATE] = 2.0 * len / (f.r * f.r);
    }
    void zeroDur(DoseEv& e, const double *wc, const double *d1) const {
      static const double none[4] = {0.0, 0.0, 0.0, 0.0};
      const double half[4] = {0.0, 1.0, 0.0, relative ? 0.0 : 0.5};
      e.zeroDur = true;
      lanes(e, wc, half, nullptr, d1, none);
    }
    // the end of the infusion r.on started
    void stopOf(const DoseRec& r, DoseEv& e) {
      static const double none[4] = {0.0, 0.0, 0.0, 0.0};
      if (r.on < 0 || !inf[r.on].on) return;
      Inf f = inf[r.on];
      Inf &left = inf[r.on];                            // the oldest of n equal ones stops
      left.on = (left.n -= 1.0) > 0.0;
      left.t0 += left.every;
      stopTimes(f, kind[r.on], f.F);
      addRate(f, -1.0);
      lanes(e, f.w.data(), f.t1, f.t2, none, none);
    }

    // Where in [0, ii) the regimen's doses fall after the record, to tol: just before ii counts as just before 0
    static double phase(const SsDose& p, double t, double tol) {
      t = std::fmod(t, p.ii);
      return t >= p.ii - tol ? t - p.ii : t;
    }
    static double tolOf(const SsDose& p) { return 1e-10 * (1.0 + p.ii); }
    // the regimen from now on: `starts` doses, and the infusions that run already (as one, each with its stop)
    void schedule(const SsDose& p, double starts) {
      const double tol = tolOf(p), at = phase(p, p.lag, tol), last = p.len + at - p.ii;  // the stop of the youngest
      if (starts > 0.0) due.push_back(Due{clock + std::max(at, 0.0), p.len, p.r, p.ii, starts});
      if (!(p.len > 0.0) || last < -tol) return;
      const double end = phase(p, last, tol), n = std::floor((last - end) / p.ii + 0.5) + 1.0;
      DoseRec stop = p.r;
      stop.type = DoseRec::STOP; stop.on = (int)inf.size();
      running(p.r, p.len - end, n, p.ii);
      due.push_back(Due{clock + end, 0.0, stop, p.ii, n});
    }
    // the steps and events of one interval, from its own clock and rates; k: where they are
    void interval(const SsDose& p, DoseSs& k) {
      const int cur0 = cur, held0 = held;
      const double clock0 = clock, end = p.constant ? CONSTANT_II : p.ii;
      const size_t n = inf.size();
      std::vector<Due> later;
      later.swap(due);
      cur = 0; held = 0; clock = 0.0;
      k.lead = k.c0 = (int)q.cyc.size(); k.ii = end; k.constant = p.constant;
      if (p.constant) running(p.r, 0.0, 1.0, 0.0);
      else schedule(p, 1.0);
      DoseRec r;
      for (double t; (t = nextDue()) < end - tolOf(p);) {
        if (t > clock) step(t - clock, q.cyc);
        while (isDue(r)) event(r);
      }
      step(end - clock, q.cyc);
      k.c1 = k.c2 = (int)q.cyc.size();
      due.swap(later);
      inf.resize(n); kind.resize(n);
      cur = cur0; held = held0; clock = clock0;
    }
    // an infusion that started `age` ago, in a state that holds it already (a steady state); one record, as event().
    // n: that many equal ones as one, each `every` younger than the one before; each has its stop
    void running(const DoseRec& r, double age, double n, double every) {
      static const double none[4] = {0.0, 0.0, 0.0, 0.0};
      Inf f = start(r);
      f.t0 = clock - age;
      f.n = n;
      f.every = every;
      DoseEv e;                                         // of the rates alone
      e.cmt = r.cmt; e.rec = r.at; e.b0 = cur; e.off0 = e.off1 = held;
      addRate(f, n);
      e.b1 = cur;
      lanes(e, f.w.data(), none, nullptr, none, none);
      q.ev.push_back(e);
      inf.push_back(f);
      kind.push_back(r.type);
    }
    void step(double dt, std::vector<DoseSeg>& to) {
      DoseSeg s;
      s.dt = dt; s.b = cur; s.off = held; s.e0 = first; s.e1 = first = (int)q.ev.size();
      s.ss = ssNext;
      ssNext = -1;
      to.push_back(s);
      clock += dt;
    }

  public:
    // lane, value: the subject's lanes and the values of the dose parameters among them.  dirs > 0: the m = dirs
    // lanes are directions, every parameter moves with them by weights(), and no derivative is in the logarithm.
    DoseBuild(DoseSeq& s, int oral_, const int *lane, const double *value, int m, bool relative_ = false, int dirs = 0)
      : q(s), oral(oral_), nz(dirs > 0 ? dirs : m - lead(lane, m)), relative(relative_ && dirs == 0) {
      q.m = m; q.mk = m - nz;
      w.assign((size_t)16 * nz, 0.0);
      for (int c = 0; c < 4; ++c)
        for (int k = 0; k < 4; ++k) { has[c][k] = dirs > 0; val[c][k] = k == DOSE_F ? 1.0 : 0.0; }
      for (int e = q.mk; dirs == 0 && e < m; ++e) {
        const int l = lane[e] - LANE_DOSE;
        has[l / 4][l % 4] = true; val[l / 4][l % 4] = value[e];
        w[(size_t)l * nz + e - q.mk] = 1.0;
      }
      q.rb.assign(q.width(), 0.0);
    }
    // d parameter / d direction of the next record into cmt: p[kind * DOSE_DIRS + direction]
    void weights(int cmt, const double *p) {
      for (int k = 0; k < 4; ++k)
        std::copy(p + k * DOSE_DIRS, p + k * DOSE_DIRS + nz, w.begin() + (size_t)(4 * cmt + k) * nz);
    }
    double weight(int cmt, int kind, int z) const { return weightsOf(cmt)[(size_t)kind * nz + z]; }
    // rxode2 re-reads a modeled rate() or dur() at each data record while the infusion runs (rxode2#1586), this list
    // keeps the start's.  p: the weights of such a record, as weights() takes them, all compartments.  true: they
    // differ from those of a running infusion, so its derivatives are not the solve's, even where the rates are equal
    bool rereads(const double *p) const {
      for (const Inf& f : inf) {
        if (!f.on || f.reread < 0) continue;
        const double *a = f.w.data() + (size_t)f.reread * nz, *b = p + (size_t)(4 * f.cmt + f.reread) * DOSE_DIRS;
        if (!std::equal(a, a + nz, b)) return true;
      }
      return false;
    }
    double now() const { return clock; }
    // The next record is at the time t of the solve (NaN: not told).  The steps alone do not give it: the tape has no
    // row for the interval up to a record that leaves nothing of the amounts
    void tell(double t) { if (!std::isnan(t)) shift = t - clock; }
    const double *rateNow() const { return q.rate(cur); }
    // The steady state p of a record: what is there goes unless p adds to it, the infusions end with their stops, and
    // the periodic state comes in (DoseSs, at the next step).  A constant infusion's arrives at the lagged time of its
    // record and so moves with the lag; the doses of any other are due at their own times (nextDue(), isDue())
    void steady(const SsDose& p) {
      static const double none[4] = {0.0, 0.0, 0.0, 0.0}, lag[4] = {0.0, 1.0, 0.0, 0.0};
      const int cmt = p.r.cmt;
      applied(p.r);
      DoseSs k;
      DoseEv e;
      e.cmt = cmt; e.rec = p.r.at; e.b0 = cur; e.off0 = held; e.time = clock + shift;
      k.depot = oral && cmt == 0 && (held & 2);
      k.reps = p.reps;
      k.replaces = p.reps > 0 && !p.adds;
      e.drops = !p.adds && p.reps == 0;
      if (e.drops) std::fill(e.drop, e.drop + 4, 1.0);
      off(-1);
      due.erase(std::remove_if(due.begin(), due.end(),
                               [&](const Due& d) { return !p.adds || d.r.type == DoseRec::STOP; }), due.end());
      held &= ~bit(cmt);
      e.b1 = cur; e.off1 = held; e.idle = idle();
      if (p.constant) lanes(e, weightsOf(cmt), lag, nullptr, none, none);
      q.ev.push_back(e);
      step(0.0);
      if (e.n > 0) {                                    // K y alone: the rates are with the event above
        e.drops = false;
        std::fill(e.drop, e.drop + 4, 0.0);
        e.b0 = e.b1 = 0; e.off0 = STILL;
        k.arrive = first++;
        q.ev.push_back(e);
      }
      interval(p, k);
      ssNext = (int)q.ss.size();
      q.ss.push_back(k);
      if (p.constant) return;
      // the doses up to the lag; the last of a lagged bolus is its own record
      const double at = phase(p, p.lag, tolOf(p));
      schedule(p, std::floor((p.lag - at) / p.ii + 0.5) + (p.lagged && !(p.len > 0.0) ? 0.0 : 1.0));
    }
    // the time of the next start or stop of a steady state
    double nextDue() const {
      double t = INFINITY;
      for (const Due& d : due) t = std::min(t, d.at);
      return t;
    }
    // is one due now?  r: it, for the next event()
    bool isDue(DoseRec& r) {
      size_t i = 0;
      while (i < due.size() && due[i].at > clock + 1e-10 * (1.0 + std::fabs(due[i].at))) ++i;
      if (i == due.size()) return false;
      const Due d = due[i];
      r = d.r;
      if (d.n > 1.0) { due[i].at += d.ii; due[i].n -= 1.0; }
      else due.erase(due.begin() + i);
      if (d.len > 0.0) {
        DoseRec stop = r;
        stop.type = DoseRec::STOP; stop.on = (int)inf.size();
        due.push_back(Due{d.at + d.len, 0.0, stop, 0.0, 1.0});
      }
      return true;
    }
    size_t records() const { return inf.size(); }       // so far, those of event() and of running infusions
    int heldNow() const { return held; }
    void event(const DoseRec& r) {
      static const double none[4] = {0.0, 0.0, 0.0, 0.0}, lag[4] = {0.0, 1.0, 0.0, 0.0};
      applied(r);
      DoseEv e;
      e.cmt = r.cmt; e.rec = r.at; e.b0 = cur; e.off0 = held; e.time = clock + shift;
      const double *wc = weightsOf(r.cmt);
      turn(r);
      e.off1 = held;
      const double F = val[r.cmt][DOSE_F], one = relative ? F : 1.0;
      double keep, keep0, d0, d1[4] = {0.0, 0.0, 0.0, 0.0}, m1[4] = {0.0, 0.0, 0.0, 0.0};
      doseMap(r, 0.0, keep0, d0);
      doseMap(r, 1.0, m1[DOSE_F], d1[DOSE_F]);
      m1[DOSE_F] = one * (m1[DOSE_F] - keep0); d1[DOSE_F] = one * (d1[DOSE_F] - d0);
      doseMap(r, F, keep, e.d);
      e.drop[r.cmt] = 1.0 - keep;
      Inf f;
      switch (r.type) {
      case DoseRec::BOLUS: case DoseRec::REPLACE: case DoseRec::MULT: lanes(e, wc, lag, nullptr, d1, m1); break;
      // an infusion of length D -> 0 is, to first order, a bolus D / 2 later
      case DoseRec::ZERO_DUR: zeroDur(e, wc, d1); break;
      case DoseRec::OFF: off(r.cmt); break;             // at its data time: no alag()
      case DoseRec::ON: break;
      case DoseRec::RESET: std::fill(e.drop, e.drop + 4, 1.0); off(-1); due.clear(); break;
      case DoseRec::STOP: stopOf(r, e); break;
      default:
        f = start(r);
        addRate(f, 1.0);
        lanes(e, wc, lag, nullptr, none, none);
      }
      inf.push_back(r.type >= DoseRec::FIXED_RATE && r.type < DoseRec::STOP ? f : Inf());
      kind.push_back(r.type);
      e.b1 = cur; e.idle = idle();
      for (double x : e.drop) e.drops = e.drops || x != 0.0;
      q.ev.push_back(e);
    }
    // the step after the events so far
    void step(double dt) { step(dt, q.seg); }
    // the last step done again, over another dt (a model that mixes linCmt() with ODEs)
    void restep(double dt) {
      clock += dt - q.seg.back().dt;
      q.seg.back().dt = dt;
    }

  private:
    std::vector<int> kind;                              // per record: its type
  };
}  // namespace lck
#endif
