#ifndef __LINCMTTAPE_H__
#define __LINCMTTAPE_H__
#include <algorithm>
#include <cmath>
// One record of a sequence of the kernel (dose or steady state, then one step) and the per-subject tape of the rows
// linCmtB solved, owned by the subject's linCmtBind: the adjoint (linCmtAdj.h) sweeps it backwards.  No dependency
// on the kernel or Stan, so the host simulator can read it.
namespace lck {
  // ss: 0 none, 1 bolus at steady state (amt into cmt every tau), 2 infusion at steady state (tinf, tau), 3 infinite
  // carry: the steady state is added to the amounts the record starts from (rxode2 ss = 2), not a replacement (ss = 1)
  struct Rec { double dt, rd, rc; int ss; double tau, tinf, amt; int cmt; int carry;
    // the share of each amount (depot first) the records before this one removed: 1 reset, replace or compartment
    // off, 1 - m a multiply by m; zero: the amounts carry over.  more: the doses into the other compartments than
    // cmt on this record (several doses at one time; not with ss)
    double drop[4] = {0.0, 0.0, 0.0, 0.0};
    double more[4] = {0.0, 0.0, 0.0, 0.0};
    int off = 0;  // turned-off compartments of the step (lck::Micro::off)
    // the time from the steady state's dose (bolus given, infusion started) to the record: 0 without a lag, else tau
    // minus the lag, as the dose of the record itself is still to come
    double tail = 0.0; };
  // the steps of the tail of a steady state, each with a multiple of the rates of its infusion; returns their number
  inline int tailSteps(const Rec& r, double *dt, double *mult) {
    if (!(r.tail > 0.0)) return 0;
    const double over = r.ss == 2 ? std::floor(r.tinf / r.tau) : (r.ss == 3 ? 1.0 : 0.0);  // those that always run
    const double on = r.ss == 2 ? std::min(r.tail, r.tinf - over * r.tau) : 0.0;
    int n = 0;
    if (on > 0.0) { dt[n] = on; mult[n++] = over + 1.0; }
    if (r.tail > on) { dt[n] = r.tail - on; mult[n++] = over; }
    return n;
  }
  inline bool hasDrop(const Rec& r) {
    return r.drop[0] != 0.0 || r.drop[1] != 0.0 || r.drop[2] != 0.0 || r.drop[3] != 0.0;
  }
  constexpr int TAPE_N = 4;  // most amounts: depot, central, two peripherals
  // `before` are the amounts the row was advanced from (the dose that rxode2 added is in them), `after` the amounts
  // the interval ended with (before the next dose), idx the record (observation) index.
  // A steady-state row that is solved again keeps its latest entry.
  // A steady-state dose solved in closed form: its kind enters the record's zero-length row (dt = 0, after = the
  // steady state), written when the next solve starts from it; trough: the extra advances rxode2 makes after it.
  // none: a dose or rate of zero or less, for which rxode2 iterates after the closed form, from the amounts from.
  // trans, th: the parameters of the closed form (theta layout).  lagged: the dose follows the record after a lag;
  // sum: the time of the advances after the closed form; start, end: the interval of the last solve
  struct TapeSs {
    int on = 0, idx = -1, trough = 0, asked = 0, trans = 1;
    bool none = false, lagged = false;
    double sum = 0.0, start = 0.0, end = 0.0;
    double th[7] = {0, 0, 0, 0, 0, 0, 0}, from[TAPE_N] = {0, 0, 0, 0};
    Rec rec;
    // Behind the closed form of a bolus come its trough (one interval) and the tail.  That of an infusion is the start
    // of its cycle, so all advances are the tail
    double tail() const {
      if (!lagged || rec.ss == 3) return 0.0;
      return rec.ss == 1 ? end - start : (none ? 0.0 : sum);
    }
    // Is a call at time t for the interval (a, b) no advance?  For ss = 2 rxode2 evaluates the model at the record's
    // time before it adds the amounts, with the interval of the last solve; twice (asked) during the steady state, so
    // any more are iterations.  Only the first step of an infusion's tail can have that interval again (the closed
    // form's), and an advance is called at its end
    bool evaluated(double t, double a, double b) {
      return a == start && b == end && (rec.ss == 1 || trough > 0 || t != b) && asked++ < 2;
    }
  };
  struct TapeRow {
    Rec rec;
    int idx;
    double before[TAPE_N], after[TAPE_N];
  };
}
#endif
