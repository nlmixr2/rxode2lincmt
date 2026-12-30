#ifndef __LINCMTTAPE_H__
#define __LINCMTTAPE_H__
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
    int off = 0; };  // turned-off compartments of the step (lck::Micro::off)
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
  // trans, th: the parameters of the closed form (theta layout)
  struct TapeSs {
    int on = 0, idx = -1, trough = 0, trans = 1;
    bool none = false;
    double th[7] = {0, 0, 0, 0, 0, 0, 0}, from[TAPE_N] = {0, 0, 0, 0};
    Rec rec;
  };
  struct TapeRow {
    Rec rec;
    int idx;
    double before[TAPE_N], after[TAPE_N];
  };
}
#endif
