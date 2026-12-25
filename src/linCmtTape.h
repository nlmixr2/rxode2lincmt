#ifndef __LINCMTTAPE_H__
#define __LINCMTTAPE_H__
// One record of a sequence of the kernel (dose or steady state, then one step) and the per-subject tape of the rows
// linCmtB solved, owned by the subject's linCmtBind: the adjoint (linCmtAdj.h) sweeps it backwards.  No dependency
// on the kernel or Stan, so the host simulator can read it.
#include <vector>
namespace lck {
  // one stage of a steady state's solution: d into cmt, then dt at the rates b (depot, central)
  struct Stage { double dt, b[2], d; };
  constexpr int CYC_N = 8;  // most stages of a cycle
  // ss: 0 none, 1 bolus at steady state (amt into cmt every tau), 2 infusion at steady state (tinf, tau), 3 infinite
  // carry: the steady state is added to the amounts the record starts from (rxode2 ss = 2), not a replacement (ss = 1)
  struct Rec { double dt, rd, rc; int ss; double tau, tinf, amt; int cmt; int carry;
    // the share of each amount (depot first) the records before this one removed: 1 reset, replace or compartment
    // off, 1 - m a multiply by m; zero: the amounts carry over.  more: the doses into the other compartments than
    // cmt on this record (several doses at one time; not with ss)
    double drop[4] = {0.0, 0.0, 0.0, 0.0};
    double more[4] = {0.0, 0.0, 0.0, 0.0};
    int off = 0;  // turned-off compartments of the step (lck::Micro::off)
    // A steady state is the periodic state of its cycle, then the stages tail (the way from there to the record: a
    // lagged dose is still to come).  cyc: the cycle when it is none of the closed forms above (a steady state rxode2
    // iterated); then ss only says it is one
    std::vector<Stage> cyc = {}, tail = {};
    // reps > 0: rxode2 stopped before it was a steady state: the stages lead, then the cycle that many times, from the
    // amounts the record found
    std::vector<Stage> lead = {};
    int reps = 0; };
  inline bool hasDrop(const Rec& r) {
    return r.drop[0] != 0.0 || r.drop[1] != 0.0 || r.drop[2] != 0.0 || r.drop[3] != 0.0;
  }
  constexpr int TAPE_N = 4;  // most amounts: depot, central, two peripherals
  // `before` are the amounts the row was advanced from (the dose that rxode2 added is in them), `after` the amounts
  // the interval ended with (before the next dose), idx the record (observation) index.
  // A steady-state row that is solved again keeps its latest entry.
  // A steady-state dose solved in closed form has a row of no length (dt = 0, after = the steady state).
  struct TapeRow {
    Rec rec;
    int idx;
    double before[TAPE_N], after[TAPE_N];
  };
}
#endif
