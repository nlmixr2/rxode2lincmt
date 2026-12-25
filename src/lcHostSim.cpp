// Test hook: one synthetic subject solved through the real linCmtA() /
// linCmtB(), the way rxode2's linear-only solve (ind_linSolve) drives them,
// with no rxode2.  The solver structs are local stand-ins built from the
// host field list, the host offsets point at them for the call, and the
// offsets and host functions are restored after.
#define R_NO_REMAP
#include <Rcpp.h>
#include <algorithm>
#include <functional>
#include <vector>
#include <cstring>
#include "lcHost.h"
#include "linCmtSensType.h"
#include "linCmtTape.h"
#include "linCmtAdjApi.h"
extern "C" void linCmtTapeReplay(const void *tape, int nt, int ncmt, int oral, int trans, const double *th, int nth,
                                 double *rep);

using namespace Rcpp;

extern "C" double linCmtA(rx_solve *rx, int id, double _t, int linCmt, int ncmt,
                          int oral0, int which, int trans, double p1, double v1,
                          double p2, double p3, double p4, double p5, double ka);
extern "C" double linCmtB(rx_solve *rx, int id, double _t, int linCmt, int ncmt,
                          int oral0, int which1, int which2, int trans, double p1,
                          double v1, double p2, double p3, double p4, double p5,
                          double ka);
extern "C" void ensureLinCmtA(int nCores);
extern "C" void ensureLinCmtB(int nCores);
extern "C" void linCmtFreeInd(rx_solving_options_ind *ind);
extern "C" void linCmtBindFree(rx_solving_options_ind *ind);
extern "C" void linCmtAdjTape(rx_solving_options_ind *ind, int on);
extern "C" const void *linCmtAdjTapeRows(rx_solving_options_ind *ind, int *n);
extern "C" int linCmtAdjObs(rx_solving_options_ind *ind, linCmtAdjObsArgs *a);

// One struct per host prefix, with exactly the listed fields
#define LCSIM_FLD_(s, f, t, d) LCSIM_##s(f, t, d)
#define LCSIM_rx(f, t, d) t f d;
#define LCSIM_op(f, t, d)
#define LCSIM_ind(f, t, d)
struct lcSimRx {
  RXLC_HOST_FIELDS(LCSIM_FLD_)
};
#undef LCSIM_rx
#undef LCSIM_op
#define LCSIM_rx(f, t, d)
#define LCSIM_op(f, t, d) t f d;
struct lcSimOp {
  RXLC_HOST_FIELDS(LCSIM_FLD_)
  int numLinCarry; // read through the carry accessor, not an offset
  int locf;        // read through the interpolation accessor
};
#undef LCSIM_op
#undef LCSIM_ind
#define LCSIM_op(f, t, d)
#define LCSIM_ind(f, t, d) t f d;
struct lcSimInd {
  RXLC_HOST_FIELDS(LCSIM_FLD_)
  int n_all_times, linCmtCarryRow; // read through the carry accessors
  double linCmtIni[RXLC_ORIGIN_MAX]; // read through the initial-amounts accessor
};
#undef LCSIM_rx
#undef LCSIM_op
#undef LCSIM_ind

#define LCSIM_T_rx lcSimRx
#define LCSIM_T_op lcSimOp
#define LCSIM_T_ind lcSimInd
#define LCSIM_OFF_(s, f, t, d) _lcOff[lcOff_##s##f] = offsetof(LCSIM_T_##s, f);

static lcSimRx *lcSimRxCur = NULL;
static const double *lcSimIiCur = NULL;  // ii per record

static const int *lcSimCmtCur = NULL;  // doseCmt and doseRate per record
static const double *lcSimRateCur = NULL;

// rxode2's account of a dosing record: applied in full, f() = 1; the stop of the k-th infusion of a rate into a
// compartment ends the k-th start
static int lcSimDoseRec(rx_solving_options_ind *ind, int at, double *f) {
  *f = 1.0;
  const int cmt = lcSimCmtCur[at];
  const double r = lcSimRateCur[at];
  if (cmt < 0 || !(r < 0.0)) return -1;
  int k = 0;
  for (int j = 0; j < at; ++j) k += lcSimCmtCur[j] == cmt && lcSimRateCur[j] == r;
  for (int j = 0; j < at; ++j) if (lcSimCmtCur[j] == cmt && lcSimRateCur[j] == -r && k-- == 0) return j;
  return -1;
}
static double lcSimIi(rx_solving_options_ind *ind, int raw) { return lcSimIiCur == NULL ? 0.0 : lcSimIiCur[raw]; }
static std::vector<double> lcSimTimes;

// Stand-ins for rxode2's carry accessors
static int lcSimNAll(rx_solving_options_ind *ind) {
  return ((lcSimInd*)ind)->n_all_times;
}
static int lcSimNumLinCarry(rx_solving_options *op) {
  return ((lcSimOp*)op)->numLinCarry;
}
static int lcSimLocf(rx_solving_options *op) {
  return ((lcSimOp*)op)->locf;
}
// the number of the subject's solve; 0 while the model is only looked at (probeRates())
static unsigned int lcSimSolve = 0;
static unsigned int lcSimSolveNo(rx_solving_options_ind *ind) {
  return lcSimSolve;
}
static int *lcSimCarryRow(rx_solving_options_ind *ind) {
  return &((lcSimInd*)ind)->linCmtCarryRow;
}
static double *lcSimLinCmtIni(rx_solving_options_ind *ind) {
  return ((lcSimInd*)ind)->linCmtIni;
}

static rx_solve *lcSimGetRxSolve(void) {
  return (rx_solve*)lcSimRxCur;
}

static double lcSimGetTime(int idx, rx_solving_options_ind *ind) {
  (void)ind;
  return (idx >= 0 && idx < (int)lcSimTimes.size()) ? lcSimTimes[idx] : NA_REAL;
}

// rxode2's encoded evid for a bolus or rate infusion into linCmt state cmt,
// at steady state for ss != 0 (1 an infinite infusion, 2 and 3 ss = 1 with ii,
// 12 and 13 an added one, ss = 2)
static int lcSimEvid(int cmt, int infusion, int ss) {
  // ss + 10 is added to the amounts (ss = 2), ss + 20 has its dose after a lag, ss + 30 both
  const int flag[4] = {ss == 1 ? EVID0_SSINF : EVID0_SS, EVID0_SS2, EVID0_SS0, EVID0_SS20};
  int wh0 = ss == 0 ? EVID0_REGULAR : flag[ss / 10];
  return (infusion ? 10000 : 0) + 100*(cmt + 1) + wh0;
}

// The records, the per-record call arguments and the stand-in structs with
// the buffers they point at.
struct lcSim {
  NumericVector t, doseAmt, doseRate, ssTau, ssVar;
  IntegerVector doseCmt, ss, ssCmt;
  NumericMatrix theta;
  int n, ncmt, oral0, trans, m, neq;
  bool useB;
  int hPar;
  double hStep;
  int forwardMax;
  lcSimRx rx;
  lcSimOp op;
  lcSimInd ind;
  int iterAt = -1;  // a record rxode2 iterates to a steady state (doSS, no linSS)
  std::vector<double> solve, inits, ini0, opInits, opIni0, save, infRate, dose, h;
  bool hostIni = true;
  // rxode2's calc_lhs pass at each row of the solve, after the row's event
  bool lhsInSolve = false;
  // rxode2's extra advances (see `steps`), and the end of the one being taken
  NumericMatrix steps;
  double tStep = NA_REAL;
  // which1 of the sentinels between repeated value calls of one solver step
  std::vector<int> between;
  // what that pass runs at row i; empty for the value call alone
  std::function<void(int)> lhsRow;
  std::vector<int> ix, evid, idose;
  double scale[7] = {0, 0, 0, 0, 0, 0, 0};
  int extraEvid = 0;
  double extraDose = 0.0;
  ptrdiff_t saved[lcOffN];
  lcHostFn_getTime savedGetTime;
  lcHostFn_getRxSolve savedGetRx;
  lcIndInt_t savedNAll;
  lcOpInt_t savedNCarry;
  lcIndIntP_t savedRow;
  lcIndSolveThread_t savedThread;
  lcIndDblP_t savedIni;
  lcDoseRec_t savedDoseRec;
  lcIndIi_t savedIi;
  lcDoseCov_t savedCovMoves;
  lcOpInt_t savedLocf;
  lcIndCount_t savedSolveNo;

  // p2In: the call's p2 (the eta-carry sentinels' value), NA for the record's
  double call(int i, int which1, int which2, double p2In = NA_REAL) {
    return callAt(i, ISNAN(tStep) ? t[i] : tStep, which1, which2, p2In);
  }

  // the call at solver time tt (rxode2 passes the time it solves to)
  // last observation carried forward: a record's interval is solved with the
  // previous record's parameters (trans = 1 only: the solve rescales by v1)
  bool locf = false;

  // which1/which2 at record i, with record j's parameters (its own if j < 0)
  double callAt(int i, double tt, int which1, int which2, double p2In = NA_REAL, int j = -1) {
    if (j < 0) j = i;
    rx_solve *prx = (rx_solve*)&rx;
    if (useB) {
      double p2 = ISNAN(p2In) ? theta(j, 2) : p2In;
      return linCmtB(prx, 0, tt, 0, ncmt, oral0, which1, which2, trans,
                     theta(j, 0), theta(j, 1), p2, theta(j, 3),
                     theta(j, 4), theta(j, 5), theta(j, 6));
    }
    return linCmtA(prx, 0, tt, 0, ncmt, oral0, which1, trans,
                   theta(j, 0), theta(j, 1), theta(j, 2), theta(j, 3),
                   theta(j, 4), theta(j, 5), theta(j, 6));
  }

  // the record's dose, as rxode2's handle_evid() applies it
  void applyDose(int i, double *yp, bool rateOnly) {
    if (doseCmt[i] < 0) return;
    if (doseRate[i] != 0.0) {
      infRate[doseCmt[i]] += doseRate[i];
    } else if (!rateOnly) {
      yp[doseCmt[i]] += doseAmt[i];
    }
  }

  void fillRecords() {
    ix.resize(n);
    evid.assign(n, 0);
    dose.assign(n, 0.0);
    for (int i = 0; i < n; i++) {
      ix[i] = i;
      if (doseCmt[i] == -3 || doseCmt[i] == -9) evid[i] = -doseCmt[i];
      if (doseCmt[i] >= 0) {
        int inf = doseRate[i] != 0.0;
        evid[i] = lcSimEvid(doseCmt[i], inf, ss[i]);
        dose[i] = inf ? doseRate[i] : doseAmt[i];
        idose.push_back(i);
      }
    }
  }

  void setupStructs(int sensType, int ndiff, int sensPhi, int lagMask, int originMask) {
    memset(&rx, 0, sizeof(rx));
    memset(&op, 0, sizeof(op));
    memset(&ind, 0, sizeof(ind));
    solve.assign((size_t)n*neq, 0.0);
    // the subject's evaluated initial amounts (ini0) start the solve and go
    // to ind->linCmtIni; op->inits is the model's (opIni0, default ini0);
    // the amounts' sensitivities start at 0
    inits.assign(neq, 0.0);
    std::copy(ini0.begin(), ini0.end(), inits.begin());
    opInits.assign(neq, 0.0);
    const std::vector<double> &opSrc = opIni0.empty() ? ini0 : opIni0;
    std::copy(opSrc.begin(), opSrc.end(), opInits.begin());
    save.assign(neq, 0.0);
    infRate.assign(neq, 0.0);
    rx.subjects = (rx_solving_options_ind*)&ind;
    rx.op = (rx_solving_options*)&op;
    rx.ndiff = ndiff;
    rx.sensType = sensType;
    rx.linCmtScale = scale;
    rx.linCmtSensPhi = sensPhi;
    rx.linCmtSuspect = 1e-6;
    rx.linCmtForwardMax = forwardMax;
    op.neq = neq;
    op.locf = locf;
    op.inits = opInits.data();
    std::copy(ini0.begin(), ini0.end(), ind.linCmtIni);
    op.numLin = m;
    op.linCmtLagMask = lagMask;
    op.linCmtOriginMask = originMask;
    ind.idose = idose.empty() ? NULL : idose.data();
    ind.ndoses = (int)idose.size();
    ind.InfusionRate = infRate.data();
    ind.ix = ix.data();
    ind.solve = solve.data();
    ind.neqOverride = -1;
    ind.evid = evid.data();
    ind.extraDoseEvid = &extraEvid;
    ind.dose = dose.data();
    ind.extraDoseDose = &extraDose;
    ind.linCmtSave = save.data();
    ind.linH = h.data();
    ind.linCmtHparIndex = -2;
    ind.linCmtH = NA_REAL;
    ind.linCmtCarryTlast = NA_REAL;
    ind.linCmtCarryRow = -1;
    ind.n_all_times = n;
  }

  bool bound = false;

  // Point the host table at the stand-ins.  Callers allocate every R object
  // before this: an R error longjmps past unbind() and the destructor.
  void bind() {
    lcSimTimes.assign(t.begin(), t.end());
    memcpy(saved, _lcOff, sizeof(saved));
    savedGetTime = _lcHost_getTime;
    savedGetRx = _lcHost_getRxSolve;
    savedNAll = _lcIndNAllTimes;
    savedNCarry = _lcOpNumLinCarry;
    savedRow = _lcIndLinCmtCarryRow;
    savedThread = _lcIndSolveThread;
    savedIni = _lcIndLinCmtIni;
    savedDoseRec = _lcDoseRec;
    savedIi = _lcIndIi;
    savedCovMoves = _lcDoseCovMoves;
    savedLocf = _lcOpLocf;
    savedSolveNo = _lcIndSolveNo;
    bound = true;
    _lcOff[lcOffIndSize] = sizeof(lcSimInd);
    _lcOff[lcOffCarryMax] = RXLC_CARRY_MAXPAIRS;
    _lcOff[lcOffOriginMax] = RXLC_ORIGIN_MAX;
    RXLC_HOST_FIELDS(LCSIM_OFF_)
    lcSimRxCur = &rx;
    lcSimIiCur = ssTau.size() == 0 ? NULL : ssTau.begin();
    lcSimCmtCur = doseCmt.begin();
    lcSimRateCur = doseRate.begin();
    _lcHost_getTime = &lcSimGetTime;
    _lcHost_getRxSolve = &lcSimGetRxSolve;
    _lcIndNAllTimes = &lcSimNAll;
    _lcOpNumLinCarry = &lcSimNumLinCarry;
    _lcIndLinCmtCarryRow = &lcSimCarryRow;
    // NULL: an rxode2 that does not send the subject's initial amounts
    _lcIndLinCmtIni = hostIni ? &lcSimLinCmtIni : NULL;
    // rxode2's thread-slot accessor would read past the stand-in subject
    _lcIndSolveThread = NULL;
    // and so would the accessors of the dosing records: the stand-in's own
    _lcDoseRec = &lcSimDoseRec;
    _lcIndIi = &lcSimIi;
    _lcDoseCovMoves = NULL;
    _lcIndSolveNo = &lcSimSolveNo;
    _lcOpLocf = &lcSimLocf;
    ensureLinCmtA(1);
    ensureLinCmtB(1);
  }

  void freeInd() {
    linCmtFreeInd((rx_solving_options_ind*)&ind);
    linCmtBindFree((rx_solving_options_ind*)&ind);
  }

  // A C++ exception (Rcpp::stop) while bound still restores the host table.
  ~lcSim() {
    if (bound) unbind();
  }

  void unbind() {
    bound = false;
    freeInd();
    memcpy(_lcOff, saved, sizeof(saved));
    _lcHost_getTime = savedGetTime;
    _lcHost_getRxSolve = savedGetRx;
    _lcIndNAllTimes = savedNAll;
    _lcOpNumLinCarry = savedNCarry;
    _lcIndLinCmtCarryRow = savedRow;
    _lcIndSolveThread = savedThread;
    _lcIndLinCmtIni = savedIni;
    _lcDoseRec = savedDoseRec;
    _lcIndIi = savedIi;
    _lcDoseCovMoves = savedCovMoves;
    _lcOpLocf = savedLocf;
    _lcIndSolveNo = savedSolveNo;
    lcSimRxCur = NULL;
    lcSimIiCur = NULL;
    lcSimCmtCur = NULL;
    lcSimRateCur = NULL;
  }

  // a steady-state record: rxode2 switches the record's infusion on first,
  // then solves the steady state; returns whether the infusion was applied
  bool setupSs(int i, double *yp) {
    ind.linSS = ss[i] % 10;
    ind.doSS = ss[i] != 0 || i == iterAt;
    if (ss[i] == 0) return false;
    ind.linSStau = ssTau[i];
    ind.linSSvar = ssVar[i];
    ind.linSSbolusCmt = ssCmt[i];
    bool ssInf = doseCmt[i] >= 0 && doseRate[i] != 0.0;
    if (ssInf) applyDose(i, yp, true);
    return ssInf;
  }

  // the model's value call advancing record i from the previous record
  void advance(int i, double xp, double *yp, NumericVector &val) {
    advanceTo(i, xp, t[i], yp, val);
  }

  void advanceTo(int i, double xp, double xout, double *yp, NumericVector &val) {
    ind.linCmtAlast = yp;
    ind.tprior = xp;
    ind.tout = xout;
    // rxode2 drops the row memo before every solve of a steady state
    if (ind.doSS) linCmtBindFree((rx_solving_options_ind*)&ind);
    if (hPar >= 0) {
      ind.linCmtHparIndex = hPar;
      ind.linCmtH = hStep;
    }
    const int j = locf && !ind.doSS && i > 0 ? i - 1 : i;
    val[i] = callAt(i, xout, -1, useB ? -1 : 0, NA_REAL, j);
    for (int w : between) {
      callAt(i, xout, w, 0, NA_REAL, j);
      val[i] = callAt(i, xout, -1, -1, NA_REAL, j);
    }
    // the record's concentration is over its own volume
    if (j != i) val[i] *= theta(j, 1)/theta(i, 1);
    ind.linCmtHparIndex = -2;
    ind.linCmtH = NA_REAL;
    std::copy(save.begin(), save.begin() + neq, yp);
  }

  // rxode2's extra advances at record i, from time xp; returns the time reached.
  // *ssDone: they include the record's steady state and dose.
  // before the first call of an added steady state: keep the amounts it is added to
  void ssFound(int i, double *yp, std::vector<double> &found) {
    if (ss[i]/10 % 2 == 0 || !ind.doSS) return;
    std::copy(yp, yp + neq, found.begin());
    std::fill(yp, yp + neq, 0.0);
  }

  double runSteps(int i, double xp, double *yp, bool *ssDone) {
    std::vector<double> found(neq, 0.0);  // the amounts a steady state is added to (ss + 20)
    for (int k = 0; k < steps.nrow(); k++) {
      if (steps(k, 0) != i) continue;
      ind.idx = (int)steps(k, 1);
      ind.doSS = (int)steps(k, 2);
      ind.linSS = (int)steps(k, 3);
      ind.linSStau = steps(k, 4);
      ind.linSSvar = steps(k, 5);
      ind.linSSbolusCmt = (int)steps(k, 9);
      if (!*ssDone) ssFound(i, yp, found);
      // only a call of the model at the record's time (compartment -2)
      if (steps(k, 9) == -2) call(i, -1, useB ? -1 : 0);
      if (steps(k, 7) > steps(k, 6)) {
        ind.linCmtAlast = yp;
        ind.tprior = steps(k, 6);
        ind.tout = tStep = steps(k, 7);
        if (ind.doSS) linCmtBindFree((rx_solving_options_ind*)&ind);
        call(i, -1, useB ? -1 : 0);
        std::copy(save.begin(), save.begin() + neq, yp);
        tStep = NA_REAL;
      }
      if (ind.doSS) *ssDone = true;
      else xp = steps(k, 7);
      if (steps(k, 8) != 0.0) infRate[(int)steps(k, 9)] += steps(k, 8);
      else if (steps(k, 9) >= 0) yp[(int)steps(k, 9)] += steps(k, 10);
    }
    for (int j = 0; j < neq; j++) yp[j] += found[j];
    ind.idx = i;
    ind.doSS = 0;
    ind.linSS = 0;
    return xp;
  }

  // what rxode2's iniSubject() and an EVID 3 record do to the decomposition
  void originReset() {
    memset(ind.linCmtOrigin, 0, sizeof(ind.linCmtOrigin));
    memset(ind.linCmtOriginOut, 0, sizeof(ind.linCmtOriginOut));
    ind.linCmtOriginSeeded = ind.linCmtOriginOutSeeded = ind.linCmtOriginSS = 0;
    ind.linCmtOriginIdx = -1;
  }

  // rxode2 iterates a steady state with an interval a few times, on a 0..ii
  // clock, before it uses the closed form, which starts over; an infusion's
  // second part is solved at its stop record
  void iterateSs(int i, const double *yp) {
    NumericVector v(n);
    const int linSS = ind.linSS;
    ind.linSS = linCmtNormal;
    const double dur = linSS == linCmtSsInf ? ssVar[i] : ssTau[i];
    int off = i;
    for (int j = i + 1; j < n && off == i && linSS == linCmtSsInf; j++) {
      if (doseCmt[j] == doseCmt[i] && doseRate[j] < 0) off = j;
    }
    std::vector<double> y(yp, yp + neq);
    for (int k = 0; k < 2; k++) {
      ind.idx = i;
      advanceTo(i, 0.0, dur, y.data(), v);
      if (dur >= ssTau[i]) continue;
      ind.idx = off;
      advanceTo(off, dur, ssTau[i], y.data(), v);
    }
    ind.idx = i;
    ind.linSS = linSS;
  }

  // rxode2's ssSavedToAdd(): the rates at an added steady state's record,
  // evaluated with rxSsAdvance 1 and 0 once it is solved; nothing is kept
  void probeRates(int i, const double *yp) {
    NumericVector v(n);
    const int linSS = ind.linSS;
    const unsigned int no = lcSimSolve;
    lcSimSolve = 0;
    ind.linSS = linCmtNormal;
    for (int adv = 1; adv >= 0; adv--) {
      std::vector<double> y(yp, yp + neq);
      ind.doSS = adv;
      advanceTo(i, t[i] + ssTau[i], t[i], y.data(), v);
    }
    lcSimSolve = no;
    ind.doSS = 1;
    ind.linSS = linSS;
  }

  // one record of the solve loop, entered from the previous record's time xp
  // the record's interval and steady state, before its dose; true for a
  // steady-state infusion, whose dose the steady state applied
  bool solveDose(int i, double xp, double *yp, NumericVector &val) {
    const bool added = ss[i]/10 % 2 == 1; // ss = 2: on top of the solved interval
    std::vector<double> prior, priorRate;
    if (added) {
      if (t[i] != xp) advance(i, xp, yp, val);
      prior.assign(yp, yp + neq);
      priorRate = infRate;
      std::fill(yp, yp + neq, 0.0);
      std::fill(infRate.begin(), infRate.end(), 0.0);
    }
    const bool ssInf = setupSs(i, yp);
    if (ss[i] % 10 > linCmtSsInf8) iterateSs(i, yp);
    if (t[i] != xp || ss[i] != 0) advance(i, xp, yp, val);
    if (ss[i] % 10 == linCmtSsBolus) {
      // rxode2's handleSSbolus(): the closed form is the state just after
      // the dose; advancing it one interval gives the trough the record's
      // own dose then goes into
      ind.linSS = linCmtNormal;
      advanceTo(i, t[i], t[i] + ssTau[i], yp, val);
    }
    if (added) {
      probeRates(i, yp);
      // the record's value is over the summed amounts
      const double ssOnly = yp[oral0];
      for (int k = 0; k < neq; k++) yp[k] += prior[k];
      val[i] *= yp[oral0]/ssOnly;
    }
    for (size_t k = 0; k < priorRate.size(); k++) infRate[k] += priorRate[k];
    return ssInf;
  }

  void solveRecord(int i, double xp, NumericVector &val) {
    double *yp = solve.data() + (size_t)i*neq;
    if (i > 0) std::copy(yp - neq, yp, yp);
    ind.idx = i;
    bool ssDone = false;
    xp = runSteps(i, xp, yp, &ssDone);
    if (doseCmt[i] == -3) {
      std::copy(inits.begin(), inits.end(), yp);
      std::fill(infRate.begin(), infRate.end(), 0.0);
      originReset();
      xp = t[i];
    }
    const bool ssInf = ssDone ? true : solveDose(i, xp, yp, val);
    if (!ssInf) applyDose(i, yp, false);
    if (lhsInSolve) {
      ind._rxFlag = 11;
      if (lhsRow) {
        lhsRow(i);
      } else {
        call(i, -1, useB ? -1 : 0);
      }
      ind._rxFlag = 1;
    }
    ind.doSS = 0;
    ind.linSS = 0;
    ind.solvedIdx = i;
  }

  // rxode2's linear-only solve loop (ind_linSolve); iniSubject() starts the
  // first record at op->inits
  void solvePass(NumericVector &val) {
    std::fill(solve.begin(), solve.end(), 0.0);
    std::copy(inits.begin(), inits.end(), solve.begin());
    std::fill(infRate.begin(), infRate.end(), 0.0);
    double xp = t[0];
    lcSimSolve++;
    ind._rxFlag = 1;
    ind.solvedIdx = 0;
    ind.linCmtAlast = NULL;
    originReset();
    for (int i = 0; i < n; i++) {
      solveRecord(i, xp, val);
      xp = t[i];
    }
  }

  // rxode2's output pass: the model re-runs on every solved record
  void outputPass(const IntegerMatrix &calls, const NumericMatrix &callVal,
                  NumericVector &lhs, NumericMatrix &callOut) {
    ind._rxFlag = 11;
    bool hasVal = callVal.nrow() == n && callVal.ncol() == calls.nrow();
    for (int i = 0; i < n; i++) {
      ind.idx = i;
      lhs[i] = call(i, -1, useB ? -1 : 0);
      for (int k = 0; k < calls.nrow(); k++) {
        callOut(i, k) = call(i, calls(k, 0), useB ? calls(k, 1) : 0,
                             hasVal ? callVal(i, k) : NA_REAL);
      }
    }
  }

  // the tape rows and their replay through the kernel's own step (dose of the ss kind, then the interval), copied
  // while bound: unbind() frees the tape
  struct TapeCopy {
    std::vector<lck::TapeRow> rows;
    std::vector<double> rep;
  };
  TapeCopy copyTape() {
    int nt = 0;
    const lck::TapeRow *tr = (const lck::TapeRow*)linCmtAdjTapeRows((rx_solving_options_ind*)&ind, &nt);
    TapeCopy c;
    c.rows.assign(tr, tr + nt);
    c.rep.resize((size_t)nt * m);
    std::vector<double> th(7 * (size_t)n);
    for (int i = 0; i < n; i++) {
      for (int l = 0; l < 2 * ncmt; l++) th[7 * (size_t)i + l] = theta(i, l);
      th[7 * (size_t)i + 2 * ncmt] = theta(i, 6);
    }
    linCmtTapeReplay(c.rows.data(), nt, ncmt, oral0, trans, th.data(), n, c.rep.data());
    return c;
  }
  // the copy as R matrices (rows: idx, dt, rd, rc, ss, tau, tinf, amt, cmt), to compare with the solve's amounts;
  // after unbind()
  List tapeList(const TapeCopy &c) const {
    const int nt = (int)c.rows.size();
    NumericMatrix rows(nt, 9), bef(nt, m), rep(nt, m), aft(nt, m), tafter(nt, m);
    for (int k = 0; k < nt; k++) {
      const lck::Rec &r = c.rows[k].rec;
      const int i = c.rows[k].idx;
      const double v[9] = {(double)i, r.dt, r.rd, r.rc, (double)r.ss, r.tau, r.tinf, r.amt, (double)r.cmt};
      for (int j = 0; j < 9; j++) rows(k, j) = v[j];
      for (int j = 0; j < m; j++) {
        bef(k, j) = c.rows[k].before[j];
        rep(k, j) = c.rep[(size_t)k * m + j];
        aft(k, j) = solve[(size_t)i * neq + j];
        tafter(k, j) = c.rows[k].after[j];
      }
    }
    return List::create(_["rows"] = rows, _["before"] = bef, _["replay"] = rep, _["after"] = aft,
                        _["tapeAfter"] = tafter);
  }

  void state(NumericMatrix &out) const {
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < neq; j++) out(i, j) = solve[(size_t)i*neq + j];
    }
  }
};

// the model shape and the fixed-width inputs
static bool lcSimShapeOk(int n, int m, int ncmt, int oral0, NumericMatrix theta,
                         IntegerMatrix calls, NumericVector linH, NumericVector inits) {
  bool shape = n >= 1 && ncmt >= 1 && ncmt <= 3 && (oral0 == 0 || oral0 == 1);
  bool dims = theta.ncol() == 7 && calls.ncol() == 2 && linH.size() == 7 &&
    (inits.size() == 0 || inits.size() == m);
  return shape && dims;
}

static void lcSimCheck(int n, int m, int ncmt, int oral0, IntegerVector doseCmt,
                       NumericVector doseAmt, NumericVector doseRate,
                       NumericMatrix theta, IntegerMatrix calls, NumericVector linH,
                       IntegerVector ss, NumericVector ssTau, NumericVector ssVar,
                       IntegerVector ssCmt, NumericVector inits) {
  // every per-record input has one entry per record
  const R_xlen_t lens[] = {doseCmt.size(), doseAmt.size(), doseRate.size(), ss.size(),
                           ssTau.size(), ssVar.size(), ssCmt.size(), theta.nrow()};
  for (R_xlen_t len : lens) {
    if (len != n) Rcpp::stop("linCmtHostSim: inconsistent inputs");
  }
  if (!lcSimShapeOk(n, m, ncmt, oral0, theta, calls, linH, inits)) {
    Rcpp::stop("linCmtHostSim: inconsistent inputs");
  }
  for (int i = 0; i < n; i++) {
    if (doseCmt[i] >= m || ss[i] < 0 || (ss[i] > 0 && (ss[i] > 33 || ss[i] % 10 < 1 || ss[i] % 10 > 3))) {
      Rcpp::stop("linCmtHostSim: dose or steady state out of range at record %d", i + 1);
    }
  }
}

// the costate sweep request (read from R before bind()) and its result (made into R objects after unbind())
struct lcSimAdjReq {
  std::vector<double> th, wH, wA;
  std::vector<int> lane, obsRow;
};
struct lcSimAdjRes {
  std::vector<double> g, H, p;  // [obs][lane], [lane][lane], [lane]
  int ok, why;
};
static lcSimAdjReq lcSimAdjRead(List adj, int ncmt, int oral0);
static lcSimAdjRes lcSimAdj(lcSim& sim, const lcSimAdjReq& q);
static List lcSimAdjList(const lcSimAdjRes& r);

// The adjoint tape of one simulated solve: the request is read before bind(), start() and finish() run bound, the
// R lists are made after unbind()
struct lcSimTapeRun {
  bool on, adj;
  lcSimAdjReq req;
  lcSim::TapeCopy copy;
  lcSimAdjRes res;
  lcSimTapeRun(bool tape, List a, int ncmt, int oral0) : on(tape), adj(tape && a.size() > 0) {
    if (adj) req = lcSimAdjRead(a, ncmt, oral0);
  }
  void start(lcSim& sim) {
    if (on) linCmtAdjTape((rx_solving_options_ind*)&sim.ind, 1);
  }
  void finish(lcSim& sim) {
    if (!on) return;
    copy = sim.copyTape();
    if (adj) res = lcSimAdj(sim, req);
    linCmtAdjTape((rx_solving_options_ind*)&sim.ind, 0);
  }
  List tapeList(const lcSim& sim) const { return on ? sim.tapeList(copy) : List(); }
  List adjList() const { return adj ? lcSimAdjList(res) : List(); }
};
// steps: the record, the solve's record index and the linCmt state an extra advance names
static void lcSimCheckSteps(const NumericMatrix &steps, int n, int m) {
  for (int k = 0; k < steps.nrow(); k++) {
    const double cmt = steps(k, 9);
    const bool rec = steps(k, 0) >= 0 && steps(k, 0) < n && steps(k, 1) >= 0 && steps(k, 1) < n;
    if (!rec || !(cmt >= -2 && cmt < m) || (steps(k, 8) != 0.0 && !(cmt >= 0))) {
      Rcpp::stop("linCmtHostSim: step %d out of range", k + 1);
    }
  }
}

// thetaBefore (NULL: theta itself), of theta's shape
static NumericMatrix lcSimBefore(const Nullable<NumericMatrix> &thetaBefore, const NumericMatrix &theta) {
  NumericMatrix before = thetaBefore.isNull() ? theta : NumericMatrix(thetaBefore.get());
  if (before.nrow() != theta.nrow() || before.ncol() != 7) Rcpp::stop("linCmtHostSim: inconsistent inputs");
  return before;
}

//' Solve one synthetic subject through linCmtA()/linCmtB() (test hook)
//'
//' Replays rxode2's linear-only solve loop on local stand-ins for its solver
//' structs: each record advances the linear system from the previous record
//' (the model's value call), stores the amounts (and with linCmtB() their
//' sensitivities), then applies the record's dose.  A second pass re-queries
//' every record as rxode2's output pass does.
//'
//' @param t record times (sorted)
//' @param doseCmt linCmt state receiving the record's dose (0 = depot when
//'   oral, else central), -1 for an observation, -3 for a reset (EVID 3), or -9
//'   for the start record rxode2 adds before data that begin after time 0
//' @param doseAmt bolus amount (0 for none)
//' @param doseRate infusion rate change at the record (0 for none)
//' @param theta numeric matrix, one row of (p1, v1, p2, p3, p4, p5, ka) per
//'   record
//' @param ncmt number of compartments
//' @param oral0 1 for a depot, else 0
//' @param trans parameterization code
//' @param useB `TRUE` for linCmtB() (sensitivities), `FALSE` for linCmtA()
//' @param sensType linCmtB() Jacobian method
//' @param ndiff linCmtB() derivative bit mask (0 = all)
//' @param sensPhi `linCmtSensPhi` control (-1 unset, 0, 1, 2)
//' @param calls integer matrix of extra `(which1, which2)` linCmtB() calls
//'   made after each record's value call in the output pass
//' @param callVal numeric matrix (records x calls) of the `p2` each call
//'   passes (`NA` for the record's own); a 0 x 0 matrix for none
//' @param linH finite-difference steps (length 7) for the FD methods
//' @param ss per-record steady-state type (0 none, 1 infinite infusion, 2
//'   repeated infusion, 3 repeated bolus) evaluated at that record; more by 10
//'   when it is added to the amounts, by 20 when its dose follows after a lag,
//'   by 30 for both (its solves are given in `steps`)
//' @param ssTau,ssVar steady-state interval and infusion duration or bolus
//'   amount per record
//' @param ssCmt steady-state bolus compartment per record
//' @param lagMask,originMask the model's `op->linCmtLagMask` and
//'   `op->linCmtOriginMask`
//' @param hPar,hStep with `hPar >= 0`, an H-perturbed evaluation of parameter
//'   `hPar` by `hStep` (rxode2's step-size probe)
//' @param forwardMax `linCmtForwardMax`: the most points the forward
//'   difference methods use (rxode2's default is 2)
//' @param inits the subject's initial amounts of the linCmt states (what
//'   rxode2's `u_inis()` leaves in `ind->solve` and copies to
//'   `ind->linCmtIni`), length `ncmt + oral0`, or length 0 for none
//' @param opInits the model's `op->inits` for the linCmt states, length
//'   `ncmt + oral0`, or length 0 for `inits`
//' @param hostIni `FALSE` to leave rxode2's `ind->linCmtIni` accessor
//'   (`.rxode2ptrs()` slot 121) unbound, as with an rxode2 that does not
//'   send it
//' @param steps advances rxode2 takes at a record besides the one to it, in
//'   order: the pieces before the doses it pushed into the interval, and the
//'   passes of a lagged steady state.  One row each: the record, `ind->idx`,
//'   `ind->doSS`, `ind->linSS`, `ssTau`, `ssVar`, start, end, then the event
//'   that ends it: rate change, compartment (-1 none; -2 for a call of the
//'   model that is no advance), bolus amount.  Record
//'   and index are 0-based; a 0 x 11 matrix for none
//' @param adj list (th, lane, obsRow, wH, wA) for the costate sweep entry on the tape, or empty
//' @param thetaBefore `theta` of a whole pass (solve and output) made first on
//'   the same subject, as a fit's earlier evaluation, or `NULL` for none
//' @param between `which1` of the sentinels (with `which2` 0) a model calls in
//'   each solver step after its value call, each followed by the value call
//'   again (`useB` only), or `NULL` for none
//' @return list with `val` (solve pass value per record), `lhs` (output pass
//'   value), `state` (solve buffer, one row per record) and `calls` (output
//'   pass results of `calls`, one row per record)
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtHostSim)]]
List linCmtHostSim(NumericVector t, IntegerVector doseCmt, NumericVector doseAmt,
                   NumericVector doseRate, NumericMatrix theta, int ncmt, int oral0,
                   int trans, bool useB, int sensType, int ndiff, int sensPhi,
                   IntegerMatrix calls, NumericMatrix callVal, NumericVector linH,
                   IntegerVector ss, NumericVector ssTau, NumericVector ssVar,
                   IntegerVector ssCmt, int lagMask, int originMask, int hPar,
                   double hStep, int forwardMax, NumericVector inits,
                   NumericVector opInits, bool hostIni, bool tape, List adj, NumericMatrix steps,
                   Nullable<NumericMatrix> thetaBefore = R_NilValue,
                   Nullable<IntegerVector> between = R_NilValue) {
  int n = t.size();
  int m = ncmt + oral0;
  lcSimCheck(n, m, ncmt, oral0, doseCmt, doseAmt, doseRate, theta, calls, linH,
             ss, ssTau, ssVar, ssCmt, inits);
  if ((callVal.size() != 0 && (callVal.nrow() != n || callVal.ncol() != calls.nrow())) ||
      (opInits.size() != 0 && opInits.size() != m) || steps.ncol() != 11) {
    Rcpp::stop("linCmtHostSim: inconsistent inputs");
  }
  lcSimCheckSteps(steps, n, m);
  const NumericMatrix before = lcSimBefore(thetaBefore, theta);
  lcSim sim;
  sim.t = t; sim.doseCmt = doseCmt; sim.doseAmt = doseAmt; sim.doseRate = doseRate;
  sim.theta = theta; sim.ss = ss; sim.ssTau = ssTau; sim.ssVar = ssVar; sim.ssCmt = ssCmt;
  sim.n = n; sim.ncmt = ncmt; sim.oral0 = oral0; sim.trans = trans; sim.m = m;
  sim.useB = useB; sim.hPar = hPar; sim.hStep = hStep;
  if (useB && !between.isNull()) sim.between = as<std::vector<int> >(between.get());
  sim.forwardMax = forwardMax;
  // the state width: amounts, then (linCmtB) their sensitivities
  sim.neq = useB ? (m + ncmt*(2*ncmt + oral0) + oral0) : m;
  sim.h.assign(linH.begin(), linH.end());
  sim.ini0.assign(inits.begin(), inits.end());
  sim.opIni0.assign(opInits.begin(), opInits.end());
  sim.hostIni = hostIni;
  sim.steps = steps;
  sim.lhsInSolve = true;
  sim.fillRecords();
  sim.setupStructs(sensType, ndiff, sensPhi, lagMask, originMask);
  NumericVector val(n, NA_REAL), lhs(n, NA_REAL);
  NumericMatrix callOut(n, calls.nrow()), state(n, sim.neq);
  lcSimTapeRun tr(tape, adj, ncmt, oral0);
  sim.bind();
  if (useB && !linCmtSensIsAD(sensType)) {
    // rxode2's step-size setup starts with a base solve with linH zeroed,
    // which resets the kernel's theta scaling for the first subject
    std::vector<double> hKeep = sim.h;
    std::fill(sim.h.begin(), sim.h.end(), 0.0);
    sim.solvePass(val);
    sim.h = hKeep;
    sim.freeInd();
  }
  if (!thetaBefore.isNull()) {
    sim.theta = before;
    sim.solvePass(val);
    sim.outputPass(calls, callVal, lhs, callOut);
    sim.theta = theta;
  }
  tr.start(sim);
  sim.solvePass(val);
  sim.outputPass(calls, callVal, lhs, callOut);
  sim.state(state);
  tr.finish(sim);
  sim.unbind();
  return List::create(_["val"] = val, _["lhs"] = lhs, _["state"] = state,
                      _["calls"] = callOut, _["tape"] = tr.tapeList(sim), _["adj"] = tr.adjList());
}

// adj: th, lane, obsRow (record indices), wH [obs], wA [lane][obs]; lengths are checked here, the values (lanes, rows)
// by the entry
static lcSimAdjReq lcSimAdjRead(List adj, int ncmt, int oral0) {
  lcSimAdjReq q;
  q.th = as<std::vector<double> >(adj["th"]);
  q.wH = as<std::vector<double> >(adj["wH"]);
  q.wA = as<std::vector<double> >(adj["wA"]);
  q.lane = as<std::vector<int> >(adj["lane"]);
  q.obsRow = as<std::vector<int> >(adj["obsRow"]);
  if (q.th.size() < (size_t)(2 * ncmt + oral0) || q.wH.size() != q.obsRow.size() ||
      q.wA.size() != q.obsRow.size() * q.lane.size()) {
    Rcpp::stop("linCmtHostSim: adj inputs of the wrong length");
  }
  return q;
}

struct lcSimAdjCtx { const lcSimAdjReq *q; lcSimAdjRes *r; };
static int lcSimAdjSeed(void *ctx, const double *g, double *wH, double *wA) {
  lcSimAdjCtx& c = *(lcSimAdjCtx*)ctx;
  std::copy(g, g + c.r->g.size(), c.r->g.begin());
  std::copy(c.q->wH.begin(), c.q->wH.end(), wH);
  std::copy(c.q->wA.begin(), c.q->wA.end(), wA);
  return 1;
}

// The entry linCmtAdjObs on the simulated subject's tape (bound; no R allocation)
static lcSimAdjRes lcSimAdj(lcSim& sim, const lcSimAdjReq& q) {
  lcSimAdjRes r;
  const size_t nL = q.lane.size();
  r.g.assign(q.wA.size(), 0.0);
  r.H.assign(nL * nL, 0.0);
  r.p.assign(nL, 0.0);
  lcSimAdjCtx c{&q, &r};
  linCmtAdjObsArgs a = linCmtAdjObsArgs();
  a.ncmt = sim.ncmt; a.oral = sim.oral0; a.trans = sim.trans; a.th = q.th.data();
  a.nLane = (int)nL; a.lane = q.lane.data(); a.nObs = (int)q.obsRow.size(); a.obsRow = q.obsRow.data();
  a.seed = lcSimAdjSeed; a.ctx = &c; a.H = r.H.data(); a.p = r.p.data();
  r.ok = linCmtAdjObs((rx_solving_options_ind*)&sim.ind, &a);
  r.why = a.why;
  return r;
}

// g [lane x obs], H [lane x lane], p [lane], why, ok
static List lcSimAdjList(const lcSimAdjRes& r) {
  const int nL = (int)r.p.size(), nO = nL > 0 ? (int)r.g.size() / nL : 0;
  return List::create(_["g"] = NumericMatrix(nL, nO, r.g.begin()), _["H"] = NumericMatrix(nL, nL, r.H.begin()),
                      _["p"] = r.p, _["why"] = r.why, _["ok"] = r.ok);
}

// linCmtHostResolve()'s subject: boluses into a one-depot model at the times t0
static void lcSimResolveModel(lcSim &sim, NumericVector t0, IntegerVector doseCmt,
                              NumericVector doseAmt, NumericMatrix theta, int ncmt) {
  const int n = t0.size(), m = ncmt + 1;
  sim.t = t0; sim.doseCmt = doseCmt; sim.doseAmt = doseAmt; sim.doseRate = NumericVector(n);
  sim.theta = theta; sim.ss = IntegerVector(n); sim.ssCmt = IntegerVector(n);
  sim.ssTau = NumericVector(n, 24.0); sim.ssVar = doseAmt;
  sim.n = n; sim.ncmt = ncmt; sim.oral0 = 1; sim.trans = 1; sim.m = m;
  sim.useB = true; sim.hPar = -1; sim.hStep = 0; sim.forwardMax = 2;
  sim.neq = m + ncmt*(2*ncmt + 1) + 1;
  sim.h.assign(7, 1e-4);
  sim.ini0.assign(m, 0.0);
  sim.lhsInSolve = true;
}

// Solve it again at the times t, the steady state iterated; live: the reads of
// the solve's own calc_lhs pass
static void lcSimSolveAgain(lcSim &sim, NumericVector t, int ssAt, const IntegerMatrix &calls,
                            NumericVector &val, NumericMatrix &live) {
  sim.t = t;
  lcSimTimes.assign(t.begin(), t.end());
  if (ssAt > 0) sim.ss[ssAt - 1] = 0;
  sim.iterAt = ssAt - 1;
  sim.lhsRow = [&](int i) {
    sim.call(i, -1, -1);
    for (int k = 0; k < calls.nrow(); k++) live(i, k) = sim.call(i, calls(k, 0), calls(k, 1));
  };
  sim.solvePass(val);
}

//' Solve one synthetic subject again at other event times (test hook)
//'
//' As [.linCmtHostSim()] with linCmtB(), for boluses into a model that lags
//' the depot and the central compartment: the subject is solved at the times
//' `t0`, then again at `t`, as an estimator does when a lag changes.
//'
//' @param t0,t record times of the two solves (each sorted)
//' @param doseCmt,doseAmt,theta,ncmt,calls as for [.linCmtHostSim()]
//' @param resetAt record (from 1) that is an EVID 3 reset, 0 for none
//' @param ssAt record (from 1) that is a steady-state depot bolus (interval
//'   24), 0 for none: in closed form in the first solve, iterated in the second
//' @return list of the results of `calls` in the second solve: `out` from the
//'   output pass, `live` from the solve's own calc_lhs pass
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtHostResolve)]]
List linCmtHostResolve(NumericVector t0, NumericVector t, IntegerVector doseCmt,
                       NumericVector doseAmt, NumericMatrix theta, int ncmt,
                       IntegerMatrix calls, int resetAt, int ssAt) {
  const int n = t.size();
  if (t0.size() != n || std::min(resetAt, ssAt) < 0 || std::max(resetAt, ssAt) > n) {
    Rcpp::stop("linCmtHostResolve: inconsistent inputs");
  }
  IntegerVector cmt = clone(doseCmt);
  if (resetAt > 0) cmt[resetAt - 1] = -3;  // the stand-in's reset
  lcSim sim;
  lcSimResolveModel(sim, t0, cmt, doseAmt, theta, ncmt);
  lcSimCheck(n, sim.m, ncmt, 1, cmt, doseAmt, sim.doseRate, theta, calls, NumericVector(7),
             sim.ss, sim.ssTau, sim.ssVar, sim.ssCmt, NumericVector(0));
  sim.fillRecords();
  if (ssAt > 0) sim.ss[ssAt - 1] = linCmtSsBolus;
  sim.setupStructs(3, 127, -1, 3, 3);
  NumericVector val(n, NA_REAL), lhs(n, NA_REAL);
  NumericMatrix out(n, calls.nrow()), live(n, calls.nrow()), callVal(0, 0);
  sim.bind();
  sim.solvePass(val);
  lcSimSolveAgain(sim, t, ssAt, calls, val, live);
  sim.outputPass(calls, callVal, lhs, out);
  sim.unbind();
  return List::create(_["out"] = out, _["live"] = live);
}

// linCmtHostResolve()'s subject: boluses into a one-depot model at the times t0
static void lcSimResolveModel(lcSim &sim, NumericVector t0, IntegerVector doseCmt,
                              NumericVector doseAmt, NumericMatrix theta, int ncmt) {
  const int n = t0.size(), m = ncmt + 1;
  sim.t = t0; sim.doseCmt = doseCmt; sim.doseAmt = doseAmt; sim.doseRate = NumericVector(n);
  sim.theta = theta; sim.ss = IntegerVector(n); sim.ssCmt = IntegerVector(n);
  sim.ssTau = NumericVector(n, 24.0); sim.ssVar = doseAmt;
  sim.n = n; sim.ncmt = ncmt; sim.oral0 = 1; sim.trans = 1; sim.m = m;
  sim.useB = true; sim.hPar = -1; sim.hStep = 0; sim.forwardMax = 2;
  sim.neq = m + ncmt*(2*ncmt + 1) + 1;
  sim.h.assign(7, 1e-4);
  sim.ini0.assign(m, 0.0);
  sim.lhsInSolve = true;
}

// Solve it again at the times t, the steady state iterated; live: the reads of
// the solve's own calc_lhs pass
static void lcSimSolveAgain(lcSim &sim, NumericVector t, int ssAt, const IntegerMatrix &calls,
                            NumericVector &val, NumericMatrix &live) {
  sim.t = t;
  lcSimTimes.assign(t.begin(), t.end());
  if (ssAt > 0) sim.ss[ssAt - 1] = 0;
  sim.iterAt = ssAt - 1;
  sim.lhsRow = [&](int i) {
    sim.call(i, -1, -1);
    for (int k = 0; k < calls.nrow(); k++) live(i, k) = sim.call(i, calls(k, 0), calls(k, 1));
  };
  sim.solvePass(val);
}

//' Solve one synthetic subject again at other event times (test hook)
//'
//' As [.linCmtHostSim()] with linCmtB(), for boluses into a model that lags
//' the depot and the central compartment: the subject is solved at the times
//' `t0`, then again at `t`, as an estimator does when a lag changes.
//'
//' @param t0,t record times of the two solves (each sorted)
//' @param doseCmt,doseAmt,theta,ncmt,calls as for [.linCmtHostSim()]
//' @param resetAt record (from 1) that is an EVID 3 reset, 0 for none
//' @param ssAt record (from 1) that is a steady-state depot bolus (interval
//'   24), 0 for none: in closed form in the first solve, iterated in the second
//' @return list of the results of `calls` in the second solve: `out` from the
//'   output pass, `live` from the solve's own calc_lhs pass
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtHostResolve)]]
List linCmtHostResolve(NumericVector t0, NumericVector t, IntegerVector doseCmt,
                       NumericVector doseAmt, NumericMatrix theta, int ncmt,
                       IntegerMatrix calls, int resetAt, int ssAt) {
  const int n = t.size();
  if (t0.size() != n || std::min(resetAt, ssAt) < 0 || std::max(resetAt, ssAt) > n) {
    Rcpp::stop("linCmtHostResolve: inconsistent inputs");
  }
  IntegerVector cmt = clone(doseCmt);
  if (resetAt > 0) cmt[resetAt - 1] = -3;  // the stand-in's reset
  lcSim sim;
  lcSimResolveModel(sim, t0, cmt, doseAmt, theta, ncmt);
  lcSimCheck(n, sim.m, ncmt, 1, cmt, doseAmt, sim.doseRate, theta, calls, NumericVector(7),
             sim.ss, sim.ssTau, sim.ssVar, sim.ssCmt, NumericVector(0));
  sim.fillRecords();
  if (ssAt > 0) sim.ss[ssAt - 1] = linCmtSsBolus;
  sim.setupStructs(3, 127, -1, 3, 3);
  NumericVector val(n, NA_REAL), lhs(n, NA_REAL);
  NumericMatrix out(n, calls.nrow()), live(n, calls.nrow()), callVal(0, 0);
  sim.bind();
  sim.solvePass(val);
  lcSimSolveAgain(sim, t, ssAt, calls, val, live);
  sim.outputPass(calls, callVal, lhs, out);
  sim.unbind();
  return List::create(_["out"] = out, _["live"] = live);
}

// linCmt.cpp's RX_LINCMT_ETA_MAX: the eta carry's default stride (no -39)
#define LCSIM_ETA_MAX 16

// One pass's direction layout: G (7 x E), GG (7 x E x E), F (4 x E), FF
// (4 x E x E), each either one block for every record or one per record.
// A pass may also hold order = 1: the first-order carry (-29), whose C2 reads are NA, and
// advances = k: the advance (-32) runs k times per row (the solve runs it twice per record).
struct lcSimEtaPass {
  NumericVector in[4];
  int base[4];
  int order;
  int advances;

  lcSimEtaPass(List ps, int n) {
    order = ps.containsElementNamed("order") ? as<int>(ps["order"]) : 2;
    advances = ps.containsElementNamed("advances") ? as<int>(ps["advances"]) : 1;
    const int E = LCSIM_ETA_MAX;
    const char *nm[4] = {"G", "GG", "F", "FF"};
    const int b[4] = {7*E, 7*E*E, 4*E, 4*E*E};
    for (int j = 0; j < 4; j++) {
      base[j] = b[j];
      in[j] = ps.containsElementNamed(nm[j]) ? as<NumericVector>(ps[nm[j]]) :
        NumericVector(b[j]);
      if (in[j].size() != b[j] && in[j].size() != (R_xlen_t)b[j]*n) {
        Rcpp::stop("linCmtEtaCarrySim: inconsistent inputs");
      }
    }
  }

  // record i's block of input j
  const double *row(int j, int i) const {
    R_xlen_t off = in[j].size() == base[j] ? 0 : (R_xlen_t)i*base[j];
    return in[j].begin() + off;
  }
};

// Set each nonzero entry of one input: first order (which1 w1, which2 =
// r*E + a) for rows rows, or second order (w2, (r*E + a)*E + b, a <= b).
static void lcSimEtaSet(lcSim &sim, int i, int w1, int w2, int rows,
                        const double *g1, const double *g2) {
  const int E = LCSIM_ETA_MAX;
  rx_solve *prx = (rx_solve*)&sim.rx;
  NumericMatrix &th = sim.theta;
  for (int r = 0; r < rows; r++) {
    for (int a = 0; a < E; a++) {
      double g = g1[r*E + a];
      if (g != 0.0) {
        linCmtB(prx, 0, sim.t[i], 0, sim.ncmt, sim.oral0, w1, r*E + a, sim.trans,
                th(i, 0), th(i, 1), g, th(i, 3), th(i, 4), th(i, 5), th(i, 6));
      }
      for (int b = a; b < E; b++) {
        int w = (r*E + a)*E + b;
        if (g2[w] != 0.0) {
          linCmtB(prx, 0, sim.t[i], 0, sim.ncmt, sim.oral0, w2, w, sim.trans,
                  th(i, 0), th(i, 1), g2[w], th(i, 3), th(i, 4), th(i, 5), th(i, 6));
        }
      }
    }
  }
}

// One row of an eta-carry pass, as the generated model drives it: the value
// call, then each nonzero input (-30/-31 per slot, -37/-38 per
// compartment), then the advance (-32), then the reads (-33, -34).
static void lcSimEtaRow(lcSim &sim, int i, const lcSimEtaPass &ps,
                        NumericMatrix &C1, NumericMatrix &C2) {
  const int E = LCSIM_ETA_MAX;
  sim.call(i, -1, -1);
  // the solve repeats the whole record: the inputs, then the advance
  for (int k = 0; k < ps.advances; k++) {
    // every model's layout starts with the stride (-39), which also resets the carry order
    sim.call(i, -39, E);
    lcSimEtaSet(sim, i, -30, -31, 7, ps.row(0, i), ps.row(1, i));
    lcSimEtaSet(sim, i, -37, -38, 4, ps.row(2, i), ps.row(3, i));
    // a first-order pass declares it as the generated model does (-29), every row
    if (ps.order == 1) sim.call(i, -29, 1);
    sim.call(i, -32, 0);
  }
  for (int a = 0; a < E; a++) {
    C1(i, a) = sim.call(i, -33, a);
    for (int b = 0; b < E; b++) C2(i, a*E + b) = sim.call(i, -34, a*E + b);
  }
}

//' Drive linCmtB()'s eta-space carry on one synthetic subject (test hook)
//'
//' Solves the subject as `.linCmtHostSim()` does (linCmtB(), AD Jacobian),
//' then runs each pass of `passes` back to back on the same subject, each
//' re-running every record as rxode2's output pass does and driving the
//' carry with that pass's direction layout.  Only nonzero inputs are set, as
//' the generated model does.
//'
//' @inheritParams .linCmtHostSim
//' @param passes list of direction layouts, each a list with `G` (7 * 16,
//'   element `k*16 + a` is dp_k/deta_a for slot k of (p1, v1, p2, p3, p4,
//'   p5, ka at 2*ncmt)), `GG` (7 * 16 * 16, element `(k*16 + a)*16 + b` is
//'   d2p_k/deta_a deta_b; only `a <= b` is read) and optionally `F` (4 * 16)
//'   and `FF` (4 * 16 * 16), the same for each compartment's bioavailability.
//'   Each may instead hold one such block per record, record-major.
//'   `advances` (default 1) is how often an added steady state's record is
//'   evaluated.
//' @param ssIn,ssTauIn,ssVarIn per-record steady-state type, interval and
//'   infusion duration or bolus amount as for `.linCmtHostSim()` (`NULL`:
//'   none), into the record's dose compartment
//' @param locf solve each record's interval with the previous record's
//'   parameters, as rxode2 does with `covsInterpolation = "locf"` (needs
//'   `trans` 1); `val` stays over the record's own volume
//' @param between as for `.linCmtHostSim()`
//' @return list with `val` (solve pass value per record) and `passes`, per
//'   pass a list of `C1` (records x 16, dC/deta_a) and `C2` (records x 256,
//'   column `a*16 + b` is d2C/deta_a deta_b); `inSolve` is the same list for
//'   the first layout, driven by the solve's own calc_lhs pass
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtEtaCarrySim)]]
List linCmtEtaCarrySim(NumericVector t, IntegerVector doseCmt, NumericVector doseAmt,
                       NumericVector doseRate, NumericMatrix theta, int ncmt, int oral0,
                       int trans, List passes,
                       Nullable<IntegerVector> ssIn = R_NilValue,
                       Nullable<NumericVector> ssTauIn = R_NilValue,
                       Nullable<NumericVector> ssVarIn = R_NilValue,
                       bool locf = false,
                       Nullable<IntegerVector> between = R_NilValue) {
  const int E = LCSIM_ETA_MAX;
  int n = t.size();
  int m = ncmt + oral0;
  IntegerVector ss = ssIn.isNull() ? IntegerVector(n) : IntegerVector(ssIn.get());
  NumericVector ssTau = ssTauIn.isNull() ? NumericVector(n) : NumericVector(ssTauIn.get());
  NumericVector ssVar = ssVarIn.isNull() ? NumericVector(n) : NumericVector(ssVarIn.get());
  IntegerVector ssCmt(n);
  NumericVector linH(7);
  for (int i = 0; i < n && i < doseCmt.size(); i++) ssCmt[i] = doseCmt[i] < 0 ? 0 : doseCmt[i];
  IntegerMatrix calls(0, 2);
  lcSimCheck(n, m, ncmt, oral0, doseCmt, doseAmt, doseRate, theta, calls, linH,
             ss, ssTau, ssVar, ssCmt, NumericVector(0));
  std::vector<lcSimEtaPass> layouts;
  for (R_xlen_t p = 0; p < passes.size(); p++) {
    layouts.push_back(lcSimEtaPass(as<List>(passes[p]), n));
  }
  lcSim sim;
  sim.t = t; sim.doseCmt = doseCmt; sim.doseAmt = doseAmt; sim.doseRate = doseRate;
  sim.theta = theta; sim.ss = ss; sim.ssTau = ssTau; sim.ssVar = ssVar; sim.ssCmt = ssCmt;
  sim.n = n; sim.ncmt = ncmt; sim.oral0 = oral0; sim.trans = trans; sim.m = m;
  sim.locf = locf;
  sim.useB = true; sim.hPar = -1; sim.hStep = 0.0;
  if (!between.isNull()) sim.between = as<std::vector<int> >(between.get());
  sim.lhsInSolve = true;
  sim.forwardMax = 2;
  sim.neq = m + ncmt*(2*ncmt + oral0) + oral0;
  sim.h.assign(7, 0.0);
  sim.fillRecords();
  sim.setupStructs(3, 127, -1, 0, 0);
  NumericVector val(n, NA_REAL);
  List out(passes.size());
  std::vector<NumericMatrix> C1s, C2s;
  for (size_t p = 0; p < layouts.size(); p++) {
    C1s.push_back(NumericMatrix(n, E));
    C2s.push_back(NumericMatrix(n, E*E));
    out[p] = List::create(_["C1"] = C1s[p], _["C2"] = C2s[p]);
  }
  // the solve's own calc_lhs pass drives the first layout (its reads are what
  // rxode2's lhs store keeps)
  NumericMatrix C1in(n, E), C2in(n, E*E);
  if (!layouts.empty()) {
    sim.lhsRow = [&](int i) { lcSimEtaRow(sim, i, layouts[0], C1in, C2in); };
  }
  sim.bind();
  sim.solvePass(val);
  sim.ind._rxFlag = 11;
  for (size_t p = 0; p < layouts.size(); p++) {
    for (int i = 0; i < n; i++) {
      sim.ind.idx = i;
      lcSimEtaRow(sim, i, layouts[p], C1s[p], C2s[p]);
    }
  }
  sim.unbind();
  return List::create(_["val"] = val, _["passes"] = out,
                      _["inSolve"] = List::create(_["C1"] = C1in, _["C2"] = C2in));
}
