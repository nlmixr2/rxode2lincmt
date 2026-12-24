#ifndef NDEBUG
#define NDEBUG // just in case
#endif
#define USE_FC_LEN_T
#define STRICT_R_HEADERS
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <climits>
#include <algorithm>
#include <atomic>
#include <vector>
#include <memory>
#include "lcOmp.h"
#include "lcHost.h"
#include "linCmt.h"
#include "linCmtTape.h"
#include "linCmtAdjDose.h"
#include "linCmtAdjApi.h"
#include "linCmtSensType.h"
#include "linCmtExt.h"

LCK_SHARED_J72(template);
namespace lck {
  // micro constants from the theta layout, in any scalar type of the kernel
  template <class T> Micro<T> adjMicro(int ncmt, int oral, int trans, const T *th) {
    Eigen::Matrix<T, Eigen::Dynamic, 1> p(2 * ncmt);
    for (int i = 0; i < 2 * ncmt; ++i) p[i] = th[i];
    const Eigen::Matrix<T, Eigen::Dynamic, 2> g = stan::math::macros2micros(p, ncmt, trans);
    Micro<T> mc;
    mc.ncmt = ncmt;
    mc.oral = oral;
    mc.ka = oral ? th[2 * ncmt] : T(0.0);
    mc.k10 = g(0, 1);
    mc.k12 = ncmt > 1 ? g(1, 0) : T(0.0);
    mc.k21 = ncmt > 1 ? g(1, 1) : T(0.0);
    mc.k13 = ncmt > 2 ? g(2, 0) : T(0.0);
    mc.k31 = ncmt > 2 ? g(2, 1) : T(0.0);
    return mc;
  }

  Micro<double> adjMicroD(int ncmt, int oral, int trans, const double *th) {
    return adjMicro<double>(ncmt, oral, trans, th);
  }
  Micro<stan::math::jet<7, 2> > adjMicroJ(int ncmt, int oral, int trans, const stan::math::jet<7, 2> *th) {
    return adjMicro<stan::math::jet<7, 2> >(ncmt, oral, trans, th);
  }
}  // namespace lck

#ifdef RXODE2_NO_STAN_TBB_OBSERVER
// stan-math's init_chainablestack.hpp is kept out of the build (see
// lcStanCompat.h).  Its global ad_tape_observer also created the AD tape of
// the thread that loads this DLL; constructing one ChainableStack here does
// the same.
namespace {
stan::math::ChainableStack rxode2MainThreadAdTape;
}
#endif


extern "C" double linCmtB(rx_solve *rx, int id,
                          double _t, int linCmt,
                          int ncmt, int oral0,
                          int which1, int which2,
                          int trans,
                          double p1, double v1,
                          double p2, double p3,
                          double p4, double p5,
                          double ka);


#define getLinRate IND(ind, InfusionRate) + OPT(op, linOffset)
#define isSameTime(xout, xp) (fabs((xout)-(xp)) <= 2.0*DBL_EPSILON*max2(fabs(xout),fabs(xp)))

// The linCmt() compartments rxode2 has turned off (lck::Micro::off); 0 in a steady state solve and with an rxode2
// whose table does not give ind->on.
static inline int linCmtOffMask(rx_solving_options_ind *ind, rx_solving_options *op, int oral0) {
  if (!LC_HAS(ind, on) || IND(ind, linSS) != 0 || IND(ind, on) == NULL) return 0;
  const int *on = IND(ind, on) + OPT(op, linOffset);
  return (oral0 && !on[0] ? 1 : 0) | (on[oral0] ? 0 : 2);
}

// What does this individual's REGIMEN look like, as far as the dose-time
// sensitivity (linCmtB which1 = -3) is concerned?
//
// Steady-state infusion:
//
// The dose-time sensitivity (linCmtB which1 = -3) needs dA/dt, which includes
// the infusion rate feeding the LINEAR system (ind->InfusionRate +
// op->linOffset).  rxode2 keeps that rate in force at every record, at a
// steady-state infusion too (the running infusion, the ones overlapping it
// and a constant one), and the linCmtRateHist cache returns it on a re-query
// (see linCmtBRateSlot() / linCmtBdoseTime() below, nlmixr2/rxode2#1236).  So
// a steady state needs no case of its own: the periodic solution moves with
// the delay like any other.
//
// Dosed compartments:
//
// The -dA/dt identity assumes every dose feeding the linear system carries
// the same delay, so which linCmt() compartments this individual actually
// doses has to be compared against op->linCmtLagMask (the ones the model
// lags).  `*dosedMask` is a bitmask over the linCmt() block of the physical
// compartments actually dosed (bit c = block index c, 0 = depot when oral),
// matching op->linCmtLagMask: `cmt` out of getWh() is the 0-based index into
// the full state vector and the linCmt() block starts at op->linOffset, so
// block index c = cmt - op->linOffset.  Doses into a mixed model's ODE
// compartments fall outside the block and are ignored -- they do not feed the
// linear system, and neither does a plain zero bolus: it puts nothing into
// the compartment, so it cannot break the shared-delay assumption and must
// not be allowed to refuse an otherwise answerable regimen.  ONLY that shape
// is skipped -- a zero `amt` on a rate/duration record is an infinite
// infusion, and on a replace or multiply record it sets the compartment to
// zero; both genuinely dose.
//
// The scan covers the individual's WHOLE regimen: an EVID 3 reset between a
// lagged and an unlagged dose means the two never coexist in the system, but
// resets are not in ind->idose and this does not window on them, so such a
// regimen is refused rather than answered.  That is the conservative
// direction (a loud NA, not a wrong number).
//
// Both answers come out of ONE pass over ind->idose.
// `unsplit` (optional) reports whether the regimen
// carries a record the decomposition cannot follow at all -- one that changes
// a compartment holding several origins' mass in a way the amounts alone
// cannot divide among them, so the whole decomposition, not just one row of
// it, stops being recoverable (see linCmtBorigin()):
//
//   REPLACE / MULTIPLY  rewrites or rescales a compartment outright (the
//     amounts follow it, linCmtWalkEvents(); the dose times do not).
//   ss = 2 (EVID0_SS2 / EVID0_SS20)  ADDS a steady state to whatever was
//     already there, so the result is neither a fresh SS solution to
//     attribute to the SS compartment nor a dose the amounts reveal.
static inline void linCmtDoseScan(rx_solving_options_ind *ind,
                                  rx_solving_options *op,
                                  int *dosedMask, int *ssInf,
                                  int *unsplit = NULL) {
  int mask = 0, ss = 0, rm = 0;
  int nLin = OPT(op, numLin) < 31 ? OPT(op, numLin) : 31;
  for (int i = 0; i < IND(ind, ndoses); ++i) {
    int wh, cmt, wh100, whI, wh0;
    getWh(getEvid(ind, IND(ind, idose)[i]), &wh, &cmt, &wh100, &whI, &wh0);
    int c = cmt - OPT(op, linOffset);
    if (c < 0 || c >= nLin) continue;   // not part of the linear system
    if ((wh0 == EVID0_SS0 || wh0 == EVID0_SS || wh0 == EVID0_SS20 ||
         wh0 == EVID0_SS2 || wh0 == EVID0_SSINF) &&
        whI != EVIDF_NORMAL && whI != EVIDF_REPLACE && whI != EVIDF_MULT) {
      ss = 1;
    }
    if (whI == EVIDF_REPLACE || whI == EVIDF_MULT) rm |= 1;
    if (wh0 == EVID0_SS2 || wh0 == EVID0_SS20) rm |= 2;
    if (!(whI == EVIDF_NORMAL && wh0 == EVID0_REGULAR &&
          getDoseNumber(ind, i) == 0.0)) {
      mask |= (1 << c);
    }
  }
  *dosedMask = mask;
  *ssInf = ss;
  if (unsplit != NULL) *unsplit = rm;
}

// Per-idx cache of the infusion rate feeding a linCmt() model, keyed the same
// way as the amounts cached via getAdvan()/Alast: written once, while the
// index is genuinely being solved (ind->InfusionRate live and correct), and
// read back on any later re-query of that same index (the output pass in
// rxode2_df.cpp, which clears ind->InfusionRate before recomputing lhs, or a
// backward re-query within the same solve).  width is op->numLin, the size of
// the rate vector linCmtBdoseTime()'s dAdt() expects.  linCmtB() writes this
// for every genuinely-solved idx (whether or not the model actually has an
// infusion -- it is simply 0 for a bolus-only regimen), so a re-query (grow =
// 0) should always find it; NULL is a defensive fallback for an idx that
// somehow was not, rather than a case expected to occur.
static inline double *linCmtBRateSlot(rx_solving_options_ind *ind, int idx, int width, int grow) {
  if (idx < 0 || width <= 0) return NULL;
  if (IND(ind, linCmtRateHistW) != width) {
    free(IND(ind, linCmtRateHist));
    IND(ind, linCmtRateHist) = NULL;
    IND(ind, linCmtRateHistCap) = 0;
    IND(ind, linCmtRateHistW) = width;
  }
  if (idx >= IND(ind, linCmtRateHistCap)) {
    if (!grow) return NULL;
    int newCap = IND(ind, linCmtRateHistCap) > 0 ? IND(ind, linCmtRateHistCap) : 64;
    while (idx >= newCap) newCap *= 2;
    double *np = (double*) realloc(IND(ind, linCmtRateHist), (size_t)newCap * width * sizeof(double));
    if (np == NULL) (Rf_error)("cannot allocate linCmt rate history");
    memset(np + (size_t)IND(ind, linCmtRateHistCap) * width, 0,
           (size_t)(newCap - IND(ind, linCmtRateHistCap)) * width * sizeof(double));
    IND(ind, linCmtRateHist) = np;
    IND(ind, linCmtRateHistCap) = newCap;
  }
  return IND(ind, linCmtRateHist) + (size_t)idx * width;
}

// What the dose-time derivative of each decomposition row has beside -dA/dt
// once a parameter changed between records.  With K1 before the change and K2
// after it, the derivative stays -(K1 A + r) there while -dA/dt becomes
// -(K2 A + r): e takes the difference (K2 - K1) A and decays like the amounts
// (linCmtVaryTo()).  A plain array of doubles: a cache slot holds one.
struct linCmtVary {
  double e[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX] = {0};
  double rows = 0.0;  // bit q: row q held an amount at a change
  double have = 0.0;  // th is set
  double th[7] = {0}; // the parameters of the last advance
};
#define RX_LINCMT_VARY_N ((int)(sizeof(linCmtVary)/sizeof(double)))

// Per-idx cache of the per-origin decomposition of the linCmt() amounts
// (ind->linCmtOrigin), keyed and grown exactly like linCmtBRateSlot() above
// and read back for the same reason: the output pass re-queries an index the
// live state has already moved past.  A slot is
// RX_LINCMT_ORIGIN_SLOTW(m) wide: the m*RX_LINCMT_ORIGIN_MAX decomposition,
// the `seeded` state that produced it, then the m*RX_LINCMT_ORIGIN_MAX
// propagator of the initial amounts (linCmtBind::originP), then the m*7 Jacobian of the
// lagged doses' amounts (linCmtBind::lagJ), then whether that Jacobian was carried
// (linCmtBind::lagMixed, -1 not decided).  That state has to travel
// WITH the row rather than be read off ind->linCmtOriginSeeded, because the
// output pass runs after iniSubject() has cleared the live flag -- which is
// the very reason this cache exists.  Last comes the row's linCmtVary.
#define RX_LINCMT_ORIGIN_SLOTW(m) (2*(m)*RX_LINCMT_ORIGIN_MAX + 2 + 7*(m) + RX_LINCMT_VARY_N)
#define RX_LINCMT_ORIGIN_SLOTV(m) (2*(m)*RX_LINCMT_ORIGIN_MAX + 2 + 7*(m))
#define RX_LINCMT_ORIGIN_SLOTP(m) ((m)*RX_LINCMT_ORIGIN_MAX + 1)
#define RX_LINCMT_ORIGIN_SLOTJ(m) (2*(m)*RX_LINCMT_ORIGIN_MAX + 1)
#define RX_LINCMT_ORIGIN_SLOTF(m) (2*(m)*RX_LINCMT_ORIGIN_MAX + 1 + 7*(m))
static inline double *linCmtOriginSlot(rx_solving_options_ind *ind, int idx, int width, int grow) {
  if (idx < 0 || width <= 0) return NULL;
  if (IND(ind, linCmtOriginHistW) != width) {
    free(IND(ind, linCmtOriginHist));
    IND(ind, linCmtOriginHist) = NULL;
    IND(ind, linCmtOriginHistCap) = 0;
    IND(ind, linCmtOriginHistW) = width;
  }
  if (idx >= IND(ind, linCmtOriginHistCap)) {
    if (!grow) return NULL;
    int newCap = IND(ind, linCmtOriginHistCap) > 0 ? IND(ind, linCmtOriginHistCap) : 64;
    while (idx >= newCap) newCap *= 2;
    double *np = (double*) realloc(IND(ind, linCmtOriginHist), (size_t)newCap * width * sizeof(double));
    if (np == NULL) (Rf_error)("cannot allocate linCmt origin history");
    memset(np + (size_t)IND(ind, linCmtOriginHistCap) * width, 0,
           (size_t)(newCap - IND(ind, linCmtOriginHistCap)) * width * sizeof(double));
    IND(ind, linCmtOriginHist) = np;
    IND(ind, linCmtOriginHistCap) = newCap;
  }
  return IND(ind, linCmtOriginHist) + (size_t)idx * width;
}

// The rate slot feeding linCmt block compartment `q`, or -1 when nothing can
// infuse into it.  The rate vector is getNrate() = 1 + oral0 long: depot then
// central when oral, central alone otherwise; peripherals are never infused.
static inline int linCmtOriginRateIdx(int q, int oral0) {
  return (q >= 0 && q < 1 + oral0) ? q : -1;
}

// Create linear compartment models for testing
using namespace Rcpp;

// Global linear compartment A model object Since this CAN be
// threaded, this needs to be a std::vector.  This is created once to
// reduce memory allocation and deallocation time.
typedef struct {
  stan::math::linCmtStan lc;
  Eigen::Matrix<double, -1, 1> theta;
  Eigen::Matrix<double, Eigen::Dynamic, 1> fx;
  Eigen::Matrix<double, Eigen::Dynamic, 1> yp;
  Eigen::Matrix<double, Eigen::Dynamic, 2> gg;
} linA_t;

std::vector<linA_t> __linCmtA;

extern "C" void ensureLinCmtA(int nCores) {
  if (__linCmtA.size() < nCores) {
    __linCmtA.resize(nCores);
  }
}

typedef stan::math::fvar<double> linCmtFv;


// Global linear compartment B model object
// Refactored to per-thread vector for thread safety, matching linCmtA pattern.
// Tagged rather than anonymous: the members are C++ (Eigen matrices, a Stan
// object), so a typedef naming an anonymous struct for linkage is what clang
// warns about under -Wnon-c-typedef-for-linkage.
typedef struct linB_s {
  stan::math::linCmtStan lc;
  double data[14];
  int numSens;
  Eigen::Matrix<double, Eigen::Dynamic, 1> fx;
  Eigen::Matrix<double, Eigen::Dynamic, 1> yp;
  Eigen::Matrix<double, Eigen::Dynamic, 2> g;
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> J;
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> Js;
  Eigen::Matrix<double, Eigen::Dynamic, 1> Jg;
  // d(Alast_i)/d(Alast_{i-1}) -- the state-transition Jacobian, only ever
  // populated on demand (which1 == -4, see linCmtB() below), not on every
  // ordinary call -- this is exclusively for the time-varying-covariate AD
  // fix (see project_lincmt_timevarying_covariate_bug); an ordinary,
  // constant-theta solve never requests it and pays nothing extra.
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> JAlast;
  // The individual (linCmtBind) whose row fx/J/Jg above belong to; the
  // value memo lives with the individual, so it may only hit here.
  const void *memoOwner = NULL;
  // Jg is computed when a read asks for it (a full row leaves it stale)
  bool jgStale = false;
  // Whether the solve on this thread slot reads the second-order steps (set
  // by linCmtSetHessThread()): 1 yes, 0 no, -1 never set (follow ndiff).
  int hessThread = -1;
} linB_t;

// linCmtB()'s per-INDIVIDUAL carried state, owned by rx_solving_options_ind.
//
// Everything here is state whose value ACROSS calls is the point: the window
// exists to hoist theta-only work out of the row loop, and the memo exists to
// serve the repeats the generated model makes of one row.  Held per THREAD,
// as it was, both had to be keyed on the subject id and were discarded the
// moment another individual landed on the same slot -- so the memo carried an
// id it only needed because it was in the wrong place.  Held per INDIVIDUAL
// the ids disappear, the state survives for the whole solve, and freedom from
// the thread schedule is structural rather than something the phi path has to
// restart per subject to enforce.
//
// Pure scratch (the Eigen work matrices, the kernel object) deliberately does
// NOT come here: it is overwritten on every call and has no meaning across
// them, so a per-individual copy would be memory allocated to hold nothing.
// eta-space carry: default direction stride, and the largest which1 = -39
// accepts (every which2 encoding, at most 7*E*E - 1, stays within an int)
#define RX_LINCMT_ETA_MAX 16
#define RX_LINCMT_ETA_STRIDE_MAX 1024

// The block the model's Hessian reads index (see linCmtBpubHess): NA when no
// record's Hessians are served.  Big enough for the largest shape (3-cmt oral:
// 4*7*7 + 7*7 doubles).
// Filled by a thread-safe static initializer: the first touch can come from
// several solve threads at once.
static const double *linCmtNaBlock() {
  static const double *blk = [] {
    static double b[256];
    for (int i = 0; i < 256; ++i) b[i] = NA_REAL;
    return (const double *)b;
  }();
  return blk;
}

// What the solve did with the bolus, replace or multiply record at sorted position j, as rxode2 tells it: 1 applied, *f
// its f(); 0 not applied (a reset or a steady-state dose cancelled it); -1 not known (or an rxode2 that does not tell).
static inline int linCmtTapeApplied(rx_solving_options_ind *ind, int j, double *f) {
  *f = NA_REAL;
  if (_lcDoseRec == NULL) return -1;
  if (_lcDoseRec(ind, j, f) == -2) return 0;
  return std::isnan(*f) ? -1 : 1;
}

// The dosing records of the solve as the event list of linCmtAdjDose.h
struct LinCmtDoseList {
  rx_solving_options_ind *ind;
  std::vector<lck::DoseRec> rec;
  std::vector<std::pair<int, int> > open;  // the running infusions: position in rec, raw record
  // after the solve (the adjoint): only the records rxode2 says it applied, and the stops it paired
  bool solved = false;
  std::vector<lck::DoseRec> ini;           // the initial amounts (the adjoint), which a reset puts back
  void initial(int at) {
    for (lck::DoseRec r : ini) { r.at = at; rec.push_back(r); }
  }

  // the start of the infusion that raw record `raw` (sorted position at) stops, -1 without
  int startOf(int raw, int at, bool model) {
    double f;
    const int paired = solved ? _lcDoseRec(ind, at, &f) : -1;
    for (size_t i = 0; i < open.size(); ++i) {
      const int on = open[i].second, start = open[i].first;
      const bool same = getEvid(ind, on) == getEvid(ind, raw) && getDose(ind, on) == -getDose(ind, raw);
      if (solved ? on != paired : (model ? on != raw - 1 : !same)) continue;
      open.erase(open.begin() + i);
      return start;
    }
    return -1;
  }
  void infusion(int raw, int whI, lck::DoseRec& r) {
    const bool rateOn = whI == EVIDF_MODEL_RATE_ON, durOn = whI == EVIDF_MODEL_DUR_ON;
    const bool modelOff = whI == EVIDF_MODEL_RATE_OFF || whI == EVIDF_MODEL_DUR_OFF;
    if (modelOff || (!rateOn && !durOn && r.amt < 0.0)) {
      r.type = lck::DoseRec::STOP;
      r.on = startOf(raw, r.at, modelOff);
      return;
    }
    r.type = whI == EVIDF_INF_RATE ? lck::DoseRec::FIXED_RATE : lck::DoseRec::FIXED_DUR;
    if (rateOn || durOn) {  // rxode2 keeps the rate in the record of the stop, which follows
      r.type = rateOn ? lck::DoseRec::MODEL_RATE : lck::DoseRec::MODEL_DUR;
      r.rate = -getDose(ind, raw + 1);
    }
    open.push_back(std::make_pair((int)rec.size(), raw));
  }
  // the kind of the dosing record r (raw record raw, compartment number cmt); false: one the list does not follow
  bool kind(int raw, int wh0, int whI, int cmt, lck::DoseRec& r) {
    if (wh0 == EVID0_ONDOSE) { r.type = lck::DoseRec::ON; r.amt = 0.0; }
    else if (wh0 == EVID0_OFF) {  // rxode2 sets the amount of a turned-off compartment to its initial one
      rx_solve *rx = getRxSolve_();
      const double *ini = OPT(RXS(rx, op), inits);
      r.type = lck::DoseRec::OFF;
      r.amt = ini != NULL ? ini[cmt] : 0.0;
    }
    else if (wh0 != EVID0_REGULAR) return false;
    else if (whI == EVIDF_REPLACE) r.type = lck::DoseRec::REPLACE;
    else if (whI == EVIDF_MULT) r.type = lck::DoseRec::MULT;
    else if (whI != EVIDF_NORMAL) infusion(raw, whI, r);
    return true;
  }
  // the record at sorted position at; false: a kind the list does not follow (a steady-state dose), or a record of
  // which rxode2 does not tell whether it was applied
  bool add(int at, int n, int off) {
    const int raw = IND(ind, ix)[at], ev = getEvid(ind, raw);
    if (ev == 3) {
      rec.push_back(lck::DoseRec{at, lck::DoseRec::RESET, 0, 0.0, 0.0, -1});
      initial(at);
    }
    if (ev < 100) return true;
    int wh, cmt, wh100, whI, wh0;
    getWh(ev, &wh, &cmt, &wh100, &whI, &wh0);
    const int c = cmt - off;
    const bool other = c < 0 || c >= n || wh0 == EVID0_PHANTOM;
    if (other) return true;
    double f = NA_REAL;
    const int applied = solved && wh0 != EVID0_ONDOSE ? linCmtTapeApplied(ind, at, &f) : 1;
    if (applied == 0) return true;
    lck::DoseRec r{at, lck::DoseRec::BOLUS, c, getDose(ind, raw), 0.0, -1};
    r.f = f;
    if (!kind(raw, wh0, whI, cmt, r)) return false;
    if (r.type <= lck::DoseRec::MULT && applied < 0) return false;
    rec.push_back(r);
    return true;
  }
};

// The sensitivities to the dose parameters (which1 = -16): one tangent of the amounts per modeled f(), alag(), rate()
// and dur() (op->linCmtOriginMask, bits 8 + 4*c + kind).  Between two solved records the records of the event table
// act through lck::doseJump(), the rule the adjoint uses; over the interval a tangent is one more vector of the kernel,
// with the derivative of the rates as its rate.
struct LinCmtDoseFwd {
  typedef Eigen::Matrix<double, Eigen::Dynamic, 1> Vec;
  struct Seq {
    lck::DoseSeq q;
    lck::DoseBuild b;
    LinCmtDoseList list;
    Seq(rx_solving_options_ind *ind, int oral, const int *lane, const double *val, int n) :
      b(q, oral, lane, val, n, true), list{ind, {}, {}} {}
  };
  std::unique_ptr<Seq> s;
  int m = 0, n = 0;                       // amounts, lanes
  int lane[16];
  int at = -1, solved = -1;               // the record the state stands at, the last solved one
  bool bad = false;                       // a record the list does not follow, or amounts that differ from the solve's
  // steady state: the starts and stops still to come (at: DoseBuild::now()), and the records of the table they replace
  struct Due { double at, len; lck::DoseRec r; };
  std::vector<Due> due;
  std::vector<int> skip;
  int search = -1;                        // the record of the last steady-state search
  double from = NAN, time = 0.0;          // the start of the last solved interval; the time of the state
  bool ss = false;                        // a steady state was seen: the records rxode2 pushed are its own
  Vec x, xEnd;                            // the amounts before and after the interval of record `solved`
  std::vector<Vec> T, tEnd;
  std::vector<double> hist;               // [record][lane][amount]
  std::vector<unsigned char> have;
};

typedef struct linCmtBind_s {
  // MUST stay the first member: the generated model's second-order reads
  // (rxode2_model_shared.h, _rxLcBsw) load it through ind->linCmtBind without
  // a call.  The record block hessCur serves (amount Hessians, then the
  // concentration Hessian), or the NA block; kept by linCmtBpubHess().
  const double *hessBlk = linCmtNaBlock();
  // Last-row value memo: a repeated (-1,-1) call for the same row (the
  // generated model executes the value line from dydt, calc_lhs and the
  // output pass) returns the cached adjustF() result and leaves J/Jg/fx
  // standing for the reads.  Keyed on everything the value depends on;
  // invalidated by a model reshape and by any carry/dose-time sentinel.
  // Row last served by the thin value path (fx + Vc only): J/Jg are stale
  // for that row until a call-form query lazily restores them.
  int liteIdx = -1;
  int memoIdx = -1, memoFlag = -1, memoDoSS = -1, memoHpar = -9;
  double memoT = 0.0, memoH = 0.0, memoHV = 0.0, memoVal = 0.0;
  double memoArgs[7] = {0, 0, 0, 0, 0, 0, 0};
  // Second-order history (diffHess models), per record idx: the m amount Hessians
  // (m*n*n, the quadratic carry for the next record) then the central
  // concentration Hessian (n*n).  Filled on each solved row, read back on
  // restore rows; hessCur is the record the which1 = -20 reads serve.
  std::vector<double> hessHist;
  std::vector<double> hessEv; // a restored row's Hessians at its own amounts (hessCur = -2)
  std::vector<unsigned char> hessHave;
  std::vector<double> hessCen; // central amount each step ended with, before the record's dose
  std::vector<double> hessTh; // the parameters of each step (7 per record)
  int hessStride = 0, hessCur = -1;
  // offsets of the which1 = -20 / -21 reads in the record's Hessian block (-1: out of range), per
  // model shape key = 2*ncmt + oral0 (the read is the cheapest call a model makes: no divisions)
  std::vector<int> hessOff, hessOffC;
  int hessKey = -1, hessKeyStride = 0;
  // -1 not yet checked; 1 when this subject's doses take carry paths the
  // Hessian does not follow (origin redistribution, added steady state).
  int hessUnsupported = -1;
  int hessLast = -1; // record of the last second-order step taken
  int rateIdx = -1; // record whose interval's rate linCmtBcacheRate() cached last
  // adjoint tape (linCmtAdjTape): off by default, so a normal solve pays one branch per row
  // tapeBad: a steady state the tape cannot follow (refused); tapeSkip: the solve just begun has no row; tapeIter: 1 +
  // the record whose steady state was iterated without a closed form; tapeSs: the closed-form steady state waiting for
  // its row
  int tapeOn = 0, tapeBad = 0, tapeSkip = 0, tapeIter = 0;
  int tapeOff = 0, tapeN = 0;  // compartment number of the first linCmt() amount, number of amounts
  double tapeFrom = NAN;       // the time the last row starts from
  lck::TapeSs tapeSs;
  std::vector<lck::TapeRow> tape;
  // where the running advance starts from: a record's block, -1 zeros, -2 hessEntry (the block
  // the advance itself overwrites)
  int hessFrom = -1;
  std::vector<double> hessEntry;
  // Where rxode2 is in this subject's solve (linCmtBseqNote()): ind->solvedIdx at the last call,
  // then the advance being taken.  One record can take several: the pieces between doses rxode2
  // pushed into its interval, and the passes of a steady state.
  int seqSolved = -1, seqRec = -1, seqSs = 0;
  bool seqFirstDone = false; // the first record is finished (ind->solvedIdx is 0 before and after)
  bool seqFresh = false; // this call starts an advance (false: repeats the one it started)
  double seqPrior = NAN, seqA[RX_LINCMT_ORIGIN_MAX] = {0};
  // the infusion rates in force after each record's own events (linCmtBrateAfter())
  std::vector<double> rateAfter;
  std::vector<unsigned char> rateAfterHave;
  // Set by linCmtFreeInd(): the subject is being released, not reset.
  int finalFree = 0;
  // The parameters of the last second-order step: the quadratic carry
  // expands around one parameter vector, so a change between steps (a
  // time-varying covariate) is a carry this does not follow.
  double hessTheta[7] = {0, 0, 0, 0, 0, 0, 0};
  // eta-space second-order carry (which1 = -30 .. -39; time-varying
  // parameters): this row's dp/deta and d2p/deta2 per slot, the carried
  // amounts' eta gradient/Hessian and the last row's concentration ones.
  // The inputs (etaG, etaGG, etaF1, etaF2) are row-local: cleared once the
  // row's advance has used them.  etaN is the pass's direction count,
  // etaNrow the count this row's inputs reach.
  int etaN = 0, etaNrow = 0, etaPrevIdx = -1, etaValid = 1, etaScan = -1;
  // direction stride of the sentinels' which2 encoding (which1 = -39), and
  // whether the last -39 was refused (the row's encoding is then unknown)
  int etaE = RX_LINCMT_ETA_MAX, etaEbad = 0;
  // the carry's order (which1 = -29): 1 when the model reads no second-order carry value
  int etaOrder = 2;
  double etaTlast = NAN;
  // the last advance's row, time, parameters and inputs: the same advance again is a no-op
  std::vector<double> etaSig, etaScratch;
  std::vector<double> etaG, etaGG, etaS1, etaS2, etaC1, etaC2;
  // this row's dF_c/deta and d2F_c/deta2 per linear compartment c (-37/-38):
  // a bolus into c on this row enters as F(eta)*amt
  std::vector<double> etaF1, etaF2;
  // the parameters the solve advanced each record with (7 per record), and
  // the previous row's local parameter model (p, dp/deta, d2p/deta2): which
  // row's parameters govern an interval depends on the covariate
  // interpolation, so the advance uses the one the solve actually used
  std::vector<double> solveTh;
  std::vector<unsigned char> solveThHave;
  double etaPprev[7] = {0, 0, 0, 0, 0, 0, 0};
  std::vector<double> etaGprev, etaGGprev;
  int etaHavePrev = 0;
  // The per-origin decomposition's propagator of the initial amounts: row k
  // is the amounts a unit initial amount in compartment k has become, laid
  // out as ind->linCmtOrigin.  Times the initial amounts
  // (linCmtOriginIni0()) it is the initial-condition row, the part of the
  // amounts never read as a dose; alone it is
  // d amounts / d A0 (which1 = -11).  Row entry and output state, rolled
  // forward with ind->linCmtOrigin / linCmtOriginOut.
  double originP[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX] = {0};
  double originPOut[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX] = {0};
  int originPSet = 0;
  // The lagged doses' amounts' Jacobian over the full theta (m rows of 7), carried like
  // originP, for a regimen that doses a lagged compartment beside an unlagged one or nonzero
  // initial amounts (the lag reads use it); lagMixed: -1 not decided yet, 0 no (nothing is
  // carried), 1 yes, decided again at the first advance of each solve.
  double lagJ[RX_LINCMT_ORIGIN_MAX*7] = {0};
  double lagJOut[RX_LINCMT_ORIGIN_MAX*7] = {0};
  int lagMixed = -1;
  linCmtVary vary, varyOut;
  int originFrom = -1; // record the decomposition is advanced from
  LinCmtDoseFwd fwd;
} linCmtBind;
// rxode2's generated models read it at offset 0
static_assert(offsetof(linCmtBind, hessBlk) == 0, "hessBlk must stay the first member of linCmtBind");

// Allocated on first touch inside the solve; released with the subject in
// rxFreeInd().  One individual is only ever solved by one thread at a time,
// so this needs no locking.
// Bitwise equality for cache keys (NaN matches NaN).
static inline bool linCmtSameBits(double a, double b) {
  uint64_t x, y;
  memcpy(&x, &a, sizeof(double));
  memcpy(&y, &b, sizeof(double));
  return x == y;
}

#if defined(__GNUC__)
#define LINCMT_NOINLINE __attribute__((noinline))
#else
#define LINCMT_NOINLINE
#endif

// Point the model's reads at the record block the next which1 = -20 / -21 read serves (the
// answer of linCmtBhessRead).  Called when a call that may move hessCur or the history returns.
static inline void linCmtBpubHess(linCmtBind &wsp) {
  if (wsp.hessCur == -2) {
    wsp.hessBlk = wsp.hessEv.data();
    return;
  }
  wsp.hessBlk = (wsp.hessCur >= 0 && wsp.hessStride > 0 &&
                 (size_t)(wsp.hessCur + 1)*wsp.hessStride <= wsp.hessHist.size())
    ? &wsp.hessHist[(size_t)wsp.hessCur*wsp.hessStride] : linCmtNaBlock();
}

// the same for a model that reads Hessians (the parser sets diffHess in ndiff); others never do
static inline void linCmtBpubHessRx(rx_solve *rx, linCmtBind &wsp) {
  if (RXS(rx, ndiff) & diffHess) linCmtBpubHess(wsp);
}

static inline __attribute__((always_inline)) linCmtBind &linCmtBindGet(rx_solving_options_ind *ind) {
  if (IND(ind, linCmtBind) == NULL) {
    IND(ind, linCmtBind) = (void*) new linCmtBind();
  }
  return *((linCmtBind*)(IND(ind, linCmtBind)));
}

// rxode2 calls this both to reset the subject's state at a steady-state solve
// (invalidating the value memo and window) and, after linCmtFreeInd(), to
// release it.  A reset keeps the second-order history: it is the record's
// carried curvature, which a steady-state solve advances through (its state
// buffers survive the reset too).  It keeps the per-origin initial-condition
// row for the same reason: ind->linCmtOrigin, the rest of the decomposition,
// survives it.
extern "C" void linCmtBindFree(rx_solving_options_ind *ind) {
  if (IND(ind, linCmtBind) != NULL) {
    linCmtBind *b = (linCmtBind*)(IND(ind, linCmtBind));
    if (!b->finalFree && (b->hessStride > 0 || !b->etaS1.empty() || b->originPSet || b->tapeOn ||
                          b->seqSolved >= 0 || b->fwd.s)) {
      linCmtBind keep;
      keep.hessHist.swap(b->hessHist);
      keep.hessEv.swap(b->hessEv);
      keep.hessHave.swap(b->hessHave);
      keep.hessCen.swap(b->hessCen);
      keep.hessTh.swap(b->hessTh);
      keep.hessStride = b->hessStride;
      keep.hessCur = b->hessCur;
      keep.hessLast = b->hessLast;
      keep.hessFrom = b->hessFrom;
      keep.hessEntry.swap(b->hessEntry);
      keep.seqSolved = b->seqSolved; keep.seqRec = b->seqRec; keep.seqSs = b->seqSs;
      keep.seqFirstDone = b->seqFirstDone;
      keep.seqPrior = b->seqPrior;
      memcpy(keep.seqA, b->seqA, sizeof(keep.seqA));
      keep.rateAfter.swap(b->rateAfter); keep.rateAfterHave.swap(b->rateAfterHave);
      keep.hessUnsupported = b->hessUnsupported;
      memcpy(keep.hessTheta, b->hessTheta, sizeof(keep.hessTheta));
      keep.etaN = b->etaN; keep.etaNrow = b->etaNrow;
      keep.etaPrevIdx = b->etaPrevIdx;
      keep.etaValid = b->etaValid; keep.etaScan = b->etaScan;
      keep.etaTlast = b->etaTlast; keep.etaE = b->etaE;
      keep.etaEbad = b->etaEbad; keep.etaOrder = b->etaOrder;
      keep.etaG.swap(b->etaG); keep.etaGG.swap(b->etaGG);
      keep.etaS1.swap(b->etaS1); keep.etaS2.swap(b->etaS2);
      keep.etaC1.swap(b->etaC1); keep.etaC2.swap(b->etaC2);
      keep.etaF1.swap(b->etaF1); keep.etaF2.swap(b->etaF2);
      keep.solveTh.swap(b->solveTh); keep.solveThHave.swap(b->solveThHave);
      memcpy(keep.etaPprev, b->etaPprev, sizeof(keep.etaPprev));
      keep.etaGprev.swap(b->etaGprev); keep.etaGGprev.swap(b->etaGGprev);
      keep.etaHavePrev = b->etaHavePrev;
      memcpy(keep.originP, b->originP, sizeof(keep.originP));
      memcpy(keep.originPOut, b->originPOut, sizeof(keep.originPOut));
      keep.originPSet = b->originPSet;
      // the adjoint tape records through a steady-state reset (the record is part of the sweep)
      keep.tapeOn = b->tapeOn; keep.tape.swap(b->tape);
      keep.tapeOff = b->tapeOff; keep.tapeN = b->tapeN; keep.tapeFrom = b->tapeFrom;
      keep.tapeBad = b->tapeBad; keep.tapeSkip = b->tapeSkip; keep.tapeIter = b->tapeIter; keep.tapeSs = b->tapeSs;
      memcpy(keep.lagJ, b->lagJ, sizeof(keep.lagJ));
      memcpy(keep.lagJOut, b->lagJOut, sizeof(keep.lagJOut));
      keep.lagMixed = b->lagMixed;
      keep.vary = b->vary;
      keep.varyOut = b->varyOut;
      keep.originFrom = b->originFrom;
      keep.fwd = std::move(b->fwd);
      *b = std::move(keep);
      linCmtBpubHess(*b);
      return;
    }
    delete b;
    IND(ind, linCmtBind) = NULL;
  }
}

std::vector<linB_t> __linCmtB;

// linCmtB(which1 = -3)'s rate history and (-9/-10)'s per-origin amount
// history are realloc'd in this DLL, so they are freed here too; rxode2 calls
// this from rxFreeInd (a free() in its DLL could use a different heap).
extern "C" void linCmtFreeInd(rx_solving_options_ind *ind) {
  if (IND(ind, linCmtBind) != NULL) {
    ((linCmtBind*)(IND(ind, linCmtBind)))->finalFree = 1; // released next
  }
  free(IND(ind, linCmtRateHist));
  IND(ind, linCmtRateHist) = NULL;
  IND(ind, linCmtRateHistCap) = 0;
  IND(ind, linCmtRateHistW) = 0;
  free(IND(ind, linCmtOriginHist));
  IND(ind, linCmtOriginHist) = NULL;
  IND(ind, linCmtOriginHistCap) = 0;
  IND(ind, linCmtOriginHistW) = 0;
}

extern "C" void ensureLinCmtB(int nCores) {
  if ((int)__linCmtB.size() < nCores) {
    __linCmtB.resize(nCores);
  }
}

// (Re)size a thread's linCmtB slot for a model shape: the kernel AND the
// per-slot scratch (fx/J/Js/Jg/yp/g, numSens).  Every path that can be the
// first touch of a slot for a shape must go through here -- sizing only the
// kernel leaves isSame() true for the next ordinary call, which then skips
// this block and runs on zero-length scratch.
static inline void linCmtBsetModel(linB_t &lcb, linCmtBind &wsp,
                                   int ncmt, int oral0, int trans,
                                   int linSS, rx_solve *rx) {
  wsp.memoIdx = -1; // reshape invalidates the last-row value memo
  wsp.liteIdx = -1;
  lcb.memoOwner = NULL; // and the slot's fx/J/Jg belong to no row yet
  lcb.lc.setModelType(ncmt, oral0, trans, linSS, RXS(rx, ndiff));
  int npars = lcb.lc.getNpars();
  lcb.fx = Eigen::Matrix<double, Eigen::Dynamic, 1>(ncmt + oral0);
  lcb.J = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>::Constant(ncmt + oral0, npars, NA_REAL);
  lcb.numSens = lcb.lc.numSens();
  lcb.Js = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>(ncmt + oral0, lcb.numSens);
  lcb.Jg = Eigen::Matrix<double, Eigen::Dynamic, 1>(npars);
  lcb.yp = Eigen::Matrix<double, Eigen::Dynamic, 1>(ncmt + oral0);
  lcb.g = Eigen::Matrix<double, Eigen::Dynamic, 2>(ncmt, 2);
  lcb.lc.setForwardOpts(RXS(rx, linCmtSuspect), RXS(rx, linCmtForwardMax));
}

#define linCmtBaddrTheta 0
#define linCmtBaddrThetaSens 1
static inline double * getLinCmtDoubleAddr(linB_t &lcb, int type) {
  switch (type) {
  case linCmtBaddrTheta: // max 7
    return lcb.data;
  case linCmtBaddrThetaSens:  // max 7
    return &lcb.data[7];
  // note fx needs cannot be a Map for use in stan :(
  }
  return NULL;
}

// Fill a macro-parameter vector in the order macros2micros() expects, which
// depends on the compartment count and whether the model is oral.  Templated
// on the target because the callers hold theta either as its own Matrix or as
// an Eigen::Map over per-thread scratch.  Returns 0 for a shape that is not a
// linCmt() model, leaving the vector untouched.
template <typename T>
static inline int linCmtFillTheta(T &th, int ncmt, int oral0,
                                  double p1, double v1,
                                  double p2, double p3,
                                  double p4, double p5,
                                  double ka) {
  switch (ncmt + 10*oral0) {
  case 1:  th << p1, v1; return 1;
  case 11: th << p1, v1, ka; return 1;
  case 2:  th << p1, v1, p2, p3; return 1;
  case 12: th << p1, v1, p2, p3, ka; return 1;
  case 3:  th << p1, v1, p2, p3, p4, p5; return 1;
  case 13: th << p1, v1, p2, p3, p4, p5, ka; return 1;
  }
  return 0;
}

// Reverse-mode AD under -DSTAN_THREADS keeps one tape per thread
// (AutodiffStackSingleton::instance_ is thread_local) but creates it lazily;
// an OpenMP worker that never built a ChainableStack has a null tape and
// crashes on its first var.  One static thread_local per thread creates it
// exactly once (a no-op on a thread that already has one).
static inline void linCmtRevTapeInit() {
  static thread_local stan::math::ChainableStack _rxLinCmtTape;
  (void)_rxLinCmtTape;
}

// ---- row counters (tests and benchmarks) -------------------------------------

static int linCmtSeqFullN = 0;
// A diagnostic counter bumped on every row: a plain load and store (a racy bump can lose a
// count, never corrupt one) instead of a locked add
static inline void lcBump(int &c) {
  __atomic_store_n(&c, __atomic_load_n(&c, __ATOMIC_RELAXED) + 1, __ATOMIC_RELAXED);
}
// Rows whose kernel took the single multi-direction (dualN) pass.
static int linCmtSeqDualN = 0;
static int linCmtValCompN = 0, linCmtValRestN = 0, linCmtMemoHitN = 0;
static int linCmtValLiteN = 0;
//' Read (and optionally reset) the linCmt() row counters
//'
//' @param reset logical; when TRUE zero the counters after reading
//' @return named integer vector: seqFullRows (gradient rows through the
//'   kernel), valueCompute (value executions that solved the row),
//'   valueRestore (value executions that restored an already-solved row),
//'   memoHit (value executions short-circuited by the last-row memo),
//'   valueLite (already-solved value re-executions served by the thin
//'   fx-plus-scaling path with the Jacobian restore skipped), dualRows
//'   (gradient rows that took one multi-direction pass)
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtSeqStats)]]
IntegerVector linCmtSeqStats(bool reset = false) {
  IntegerVector r = IntegerVector::create(_["seqFullRows"] = linCmtSeqFullN,
                                          _["valueCompute"] = linCmtValCompN,
                                          _["valueRestore"] = linCmtValRestN,
                                          _["memoHit"] = linCmtMemoHitN,
                                          _["valueLite"] = linCmtValLiteN,
                                          _["dualRows"] = linCmtSeqDualN);
  if (reset) {
    linCmtSeqFullN = linCmtSeqDualN = 0;
    linCmtValCompN = linCmtValRestN = linCmtMemoHitN = 0;
    linCmtValLiteN = 0;
  }
  return r;
}

// Alast snapshot returned by linCmtModelDouble().
static inline NumericVector linCmtModelDoubleAlast(const double *asave, int nAlast) {
  NumericVector Alast(nAlast);
  for (int i = 0; i < nAlast; i++) {
    Alast[i] = asave[i];
  }
  return Alast;
}

// Jacobian for linCmtModelDouble(); false for a sensType it does not
// support.  The AD methods (3/30 forward fvar, 32 multi-direction fvar,
// 31 reverse) need no step.  The finite differences use sensH: 1/10
// forward, 2/20 central (rxode2 estimates the 1/2 step per subject, which a
// single kernel call cannot).  Like linCmtBfdJac(), they need the base value
// from calcFx() first.
static inline bool linCmtModelDoubleJac(stan::math::linCmtStan &lc, int sensType,
                                        double sensH,
                                        Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1>> &thetaSens,
                                        Eigen::Matrix<double, Eigen::Dynamic, 1> &fx,
                                        Eigen::Matrix<double, -1, -1> &Js) {
  Eigen::Matrix<double, Eigen::Dynamic, 1> h =
    Eigen::Matrix<double, Eigen::Dynamic, 1>::Constant(thetaSens.size(), sensH);
  switch (sensType) {
  case 1:
  case 10: // forward
    lc.calcFx(thetaSens);
    lc.fForwardJac(thetaSens, h.data(), fx, Js);
    return true;
  case 2:
  case 20: // central
    lc.calcFx(thetaSens);
    lc.fCentralJac(thetaSens, h.data(), fx, Js);
    return true;
  case 31: // reverse-mode AD
    linCmtRevTapeInit();
    stan::math::jacobian(lc, thetaSens, fx, Js);
    return true;
  case 3:   // "AD": forward-mode fvar, the same as linCmtB()'s own dispatch
  case 30:  // explicit forward-mode AD; matches 31 to round-off
    lc.linCmtFwdJac(thetaSens, fx, Js);
    return true;
  case 32:  // "ADm": all directions in one forward-mode pass; bitwise as 3
    lc.linCmtDualJac(thetaSens, fx, Js);
    return true;
  default:
    return false;
  }
}

//' Advance a linear compartment model by one step
//'
//' Advances the amounts of a one, two or three compartment linear model by
//' `dt` and returns the central concentration, optionally with its
//' derivatives.  This is the per-row kernel behind rxode2's `linCmt()`.
//'
//' At a steady state with exactly `q = 0` the derivative with respect to `q` is
//' that of an empty peripheral compartment and differs from the limit
//' `q -> 0`: estimate `q` on the log scale or with a lower bound above 0.
//' This holds for automatic differentiation (the default); at `q = 0` forward
//' differences give the limit and central differences `NaN`, because their step
//' below 0 has no steady state.
//'
//' @param dt time step
//' @param p1,v1,p2,p3,p4,p5 parameters in the `trans` parameterization (see
//'   [linCmtMicros()])
//' @param ka absorption rate constant (used when `oral0` is 1)
//' @param alastNV amounts at the start of the step (depot first when
//'   `oral0` is 1, then central and peripherals); with `deriv = TRUE`
//'   followed by their parameter sensitivities
//' @param rateNV zero-order rates into each compartment, in the same order
//' @param ncmt number of compartments, 1 to 3
//' @param oral0 1 when the model has a depot compartment, otherwise 0
//' @param trans parameterization number
//' @param deriv logical; also return the derivatives
//' @param type 0 for a regular step; 1 and 2 steady-state infusion, 3
//'   steady-state bolus
//' @param tau steady-state dosing interval
//' @param tinf steady-state infusion duration
//' @param amt steady-state bolus amount
//' @param bolusCmt steady-state bolus compartment
//' @param ndiff differentiation bit mask as used by rxode2 (`ka` 1, `p1` 2,
//'   `v1` 4, `p2` 8, `p3` 16, `p4` 32, `p5` 64)
//' @param sensType derivative method: 3 or 30 forward-mode automatic
//'   differentiation, 32 all directions in one forward-mode pass, 31
//'   reverse mode, 100 automatic choice, 1 or 10 forward and 2 or 20
//'   central differences with step `sensH`
//' @param sensH finite-difference step for `sensType` 1, 2, 10 and 20
//' @return list with `val` (central concentration) and `Alast` (carried
//'   state after the step); with `deriv = TRUE` also `J` (Jacobian of the
//'   amounts) and `Jg` (gradient of `val`)
//' @export
//' @examples
//' linCmtModelDouble(1, 2, 20, 0, 0, 0, 0, 0, 100, 0, 1L, 0L, 1L, FALSE,
//'                   0L, 0, 0, 0, 0L, 0L)
// [[Rcpp::export]]
RObject linCmtModelDouble(double dt,
                          double p1, double v1, double p2,
                          double p3, double p4, double p5,
                          double ka,
                          NumericVector alastNV, NumericVector rateNV,
                          const int ncmt, const int oral0, const int trans,
                          bool deriv,
                          int type,
                          double tau, double tinf, double amt,
                          int bolusCmt,
                          int ndiff,
                          int sensType=3,
                          double sensH=0.001) {
  stan::math::linCmtStan lc(ncmt, oral0, trans, deriv, type, ndiff);
  if (type == linCmtSsInf) {
    lc.setSsInf(tinf, tau);
  } else if (type == linCmtSsBolus) {
    lc.setSsBolus(amt, tau, bolusCmt);
  }
  Eigen::Matrix<double, -1, 1> theta0;
  Eigen::Matrix<double, -1, 1> alast0 = as<Eigen::Matrix<double, -1, 1> >(alastNV);
  Eigen::Matrix<double, -1, 1> rate = as<Eigen::Matrix<double, -1, 1> >(rateNV);
  int nAlast = lc.getNalast();

  if (alast0.size() != nAlast) {
    Rcpp::stop("Alast0 size needs to be %d", nAlast);
  }
  theta0.resize(lc.getNpars());
  Eigen::Map<Eigen::Matrix<double, -1, 1>> theta(theta0.data(), theta0.size());

  linCmtFillTheta(theta, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);

  int numSens = lc.numSens();
  Eigen::Matrix<double, Eigen::Dynamic, 1> thetaSens0(numSens);
  Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1>> thetaSens(thetaSens0.data(), thetaSens0.size());

  Eigen::Matrix<double, 7, 1> scale;
  scale.setZero();

  // The AD methods (3/30 forward fvar, 31 reverse, 100 auto -> forward) use
  // the unscaled (isAD = true) path so the Jacobian comes out in true-theta
  // units.
  sensType = linCmtSensResolveAuto(sensType, ndiff, ncmt, oral0);
  lc.sensTheta(theta, thetaSens, linCmtSensIsAD(sensType), scale.data());

  double *a = new double[nAlast];
  double *asave = new double[nAlast];
  double *r = new double[lc.getNrate()];
  lc.setPtr(a, r, asave);
  lc.setAlast(alast0, nAlast);
  lc.setRate(rate.data());
  lc.setDt(dt);
  List retList;
  if (deriv) {
    Eigen::Matrix<double, Eigen::Dynamic, 1> fx;
    Eigen::Matrix<double, -1, -1> Js(ncmt+ oral0, numSens);
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> J =
      Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>::Constant(ncmt + oral0, 2*ncmt+ oral0, NA_REAL);
    lc.resizeModel();

    Eigen::Matrix<double, Eigen::Dynamic, 1> yp(ncmt+oral0, 1);
    Eigen::Matrix<double, Eigen::Dynamic, 2> g(ncmt, 2);
    lc.linAcalcAlast(yp, g, theta);

    if (!linCmtModelDoubleJac(lc, sensType, sensH, thetaSens, fx, Js)) {
      delete[] a;
      delete[] r;
      delete[] asave;
      Rcpp::stop("linCmtModelDouble: unsupported sensType %d", sensType);
    }
    lc.updateJfromJs(J, Js);
    lc.saveJac(J);
    Eigen::Matrix<double, -1, 1> Jg(ncmt+oral0);
    lc.getJacCp(J, fx, theta, Jg);
    double val = lc.adjustF(fx, theta);
    retList = List::create(_["val"] = wrap(val),
                           _["J"] = wrap(J),
                           _["Jg"] = wrap(Jg),
                           _["Alast"] = linCmtModelDoubleAlast(asave, nAlast));
  } else {
    Eigen::Matrix<double, Eigen::Dynamic, 1> fx;
    Eigen::Matrix<double, Eigen::Dynamic, 1> yp(oral0+ncmt, 1);
    Eigen::Matrix<double, Eigen::Dynamic, 2> g(ncmt, 2);
    lc.linAcalcAlast(yp, g, theta);
    fx = lc(theta);
    double val = lc.adjustF(fx, theta);
    retList = List::create(_["val"] = wrap(val),
                           _["Alast"] = linCmtModelDoubleAlast(asave, nAlast));
  }
  delete[] a;
  delete[] r;
  delete[] asave;
  return retList;
}

//' Advance a linear compartment model one step with exact Hessians
//'
//' Like [linCmtModelDouble()] with `deriv = TRUE`, but also carries and
//' returns the Hessian of each amount, and of the central concentration,
//' with respect to the full parameter vector `(p1, v1, ..., ka)`, by nested
//' forward-mode automatic differentiation (rxode2lincmt#17).
//'
//' @inheritParams linCmtModelDouble
//' @param alastH Hessians of the starting amounts: `m * n * n` values, one
//'   column-major `n x n` block per amount (`m` amounts, `n` parameters)
//' @param quadCarry logical; use the quadratic carry-forward of the starting
//'   amounts.  `FALSE` uses the linear carry of the first-order path.
//' @return list with `val` (central concentration), `Jg` (its gradient),
//'   `Hc` (its `n x n` Hessian), `fx` (amounts after the step), `J`
//'   (`m x n` Jacobian), `H` (`n x n x m` array of amount Hessians) and
//'   `Alast` (carried state for the next call)
//' @keywords internal
//' @export
// [[Rcpp::export]]
List linCmtModelHess(double dt,
                     double p1, double v1, double p2,
                     double p3, double p4, double p5,
                     double ka,
                     NumericVector alastNV, NumericVector alastH,
                     NumericVector rateNV,
                     const int ncmt, const int oral0, const int trans,
                     int type = 0, double tau = 0.0, double tinf = 0.0,
                     double amt = 0.0, int bolusCmt = 0, int ndiff = 0,
                     bool quadCarry = true) {
  stan::math::linCmtStan lc(ncmt, oral0, trans, true, type, ndiff);
  if (type == linCmtSsInf) {
    lc.setSsInf(tinf, tau);
  } else if (type == linCmtSsBolus) {
    lc.setSsBolus(amt, tau, bolusCmt);
  }
  Eigen::Matrix<double, -1, 1> alast0 = as<Eigen::Matrix<double, -1, 1> >(alastNV);
  Eigen::Matrix<double, -1, 1> rate = as<Eigen::Matrix<double, -1, 1> >(rateNV);
  int nAlast = lc.getNalast();
  int m = ncmt + oral0, n = 2*ncmt + oral0;
  if (alast0.size() != nAlast) {
    Rcpp::stop("alastNV size needs to be %d", nAlast);
  }
  if (alastH.size() != m*n*n) {
    Rcpp::stop("alastH size needs to be %d", m*n*n);
  }
  Eigen::Matrix<double, -1, 1> theta0(lc.getNpars());
  Eigen::Map<Eigen::Matrix<double, -1, 1>> theta(theta0.data(), theta0.size());
  linCmtFillTheta(theta, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);

  std::vector<double> a(nAlast), asave(nAlast), r(lc.getNrate());
  lc.setPtr(a.data(), r.data(), asave.data());
  lc.setAlast(alast0, nAlast);
  lc.setRate(rate.data());
  lc.setDt(dt);
  lc.resizeModel();

  Eigen::Matrix<double, -1, 1> fx;
  Eigen::Matrix<double, -1, -1> J;
  NumericVector H(m*n*n);
  NumericMatrix Hc(n, n);
  lc.linCmtFwdHess(theta0, &alastH[0], quadCarry, fx, J, &H[0], &Hc[0]);
  H.attr("dim") = IntegerVector::create(n, n, m);
  for (int i = 0; i < m; i++) asave[i] = fx(i);
  lc.saveJac(J);
  Eigen::Matrix<double, -1, 1> Jg(n);
  lc.getJacCp(J, fx, theta, Jg);
  double val = lc.adjustF(fx, theta);
  return List::create(_["val"] = wrap(val),
                      _["Jg"] = wrap(Jg),
                      _["Hc"] = Hc,
                      _["fx"] = wrap(fx),
                      _["J"] = wrap(J),
                      _["H"] = H,
                      _["Alast"] = linCmtModelDoubleAlast(asave.data(), nAlast));
}

//' Value-path constant cache against the uncached kernel (test hook)
//'
//' Steps one kernel object through the rows of `par` with the theta-keyed
//' constant cache linCmtA() uses, and another through the uncached
//' evaluation, both from `alast0` with infusion `rate`.
//'
//' @param dt row time steps
//' @param par numeric matrix, one row of (p1, v1, p2, p3, p4, p5, ka) per
//'   step
//' @param ncmt number of compartments
//' @param oral0 1 for a depot, else 0
//' @param trans parameterization code
//' @param alast0 starting amounts
//' @param rate infusion rates
//' @return list with `cached` and `direct`, the amounts after each step
//'   (one row per step)
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtValueCacheCheck)]]
List linCmtValueCacheCheck(NumericVector dt, NumericMatrix par,
                           int ncmt, int oral0, int trans,
                           NumericVector alast0, NumericVector rate) {
  int m = ncmt + oral0;
  if (alast0.size() != m) Rcpp::stop("alast0 size needs to be %d", m);
  if (par.ncol() != 7 || par.nrow() != dt.size()) {
    Rcpp::stop("par needs 7 columns and one row per dt");
  }
  stan::math::linCmtStan lcC(ncmt, oral0, trans, false, linCmtNormal, 0);
  stan::math::linCmtStan lcD(ncmt, oral0, trans, false, linCmtNormal, 0);
  int nRate = lcC.getNrate();
  if (rate.size() != nRate) Rcpp::stop("rate size needs to be %d", nRate);
  std::vector<double> aC(alast0.begin(), alast0.end()), aD = aC, sC(m), sD(m);
  std::vector<double> r(rate.begin(), rate.end());
  lcC.setPtr(aC.data(), r.data(), sC.data());
  lcD.setPtr(aD.data(), r.data(), sD.data());
  Eigen::Matrix<double, Eigen::Dynamic, 1> theta(lcC.getNpars()), fx;
  Eigen::Matrix<double, Eigen::Dynamic, 1> yp(m);
  Eigen::Matrix<double, Eigen::Dynamic, 2> g(ncmt, 2);
  NumericMatrix outC(dt.size(), m), outD(dt.size(), m);
  for (int i = 0; i < dt.size(); i++) {
    linCmtFillTheta(theta, ncmt, oral0, par(i, 0), par(i, 1), par(i, 2),
                    par(i, 3), par(i, 4), par(i, 5), par(i, 6));
    lcC.setDt(dt[i]);
    lcC.linAcalcAlast(yp, g, theta);
    lcC.evalTo(theta, fx);
    lcD.setDt(dt[i]);
    lcD.linAcalcAlast(yp, g, theta);
    Eigen::Matrix<double, Eigen::Dynamic, 1> fxD = lcD(theta);
    for (int j = 0; j < m; j++) {
      outC(i, j) = aC[j] = sC[j];
      outD(i, j) = aD[j] = fxD(j, 0);
    }
  }
  return List::create(_["cached"] = outC, _["direct"] = outD);
}

// Phase 3b.4 runtime fast-path state for the which1=-5 carry advance (see
// the -5 branch in linCmtB below).  The enable flag is set from the R main
// thread only (test/benchmark toggle; default on); the counters are
// incremented under omp atomic inside threaded inner solves and prove from
// R that the mechanism engaged (feedback_tests_assert_mechanism_used):
// AdvCalls counts every -5 invocation, AdvFast the subset that skipped the
// transition-matrix work.
static int linCmtCarryFastEnabled = 1;
static uint64_t linCmtCarryAdvCallsN = 0;
static uint64_t linCmtCarryAdvFastN = 0;

//' Toggle the linCmt() carry-advance runtime fast path (test/benchmark hook)
//'
//' @param enable logical; new state
//' @return the previous state, invisibly
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtCarrySetFast)]]
LogicalVector linCmtCarrySetFast(bool enable) {
  bool prev = linCmtCarryFastEnabled != 0;
  linCmtCarryFastEnabled = enable ? 1 : 0;
  return LogicalVector::create(prev);
}

//' Highest carry sentinel `linCmtB(which1 = -k)` this build understands
//'
//' nlmixr2est gates its carry codegen on this: `-8` (the fast-path pin an
//' event-modifier jump needs) is only emitted when the loaded rxode2 has it.
//' @return integer, the magnitude of the most negative carry sentinel
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtCarrySentinelMax)]]
IntegerVector linCmtCarrySentinelMax() {
  return IntegerVector::create(8L);
}

//' Most directions the eta-space carry (`linCmtB(which1 = -30 .. -39)`) takes
//'
//' A model with more than 16 directions sets its stride with
//' `which1 = -39`; an rxode2lincmt without this function has only the fixed
//' stride of 16.
//' @return integer, the largest stride `which1 = -39` accepts
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtEtaDirMax)]]
IntegerVector linCmtEtaDirMax() {
  return IntegerVector::create(RX_LINCMT_ETA_STRIDE_MAX);
}

static inline bool lcCarryInSolve(void);

//' Carry pairs a linCmt() model can carry at once
//'
//' With an rxode2 that keeps the carry in its solve buffer the carry is
//' sized to each model, so there is no cap and this is
//' `.Machine$integer.max`; with an older rxode2 it is the fixed array's 8.
//' nlmixr2est keeps a model's carry within it.
//' @return integer
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtCarryMaxPairs)]]
IntegerVector linCmtCarryMaxPairs() {
  return IntegerVector::create(lcCarryInSolve() ? INT_MAX : RX_LINCMT_CARRY_MAXPAIRS);
}

//' Read (and optionally reset) the linCmt() carry-advance fast-path counters
//'
//' @param reset logical; when TRUE zero the counters after reading
//' @return named numeric vector: advCalls (every which1=-5 invocation),
//'   advFast (subset that took the constant-theta skip)
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtCarryFastStats)]]
NumericVector linCmtCarryFastStats(bool reset = false) {
  NumericVector out = NumericVector::create(
    _["advCalls"] = (double)linCmtCarryAdvCallsN,
    _["advFast"] = (double)linCmtCarryAdvFastN);
  if (reset) {
    linCmtCarryAdvCallsN = 0;
    linCmtCarryAdvFastN = 0;
  }
  return out;
}

// Test-only entry point for Phases 2/3b.2 of the sensitivity-carry subsystem
// (project_lincmt_timevarying_covariate_bug / the linCmt-subject-ad plan):
// exercises linCmtB()'s which1=-5/-6/-7 (cumulative carry) sentinels through
// a REAL, already-solved subject context, not a fabricated ind/rx_solve.
// Must be called from R right after an rxSolve() of a real linCmt() model in
// the SAME session (getRxSolve_() returns whatever the most recent solve
// left behind, exactly like every other post-solve accessor in this package
// -- see rxSerialize.cpp/rxData.cpp). `id` is the 0-based subject index.
// `t`/`tPrior` are that subject's real per-row output time and the real
// time of the PRECEDING row (0 for the first row), read back from the
// solved data.frame -- ind->idx/ind->tprior are set here to mirror exactly
// what rxode2_df.cpp's own per-row output-pass loop already does before
// calling calc_lhs for row i, so linCmtB's dt computation
// (ind->doSS ? tout-tprior : _t-tprior) sees the same values a real
// generated model's calc_lhs would produce.
// `theta` is n x 7 (p1, v1, p2, p3, p4, p5, ka) -- per ROW, so a
// time-varying covariate on ANY linCmt() parameter (not just p1) is
// representable, which the 3b.2 multi-pair test needs (e.g. eta.cl on cl
// AND eta.v on a wt-driven v). For which1=-7 the value to add rides in the
// p2 argument slot of linCmtB (per that sentinel's contract), so addVal[i]
// is passed THERE and theta(i,2) is ignored for those rows (no theta is
// read by -7 anyway).
static inline int lcCarryNpair(rx_solving_options *op, int m);

//' Drive linCmtB() carry sentinels on a solved subject (test hook)
//'
//' Replays linCmtB() calls for one subject of the most recent rxode2 solve
//' in the same session, the way that subject's output pass would, so tests
//' can check the carry sentinels.  Needs rxode2 to be loaded and a solve to
//' have run.
//'
//' @param id 0-based subject index in the most recent solve
//' @param t output time of each row
//' @param tPrior time of the preceding row (0 for the first row)
//' @param theta numeric matrix with one row per element of `t` and 7
//'   columns: p1, v1, p2, p3, p4, p5, ka
//' @param ncmt number of compartments, 1 to 3
//' @param oral0 1 when the model has a depot compartment, otherwise 0
//' @param trans parameterization number
//' @param which1 per-row `which1` argument passed to linCmtB()
//' @param which2 per-row `which2` argument passed to linCmtB()
//' @param addVal for rows with `which1 = -7`, the value to add (passed in
//'   the p2 argument); `NULL` for none
//' @return numeric vector of linCmtB() results, one per row
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtCarryLiveTest)]]
NumericVector linCmtCarryLiveTest(int id, NumericVector t, NumericVector tPrior,
                                   NumericMatrix theta,
                                   int ncmt, int oral0, int trans,
                                   IntegerVector which1, IntegerVector which2,
                                   Nullable<NumericVector> addVal = R_NilValue) {
  rx_solve *rx = getRxSolve_();
  if (rx == NULL) {
    Rcpp::stop("'.linCmtCarryLiveTest' needs a solve from rxode2, which is not linked");
  }
  rx_solving_options_ind *ind = RX_IND(rx, id);
  int n = t.size();
  if (theta.nrow() != n || theta.ncol() != 7) {
    Rcpp::stop("theta must be length(t) x 7 (p1, v1, p2, p3, p4, p5, ka)");
  }
  int m = ncmt + oral0;
  int npair = m > 0 ? lcCarryNpair(RXS(rx, op), m) : 0;
  // in ind->solve, the -5 at call i works on record row i
  int nRow = lcCarryInSolve() ? _lcIndNAllTimes(ind) : INT_MAX;
  NumericVector out(n);
  NumericVector av = addVal.isNull() ? NumericVector(n, 0.0) : NumericVector(addVal);
  for (int i = 0; i < n; i++) {
    // an impossible shape (m <= 0) is left to linCmtB(), which gives NA
    if (m > 0 && (which1[i] == -5 || which1[i] == -6 || which1[i] == -7)) {
      int pair = which2[i] / m;
      if (pair < 0 || pair >= npair) {
        Rcpp::stop("carry pair index %d out of range (which2=%d, m=%d): the solved model's carry holds %d pairs",
                   pair, which2[i], m, npair);
      }
      if (i >= nRow) {
        Rcpp::stop("carry call %d past the solved subject's %d records", i + 1, nRow);
      }
    }
    IND(ind, idx) = i;
    IND(ind, tprior) = tPrior[i];
    // The -5 advance derives its interval from its own previous invocation
    // time (ind->linCmtCarryTlast) rather than ind->tprior (stale in the
    // post-solve lhs pass) -- seed it per call so this harness keeps its
    // documented caller-supplied t/tPrior interval semantics.  Also pin the
    // slow path (mode 2): this harness's manual drive predates the 3b.4
    // constant-theta skip and its callers (the phase 2/3b.2 benches) assert
    // the full M-advance semantics, constant theta included.  Mode 3 is mode
    // 2 without the record lookups: idx here counts calls, not records.
    if (which1[i] == -5) {
      IND(ind, linCmtCarryTlast) = tPrior[i];
      IND(ind, linCmtCarryVarying) = 3;
    }
    double p2i = which1[i] == -7 ? av[i] : theta(i, 2);
    out[i] = linCmtB(rx, id, t[i], 0, ncmt, oral0, which1[i], which2[i], trans,
                      theta(i, 0), theta(i, 1), p2i, theta(i, 3),
                      theta(i, 4), theta(i, 5), theta(i, 6));
  }
  return out;
}

// Compartment count m = ncmt + oral0 for the carry sentinels, or 0 when the
// shape is not one linCmt() can produce.  A hand-written linCmtB() call can
// pass any ncmt/oral0, and the carry has at most 4 rows, so every
// sentinel that indexes by row must refuse anything else.
static inline int linCmtCarryM(int ncmt, int oral0) {
  if (ncmt < 1 || ncmt > 3 || oral0 < 0 || oral0 > 1) return 0;
  return ncmt + oral0;
}

// Which thread slots linCmtB() has run on since the last reset -- the
// observable that a solve really was multi-threaded (tests assert on it).
#define RX_LINCMTB_THREAD_SEEN 256
static int linCmtBThreadSeen[RX_LINCMTB_THREAD_SEEN];

// Which sensType codes linCmtB() has computed a Jacobian with since the last
// reset -- the observable that a solve (or a fit) really used a given method.
#define RX_LINCMTB_SENS_SEEN 128
static int linCmtBSensSeen[RX_LINCMTB_SENS_SEEN];

//' Sensitivity methods linCmtB() has used (test hook)
//'
//' @param reset logical; when `TRUE` clear the record after reading it
//' @return integer vector of the `sensType` codes linCmtB() computed a
//'   Jacobian with since the last reset
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtBSensTypesSeen)]]
IntegerVector linCmtBSensTypesSeen(bool reset) {
  std::vector<int> v;
  for (int i = 0; i < RX_LINCMTB_SENS_SEEN; i++) {
    if (linCmtBSensSeen[i]) v.push_back(i);
    if (reset) linCmtBSensSeen[i] = 0;
  }
  return wrap(v);
}

//' Number of threads linCmtB() has run on (test hook)
//'
//' @param reset logical; when `TRUE` clear the record after reading it
//' @return integer count of the distinct thread slots linCmtB() ran on
//'   since the last reset
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtBThreadsSeen)]]
int linCmtBThreadsSeen(bool reset) {
  int n = 0;
  for (int i = 0; i < RX_LINCMTB_THREAD_SEEN; i++) {
    if (linCmtBThreadSeen[i]) n++;
    if (reset) linCmtBThreadSeen[i] = 0;
  }
  return n;
}

/*
 *  linCmtA
 *
 *  This function is called from rxode2 to compute the linear function
 *  values as well as the compartment amounts.
 *
 *  @param rx The rxSolve object
 *
 *  @param id The subject id
 *
 *  @param linCmt the compartment number of the linear compartment model
 *
 *  @param trans The transformation id
 *
 *  @param ncmt The number of compartments
 *
 *  @param oral0 A indicator of 0 or 1 saying if this was an oral dose
 *
 *  @param which1 The index of the amount to be returned. When less
 *  than zero, this returns the linear compartment model value for the
 *  time.  When greater than zero it returns the amount in the linear
 *  compartment models which can be:
 *
 *   depot, central, peripheral, second peripheral
 *
 *  @param _t The time where the function/jacobian is evaluated
 *
 *  @param p1 The first parameter, can be clearance
 *
 *  @param v1 The central volume
 *
 *  @param p2 The second parameter, can be inter-comparmental clearance
 *
 *  @param p3 The third parameter, can be second peripheral volume
 *
 *  @param p4 The fourth parameter, can be second inter-compartmental
 *            clearance
 *
 *  @param p5 The fifth parameter, can be second peripheral volume
 *
 *  @param ka The first order oral absorption rate constant
 *
 *  @return The function value or the jacobian value
 *
 * This function can bebe called multiple times in the same function.
 *
 * The first time linCmtA is called time _t and a specific id
 * called the function and gradients are calculated.
 *
 * @author Matthew Fidler
 *
 */
// linCmtA() past the restored-row fast path: model (re)setup, the
// steady-state setters, the pointers and the row solve.  Kept out of line so
// the restored rows -- the calc_lhs walks of every solved record -- do not pay
// this frame.
static LINCMT_NOINLINE double linCmtAbody(linA_t &lca, rx_solve *rx,
                                          rx_solving_options_ind *ind,
                                          rx_solving_options *op, int idx,
                                          double _t, int ncmt,
                                          int oral0, int which,
                                          int trans,
                                          double p1, double v1,
                                          double p2, double p3,
                                          double p4, double p5,
                                          double ka) {
#define fx    lca.fx
#define lc    lca.lc
#define theta lca.theta
#define yp    lca.yp
  // Create the solved system object
  lc.off_ = linCmtOffMask(ind, op, oral0);
  if (!lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff))) {
    lc.setModelType(ncmt, oral0, trans, IND(ind, linSS), RXS(rx, ndiff));
    // only resize when needed
    theta = Eigen::Matrix<double, Eigen::Dynamic, 1>(lc.getNpars());
    fx = Eigen::Matrix<double, Eigen::Dynamic, 1>(ncmt + oral0);
    yp = Eigen::Matrix<double, Eigen::Dynamic, 1>(ncmt + oral0, 1);
    lca.gg = Eigen::Matrix<double, Eigen::Dynamic, 2>(ncmt, 2);
  } else {
    lc.setSsType(IND(ind, linSS));
  }
  if (IND(ind, linSS) == linCmtSsInf) {
    lc.setSsInf(IND(ind, linSSvar), IND(ind, linSStau));
  } else if (IND(ind, linSS) == linCmtSsBolus) {
    lc.setSsBolus(IND(ind, linSSvar), IND(ind, linSStau), IND(ind, linSSbolusCmt));
  }

  // Get number of items in Alast
  int nAlast = lc.getNalast();

  // Get/Set the pointers
  double *asave = IND(ind, linCmtSave);
  double *r = getLinRate;
  double *a;
  if (IND(ind, linCmtAlast) == NULL) {
    a = getAdvan(IND(ind, solvedIdx));
  } else {
    a = IND(ind, linCmtAlast);
  }
  lc.setPtr(a, r, asave);
  // Setup parameter matrix
  linCmtFillTheta(theta, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);

  // Here we restore the last solved value
  if (!IND(ind, doSS) && IND(ind, solvedIdx) >= idx) {
    double *acur = getAdvan(idx);
    if (which < 0) {
      lc.restoreFxTo(acur, fx);
      return lc.adjustF(fx, theta);
    } else {
      return acur[which];
    }
  }
  // Currently this may not have been calculated, calculate now
  if (which < 0) {
    if (IND(ind, _rxFlag) == 11) {
      // If we are calculating the LHS values or other values, these are
      // stored in the corresponding compartments.
      //
      // This also handles the case where _t = ind->tcur, where the
      // solution is already known
      // ind->linCmtSave = getAdvan(idx);
      lc.restoreFxTo(getAdvan(idx), fx);
    } else {
      // Here we are doing ODE solving OR only linear solving
      // so we calculate these values here.
      //
      // For these cases:

      // ind->tprior gives the prior known time or current time solved to
      //
      // ind->tout gives the time solved
      //
      // _t gives the time requested to solve for (which with ODE
      // solving may not be tout); note that if _t = ind->tprior the
      // solution is the last solution solved or initial conditions
      //

      // Get/Set the dt; This is only applicable in the ODE/linCmt() case

      double dt;
      if (IND(ind, doSS)) {
        dt = IND(ind, tout) - IND(ind, tprior);
      } else {
        dt =  _t - IND(ind, tprior);
      }
      lc.setDt(dt);

      lc.linAcalcAlast(lc.yp_, lc.g_, theta);
      lc.evalTo(theta, fx);
    }
    return lc.adjustF(fx, theta, IND(ind, linCmtHV));
  } else if (which >= 0 && which < nAlast) {
    // Return the amount in the linear compartment model
    // which can be depot, central, peripheral, second peripheral
    // This assumes that the function value is the first
    if (IND(ind, _rxFlag) != 11) {
      return IND(ind, linCmtSave)[which];
    } else {
      double *acur = getAdvan(idx);
      return acur[which];
    }
  }
  // Invalid index
  return NA_REAL;
#undef fx
#undef lc
#undef theta
#undef yp
}

extern "C" double linCmtA(rx_solve *rx, int id,
                          double _t,
                          int linCmt, int ncmt,
                          int oral0, int which,
                          int trans,
                          double p1, double v1,
                          double p2, double p3,
                          double p4, double p5,
                          // Oral parameters
                          double ka) {
  (void)linCmt;
  rx_solving_options_ind *ind = RX_IND(rx, id);
  rx_solving_options *op = RXS(rx, op);
  // The slot the subject was set up on (lcIndThread()), else rx_get_thread(),
  // which honors the cross-DLL thread-id override (see rxData.cpp /
  // setRxThreadId): under an external OpenMP team rxode2's omp_get_thread_num()
  // would return 0 for every worker, collapsing this per-thread linCmt scratch
  // onto slot 0.
  linA_t &lca = __linCmtA[lcIndThread(ind, (int)__linCmtA.size())];
  int idx = IND(ind, idx);
  // Restored row (already solved, not steady state): the amounts are in the
  // solve, so the value is the central amount over Vc -- no setup, solve or
  // copy.  Same arithmetic as restoreFxTo() + adjustF(fx, theta).
  if (!IND(ind, doSS) && IND(ind, solvedIdx) >= idx &&
      lca.lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff))) {
    double *acur = getAdvan(idx);
    if (which >= 0) return acur[which];
    linCmtFillTheta(lca.theta, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);
    return acur[oral0] / lca.lc.getVc(lca.theta);
  }
  return linCmtAbody(lca, rx, ind, op, idx, _t, ncmt, oral0, which, trans,
                     p1, v1, p2, p3, p4, p5, ka);
}

// These scaling/step-size helpers are read from the finite-difference H setup
// (shi21ForwardH/gillForwardH) after ind_linCmtFH has populated THIS thread's
// linCmtB slot, so they must read the same per-thread slot rx_get_thread()
// selects -- not the hardcoded [0] slot, which another thread mutates (and may
// resize) during a parallel linCmt solve.  rx_get_thread() takes an int, so the
// size_t pool size is cast once to avoid a narrowing conversion.
extern "C" double linCmtScaleInitPar(int which) {
  int tid = rx_get_thread((int)__linCmtB.size());
  return __linCmtB[tid].lc.initPar(which);
}

extern "C" double linCmtScaleInitN() {
  int tid = rx_get_thread((int)__linCmtB.size());
  Eigen::Matrix<double, Eigen::Dynamic, 1> theta = __linCmtB[tid].lc.initPar();
  return theta.size();
}

extern "C" int linCmtZeroJac(int i) {
  int tid = rx_get_thread((int)__linCmtB.size());
  return __linCmtB[tid].lc.parDepV1(i);
}



// The lagged doses' own state for a regimen that doses lagged and unlagged compartments: their
// amounts, the rate they see, and the Jacobian of the amounts (m rows of 7); ok = readable.
struct linCmtLagView {
  double a[RX_LINCMT_ORIGIN_MAX], rl[RX_LINCMT_ORIGIN_MAX], lj[RX_LINCMT_ORIGIN_MAX*7];
  bool ok;
};

// Is the one-shared-delay read decided without the system's own arithmetic?  true with *val set
// to NA_REAL (a call that does not describe the model, a mixed regimen without a readable
// lagged state, no recoverable rate) or to an exact 0 (no dose reaches a lagged
// compartment).  false: the caller computes the read.
static inline bool linCmtBlagGate(stan::math::linCmtStan &lc, int nAmt,
                                  rx_solving_options_ind *ind, rx_solving_options *op,
                                  const double *rate, int ncmt, int oral0, int trans,
                                  const linCmtLagView *lv, double *val) {
  *val = NA_REAL;
  if (lc.ncmt_ != ncmt || lc.oral0_ != oral0 || lc.trans_ != trans || nAmt != ncmt + oral0) {
    return true;
  }
  int dosed, ssInf;
  linCmtDoseScan(ind, op, &dosed, &ssInf);
  // Does this individual's regimen actually satisfy the one-shared-delay
  // assumption the -dA/dt identity rests on (nlmixr2/rxode2#1237)?  Which
  // compartments carry a modeled alag() is model information
  // (op->linCmtLagMask); which ones this individual doses is DATA, so it can
  // only be decided here.  With no modeled alag() declared on any linCmt()
  // compartment there is nothing to compare against -- the caller is asking
  // for a delay it applies to every dose itself, so answer as before.
  if (OPT(op, linCmtLagMask) != 0) {
    if ((dosed & OPT(op, linCmtLagMask)) == 0) {
      // No dose reaches a lagged compartment, so the amounts do not depend on
      // the delay at all: the derivative is exactly 0, whatever the rest of
      // the regimen looks like.  (The IV arm of a paired IV/oral design lands
      // here.)  This covers an individual with no linCmt() dose at all,
      // whose amounts are whatever the initial conditions put there -- those
      // are not delayed either, so -dA/dt would be a nonzero answer to a
      // question whose answer is 0.
      *val = 0.0;
      return true;
    }
    // Some doses are delayed and some are not, or initial amounts sit beside the delayed doses:
    // the total amounts are not a single delay's (nlmixr2/rxode2#1237), so the reads use the
    // lagged doses' own state `lv` alone -- the undelayed doses and the initial amounts
    // contribute nothing -- and are NA where that state is not readable.
    if (lv != NULL && !lv->ok) return true;
    if ((dosed & ~OPT(op, linCmtLagMask)) != 0 && lv == NULL) return true;
  }
  return rate == NULL;
}

// The lag reads' range of which2: which1 = -3 / -14 take -3 (the concentration) or a row;
// -12 a theta slot; -13 row*7 + slot.
static inline bool linCmtBlagWhich2Ok(int which1, int which2, int m, int n) {
  if (which1 == -12) return which2 >= 0 && which2 < n;
  if (which1 == -13) return which2 >= 0 && which2 / 7 < m && which2 % 7 < n;
  return which2 == -3 || (which2 >= 0 && which2 < m);
}

// the dose-time read and its second-order companions
static inline bool linCmtBisLagRead(int which1) { return which1 == -3 || (which1 <= -12 && which1 >= -14); }

typedef stan::math::dualN<RX_LINCMT_DUAL_MAX> linCmtLagJet;

// d(dA/dt)/d(theta) of the carried state at once: the amounts carry the Jacobian J as their
// gradient, the micro constants and the central volume carry the identity, and dAdt() then
// gives A_k x + A J_k in every direction k (the rate is data, not a function of theta).
// The amounts as jets: value amt, gradient the rows of J (m x >= n, or the m x 7 `ld` layout).
static inline void linCmtBlagAmounts(const double *amt, int m, int n,
                                     const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> *J,
                                     const double *ld,
                                     Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 1> &x) {
  x.resize(m);
  for (int i = 0; i < m; ++i) {
    x(i) = linCmtLagJet(amt[i]);
    for (int k = 0; k < n; ++k) x(i).g_[k] = J != NULL ? (*J)(i, k) : ld[i*7 + k];
  }
}

// theta seeded as the identity jets, with its micro constants and absorption rate.
static inline void linCmtBlagTheta(stan::math::linCmtStan &lc,
                                   const Eigen::Matrix<double, Eigen::Dynamic, 1> &th, int trans,
                                   Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 1> &thJ,
                                   Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 2> &g,
                                   linCmtLagJet &ka) {
  const int n = (int)th.size();
  thJ.resize(n);
  for (int i = 0; i < n; ++i) thJ(i) = linCmtLagJet::seed(th(i), i);
  g = stan::math::macros2micros(thJ, lc.ncmt_, trans);
  ka = 0.0;
  if (lc.oral0_) ka = thJ(lc.ncmt_*2);
}

static inline void linCmtBlagJets(stan::math::linCmtStan &lc,
                                  const Eigen::Matrix<double, Eigen::Dynamic, 1> &amt,
                                  const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &J,
                                  const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                  int trans, const double *rate,
                                  Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 1> &dot,
                                  linCmtLagJet &vc) {
  const int n = (int)th.size(), m = (int)amt.size();
  Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 1> thJ, x;
  Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 2> g;
  linCmtLagJet ka;
  linCmtBlagTheta(lc, th, trans, thJ, g, ka);
  linCmtBlagAmounts(amt.data(), m, n, &J, NULL, x);
  dot.resize(m);
  lc.dAdt(x, g, ka, rate, dot);
  vc = lc.getVcT<linCmtLagJet>(thJ);
}

// which1 = -12 / -13: d/d(theta_k) of the dose-time read, d2 conc / dL dtheta_k (which2 = k) or
// d2 A_row / dL dtheta_k (which2 = row*7 + k).
static inline double linCmtBlagMixed(stan::math::linCmtStan &lc,
                                     const Eigen::Matrix<double, Eigen::Dynamic, 1> &amt,
                                     const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &J,
                                     const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                     int trans, const double *rate, int which1, int which2) {
  Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 1> dot;
  linCmtLagJet vc;
  linCmtBlagJets(lc, amt, J, th, trans, rate, dot, vc);
  if (which1 == -13) return -dot(which2 / 7).g_[which2 % 7];
  linCmtLagJet cp = -dot(lc.oral0_) / vc;
  return cp.g_[which2];
}

// which1 = -14: d2/dL2 = d/dt of the -3 read's -dA/dt, so (A dA/dt) with no input
// (which2 = -3 the concentration, else an amount row).
static inline double linCmtBlagSecond(stan::math::linCmtStan &lc,
                                      const Eigen::Matrix<double, Eigen::Dynamic, 1> &amt,
                                      const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                      int trans, const double *rate, double ka, int which2) {
  Eigen::Matrix<double, Eigen::Dynamic, 2> gm = stan::math::macros2micros(th, lc.ncmt_, trans);
  Eigen::Matrix<double, Eigen::Dynamic, 1> dot(amt.size()), dot2(amt.size());
  const double none[2] = {0.0, 0.0};
  lc.dAdt(amt, gm, ka, rate, dot);
  lc.dAdt(dot, gm, ka, none, dot2);
  return which2 == -3 ? dot2(lc.oral0_) / lc.getVc(th) : dot2(which2);
}

// The lag reads (which1 = -3, -12, -13, -14), all for ONE delay shared by every dose.  `amt` and
// `J` are the amounts and their Jacobian at the requested time from the which1=-1/which2=-1 call
// the caller is required to have made, and the linear system's own right-hand side gives the
// delay's derivatives exactly (see linCmtStan::dAdt()): A(t; L) = A(t - L), so
//   -3   d conc / dL        = -(dA/dt)_c / Vc          (which2 = -3; a row: -(dA/dt)_row)
//   -12  d2 conc / dL dth_k = d/dth_k of the -3 read   (which2 = k)
//   -13  d2 A_row / dL dth_k                            (which2 = row*7 + k)
//   -14  d2 conc / dL2      = (A dA/dt)_c / Vc          (which2 = -3; a row: (A dA/dt)_row)
// The theta direction k is the kernel's slot (p1, v1, p2, p3, p4, p5, ka); a column the caller did
// not ask the Jacobian for (numDiff) is NA (linCmtBlagSlotDiffed()).
// `rate` is either the live ind->InfusionRate slice (while genuinely solving) or the
// linCmtBRateSlot() cache for that idx (a re-query, e.g. the output pass); see the caller in
// linCmtB().  NA_REAL where linCmtBlagGate() says so, or for an out of range `which2`.
static inline double linCmtBdoseTime(stan::math::linCmtStan &lc,
                                     const Eigen::Matrix<double, Eigen::Dynamic, 1> &amt,
                                     const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &J,
                                     rx_solving_options_ind *ind,
                                     rx_solving_options *op,
                                     const double *rate,
                                     int ncmt, int oral0, int which1, int which2, int trans,
                                     double p1, double v1,
                                     double p2, double p3,
                                     double p4, double p5,
                                     double ka, const linCmtLagView *lv) {
  double val;
  if (lc.ncmt_ == ncmt && lc.oral0_ == oral0 &&
      !linCmtBlagWhich2Ok(which1, which2, ncmt + oral0, 2*ncmt + oral0)) {
    return NA_REAL;
  }
  if (linCmtBlagGate(lc, (int)amt.size(), ind, op, rate, ncmt, oral0, trans, lv, &val)) return val;
  Eigen::Matrix<double, Eigen::Dynamic, 1> th(lc.getNpars());
  if (!linCmtFillTheta(th, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka)) return NA_REAL;
  const int m = ncmt + oral0;
  Eigen::Matrix<double, Eigen::Dynamic, 1> amtL = amt;
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> JL = J;
  if (lv != NULL) {
    amtL = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, 1> >(lv->a, m);
    JL = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> >(lv->lj, m, 7);
    rate = lv->rl;
  }
  if (which1 == -12 || which1 == -13) {
    return linCmtBlagMixed(lc, amtL, JL, th, trans, rate, which1, which2);
  }
  if (which1 == -14) return linCmtBlagSecond(lc, amtL, th, trans, rate, ka, which2);
  Eigen::Matrix<double, Eigen::Dynamic, 2> gm = stan::math::macros2micros(th, ncmt, trans);
  Eigen::Matrix<double, Eigen::Dynamic, 1> dot(ncmt + oral0);
  lc.dAdt(amtL, gm, ka, rate, dot);
  return which2 == -3 ? -dot(oral0, 0) / lc.getVc(th) : -dot(which2, 0);
}

// The initial amount of linCmt block compartment j: the subject's evaluated
// one (ind->linCmtIni through rxode2's accessor, which an initial
// concentration such as central(0) <- c0*v needs), or op->inits from an
// rxode2 that does not send it.
static inline double linCmtOriginIni0(rx_solving_options_ind *ind,
                                      rx_solving_options *op, int j) {
  if (_lcIndLinCmtIni != NULL) {
    return (j >= 0 && j < RX_LINCMT_ORIGIN_MAX) ? _lcIndLinCmtIni(ind)[j] : 0.0;
  }
  return OPT(op, inits) != NULL ? OPT(op, inits)[OPT(op, linOffset) + j] : 0.0;
}

// The propagator before any advance: the identity.
static inline void linCmtOriginPident(double *P) {
  const int st = RX_LINCMT_ORIGIN_MAX;
  std::fill(P, P + st*st, 0.0);
  for (int k = 0; k < st; ++k) P[k*st + k] = 1.0;
}

// The initial-condition row's amount in compartment j: what the initial
// amounts have become under the propagator P.
static inline double linCmtOriginIniAmt(rx_solving_options_ind *ind,
                                        rx_solving_options *op, const double *P,
                                        int m, int j) {
  double v = 0.0;
  for (int k = 0; k < m; ++k) v += P[k*RX_LINCMT_ORIGIN_MAX + j]*linCmtOriginIni0(ind, op, k);
  return v;
}

// Record this row's decomposition and initial-amount propagator in the
// per-idx cache.
//
// The stored flag is 1 for any usable decomposition and 2 for a poisoned one;
// a slot never written keeps the 0 linCmtOriginSlot() zero-fills it with, so a
// re-query can tell "this row has no answer" from "this row's answer is 0".
// A row that only RESTORED (no advance -- the first record of a subject, whose
// amounts are still the initial conditions) is a usable all-zero
// decomposition whose propagator is the identity, but the live
// linCmtOriginSeeded stays 0 there: it also means "the propagator is not set
// yet", which the first real advance needs.
static inline void linCmtOriginCacheRow(rx_solving_options_ind *ind, int idx, int m,
                                       const double *O, const double *P, int seeded,
                                       const double *lj, int lagMixed, const linCmtVary &vary) {
  if (m <= 0 || m > RX_LINCMT_ORIGIN_MAX) return;
  double *slot = linCmtOriginSlot(ind, idx, RX_LINCMT_ORIGIN_SLOTW(m), 1);
  if (slot == NULL) return;
  std::copy(lj, lj + m*7, slot + RX_LINCMT_ORIGIN_SLOTJ(m));
  slot[RX_LINCMT_ORIGIN_SLOTF(m)] = (double)lagMixed;
  memcpy(slot + RX_LINCMT_ORIGIN_SLOTV(m), &vary, sizeof(vary));
  std::copy(O, O + m*RX_LINCMT_ORIGIN_MAX, slot);
  slot[m*RX_LINCMT_ORIGIN_MAX] = (seeded == 2) ? 2.0 : 1.0;
  std::copy(P, P + m*RX_LINCMT_ORIGIN_MAX, slot + RX_LINCMT_ORIGIN_SLOTP(m));
}

// linCmtWalkEvents() on the decomposition: compartment c of every row takes the
// factor of its amount; a reset (c = -1) drops the rows and starts over.
static inline void linCmtOriginEvent(double *O, double *P, int m, int c, double keep) {
  const int st = RX_LINCMT_ORIGIN_MAX;
  if (c < 0) {
    std::fill(O, O + st*m, 0.0);
    linCmtOriginPident(P);
    return;
  }
  for (int q = 0; q < m; ++q) {
    O[q*st + c] *= keep;
    P[q*st + c] *= keep;
  }
}

// The records that changed the amounts since record `from`, in order: f(c, keep)
// for a replace (keep 0, after its own row) or multiply of compartment c, among
// records from .. last, and f(-1, 0) for a reset (before its row), up to idx.
// Returns false for a multiply with a modeled input on the compartment, whose
// factor F*amt is not known here.
template <class F>
static inline bool linCmtWalkEvents(rx_solving_options_ind *ind, rx_solving_options *op,
                                    int from, int last, int idx, int m, F f) {
  for (int j = from; j <= idx; ++j) {
    if (j > from && getEvid(ind, IND(ind, ix)[j]) == 3) f(-1, 0.0);
    if (j > last) continue;
    int k = IND(ind, ix)[j];
    int wh, cmt, wh100, whI, wh0;
    getWh(getEvid(ind, k), &wh, &cmt, &wh100, &whI, &wh0);
    int c = cmt - OPT(op, linOffset);
    if ((whI != EVIDF_REPLACE && whI != EVIDF_MULT) || c < 0 || c >= m) continue;
    if (whI == EVIDF_MULT && (OPT(op, linCmtOriginMask) & (1 << c))) return false;
    f(c, (whI == EVIDF_MULT) ? getDose(ind, k) : 0.0);
  }
  return true;
}

// The record linCmtWalkEvents() starts from for a decomposition with no advance
// behind it: the last reset up to idx, or the subject's first record.  The
// initial amounts are in place there, and a replace or multiply before the
// first advance changes them too.
static inline int linCmtOriginStart(rx_solving_options_ind *ind, int idx) {
  int j = idx;
  while (j > 0 && getEvid(ind, IND(ind, ix)[j]) != 3) --j;
  return j;
}

// The per-origin decomposition of the linCmt() amounts, kept in step with the
// solve one interval at a time.
//
// Row q of ind->linCmtOrigin is the part of the amount vector that arrived
// through doses into linCmt block compartment q.  The system is linear, so the
// rows sum to the amounts -- which is what makes them recoverable here without
// any cooperation from handle_evid.  Whatever a dose added to the amounts since
// the previous advance shows up as the difference between the amounts now and
// the rows' sum, and a bolus only changes the compartment it was given to, so
// that difference IS the dose, already attributed to the right row.  Each row
// is then advanced by the same kernel that advances the amounts, with the rate
// restricted to its own compartment.  Rounding keeps the rows summing to the
// amounts exactly, because the residual is re-attributed every step.
//
// The initial amounts are not a dose: their part of the amounts is the
// propagator linCmtBind::originP (the identity at the first advance, carried
// like the rows) times the initial amounts, so the difference never books
// them.
// A steady-state record replaces the state outright rather than adding
// to it, so its whole result belongs to the compartment the SS dose was given
// to.  If that compartment cannot be identified the state is poisoned
// (linCmtOriginSeeded = 2) and every later query answers NA rather than a
// number built on a guess.
//
// `th` must be the parameters the amounts were ACTUALLY advanced with -- i.e.
// lc.trueTheta(thetaSens), not the p1..ka the caller passed.  They differ on
// a finite-difference H-optimization probe row, where linCmtBsolveRow() has
// perturbed one of them, and wherever rx->ndiff masks a parameter out of the
// sensitivity set.  Advancing the rows with anything else would let the
// mismatch reappear as a phantom dose on the next interval.
// Roll the entry state forward when a new advance starts (linCmtBseqNote()).
// Every later call of the same advance recomputes from that same entry, so the
// many re-entries a mixed linCmt()+ODE model makes within one interval (dydt
// fires at every internal solver step) cannot accumulate; the last call wins,
// which is where copyLinCmt() takes the amounts from too.
//
// Recomputing (rather than stepping) is what the surrounding machinery already
// does: ind->tprior is set once per interval by preSolve(), never per
// internal step, so linCmtBsolveRow()'s dt = _t - ind->tprior spans the whole
// interval on every call and `aPrev` stays the interval's starting amounts
// until copyLinCmt() writes at the end of it.  Advancing incrementally instead
// read ~16% off on a mixed linCmt()+ODE model.
static inline void linCmtOriginRollForward(rx_solving_options_ind *ind, linCmtBind &b,
                                           int rec) {
  if (!b.seqFresh) return;
  if (IND(ind, linCmtOriginIdx) >= 0) {
    memcpy(IND(ind, linCmtOrigin), IND(ind, linCmtOriginOut), sizeof(IND(ind, linCmtOrigin)));
    IND(ind, linCmtOriginSeeded) = IND(ind, linCmtOriginOutSeeded);
    memcpy(b.originP, b.originPOut, sizeof(b.originP));
    memcpy(b.lagJ, b.lagJOut, sizeof(b.lagJ));
    b.vary = b.varyOut;
  }
  b.originFrom = IND(ind, linCmtOriginIdx);
  IND(ind, linCmtOriginIdx) = rec;
  IND(ind, linCmtOriginSS) = IND(ind, linSS);
}

// A steady-state record establishes the amounts analytically, replacing
// whatever was there, so the whole result came through the SS dose's own
// compartment, and nothing is left of the initial amounts.  Returns the
// seeded state to record (2 = the compartment could not be identified, so
// nothing may be attributed).
// Is an infusion running (`rate` is the rate in force) into a compartment that is lagged
// (lagged = true) or unlagged (false)?
static inline bool linCmtLagRateRunning(const double *rate, int lagMask, int m, int oral0,
                                        bool lagged) {
  for (int q = 0; q < m; ++q) {
    const int ri = linCmtOriginRateIdx(q, oral0);
    if (ri >= 0 && rate != NULL && ((lagMask & (1 << q)) != 0) == lagged && rate[ri] != 0.0) {
      return true;
    }
  }
  return false;
}

// The steady state's Jacobian (m rows of 7) from the kernel on theta as jets, with the steady
// state the row's kernel is set up for; NA in row 0 when its value is not `fx` (the row's).
static inline void linCmtOriginSsJac(stan::math::linCmtStan &lc,
                                     const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                     int trans, const Eigen::Matrix<double, Eigen::Dynamic, 1> &fx,
                                     int m, double *lj) {
  Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 1> thJ, ret(m);
  Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 2> g;
  linCmtLagJet ka;
  linCmtBlagTheta(lc, th, trans, thJ, g, ka);
  lck::Disp<linCmtLagJet> dp;
  lc.linCmtDisp<linCmtLagJet>(g, ka, dp);
  lc.linCmtSteady<linCmtLagJet>(dp, ret);
  const int n = (int)th.size();
  bool same = true;
  for (int j = 0; j < m; ++j) {
    const double v = ret(j).val();
    same = same && std::fabs(v - fx(j, 0)) <= 1e-8*(1.0 + std::fabs(fx(j, 0)));
    for (int k = 0; k < 7; ++k) lj[j*7 + k] = k < n ? ret(j).g_[k] : 0.0;
  }
  if (!same) lj[0] = NA_REAL;
}

static inline int linCmtOriginSeedSs(stan::math::linCmtStan &lc,
                                     rx_solving_options_ind *ind,
                                     rx_solving_options *op, double *O, double *P,
                                     const Eigen::Matrix<double, Eigen::Dynamic, 1> &fx,
                                     int m, int oral0, double *lj, const double *rate,
                                     const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                     int trans) {
  int cmt = (IND(ind, linSS) == linCmtSsBolus) ? IND(ind, linSSbolusCmt) : IND(ind, cmt);
  int q0 = cmt - OPT(op, linOffset);
  memset(O, 0, sizeof(IND(ind, linCmtOriginOut)));
  std::fill(P, P + RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX, 0.0);
  if (q0 < 0 || q0 >= m || (int)fx.size() != m) return 2;
  for (int j = 0; j < m; ++j) O[q0*RX_LINCMT_ORIGIN_MAX + j] = fx(j, 0);
  if (lj != NULL) {
    // the steady state's Jacobian is the whole state's: it belongs to the lagged doses or not
    // (from the kernel on jets: the row's J is not computed on every row, nor in every direction)
    const bool lagged = (OPT(op, linCmtLagMask) & (1 << q0)) != 0;
    std::fill(lj, lj + m*7, 0.0);
    if (lagged) linCmtOriginSsJac(lc, th, trans, fx, m, lj);
    // An infusion running through the reset restarts with it: an unlagged one after a lagged
    // reset then adds what moves with the lag, a lagged one after an unlagged reset what does
    // not (the reset time is fixed), and the lagged rows hold neither: the reads are NA from here.
    if (linCmtLagRateRunning(rate, OPT(op, linCmtLagMask), m, oral0, !lagged)) {
      lj[0] = NA_REAL;
    }
  }
  return 1;
}

// Carry one decomposition row (m amounts) over the interval, seeing only rate
// slot `ri` (none when ri < 0).
static inline void linCmtOriginCarryRow(stan::math::linCmtStan &lc,
                                        const Eigen::Matrix<double, Eigen::Dynamic, 2> &g,
                                        double ka, double *row, int ri, const double *rate,
                                        int oral0, int m) {
  double rq[RX_LINCMT_ORIGIN_MAX];
  for (int k = 0; k < 1 + oral0; ++k) rq[k] = 0.0;
  if (ri >= 0 && rate != NULL) rq[ri] = rate[ri];
  Eigen::Matrix<double, Eigen::Dynamic, 1> in(m), outv(m);
  for (int j = 0; j < m; ++j) in(j, 0) = row[j];
  lc.advanceWithRate(in, g, ka, rq, outv);
  for (int j = 0; j < m; ++j) row[j] = outv(j, 0);
}

// Does this individual dose a lagged linCmt() compartment alongside an unlagged dose or a
// nonzero initial amount (neither moves with the lag, so the lag reads need the lagged doses'
// own amounts and Jacobian)?
static inline int linCmtLagMixed(rx_solving_options_ind *ind, rx_solving_options *op, int m) {
  int dosed, ssInf;
  linCmtDoseScan(ind, op, &dosed, &ssInf);
  const int lm = OPT(op, linCmtLagMask);
  if (lm == 0 || (dosed & lm) == 0) return 0;
  if ((dosed & ~lm) != 0) return 1;
  for (int j = 0; j < m; ++j) {
    if (linCmtOriginIni0(ind, op, j) != 0.0) return 1;
  }
  return 0;
}

// The rate vector seen by the lagged compartments alone (those of `lagMask`).
static inline void linCmtLagRate(const double *rate, int lagMask, int m, int oral0,
                                 double *rl) {
  for (int k = 0; k < 1 + oral0; ++k) rl[k] = 0.0;
  for (int q = 0; q < m; ++q) {
    const int ri = linCmtOriginRateIdx(q, oral0);
    if (ri >= 0 && rate != NULL && (lagMask & (1 << q))) rl[ri] = rate[ri];
  }
}

// The lagged doses' amounts: the sum of the decomposition rows of the lagged compartments.
static inline void linCmtLagAmounts(const double *O, int lagMask, int m, double *a) {
  for (int j = 0; j < m; ++j) {
    a[j] = 0.0;
    for (int q = 0; q < m; ++q) if (lagMask & (1 << q)) a[j] += O[q*RX_LINCMT_ORIGIN_MAX + j];
  }
}

// Carry the Jacobian `lj` (m rows of 7) of the lagged doses' amounts over the interval: the
// amounts as jets seeded from it go through the kernel on theta as jets, seeing only the
// lagged compartments' rates (a dose adds a constant, so the Jacobian is untouched by it).
static inline void linCmtOriginLagStep(stan::math::linCmtStan &lc, const double *O,
                                       int lagMask, const double *rate,
                                       const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                       int trans, int m, double *lj) {
  double a[RX_LINCMT_ORIGIN_MAX], rl[RX_LINCMT_ORIGIN_MAX];
  linCmtLagAmounts(O, lagMask, m, a);
  linCmtLagRate(rate, lagMask, m, lc.oral0_, rl);
  Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 1> thJ, x, ret;
  Eigen::Matrix<linCmtLagJet, Eigen::Dynamic, 2> g;
  linCmtLagJet ka;
  linCmtBlagTheta(lc, th, trans, thJ, g, ka);
  linCmtBlagAmounts(a, m, (int)th.size(), NULL, lj, x);
  lc.advanceWithRate<linCmtLagJet>(x, g, ka, rl, ret);
  for (int j = 0; j < m; ++j) {
    for (int k = 0; k < 7; ++k) lj[j*7 + k] = k < (int)th.size() ? ret(j).g_[k] : 0.0;
  }
}

static inline bool linCmtVarySame(const linCmtVary &v, const Eigen::Matrix<double, Eigen::Dynamic, 1> &th) {
  for (int k = 0; k < (int)th.size(); ++k) {
    if (!(std::fabs(th(k, 0) - v.th[k]) <= 1e-9*std::fabs(th(k, 0)))) return false;
  }
  return true;
}

// Move `v` to the parameters `th`, from the rows O as they were when the
// parameters changed (NULL: the change moves with the dose, no difference).  A
// relative difference below 1e-9 is the rounding of the scaled finite-difference
// parameters, not a change.
static inline void linCmtVaryTo(stan::math::linCmtStan &lc, linCmtVary &v,
                                const Eigen::Matrix<double, Eigen::Dynamic, 1> &th, int trans,
                                const double *O, int m) {
  const int n = (int)th.size();
  if (v.have != 0.0 && linCmtVarySame(v, th)) return;
  if (v.have != 0.0 && O != NULL) {
    Eigen::Matrix<double, Eigen::Dynamic, 1> th0(n), a(m), d0(m), d1(m);
    for (int k = 0; k < n; ++k) th0(k, 0) = v.th[k];
    const Eigen::Matrix<double, Eigen::Dynamic, 2> g0 =
      stan::math::macros2micros(th0, lc.ncmt_, trans), g1 =
      stan::math::macros2micros(th, lc.ncmt_, trans);
    const double none[RX_LINCMT_ORIGIN_MAX] = {0};
    int rows = (int)v.rows;
    for (int q = 0; q < m; ++q) {
      for (int j = 0; j < m; ++j) a(j, 0) = O[q*RX_LINCMT_ORIGIN_MAX + j];
      if (a.isZero(0.0)) continue;
      lc.dAdt(a, g0, lc.oral0_ ? th0(n - 1, 0) : 0.0, none, d0);
      lc.dAdt(a, g1, lc.oral0_ ? th(n - 1, 0) : 0.0, none, d1);
      for (int j = 0; j < m; ++j) v.e[q*RX_LINCMT_ORIGIN_MAX + j] += d1(j, 0) - d0(j, 0);
      rows |= 1 << q;
    }
    v.rows = (double)rows;
  }
  for (int k = 0; k < n; ++k) v.th[k] = th(k, 0);
  v.have = 1.0;
}

// Attribute whatever entered the compartments since the last advance, then
// carry every row over this interval seeing only its own rate, and the
// rows of the initial-amount propagator `P` seeing none.  `P` is the identity
// at the first advance (linCmtOriginAdvance()), so neither the initial amounts
// nor what is left of them later is booked as a dose.  Returns the seeded
// state to record.
static inline int linCmtOriginStep(stan::math::linCmtStan &lc,
                                   rx_solving_options_ind *ind,
                                   rx_solving_options *op, double *O, double *P,
                                   const double *aPrev, const double *rate,
                                   const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                   int ncmt, int oral0, int trans, int m, int sIn,
                                   double *lj, linCmtVary &vary) {
  const int st = RX_LINCMT_ORIGIN_MAX;
  if (sIn == 0) {
    // the first advance of a solve: no lagged dose has entered yet, so the carried Jacobian
    // starts at zero (a kept linCmtBind still holds the previous solve's final one)
    if (lj != NULL) std::fill(lj, lj + m*7, 0.0);
    vary = linCmtVary();
  }
  // before the doses are booked: one at the change is delayed under the new parameters.  The
  // passes of a steady state meet at an infusion's start or stop, which moves with the lag.
  if ((int)th.size() == 2*ncmt + oral0) {
    linCmtVaryTo(lc, vary, th, trans, IND(ind, doSS) ? NULL : O, m);
  }
  for (int j = 0; j < m; ++j) {
    double sum = linCmtOriginIniAmt(ind, op, P, m, j);
    for (int q = 0; q < m; ++q) sum += O[q*st + j];
    O[j*st + j] += aPrev[j] - sum;
  }
  if ((int)th.size() != 2*ncmt + oral0) return 2;
  if (lj != NULL) linCmtOriginLagStep(lc, O, OPT(op, linCmtLagMask), rate, th, trans, m, lj);
  double ka = oral0 ? th(2*ncmt, 0) : 0.0;
  Eigen::Matrix<double, Eigen::Dynamic, 2> g =
    stan::math::macros2micros(th, ncmt, trans);
  for (int q = 0; q < m; ++q) {
    linCmtOriginCarryRow(lc, g, ka, O + q*st, linCmtOriginRateIdx(q, oral0), rate,
                         oral0, m);
    if ((int)vary.rows & (1 << q)) {
      linCmtOriginCarryRow(lc, g, ka, vary.e + q*st, -1, rate, oral0, m);
    }
  }
  for (int k = 0; k < m; ++k) {
    linCmtOriginCarryRow(lc, g, ka, P + k*st, -1, rate, oral0, m);
  }
  return 1;
}

static inline void linCmtOriginAdvance(stan::math::linCmtStan &lc,
                                       rx_solving_options_ind *ind,
                                       rx_solving_options *op,
                                       const double *aPrev,
                                       const Eigen::Matrix<double, Eigen::Dynamic, 1> &fx,
                                       const double *rate,
                                       const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                       int ncmt, int oral0, int trans) {
  const int m = ncmt + oral0;
  if (m <= 0 || m > RX_LINCMT_ORIGIN_MAX) return;
  linCmtBind &b = linCmtBindGet(ind);
  const int idx = b.seqRec;  // the record, which a steady-state pass's ind->idx need not be
  linCmtOriginRollForward(ind, b, idx);
  // decided again at the first advance of each solve: the initial amounts can change with theta
  if (b.lagMixed < 0 || IND(ind, linCmtOriginSeeded) == 0) b.lagMixed = linCmtLagMixed(ind, op, m);
  double *lj = b.lagMixed == 1 ? b.lagJOut : NULL;
  memcpy(b.lagJOut, b.lagJ, sizeof(b.lagJOut));
  double *O = IND(ind, linCmtOriginOut);
  memcpy(O, IND(ind, linCmtOrigin), sizeof(IND(ind, linCmtOriginOut)));
  double *P = b.originPOut;
  memcpy(P, b.originP, sizeof(b.originPOut));
  b.originPSet = 1;
  b.varyOut = b.vary;
  int sIn = IND(ind, linCmtOriginSeeded), sOut;
  if (sIn == 0) linCmtOriginPident(P);
  // a reset, replace or multiply record acts on the rows as on the amounts
  const int from = b.originFrom >= 0 ? b.originFrom : linCmtOriginStart(ind, idx);
  if (!linCmtWalkEvents(ind, op, from, idx - 1, idx, m, [&](int c, double keep) {
        linCmtOriginEvent(O, P, m, c, keep);
        if (c < 0 && sIn == 2) sIn = 1;
      })) {
    sIn = 2;
  }
  if (IND(ind, linSS) != 0) {
    sOut = linCmtOriginSeedSs(lc, ind, op, O, P, fx, m, oral0, lj, rate, th, trans);
    b.varyOut = linCmtVary();
    if ((int)th.size() == 2*ncmt + oral0) linCmtVaryTo(lc, b.varyOut, th, trans, O, m);
  } else if (sIn == 2) {
    // Poisoned by an earlier record whose origin could not be identified;
    // there is nothing to attribute the amounts to any more.
    sOut = 2;
  } else {
    sOut = linCmtOriginStep(lc, ind, op, O, P, aPrev, rate, th, ncmt, oral0, trans, m, sIn, lj,
                            b.varyOut);
  }
  IND(ind, linCmtOriginOutSeeded) = sOut;
  linCmtOriginCacheRow(ind, idx, m, O, P, sOut, b.lagJOut, b.lagMixed, b.varyOut);
}

// linCmtB's which1 = -9 / -10 cases: the PER-COMPARTMENT dose-time and
// bioavailability sensitivities.
//
// which1 = -3 differentiates wrt ONE delay shared by every dose feeding the
// linear system, which a regimen that doses a lagged depot alongside an
// unlagged central cannot supply -- it has to be refused
// (nlmixr2/rxode2#1237).  These modes answer it instead, by asking the
// per-origin decomposition (linCmtOriginAdvance() above) what part of the
// amounts came through compartment q:
//
//   which1 = -9   d/dL_q, the derivative wrt a delay on compartment q's doses
//                 alone.  Only that part of the state moves with L_q, so the
//                 same A(t; L) = A(t - L; 0) argument gives -(M A^(q) + r^(q)),
//                 the system's own right-hand side evaluated on the row.
//   which1 = -10  A^(q) itself, the amounts that arrived through compartment q.
//                 The system is linear in the dose, so the bioavailability
//                 sensitivity is d/dF_q = A^(q)/F_q -- no extra mode needed.
//
// which2 packs both indices: q*RX_LINCMT_ORIGIN_W2 + out, with out the
// compartment whose amount is wanted, or RX_LINCMT_ORIGIN_CONC for the
// reported concentration.  Summing which1 = -9 over every dosed q reproduces
// which1 = -3 where -3 is defined.
//
// The micro-constants come from the CALLER's p1..ka, while the decomposition
// they are applied to was advanced with lc.trueTheta(thetaSens).  Those agree
// on every ordinary row and differ only on a finite-difference H-optimization
// probe, where linCmtBsolveRow() perturbs thetaSens but not the caller's
// arguments -- exactly the convention which1 = -3 has always used
// (linCmtBdoseTime() builds gm the same way from amounts that came out of the
// perturbed solve), so the two modes stay consistent with each other.
//
// NA_REAL for a call that does not describe the model `lc` is set up for, an
// out of range q/out, a poisoned decomposition, a regimen carrying a record
// the decomposition cannot follow (a REPLACE/MULTIPLY into the linCmt() block,
// or an ss = 2 steady state, which ADDS to whatever was already there -- see
// linCmtDoseScan()), or -- for which1 = -9 -- a rate that could not be
// recovered.
#define RX_LINCMT_ORIGIN_W2   8
#define RX_LINCMT_ORIGIN_CONC 7
// Is this a call the decomposition can answer, and which (origin, output) does
// its which2 name?  `seeded` != 1 is either a row that never advanced the
// decomposition -- a model taking its VALUE from linCmtA() rather than the
// linCmtB(which1 = which2 = -1) call these modes require, or one that declares
// no modeled alag()/f() so op->linCmtOriginMask left it off -- or one poisoned
// by a record whose origin could not be identified.  All of them are NA, never
// a 0 that reads like a real derivative.
static inline bool linCmtOriginDecode(stan::math::linCmtStan &lc, const double *origin,
                                      int seeded, int ncmt, int oral0, int which2,
                                      int trans, int *q, int *out) {
  const int m = ncmt + oral0;
  if (lc.ncmt_ != ncmt || lc.oral0_ != oral0 || lc.trans_ != trans ||
      m > RX_LINCMT_ORIGIN_MAX) {
    return false;
  }
  if (which2 < 0 || origin == NULL || seeded != 1) return false;
  *q   = which2 / RX_LINCMT_ORIGIN_W2;
  *out = which2 % RX_LINCMT_ORIGIN_W2;
  if (*q >= m) return false;
  return *out == RX_LINCMT_ORIGIN_CONC || *out < m;
}

// Can this individual's regimen be split into origins at all?  A REPLACE or
// MULTIPLY into the linCmt() block, or an ss = 2 steady state, changes a
// compartment holding several origins' mass in a way the amounts alone cannot
// divide among them -- see linCmtDoseScan().
static inline bool linCmtOriginFollows(rx_solving_options_ind *ind,
                                       rx_solving_options *op, bool doseTime) {
  int dosed, ssInf, unsplit;
  linCmtDoseScan(ind, op, &dosed, &ssInf, &unsplit);
  // the amounts follow a replace or multiply; their dose-time derivative does
  // not (the amounts it discards moved with the delay too)
  return doseTime ? unsplit == 0 : (unsplit & 2) == 0;
}

// The amounts that arrived through origin `q`, as the requested output.
static inline double linCmtOriginAmount(stan::math::linCmtStan &lc, const double *origin,
                                        const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                        int oral0, int q, int out) {
  const int st = RX_LINCMT_ORIGIN_MAX;
  if (out == RX_LINCMT_ORIGIN_CONC) return origin[q*st + oral0] / lc.getVc(th);
  return origin[q*st + out];
}

// -(M A^(q) + r^(q)): the system's own right-hand side on origin `q`'s row,
// which is its dose-time derivative.
static inline double linCmtOriginDoseTime(stan::math::linCmtStan &lc, const double *origin,
                                          const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                          const double *rate, int ncmt, int oral0,
                                          int trans, int q, int out, double ka) {
  const int m = ncmt + oral0, st = RX_LINCMT_ORIGIN_MAX;
  Eigen::Matrix<double, Eigen::Dynamic, 2> gm =
    stan::math::macros2micros(th, ncmt, trans);
  Eigen::Matrix<double, Eigen::Dynamic, 1> Aq(m), dot(m);
  for (int j = 0; j < m; ++j) Aq(j, 0) = origin[q*st + j];
  double rq[RX_LINCMT_ORIGIN_MAX];
  for (int k = 0; k < 1 + oral0; ++k) rq[k] = 0.0;
  int ri = linCmtOriginRateIdx(q, oral0);
  if (ri >= 0) rq[ri] = rate[ri];
  lc.dAdt(Aq, gm, ka, rq, dot);
  if (out == RX_LINCMT_ORIGIN_CONC) return -dot(oral0, 0) / lc.getVc(th);
  return -dot(out, 0);
}

static inline double linCmtBorigin(stan::math::linCmtStan &lc,
                                   rx_solving_options_ind *ind,
                                   rx_solving_options *op,
                                   const double *origin, int seeded, const double *rate,
                                   int ncmt, int oral0, int which1, int which2,
                                   int trans,
                                   double p1, double v1,
                                   double p2, double p3,
                                   double p4, double p5,
                                   double ka) {
  int q, out;
  if (!linCmtOriginDecode(lc, origin, seeded, ncmt, oral0, which2, trans, &q, &out)) {
    return NA_REAL;
  }
  Eigen::Matrix<double, Eigen::Dynamic, 1> th(lc.getNpars());
  if (!linCmtFillTheta(th, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka)) {
    return NA_REAL;
  }
  if (!linCmtOriginFollows(ind, op, which1 == -9)) return NA_REAL;
  if (which1 == -10) {
    return linCmtOriginAmount(lc, origin, th, oral0, q, out);
  }
  if (rate == NULL) return NA_REAL;
  return linCmtOriginDoseTime(lc, origin, th, rate, ncmt, oral0, trans, q, out, ka);
}

// linCmtB's which1 = -11: the sensitivity to the initial amounts,
// d (output) / d A0_j, read off the propagator of the initial amounts
// (linCmtBind::originP).  which2 = j*RX_LINCMT_ORIGIN_W2 + out, as -9/-10,
// with j the compartment of the initial amount.  The amounts are linear in
// A0, so the kernel's own gradient (which1 = -2, A0 held fixed) plus this
// read times d A0 / d theta is the gradient of a model whose initial amounts
// depend on the parameters (an initial concentration, A0 = c0*v).  It needs
// the per-origin decomposition running (op->linCmtOriginMask != 0) and is NA
// where -9/-10 are: a regimen the decomposition cannot follow, a poisoned
// state.  A steady state replaces the amounts, leaving nothing of A0: 0.
static inline double linCmtBoriginIni(stan::math::linCmtStan &lc,
                                      rx_solving_options_ind *ind,
                                      rx_solving_options *op,
                                      const double *P, int seeded,
                                      int ncmt, int oral0, int which2, int trans,
                                      double p1, double v1, double p2, double p3,
                                      double p4, double p5, double ka) {
  int j, out;
  if (!linCmtOriginDecode(lc, P, seeded, ncmt, oral0, which2, trans, &j, &out)) {
    return NA_REAL;
  }
  Eigen::Matrix<double, Eigen::Dynamic, 1> th(lc.getNpars());
  if (!linCmtFillTheta(th, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka)) {
    return NA_REAL;
  }
  if (!linCmtOriginFollows(ind, op, false)) return NA_REAL;
  return linCmtOriginAmount(lc, P, th, oral0, j, out);
}

/*
 *  linCmtB
 *
 *  This function is called from rxode2 to compute both the jacobian of
 *  the linear model and the function value.
 *
 *  @param rx The rxSolve object
 *
 *  @param id The subject id
 *
 *  @param linCmt the compartment number of the linear compartment model
 *
 *  @param trans The transformation id
 *
 *  @param ncmt The number of compartments
 *
 *  @param oral0 A indicator of 0 or 1 saying if this was an oral dose
 *
 *  @param which1 The first index of the Jacobian (0 indexed; compartment number)

 *  @param which2 The second index of the Jacobian (0 indexed; parameter number)

 *
 *  When which1 and which2 are both -1, the solved linear compartment
 *  model value returned
 *
 *  When which2 is -2, the amounts in the saved function are returned
 *  with which1 (zero indexed)
 *
 *  The order of the amounts is as follows:
 *
 *   (depot if present), central, peripheral, second peripheral
 *
 *  When which1 is -2, the gradient of the linear compartment model
 *  with respect to the parameter is returned.
 *
 *  When which1 is -3, the DOSE-TIME (moving boundary) sensitivity is
 *  returned -- the derivative with respect to a delay applied to every dose
 *  feeding the linear system, i.e. what a modeled `alag()` on its dosed
 *  compartment produces (nlmixr2/rxode2#1119).  which2 = -3 gives it for the
 *  reported concentration, which2 >= 0 for the amount in that compartment.
 *  The system is linear and its whole input is delayed together, so
 *  A(t; L) = A(t - L; 0) and the derivative is exactly -dA/dt; chain-rule it
 *  with d(alag)/dp to get the sensitivity wrt a model parameter.  This
 *  requires that EVERY dose reaching the linear system carries the same
 *  `alag()`; it is not the per-compartment derivative of a model that lags
 *  its compartments differently (nlmixr2/rxode2#1237).  Two complementary
 *  checks keep it from silently answering anyway: a model whose linCmt()
 *  compartments carry more than one distinct `alag()` expression is refused
 *  at build time by `.rxLinCmtDoseTimeSensCheck()` (R/eventSens.R), and an
 *  individual whose REGIMEN doses both a lagged and an unlagged linCmt()
 *  compartment -- data this package only sees while solving -- gets
 *  `NA_REAL` here.  An individual dosing no lagged compartment at all gets
 *  an exact 0: its amounts do not depend on the delay, whether they came
 *  from undelayed doses or from an initial condition.  A regular
 *  infusion's rate is recovered at output time via the linCmtBRateSlot()
 *  per-idx cache (nlmixr2/rxode2#1236); an individual with a steady-state
  *  infusion still gets `NA_REAL` -- see linCmtDoseScan().
 *
 *  When which1 is -9, the PER-COMPARTMENT dose-time sensitivity is returned:
 *  the derivative wrt a delay on ONE linCmt() compartment's doses rather than
 *  a delay shared by all of them, so a regimen that doses a lagged depot
 *  alongside an unlagged central is answered instead of refused.  When which1
 *  is -10, the amounts that arrived through one compartment are returned,
 *  which chain-rules to bioavailability as A^(q)/F_q.  Both take which2 =
 *  q*8 + out (out = the compartment whose amount is wanted, or 7 for the
 *  reported concentration) and both need the model to declare a modeled
 *  alag()/f() on a linCmt() compartment, which is what turns the underlying
 *  decomposition on.  See linCmtBorigin() below.
 *
 *  When which1 is -11, the sensitivity to the initial amounts is returned:
 *  d (output) / d A0_j, which2 = j*8 + out as for -9/-10, with the same
 *  requirement.  See linCmtBoriginIni() below.
 *
 *  The parameter order is as follows:
 *
 *   p1, v1, p2, p3, p4, p5, ka; for 3 compartment models
 *
 *   p1, v1, p2, p3, ka; for 2 compartment models
 *
 *   p1, v1, ka; for 1 compartment models
 *
 *  The ka is only appended for oral model
 *
 *  @param _t The time where the function/jacobian is evaluated
 *
 *  @param p1 The first parameter, can be clearance
 *
 *  @param v1 The central volume
 *
 *  @param p2 The second parameter, can be inter-comparmental clearance
 *
 *  @param p3 The third parameter, can be second peripheral volume
 *
 *  @param p4 The fourth parameter, can be second inter-compartmental
 *            clearance
 *
 *  @param p5 The fifth parameter, can be second peripheral volume
 *
 *  @param ka The first order oral absorption rate constant
 *
 *  @return The function value or the jacobian value
 *
 * This function will likely be called multiple times in the same ODE
 * system when running focei.
 *
 * The first time linCmtB is called time _t and a specific id
 * called the function and gradients are calculated.
 *
 * @author Matthew Fidler
 *
*/
// linCmtSensIsAD() (the AD jacobian classifier; forward-mode fvar 3/30,
// reverse-mode 31, auto 100 -> unscaled thetaSens + passthrough trueTheta; the
// finite-difference methods keep the scaled path) lives in linCmtSensType.h so
// linCmt.cpp, par_solve.cpp and rxData.cpp share one definition.
typedef stan::math::fvar<double> linCmtFv;

// Rate of the interval ending at idx for a carry sentinel: the cached per-idx
// slot on a re-query (the output pass, where ind->InfusionRate has moved on)
// and in the solve's own calc_lhs pass (_rxFlag 11), which runs after the
// row's event but before solvedIdx reaches idx; otherwise ind->InfusionRate
// -- also the fallback when the slot was never cached, i.e. a standalone
// re-query after the subject finished solving.
static inline const double *linCmtBcarryRate(rx_solving_options_ind *ind,
                                             rx_solving_options *op, int idx) {
  bool cached = !IND(ind, doSS) &&
    (IND(ind, solvedIdx) >= idx ||
     (IND(ind, _rxFlag) == 11 && linCmtBindGet(ind).rateIdx == idx));
  const double *rate = cached ?
    linCmtBRateSlot(ind, idx, OPT(op, numLin), 0) : getLinRate;
  if (rate == NULL) rate = getLinRate;
  return rate;
}

// Micro constants and ka as fvar seeds (derivative part 0) from the row's
// own macro parameters, for the state-transition passes below.
static inline void linCmtBcarryMicros(stan::math::linCmtStan &lc, int ncmt, int oral0,
                                      int trans,
                                      double p1, double v1, double p2, double p3,
                                      double p4, double p5, double ka,
                                      Eigen::Matrix<linCmtFv, Eigen::Dynamic, 2> &gF,
                                      linCmtFv &kaV) {
  int npars = lc.getNpars();
  Eigen::Matrix<double, Eigen::Dynamic, 1> thetaD(npars);
  linCmtFillTheta(thetaD, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);
  Eigen::Matrix<linCmtFv, Eigen::Dynamic, 1> thetaF(npars);
  for (int k = 0; k < npars; k++) thetaF(k, 0) = linCmtFv(thetaD(k, 0), 0.0);
  gF = stan::math::macros2micros(thetaF, ncmt, trans);
  kaV = linCmtFv(0.0, 0.0);
  if (oral0) kaV = thetaF(ncmt*2, 0);
}

// One column of the local state-transition matrix d(Alast_i)/d(Alast_{i-1})
// (constant: the closed form is linear in Alast) -- a forward-mode pass
// seeded on previous-timepoint compartment col.
static inline void linCmtBtransitionColumn(stan::math::linCmtStan &lc,
                                           const Eigen::Matrix<linCmtFv, Eigen::Dynamic, 2> &gF,
                                           linCmtFv kaV, int ncmt, int m, int col,
                                           double *out) {
  Eigen::Matrix<linCmtFv, Eigen::Dynamic, 1> yp0 =
    Eigen::Matrix<linCmtFv, Eigen::Dynamic, 1>::Zero(m);
  yp0(col, 0) = linCmtFv(0.0, 1.0);
  Eigen::Matrix<linCmtFv, Eigen::Dynamic, 1> ret(m);
  lc.linCmtStep<linCmtFv>(gF, yp0, kaV, ret);
  for (int r = 0; r < m; r++) out[r] = ret(r, 0).d_;
}

// which1 == -4: entry (row, col) of d(Alast_i)/d(Alast_{i-1}), which2 =
// row + m*col, m = ncmt+oral0.  Recomputes theta/g from the passed-in
// parameters so it does not depend on state cached by a prior -1,-1 call;
// opt-in only, so an ordinary solve pays nothing for it.  Validated against
// rxode2's own linToOde() ODE (useLinCmt=FALSE) across all 1/2/3-cmt
// IV/oral configs.
static inline double linCmtBtransition(linB_t &lcb, rx_solve *rx,
                                       rx_solving_options_ind *ind,
                                       rx_solving_options *op, int idx, double _t,
                                       int ncmt, int oral0, int which2, int trans,
                                       double p1, double v1, double p2, double p3,
                                       double p4, double p5, double ka) {
  int m = linCmtCarryM(ncmt, oral0);
  if (m == 0) return NA_REAL;
  int row = which2 % m;
  int col = which2 / m;
  if (which2 < 0 || col >= m) return NA_REAL;
  // may be the first touch of this slot (a model with no -1 call)
  if (!lcb.lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff))) {
    linCmtBsetModel(lcb, linCmtBindGet(ind), ncmt, oral0, trans, IND(ind, linSS), rx);
  }
  Eigen::Matrix<linCmtFv, Eigen::Dynamic, 2> gF;
  linCmtFv kaV;
  linCmtBcarryMicros(lcb.lc, ncmt, oral0, trans, p1, v1, p2, p3, p4, p5, ka, gF, kaV);
  // ind->tprior is stale in the post-solve lhs pass (frozen at the solve's
  // final interval, see linCmtBcarryAdvance), so the interval is the time
  // since the previous event row in solve order.
  double dt;
  if (IND(ind, doSS)) {
    dt = IND(ind, tout) - IND(ind, tprior);
  } else {
    dt = idx > 0 ? _t - getTime(IND(ind, ix)[idx - 1], ind) : 0.0;
  }
  lcb.lc.setDt(dt);
  lcb.lc.setRate(const_cast<double*>(linCmtBcarryRate(ind, op, idx)));
  double colOut[4];
  linCmtBtransitionColumn(lcb.lc, gF, kaV, ncmt, m, col, colOut);
  return colOut[row];
}

// The carry, d(Alast)/d(eta) for each carried (linCmt parameter, eta)
// pair: element (row r, pair p) is x[r*rs + p*ps].  An rxode2 with the
// carry accessors (src/host.c) keeps it in ind->solve, the last
// op->numLinCarry states of each record's row (state r + m*p); the carry in use is the row of the
// record last advanced (ind->linCmtCarryRow, -1 before any, -2 once a -5
// found no row, after which the subject's carry is NA).  An older
// rxode2 has only the fixed ind->linCmtCarryT, 4 rows by
// RX_LINCMT_CARRY_MAXPAIRS pairs.
struct lcCarryV {
  double *x;
  int rs, ps, npair;
  double &at(int r, int p) const { return x[(ptrdiff_t)r*rs + (ptrdiff_t)p*ps]; }
};

static inline bool lcCarryInSolve(void) {
  return _lcOpNumLinCarry != NULL && _lcIndLinCmtCarryRow != NULL &&
    _lcIndNAllTimes != NULL;
}

// Pairs the carry holds for m = ncmt + oral0
static inline int lcCarryNpair(rx_solving_options *op, int m) {
  return lcCarryInSolve() ? _lcOpNumLinCarry(op)/m : RX_LINCMT_CARRY_MAXPAIRS;
}

// Record row k's carry in ind->solve, or NULL when there is none
static inline double *lcCarrySolveRow(rx_solving_options_ind *ind,
                                      rx_solving_options *op, int k) {
  int n = _lcOpNumLinCarry(op);
  int neq = rxEffNeq(ind, op);
  int off = OPT(op, neq) - n;
  if (n <= 0 || k < 0 || k >= _lcIndNAllTimes(ind) || off < 0 || off + n > neq ||
      IND(ind, solve) == NULL) {
    return NULL;
  }
  return IND(ind, solve) + (ptrdiff_t)neq*k + off;
}

static inline lcCarryV lcCarryView(rx_solving_options_ind *ind, rx_solving_options *op,
                                   int m, int k) {
  if (!lcCarryInSolve()) {
    lcCarryV v = {IND(ind, linCmtCarryT), RX_LINCMT_CARRY_MAXPAIRS, 1,
                  RX_LINCMT_CARRY_MAXPAIRS};
    return v;
  }
  lcCarryV v = {lcCarrySolveRow(ind, op, k), 1, m, 0};
  if (v.x != NULL) v.npair = _lcOpNumLinCarry(op)/m;
  return v;
}

// The carry in use.  In ind->solve, a carry not yet started begins, zeroed,
// at record row idx (Alast starts at 0).
static inline lcCarryV lcCarryCur(rx_solving_options_ind *ind, rx_solving_options *op,
                                  int m, int idx) {
  if (!lcCarryInSolve()) return lcCarryView(ind, op, m, 0);
  int k = *_lcIndLinCmtCarryRow(ind);
  if (k >= 0) return lcCarryView(ind, op, m, k);
  if (k < -1) return lcCarryView(ind, op, m, -1);
  lcCarryV v = lcCarryView(ind, op, m, idx);
  if (v.x != NULL) {
    memset(v.x, 0, (size_t)_lcOpNumLinCarry(op)*sizeof(double));
    *_lcIndLinCmtCarryRow(ind) = idx;
  }
  return v;
}

// The carry the -5 advance at record row idx works on in place.  In
// ind->solve that is row idx, first set to the row last advanced (zero
// before any); the fixed array is advanced where it is.  A row with no
// carry marks the subject's carry broken (-2), so the -7/-6 after it give
// NA instead of using the row before.
static inline lcCarryV lcCarryToRow(rx_solving_options_ind *ind, rx_solving_options *op,
                                    int m, int idx) {
  if (!lcCarryInSolve()) return lcCarryView(ind, op, m, 0);
  int k = *_lcIndLinCmtCarryRow(ind);
  lcCarryV v = lcCarryView(ind, op, m, k < -1 ? -1 : idx);
  if (v.x == NULL) {
    *_lcIndLinCmtCarryRow(ind) = -2;
    return v;
  }
  size_t nb = (size_t)_lcOpNumLinCarry(op)*sizeof(double);
  if (k != idx) {
    double *src = (k >= 0) ? lcCarrySolveRow(ind, op, k) : NULL;
    if (src == NULL) {
      memset(v.x, 0, nb);
    } else {
      memcpy(v.x, src, nb);
    }
    *_lcIndLinCmtCarryRow(ind) = idx;
  }
  return v;
}

// which1 == -7: add a caller-supplied local contribution (dPredDTheta_i *
// dThetaDEta_i, riding in the otherwise unused p2) to the stored cumulative
// carry at (row, pair), which2 = row + m*pair, on top of what -5 carried.
static inline double linCmtBcarryAdd(rx_solving_options_ind *ind, rx_solving_options *op,
                                     int idx, int ncmt, int oral0, int which2, double p2) {
  int m = linCmtCarryM(ncmt, oral0);
  if (m == 0 || which2 < 0) return NA_REAL;
  int row = which2 % m;
  int pair = which2 / m;
  if (pair >= lcCarryNpair(op, m)) return NA_REAL;
  lcCarryV v = lcCarryCur(ind, op, m, idx);
  if (v.x == NULL) return NA_REAL;
  v.at(row, pair) += p2;
  return v.at(row, pair);
}

// Runtime per-subject fast path for the -5 advance (phase 3b.4): while this
// subject's theta has been bit-identical on every row of the CURRENT pass,
// the carried recurrence telescopes to G*J_n with J the production
// constant-theta Jacobian (exact there), so skipping the M advance --
// leaving the carry AND tracker columns un-multiplied -- makes the emitted
// -7 adds accumulate G*(J_i - J_{i-1}) = G*J_n.  The first row is always
// skippable (carry state is 0).  Mode lives in ind and resets at
// iniSubject(), so the comparison is within-pass only -- etas changing
// between inner iterations never cross it.  Tlast still advances so a
// later theta change resumes the slow path with the correct interval.
// PRECONDITION: exact only for the tracker-column calling convention
// nlmixr2est's carry codegen emits (each pair's -7 add is G*(J_i - P) with
// P the pair's tracker column, itself updated by a -7 add of J_i - P).  A
// caller feeding -7 an arbitrary local contribution must pin the slow path
// with linCmtCarrySetFast(FALSE) or set ind->linCmtCarryVarying = 2
// (linCmtCarryLiveTest sets 3, which is 2 without linCmtBcarryPre()'s
// record lookups).  Returns true when the advance was skipped.
static inline bool linCmtBcarryFast(rx_solving_options_ind *ind, const double *thNow,
                                    double _t) {
  if (!linCmtCarryFastEnabled) return false;
  if (IND(ind, linCmtCarryVarying) == 0) {
    memcpy(IND(ind, linCmtCarryPrevTheta), thNow, 7*sizeof(double));
    IND(ind, linCmtCarryVarying) = 1;
  } else if (IND(ind, linCmtCarryVarying) == 1 &&
             memcmp(IND(ind, linCmtCarryPrevTheta), thNow, 7*sizeof(double)) != 0) {
    // Exact bit compare; any difference (including NaN anywhere) flips
    // permanently to the slow path for this pass.
    IND(ind, linCmtCarryVarying) = 2;
  }
  if (IND(ind, linCmtCarryVarying) >= 2) return false;
  IND(ind, linCmtCarryTlast) = _t;
#pragma omp atomic
  linCmtCarryAdvFastN++;
  return true;
}

// A replace or multiply record (EVID 5/6, from the data or pushed by
// evid_()) sets or scales one compartment's amount outright.  In the
// linCmt() parameters a replaced amount (F*amt) has derivative 0 and a
// multiplied one F*amt times the old one, so that compartment's row of every
// carry column (the carried sensitivities, their trackers, the amounts
// column) is zeroed or scaled.  A record's event applies after its own row,
// so it is the record before this row that is read, before this row's
// advance.  The constant-theta fast path does not telescope across such an
// event, so the subject leaves it for the pass.  F is not known here, so
// with f() (or alag()) modeled on the compartment (op->linCmtOriginMask) a
// multiply leaves the row and the fast path as they are, which is what the
// carry did with every replace and multiply before it handled them.
static inline void linCmtBcarryEvent(rx_solving_options_ind *ind,
                                     rx_solving_options *op, int idx, int m,
                                     const lcCarryV &v) {
  if (idx <= 0) return;
  int kPrev = IND(ind, ix)[idx - 1];
  int wh, cmt, wh100, whI, wh0;
  getWh(getEvid(ind, kPrev), &wh, &cmt, &wh100, &whI, &wh0);
  if (whI != EVIDF_REPLACE && whI != EVIDF_MULT) return;
  int c = cmt - OPT(op, linOffset);
  if (c < 0 || c >= m) return;
  if (whI == EVIDF_MULT && (OPT(op, linCmtOriginMask) & (1 << c))) return;
  double k = (whI == EVIDF_MULT) ? getDose(ind, kPrev) : 0.0;
  for (int p = 0; p < v.npair; ++p) {
    double &x = v.at(c, p);
    x = (whI == EVIDF_REPLACE) ? 0.0 : k*x;
  }
  IND(ind, linCmtCarryVarying) = 2;
}

// The -5 advance up to its transition matrix.  A reset (EVID 3, which an
// EVID 4 begins with) zeroes the compartments and with them the cumulative
// Jacobian, so every carry column (the carried sensitivities, their
// trackers, the amounts column) restarts from 0, as after iniSubject().
// Tlast restarts too: the next row advances zero columns, so its interval
// does not matter, and a reset shifts the solve's time.  Otherwise the
// previous record's replace or multiply applies, and the constant-theta
// fast path may skip the advance.  Returns true when the row takes no M.
static inline bool linCmtBcarryPre(rx_solving_options_ind *ind, rx_solving_options *op,
                                   int idx, int m, const lcCarryV &v,
                                   const double *thNow, double _t) {
  // mode 3: linCmtCarryLiveTest()'s hand drive, whose idx is no record
  bool records = IND(ind, linCmtCarryVarying) != 3;
#pragma omp atomic
  linCmtCarryAdvCallsN++;
  if (records && idx >= 0 && getEvid(ind, IND(ind, ix)[idx]) == 3) {
    for (int p = 0; p < v.npair; ++p) {
      for (int r = 0; r < m; ++r) v.at(r, p) = 0.0;
    }
    IND(ind, linCmtCarryTlast) = NAN;
    return true;
  }
  if (records) linCmtBcarryEvent(ind, op, idx, m, v);
  return linCmtBcarryFast(ind, thNow, _t);
}

// s_new = M * s_old for every pair column (top m rows).  localM is 4x4
// row-major.  No FMA contraction: clang (e.g. macOS arm64) may otherwise
// fuse one specialized copy of the loop and not another, so the solve-buffer
// and fixed-array carries would differ in the last bits.
static inline void linCmtBcarryApplyM(const lcCarryV &v, const double *localM, int m) {
#ifdef __clang__
#pragma clang fp contract(off)
#endif
  for (int c = 0; c < v.npair; c++) {
    double sNew[4];
    for (int r = 0; r < m; r++) {
      double s = 0.0;
      for (int k2 = 0; k2 < m; k2++) s += localM[r*4 + k2] * v.at(k2, c);
      sNew[r] = s;
    }
    for (int r = 0; r < m; r++) v.at(r, c) = sNew[r];
  }
}

// Test hook: one synthetic subject's -5/-7 carry bookkeeping, run through
// the real linCmtBcarryPre(), linCmtBcarryApplyM() and linCmtBcarryAdd() on
// a local struct, with the field offsets they read pointed at it for the
// call and restored after, so it needs no rxode2.  Rows are records in solve
// order (ix the identity): evid as rxode2 stores it (encoded), dose, theta
// (n x 7, what the fast path compares), M (m x m x n, row i's transition
// matrix), add (n x m x npair, row i's -7 adds), then op's linCmtOriginMask
// and linOffset, the fast-path switch, and whether the carry is kept in a
// solve buffer (as rxode2 sending op->numLinCarry does) or in the fixed
// array; for the solve buffer, the states before the carry in each row
// (pad) and the buffer's rows (nAll; rows past it have no carry).  Returns
// the carry (n x m x npair) after each row's adds, NA where there is none.
struct lcCarryProbeInd {
  lcT_indix ix;
  lcT_indevid evid;
  lcT_indextraDoseEvid extraDoseEvid;
  lcT_inddose dose;
  lcT_indextraDoseDose extraDoseDose;
  lcT_indlinCmtCarryT linCmtCarryT;
  lcT_indlinCmtCarryTlast linCmtCarryTlast;
  lcT_indlinCmtCarryPrevTheta linCmtCarryPrevTheta;
  lcT_indlinCmtCarryVarying linCmtCarryVarying;
  lcT_indsolve solve;
  lcT_indneqOverride neqOverride;
  int n_all_times;
  int linCmtCarryRow;
};
struct lcCarryProbeOp {
  lcT_oplinOffset linOffset;
  lcT_oplinCmtOriginMask linCmtOriginMask;
  lcT_opneq neq;
  int numLinCarry;
};

// The probe's input checks; returns the pair count.
static int lcCarryProbeNpair(SEXP evidS, SEXP doseS, SEXP thetaS, SEXP MS,
                             SEXP addS, int n, int m, int inSolve) {
  if (n < 1 || m == 0 || TYPEOF(evidS) != INTSXP || TYPEOF(doseS) != REALSXP ||
      TYPEOF(thetaS) != REALSXP || TYPEOF(MS) != REALSXP || TYPEOF(addS) != REALSXP ||
      Rf_length(doseS) != n || Rf_length(thetaS) != 7*n || Rf_length(MS) != m*m*n ||
      Rf_length(addS) % (n*m) != 0) {
    Rf_error("carryEventProbe: inconsistent inputs");
  }
  int npair = Rf_length(addS) / (n*m);
  if (npair < 1 || (!inSolve && npair > RX_LINCMT_CARRY_MAXPAIRS)) {
    Rf_error("carryEventProbe: 1 to %d pairs", RX_LINCMT_CARRY_MAXPAIRS);
  }
  return npair;
}

// The probe's stand-ins for rxode2's carry accessors
static int lcCarryProbeNAll(rx_solving_options_ind *ind) {
  return ((lcCarryProbeInd*)ind)->n_all_times;
}
static int lcCarryProbeNumLinCarry(rx_solving_options *op) {
  return ((lcCarryProbeOp*)op)->numLinCarry;
}
static int *lcCarryProbeRowP(rx_solving_options_ind *ind) {
  return &((lcCarryProbeInd*)ind)->linCmtCarryRow;
}

// Points the offsets the carry reads at the probe's structs; without
// inSolve the carry accessors are unset, as with an older rxode2.
static void lcCarryProbeSetOff(int inSolve) {
  _lcOff[lcOff_indix] = offsetof(lcCarryProbeInd, ix);
  _lcOff[lcOff_indevid] = offsetof(lcCarryProbeInd, evid);
  _lcOff[lcOff_indextraDoseEvid] = offsetof(lcCarryProbeInd, extraDoseEvid);
  _lcOff[lcOff_inddose] = offsetof(lcCarryProbeInd, dose);
  _lcOff[lcOff_indextraDoseDose] = offsetof(lcCarryProbeInd, extraDoseDose);
  _lcOff[lcOff_indlinCmtCarryT] = offsetof(lcCarryProbeInd, linCmtCarryT);
  _lcOff[lcOff_indlinCmtCarryTlast] = offsetof(lcCarryProbeInd, linCmtCarryTlast);
  _lcOff[lcOff_indlinCmtCarryPrevTheta] = offsetof(lcCarryProbeInd, linCmtCarryPrevTheta);
  _lcOff[lcOff_indlinCmtCarryVarying] = offsetof(lcCarryProbeInd, linCmtCarryVarying);
  _lcOff[lcOff_oplinOffset] = offsetof(lcCarryProbeOp, linOffset);
  _lcOff[lcOff_oplinCmtOriginMask] = offsetof(lcCarryProbeOp, linCmtOriginMask);
  _lcOff[lcOff_indsolve] = offsetof(lcCarryProbeInd, solve);
  _lcOff[lcOff_indneqOverride] = offsetof(lcCarryProbeInd, neqOverride);
  _lcOff[lcOff_opneq] = offsetof(lcCarryProbeOp, neq);
  _lcIndNAllTimes = inSolve ? &lcCarryProbeNAll : NULL;
  _lcOpNumLinCarry = inSolve ? &lcCarryProbeNumLinCarry : NULL;
  _lcIndLinCmtCarryRow = inSolve ? &lcCarryProbeRowP : NULL;
}

// One probe row: the -5 advance, the -7 adds, then the carry into out.
static void lcCarryProbeRow(lcCarryProbeInd *pind, lcCarryProbeOp *pop, int i,
                            int n, int m, int ncmt, int oral0, int npair,
                            const double *theta, const double *M,
                            const double *add, double *out) {
  rx_solving_options_ind *ind = (rx_solving_options_ind*)pind;
  rx_solving_options *op = (rx_solving_options*)pop;
  double th[7];
  for (int j = 0; j < 7; ++j) th[j] = theta[i + n*j];
  lcCarryV v = lcCarryToRow(ind, op, m, i);
  // as linCmtBcarryAdvance(): a row with no carry is not advanced
  if (v.x != NULL && !linCmtBcarryPre(ind, op, i, m, v, th, (double)i)) {
    double localM[16];
    for (int r = 0; r < m; ++r) {
      for (int c = 0; c < m; ++c) localM[r*4 + c] = M[r + m*c + m*m*i];
    }
    linCmtBcarryApplyM(v, localM, m);
  }
  for (int p = 0; p < npair; ++p) {
    for (int r = 0; r < m; ++r) {
      linCmtBcarryAdd(ind, op, i, ncmt, oral0, r + m*p, add[i + n*r + n*m*p]);
    }
  }
  lcCarryV cur = lcCarryCur(ind, op, m, i);
  for (int p = 0; p < npair; ++p) {
    for (int r = 0; r < m; ++r) {
      out[i + n*r + n*m*p] = cur.x == NULL ? NA_REAL : cur.at(r, p);
    }
  }
}

extern "C" SEXP _rxode2lincmt_carryEventProbe(SEXP evidS, SEXP doseS, SEXP thetaS,
                                              SEXP MS, SEXP addS, SEXP ncmtS,
                                              SEXP oral0S, SEXP maskS,
                                              SEXP linOffsetS, SEXP fastS,
                                              SEXP inSolveS, SEXP padS, SEXP nAllS) {
  int n = Rf_length(evidS);
  int ncmt = Rf_asInteger(ncmtS), oral0 = Rf_asInteger(oral0S);
  int m = linCmtCarryM(ncmt, oral0);
  int inSolve = Rf_asLogical(inSolveS) == TRUE;
  int npair = lcCarryProbeNpair(evidS, doseS, thetaS, MS, addS, n, m, inSolve);
  SEXP ret = PROTECT(Rf_allocVector(REALSXP, n*m*npair));
  double *out = REAL(ret);
  const double *theta = REAL(thetaS), *M = REAL(MS), *add = REAL(addS);
  std::vector<int> ix(n);
  for (int i = 0; i < n; ++i) ix[i] = i;
  lcCarryProbeInd pind;
  memset(&pind, 0, sizeof(pind));
  pind.ix = ix.data();
  pind.evid = INTEGER(evidS);
  pind.dose = REAL(doseS);
  pind.linCmtCarryTlast = NAN;
  // in the solve buffer, each of nAll rows holds pad other states, then the
  // carry; the other states are set to -1 and must stay so
  int pad = Rf_asInteger(padS), nAll = Rf_asInteger(nAllS);
  if (pad < 0 || pad == NA_INTEGER || nAll < 0 || nAll == NA_INTEGER) {
    Rf_error("carryEventProbe: inconsistent inputs");
  }
  int neq = pad + m*npair;
  std::vector<double> solve((size_t)nAll*neq, 0.0);
  for (int i = 0; i < nAll; ++i) {
    for (int j = 0; j < pad; ++j) solve[(size_t)i*neq + j] = -1.0;
  }
  pind.solve = nAll > 0 ? solve.data() : NULL;
  pind.neqOverride = -1;
  pind.n_all_times = nAll;
  pind.linCmtCarryRow = -1;
  lcCarryProbeOp pop;
  pop.linOffset = Rf_asInteger(linOffsetS);
  pop.linCmtOriginMask = Rf_asInteger(maskS);
  pop.neq = neq;
  pop.numLinCarry = m*npair;
  int fast = Rf_asLogical(fastS) == TRUE;
  // nothing below calls back into R until the offsets are restored
  ptrdiff_t saved[lcOffN];
  memcpy(saved, _lcOff, sizeof(saved));
  lcIndInt_t savedNAll = _lcIndNAllTimes;
  lcOpInt_t savedNCarry = _lcOpNumLinCarry;
  lcIndIntP_t savedRow = _lcIndLinCmtCarryRow;
  lcCarryProbeSetOff(inSolve);
  int fastPrev = linCmtCarryFastEnabled;
  linCmtCarryFastEnabled = fast;
  for (int i = 0; i < n; ++i) {
    lcCarryProbeRow(&pind, &pop, i, n, m, ncmt, oral0, npair, theta, M, add, out);
  }
  linCmtCarryFastEnabled = fastPrev;
  memcpy(_lcOff, saved, sizeof(saved));
  _lcIndNAllTimes = savedNAll;
  _lcOpNumLinCarry = savedNCarry;
  _lcIndLinCmtCarryRow = savedRow;
  for (int i = 0; i < nAll; ++i) {
    for (int j = 0; j < pad; ++j) {
      if (solve[(size_t)i*neq + j] != -1.0) {
        UNPROTECT(1);
        Rf_error("carryEventProbe: a non-carry state was written");
      }
    }
  }
  UNPROTECT(1);
  return ret;
}

// which1 == -6 (read) / -5 (advance) of the cumulative carry (lcCarryV;
// each pair column is that (linCmt-parameter, eta) pair's own
// d(Alast)/d(eta) m-vector evolving as s_i = M_i*s_{i-1} + (-7 adds)).
// which2 = row + m*pair is the encoding the carry codegen emits; a pair
// index past the carry's columns returns NA (no OOB write).  -6 returns the
// stored value with no recomputation.
// -5 applies THIS interval's local transition matrix M_i (which depends
// only on the row's own theta, so one advance serves every pair) to every
// column at once; it must be called EXACTLY ONCE PER ROW per subject.  Each
// pair's own local contribution is composed by the caller via -7.
static inline double linCmtBcarryAdvance(linB_t &lcb, rx_solve *rx,
                                         rx_solving_options_ind *ind,
                                         rx_solving_options *op, int idx, double _t,
                                         int ncmt, int oral0, int which1, int which2,
                                         int trans,
                                         double p1, double v1, double p2, double p3,
                                         double p4, double p5, double ka) {
  int m = linCmtCarryM(ncmt, oral0);
  if (m == 0 || which2 < 0) return NA_REAL;
  int row = which2 % m;
  int pair = which2 / m;
  if (pair >= lcCarryNpair(op, m)) return NA_REAL;
  if (which1 == -6) {
    lcCarryV cur = lcCarryCur(ind, op, m, idx);
    return cur.x == NULL ? NA_REAL : cur.at(row, pair);
  }
  lcCarryV v = lcCarryToRow(ind, op, m, idx);
  if (v.x == NULL) return NA_REAL;
  double thNow[7] = {p1, v1, p2, p3, p4, p5, ka};
  if (linCmtBcarryPre(ind, op, idx, m, v, thNow, _t)) return v.at(row, pair);
  // may be the first touch of lc on this thread (a standalone re-query)
  if (!lcb.lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff))) {
    linCmtBsetModel(lcb, linCmtBindGet(ind), ncmt, oral0, trans, IND(ind, linSS), rx);
  }
  // The advance interval is the time since this sentinel's OWN previous
  // invocation: calc_lhs fires once per event row in solve order, but in
  // the post-solve lhs pass ind->tprior is frozen at the solve's final
  // interval.  Tlast is NAN after iniSubject(), so the first row advances
  // over dt = 0 (M = I on a zero carry state).
  double carryDt = ISNAN(IND(ind, linCmtCarryTlast)) ? 0.0 :
    (_t - IND(ind, linCmtCarryTlast));
  IND(ind, linCmtCarryTlast) = _t;
  Eigen::Matrix<linCmtFv, Eigen::Dynamic, 2> gF;
  linCmtFv kaV;
  linCmtBcarryMicros(lcb.lc, ncmt, oral0, trans, p1, v1, p2, p3, p4, p5, ka, gF, kaV);
  lcb.lc.setDt(carryDt);
  lcb.lc.setRate(const_cast<double*>(linCmtBcarryRate(ind, op, idx)));
  double localM[16];
  for (int c = 0; c < m; c++) {
    double colOut[4];
    linCmtBtransitionColumn(lcb.lc, gF, kaV, ncmt, m, c, colOut);
    for (int r = 0; r < m; r++) localM[r*4 + c] = colOut[r];
  }
  linCmtBcarryApplyM(v, localM, m);
  return v.at(row, pair);
}

// Reads of the row's stored Jacobian/amounts/concentration gradient.
static inline bool linCmtBread(linB_t &lcb, int which1, int which2, double *out) {
  if (which1 >= 0 && which2 >= 0) {
    *out = lcb.J(which1, which2);
    return true;
  }
  if (which1 >= 0 && which2 == -2) {
    *out = lcb.fx(which1);
    return true;
  }
  if (which1 == -2 && which2 >= 0) {
    if (lcb.jgStale) {
      Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> >
        th(getLinCmtDoubleAddr(lcb, linCmtBaddrTheta), lcb.lc.getNpars());
      lcb.lc.getJacCp(lcb.J, lcb.fx, th, lcb.Jg);
      lcb.jgStale = false;
    }
    *out = lcb.Jg(which2);
    return true;
  }
  return false;
}

// Did a reset (EVID 3) start the linear system over at record i?
static inline bool linCmtResetAt(rx_solving_options_ind *ind, int i) {
  return getEvid(ind, IND(ind, ix)[i]) == 3;
}

// The latest record up to `i` with a cached decomposition, or -1; a reset
// record ends the search (*reset): nothing before it is left in the amounts.
static inline int linCmtOriginCached(rx_solving_options_ind *ind, int i, int w, int flag,
                                     bool *reset) {
  *reset = false;
  for (; i >= 0; --i) {
    const double *s = linCmtOriginSlot(ind, i, w, 0);
    if (s != NULL && s[flag] != 0.0) return i;
    if (linCmtResetAt(ind, i)) {
      *reset = true;
      return -1;
    }
  }
  return -1;
}

// The decomposition at a record the solve never advanced: one at the same
// time as the record before it (an observation at a dose time) or a
// subject's first record.  It has no cache slot of its own, so its reads were
// NA -- and an estimator that reads the -10 bioavailability sensitivity at
// every observation failed the whole subject on one such row.  Its amounts
// are the last advanced record's carried forward plus the doses given at
// this time, so its decomposition is that record's cached one plus exactly
// the attribution the next advance would make (linCmtOriginStep()): the
// difference between the amounts here and the rows' sum, initial-condition
// row included, which a bolus only puts in its own compartment.  Before the
// first advance (a record at the first record's time or at a reset's, no
// cached slot yet) the initial-condition row is the initial amounts.  A model
// tracking no origin, or a later record with no
// cached decomposition to build on, stays NA.  Writes the decomposition to O
// and the initial-amount propagator to P (each RX_LINCMT_ORIGIN_MAX squared;
// no advance since the cached record leaves the propagator as it was);
// *base is the cached record's slot (NULL: none); returns the seeded state (0
// or 2: NA).
static inline int linCmtOriginUnsolved(rx_solving_options_ind *ind, rx_solving_options *op,
                                       int idx, int m, double *O, double *P,
                                       double *LJ, int *lagMixed, const double **base) {
  const int st = RX_LINCMT_ORIGIN_MAX;
  const int w = RX_LINCMT_ORIGIN_SLOTW(m);
  *lagMixed = -1;
  *base = NULL;
  if (OPT(op, linCmtOriginMask) == 0) return 0;
  bool reset;
  const int from = linCmtOriginCached(ind, idx, w, m*st, &reset);
  const double *slot = linCmtOriginSlot(ind, from, w, 0);
  *base = slot;
  const bool first = reset || getTime(IND(ind, ix)[idx], ind) == getTime(IND(ind, ix)[0], ind);
  if (slot == NULL && !first) return 0;
  if (slot != NULL && slot[m*st] == 2.0) return 2;
  std::fill(O, O + st*st, 0.0);
  std::fill(LJ, LJ + st*7, 0.0);
  linCmtOriginPident(P);
  if (slot != NULL) {
    std::copy(slot, slot + m*st, O);
    std::copy(slot + RX_LINCMT_ORIGIN_SLOTJ(m), slot + RX_LINCMT_ORIGIN_SLOTJ(m) + m*7, LJ);
    *lagMixed = (int)slot[RX_LINCMT_ORIGIN_SLOTF(m)];
    std::fill(P, P + st*st, 0.0);
    std::copy(slot + RX_LINCMT_ORIGIN_SLOTP(m), slot + RX_LINCMT_ORIGIN_SLOTP(m) + m*st, P);
  }
  // the reset, replace and multiply records since the cached one
  const int start = from >= 0 ? from : linCmtOriginStart(ind, idx);
  if (!linCmtWalkEvents(ind, op, start, idx, idx, m, [&](int c, double keep) {
        linCmtOriginEvent(O, P, m, c, keep);
      })) {
    return 2;
  }
  const double *A = getAdvan(idx);
  for (int j = 0; j < m; ++j) {
    double sum = linCmtOriginIniAmt(ind, op, P, m, j);
    for (int q = 0; q < m; ++q) sum += O[q*st + j];
    O[j*st + j] += A[j] - sum;
  }
  return 1;
}

// The infusion rates the lag reads take at a re-queried record: those in force
// after its own events, which the solve left in rateAfter.  They are not the
// rates of the interval that ends at the record (linCmtBRateSlot(), the
// carry's) at an infusion's start or stop.  Only the subject's first record can
// lack an entry (its calc_lhs pass looks like a re-query): the rates are 0
// there until it doses, else the next record's.
static inline const double *linCmtBrateAfter(linCmtBind &b, rx_solving_options_ind *ind,
                                             rx_solving_options *op, int idx) {
  static const double none[RX_LINCMT_ORIGIN_MAX] = {0};
  const int w = OPT(op, numLin), n = (int)b.rateAfterHave.size();
  if (idx < n && b.rateAfterHave[idx]) return &b.rateAfter[(size_t)idx*w];
  if (idx == 0 && getEvid(ind, IND(ind, ix)[0]) < 100) return none;
  for (int i = idx + 1; i < n; ++i) {
    if (b.rateAfterHave[i]) return &b.rateAfter[(size_t)i*w];
  }
  return linCmtBRateSlot(ind, idx, w, 0);
}

// The rate for a lag read: the live one while solving, else the record's.
static inline const double *linCmtBlagRate(rx_solving_options_ind *ind, rx_solving_options *op,
                                           int idx) {
  if (IND(ind, doSS) || IND(ind, solvedIdx) < idx) return getLinRate;
  if (OPT(op, linCmtOriginMask) == 0) return linCmtBRateSlot(ind, idx, OPT(op, numLin), 0);
  return linCmtBrateAfter(linCmtBindGet(ind), ind, op, idx);
}

// What the decomposition holds for this row: the rows O, the initial-amount propagator P, the
// lagged doses' Jacobian LJ, the rate in force and the seeded state.  A re-queried row reads
// the per-idx caches; the buffers back the pointers of a row the solve never advanced.
struct linCmtOriginView {
  const double *O, *P, *LJ, *rate;
  int seeded, lagMixed;  // lagMixed: the row's decision (-1 not known)
  const double *base;    // the rows after the last advance, before the doses since (NULL: none)
  linCmtVary vary;       // as of that advance
  double uO[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX];
  double uP[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX];
  double uJ[RX_LINCMT_ORIGIN_MAX*7];
};

// A re-queried row: the per-idx caches, or the record built from the last advanced one.
static inline void linCmtOriginViewCached(rx_solving_options_ind *ind, rx_solving_options *op,
                                          int idx, int m, linCmtOriginView &v) {
  v.O = linCmtOriginSlot(ind, idx, RX_LINCMT_ORIGIN_SLOTW(m), 0);
  v.seeded = (v.O == NULL) ? 0 : (int)v.O[m*RX_LINCMT_ORIGIN_MAX];
  v.P = v.O == NULL ? NULL : v.O + RX_LINCMT_ORIGIN_SLOTP(m);
  v.LJ = v.O == NULL ? NULL : v.O + RX_LINCMT_ORIGIN_SLOTJ(m);
  v.lagMixed = v.O == NULL ? -1 : (int)v.O[RX_LINCMT_ORIGIN_SLOTF(m)];
  v.base = v.O;
  if (v.seeded != 0 || m <= 0 || m > RX_LINCMT_ORIGIN_MAX) return;
  v.seeded = linCmtOriginUnsolved(ind, op, idx, m, v.uO, v.uP, v.uJ, &v.lagMixed, &v.base);
  v.O = v.uO;
  v.P = v.uP;
  v.LJ = v.uJ;
}

static inline void linCmtOriginViewFill(rx_solving_options_ind *ind, rx_solving_options *op,
                                        int idx, int ncmt, int oral0, linCmtOriginView &v) {
  const bool reQuery = (!IND(ind, doSS) && IND(ind, solvedIdx) >= idx);
  v.rate = linCmtBlagRate(ind, op, idx);
  if (reQuery) {
    const int m = ncmt + oral0;
    linCmtOriginViewCached(ind, op, idx, m, v);
    if (v.base != NULL) memcpy((void*)&v.vary, v.base + RX_LINCMT_ORIGIN_SLOTV(m), sizeof(v.vary));
    return;
  }
  v.O = IND(ind, linCmtOriginOut);
  v.seeded = IND(ind, linCmtOriginOutSeeded);
  v.P = linCmtBindGet(ind).originPOut;
  v.LJ = linCmtBindGet(ind).lagJOut;
  v.base = v.O;
  v.vary = linCmtBindGet(ind).varyOut;
  // nothing advanced yet in this solve: the kept bind's decision may be the previous solve's
  v.lagMixed = IND(ind, linCmtOriginSeeded) == 0 ? -1 : linCmtBindGet(ind).lagMixed;
}

// What the dose-time reads add to -dA/dt for the rows in `mask` after a
// parameter change: linCmtVary::e as of this record's own parameters, as the
// concentration (out < 0) or an amount.  NA for a second-order read (they
// differentiate -dA/dt itself) once one of the rows held an amount at a change.
static inline double linCmtVaryRead(stan::math::linCmtStan &lc, linCmtOriginView &v,
                                    int m, int mask, int out, int trans, bool second,
                                    double p1, double v1, double p2, double p3,
                                    double p4, double p5, double ka) {
  Eigen::Matrix<double, Eigen::Dynamic, 1> th(lc.getNpars());
  if (v.base == NULL || v.seeded != 1 || v.vary.have == 0.0 ||
      !linCmtFillTheta(th, lc.ncmt_, lc.oral0_, p1, v1, p2, p3, p4, p5, ka)) {
    return 0.0;
  }
  linCmtVaryTo(lc, v.vary, th, trans, v.base, m);
  if (((int)v.vary.rows & mask) == 0) return 0.0;
  if (second) return NA_REAL;
  double sum = 0.0;
  for (int q = 0; q < m; ++q) {
    if (mask & (1 << q)) sum += v.vary.e[q*RX_LINCMT_ORIGIN_MAX + (out < 0 ? lc.oral0_ : out)];
  }
  return out < 0 ? sum/lc.getVc(th) : sum;
}

// which1 = -9/-10 dispatch: find this row's decomposition and rate, then read
// it.  Same re-query rule as which1 = -3 -- an already-solved idx reads the
// per-idx caches, since both the live rate and the live decomposition have
// moved on by the time the output pass asks, and a re-queried row carries its
// own seeded state because the live flag is gone by then.  The cache width
// must match what linCmtOriginAdvance() wrote, so it comes from the CALL's
// shape (ncmt + oral0), not from op->numLin.
static inline double linCmtBoriginQuery(linB_t &lcb, rx_solving_options_ind *ind,
                                        rx_solving_options *op, int idx,
                                        int ncmt, int oral0, int which1, int which2,
                                        int trans,
                                        double p1, double v1, double p2, double p3,
                                        double p4, double p5, double ka) {
  linCmtOriginView v;
  linCmtOriginViewFill(ind, op, idx, ncmt, oral0, v);
  if (which1 == -11) {
    return linCmtBoriginIni(lcb.lc, ind, op, v.P, v.seeded, ncmt, oral0, which2, trans,
                            p1, v1, p2, p3, p4, p5, ka);
  }
  const double val = linCmtBorigin(lcb.lc, ind, op, v.O, v.seeded, v.rate, ncmt, oral0,
                                   which1, which2, trans, p1, v1, p2, p3, p4, p5, ka);
  if (which1 != -9 || !std::isfinite(val)) return val;
  const int out = which2 % RX_LINCMT_ORIGIN_W2;
  return val + linCmtVaryRead(lcb.lc, v, ncmt + oral0, 1 << (which2 / RX_LINCMT_ORIGIN_W2),
                              out == RX_LINCMT_ORIGIN_CONC ? -1 : out, trans, false,
                              p1, v1, p2, p3, p4, p5, ka);
}

// The lagged doses' state of a mixed regimen, lagged doses beside unlagged ones or initial
// amounts (NULL for any other: the shared-delay reads use the total amounts there).  ok stays
// false where the decomposition cannot answer.
static inline const linCmtLagView *linCmtLagViewGet(linB_t &lcb, rx_solving_options_ind *ind,
                                                    rx_solving_options *op, int idx,
                                                    int ncmt, int oral0, linCmtLagView &lv) {
  const int m = ncmt + oral0;
  linCmtOriginView v;
  linCmtOriginViewFill(ind, op, idx, ncmt, oral0, v);
  // the decision the row was solved with; undecided (a first record): this solve's
  const int lm = v.lagMixed >= 0 ? v.lagMixed : linCmtLagMixed(ind, op, m);
  if (lm != 1) return NULL;
  lv.ok = m > 0 && m <= RX_LINCMT_ORIGIN_MAX && v.seeded == 1 && v.LJ != NULL &&
    linCmtOriginFollows(ind, op, true);
  for (int i = 0; lv.ok && i < m*7; ++i) lv.ok = std::isfinite(v.LJ[i]);
  if (!lv.ok) return &lv;
  linCmtLagAmounts(v.O, OPT(op, linCmtLagMask), m, lv.a);
  linCmtLagRate(v.rate, OPT(op, linCmtLagMask), m, oral0, lv.rl);
  std::copy(v.LJ, v.LJ + m*7, lv.lj);
  return &lv;
}

// Is the theta slot of a -12 / -13 read one the kernel differentiates (effDiff())?  A
// masked slot has a zero column in the row's Jacobian, so the read would be partial: NA instead.
static inline bool linCmtBlagSlotDiffed(int nd, int ncmt, int oral0, int which1, int which2) {
  if (which1 != -12 && which1 != -13) return true;
  const int k = which1 == -13 ? (which2 >= 0 ? which2 % 7 : -1) : which2;
  if (k < 0) return true;  // out of range: linCmtBdoseTime() answers NA
  if (k < 2*ncmt) return (nd & (diffP1 << k)) != 0;
  return !(oral0 && k == 2*ncmt) || (nd & diffKa) != 0;
}

#include "linCmtDoseFwd.h"

static double linCmtBdoseSens(linB_t &lcb, linCmtBind &wsp, rx_solve *rx, rx_solving_options_ind *ind, int idx,
                              int ncmt, int oral0, int which2, int trans, double p1, double v1, double p2, double p3,
                              double p4, double p5, double ka) {
  if (!lcb.lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff))) return NA_REAL;
  Eigen::Matrix<double, Eigen::Dynamic, 1> th(lcb.lc.getNpars());
  if (!linCmtFillTheta(th, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka)) return NA_REAL;
  return linCmtFwdRead(wsp.fwd, lcb.lc, ind, RXS(rx, op), idx, th, ncmt, oral0, trans, which2);
}

// The lag reads (which1 = -3, -12, -13, -14) at record idx.
static double linCmtBlagQuery(linB_t &lcb, rx_solving_options_ind *ind, rx_solving_options *op, int idx,
                              int ncmt, int oral0, int which1, int which2, int trans, double p1, double v1,
                              double p2, double p3, double p4, double p5, double ka) {
  if (!linCmtBlagSlotDiffed(lcb.lc.effDiff(), ncmt, oral0, which1, which2)) {
    return NA_REAL;
  }
  const double *rate = linCmtBlagRate(ind, op, idx);
  linCmtLagView lagView;
  const linCmtLagView *lv = linCmtLagViewGet(lcb, ind, op, idx, ncmt, oral0, lagView);
  double out = linCmtBdoseTime(lcb.lc, lcb.fx, lcb.J, ind, op, rate, ncmt, oral0, which1, which2,
                         trans, p1, v1, p2, p3, p4, p5, ka, lv);
  if (OPT(op, linCmtOriginMask) != 0 && std::isfinite(out)) {
    linCmtOriginView v;
    linCmtOriginViewFill(ind, op, idx, ncmt, oral0, v);
    out += linCmtVaryRead(lcb.lc, v, ncmt + oral0, OPT(op, linCmtLagMask), which2, trans,
                           which1 != -3, p1, v1, p2, p3, p4, p5, ka);
  }
  return out;
}

// Sentinel reads and carry calls (which1/which2 not both -1).  These assume
// the -1,-1 solve for this row has already run.  Returns false for a
// combination no sentinel handles, in which case linCmtB() falls through
// to the ordinary solve path.
static inline bool linCmtBquery(linB_t &lcb, linCmtBind &wsp, rx_solve *rx,
                                rx_solving_options_ind *ind,
                                rx_solving_options *op, int idx, double _t,
                                int ncmt, int oral0, int which1, int which2, int trans,
                                double p1, double v1, double p2, double p3,
                                double p4, double p5, double ka, double *out) {
  if (linCmtBread(lcb, which1, which2, out)) return true;
  // A dose-time/carry sentinel may touch lc state between value calls;
  // pure reads (above) do not.  Drop the last-row value memo either way --
  // correctness over a lost short-circuit.
  wsp.memoIdx = -1;
  if (linCmtBisLagRead(which1)) {
    *out = linCmtBlagQuery(lcb, ind, op, idx, ncmt, oral0, which1, which2, trans, p1, v1, p2, p3, p4, p5, ka);
  } else if (which1 == -4) {
    *out = linCmtBtransition(lcb, rx, ind, op, idx, _t, ncmt, oral0, which2, trans,
                             p1, v1, p2, p3, p4, p5, ka);
  } else if (which1 == -9 || which1 == -10 || which1 == -11) {
    *out = linCmtBoriginQuery(lcb, ind, op, idx, ncmt, oral0, which1, which2,
                              trans, p1, v1, p2, p3, p4, p5, ka);
  } else if (which1 == -16) {
    *out = linCmtBdoseSens(lcb, wsp, rx, ind, idx, ncmt, oral0, which2, trans, p1, v1, p2, p3, p4, p5, ka);
  } else if (which1 == -7) {
    *out = linCmtBcarryAdd(ind, op, idx, ncmt, oral0, which2, p2);
  } else if (which1 == -8) {
    // Pin this subject's pass to the full -5 advance: a caller feeding -7
    // a contribution that does not telescope (an event jump) must not have
    // the constant-theta fast path skip the M products that propagate it.
    IND(ind, linCmtCarryVarying) = 2;
    *out = 0.0;
  } else if (which1 == -5 || which1 == -6) {
    *out = linCmtBcarryAdvance(lcb, rx, ind, op, idx, _t, ncmt, oral0, which1, which2,
                               trans, p1, v1, p2, p3, p4, p5, ka);
  } else {
    return false;
  }
  return true;
}

static inline void linCmtBsetupSs(stan::math::linCmtStan &lc, rx_solving_options_ind *ind) {
  if (IND(ind, linSS) == linCmtSsInf) {
    lc.setSsInf(IND(ind, linSSvar), IND(ind, linSStau));
  } else if (IND(ind, linSS) == linCmtSsBolus) {
    lc.setSsBolus(IND(ind, linSSvar), IND(ind, linSStau), IND(ind, linSSbolusCmt));
  }
}

// idx is genuinely being solved right now (not a re-query of an already
// solved index, e.g. the output pass) -- ind->InfusionRate is live, so cache
// it for linCmtBdoseTime() (which1 = -3) and the eta-space carry to read back
// on a later re-query.  The model's calc_lhs pass at a row (_rxFlag 11) runs
// after the row's event was applied, with solvedIdx still the previous row's:
// its rate is the one after an infusion's stop, not the interval's, so it
// does not overwrite the solve's.  A record at the time of the one before it
// has no interval: that pass is the only call to cache its rate.
static inline void linCmtBcacheRate(rx_solving_options_ind *ind, rx_solving_options *op,
                                    int idx, const double *r) {
  if (OPT(op, numLin) > 0 && (IND(ind, doSS) ||
                              (IND(ind, solvedIdx) < idx &&
                               (IND(ind, _rxFlag) != 11 || linCmtBindGet(ind).rateIdx != idx)))) {
    linCmtBindGet(ind).rateIdx = idx;
    double *rslot = linCmtBRateSlot(ind, idx, OPT(op, numLin), 1);
    if (rslot != NULL) std::copy(r, r + OPT(op, numLin), rslot);
  }
}

// Finite-difference family for a sensType: 1 forward (1/10/6, 6 with gill H
// estimate), 2 central (2/20), 3 three-point forward (4/40/7), 4 five-point
// endpoint (5/50); 0 for the AD methods.
static inline int linCmtBfdKind(int sensType) {
  static const int kind[51] = {
    0, 1, 2, 0, 3, 4, 1, 3, 0, 0,  // 0-9
    1, 0, 0, 0, 0, 0, 0, 0, 0, 0,  // 10-19
    2, 0, 0, 0, 0, 0, 0, 0, 0, 0,  // 20-29
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,  // 30-39
    3, 0, 0, 0, 0, 0, 0, 0, 0, 0,  // 40-49
    4                              // 50
  };
  return (sensType >= 0 && sensType <= 50) ? kind[sensType] : 0;
}

static inline void linCmtBfdJac(linB_t &lcb, int kind, double *linH,
                                Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta,
                                Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &thetaSens) {
  lcb.lc.linAcalcAlast(lcb.yp, lcb.g, theta);
  lcb.lc.calcFx(thetaSens);
  if (kind == 1) {
    lcb.lc.fForwardJac(thetaSens, linH, lcb.fx, lcb.Js);
  } else if (kind == 2) {
    lcb.lc.fCentralJac(thetaSens, linH, lcb.fx, lcb.Js);
  } else if (kind == 3) {
    lcb.lc.fF3Jac(thetaSens, linH, lcb.fx, lcb.Js);
  } else {
    lcb.lc.fEndpoint5Jac(thetaSens, linH, lcb.fx, lcb.Js);
  }
}

// The row's Jacobian by rx->sensType: a finite-difference family, reverse-
// mode AD (31), or forward-mode AD (3/30 and anything unspecified).
static inline void linCmtBjac(linB_t &lcb, linCmtBind &wsp, rx_solve *rx,
                              rx_solving_options_ind *ind,
                              int sensType, int id, int idx,
                              Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta,
                              Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &thetaSens,
                              bool hessDone) {
  if (sensType >= 0 && sensType < RX_LINCMTB_SENS_SEEN) {
#pragma omp atomic write
    linCmtBSensSeen[sensType] = 1;
  }
  int kind = linCmtBfdKind(sensType);
  if (kind != 0) {
    linCmtBfdJac(lcb, kind, IND(ind, linH), theta, thetaSens);
  } else if (sensType == 31) {
    linCmtRevTapeInit();
    stan::math::jacobian(lcb.lc, thetaSens, lcb.fx, lcb.Js);
  } else if (hessDone) {
    // the second-order pass has just taken this step: its value and first derivatives are
    // the dual pass's, in lcb.fx / lcb.J already
    lcBump(linCmtSeqDualN);
    lcb.lc.saveJac(lcb.J);
    lcb.lc.saveAmounts(lcb.fx);
    return;
  } else {
    // every other AD row: the one kernel, all directions in one pass
    lcBump(linCmtSeqDualN);
    lcb.lc.linCmtDualJac(thetaSens, lcb.fx, lcb.Js);
  }
  lcb.lc.updateJfromJs(lcb.J, lcb.Js);
  lcb.lc.saveJac(lcb.J);
}

// ---- Second-order linCmtB() (rxode2lincmt#17) ----------------------------
//
// When the model reads a Hessian (the parser sets diffHess in ndiff), every
// row linCmtB() solves also takes one nested forward-mode step
// (linCmtStan::linCmtFwdHess) from the same kernel state its Jacobian uses --
// the previous record's amounts, Jacobian and Hessians, dt, rate and
// steady-state setup -- and every row it restores serves the kept history.
// The Hessian follows the first-order carry by living in the same code path;
// a carry path it does not mirror makes the reads NA, never stale.
//
//   which1 = -20, which2 = row*49 + k*7 + l   d2(amount row)/dk dl
//   which1 = -21, which2 = k*7 + l            d2(central conc)/dk dl
//
// over the full parameter order (p1, v1, p2, p3, p4, p5, ka; ka at 2*ncmt).
// NA: finite-difference sensType, H-perturbed probe rows, and subjects whose
// linCmt() doses use origin redistribution (modeled F/lag/rate/dur), add a
// steady state (ss = 2), or multiply a compartment with a modeled input.

// Doses whose input the second-order carries do not follow: an added steady
// state (ss = 2) and (ssCounts) a steady-state infusion.  A modeled lag, rate or
// duration is not among them: the carries differentiate over the linCmt()
// parameters (p1 .. ka), the dose's own time, rate and duration are the
// values rxode2 solved with (the shifted dose time, the infusion's rate and
// stop), so the carry follows exactly those doses.  The derivative with
// respect to the lag, rate or duration itself is not a carried column (the
// dose-time reads -3/-9 give the first order).  A modeled bioavailability is
// not among them either: it scales a dose amount, which carries no dependence
// on the PK parameters (the eta-space carry adds its own eta dependence as a
// jump).
static inline int linCmtSecondOrderUnsupported(rx_solving_options_ind *ind,
                                               rx_solving_options *op,
                                               int ssCounts) {
  int dosed = 0, ssInf = 0, rm = 0;
  linCmtDoseScan(ind, op, &dosed, &ssInf, &rm);
  // Both carries apply replace and multiply records themselves
  // (linCmtBhessEvents(), linCmtBetaSentinel()); an added steady state
  // (ss = 2) neither does.
  if ((rm & 2) && !ssCounts) return 1;
  if (ssCounts && ssInf) return 1;
  if (!ssCounts) return 0;
  // The eta-space carry moves the dose with the eta (its lag and rate jump
  // channels are the estimator's), so it still refuses a modeled input timing.
  if (OPT(op, linCmtLagMask) != 0) return 1;
  for (int i = 0; i < IND(ind, ndoses); ++i) {
    int wh, cmt, wh100, whI, wh0;
    getWh(getEvid(ind, IND(ind, idose)[i]), &wh, &cmt, &wh100, &whI, &wh0);
    if (wh0 == EVID0_SS2 || wh0 == EVID0_SS20) return 1;
    if (whI == EVIDF_MODEL_DUR_ON || whI == EVIDF_MODEL_DUR_OFF ||
        whI == EVIDF_MODEL_RATE_ON || whI == EVIDF_MODEL_RATE_OFF) {
      return 1;
    }
  }
  return 0;
}

// Whether this thread's solve wants the second-order steps.  The model's
// parse opts in (ndiff bit diffHess), but rx->ndiff is one field shared by
// every model an estimator solves on the same rx_solve: a caller that solves
// several models concurrently (nlmixr2est's inner and second-order models,
// for different subjects on different threads) keeps the bit on for all of
// them and says per solve, on the solving thread, whether this one reads the
// Hessians: 1 yes, 0 no.  -1 (never set) follows ndiff alone.
//
// The flag lives in the per-thread slot (linB_t), the one the solving thread
// reads with its own subject's slot number, so a call reads no thread-local
// storage.  The setter finds the slot as the pools do (rx_get_thread()); a
// slot not allocated yet keeps -1, which only costs steps nobody reads.
extern "C" void linCmtSetHessThread(int on) {
  const int mx = (int)__linCmtB.size();
  if (mx > 0) __linCmtB[rx_get_thread(mx)].hessThread = on;
}
static inline bool linCmtHessOn(const linB_t &lcb, rx_solve *rx) {
  return (RXS(rx, ndiff) & diffHess) != 0 && lcb.hessThread != 0;
}

// The history slot of record idx (grown on demand).
static inline double *linCmtBhessSlot(linCmtBind &wsp, int idx, int ncmt, int oral0) {
  int m = ncmt + oral0, n = 2*ncmt + oral0;
  int stride = m*n*n + n*n;
  if (wsp.hessStride != stride) {
    wsp.hessHist.clear();
    wsp.hessHave.clear();
    wsp.hessCen.clear();
    wsp.hessTh.clear();
    wsp.hessStride = stride;
  }
  if ((int)wsp.hessHave.size() <= idx) {
    wsp.hessHist.resize((size_t)(idx + 1)*stride, 0.0);
    wsp.hessHave.resize(idx + 1, 0);
    wsp.hessCen.resize(idx + 1, 0.0);
    wsp.hessTh.resize((size_t)(idx + 1)*7, 0.0);
  }
  return &wsp.hessHist[(size_t)idx*stride];
}

// The record whose Hessians hold at record idx: idx itself once solved,
// otherwise the latest earlier solved record -- a record rxode2 does not
// solve (one at the same time as the previous) carries that record's state
// forward unchanged, Jacobian included, and doses add parameter-free amounts.
// -1: nothing solved yet, or not since a reset: the parameter-free initial conditions.
static inline int linCmtBhessFrom(linCmtBind &wsp, rx_solving_options_ind *ind, int idx) {
  for (int i = idx; i >= 0; --i) {
    if (i < (int)wsp.hessHave.size() && wsp.hessHave[i]) return i;
    if (linCmtResetAt(ind, i)) return -1;
  }
  return -1;
}

// linCmtWalkEvents() on the carried Hessians: they change as the amounts do.
// H (`from`'s, or zeros) is copied to `copy` before its first change.
static inline bool linCmtBhessEvents(rx_solving_options_ind *ind, rx_solving_options *op,
                                     int from, int last, int idx, int m, int n,
                                     const double *&H, std::vector<double> &copy,
                                     int stride) {
  return linCmtWalkEvents(ind, op, from, last, idx, m, [&](int c, double keep) {
    if (H != copy.data()) {
      copy.assign(H, H + stride);
      H = copy.data();
    }
    if (c < 0) {
      std::fill(copy.begin(), copy.end(), 0.0);
      return;
    }
    for (int i = c*n*n; i < (c + 1)*n*n; ++i) copy[i] *= keep;
  });
}

// Are the central amount and the parameters those the step of record from (-1: none) ended with?
static inline bool linCmtBhessSameStep(const linCmtBind &wsp, int from, double central,
                                       const Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta) {
  if (from < 0) return central == 0.0;
  bool same = central == wsp.hessCen[from];
  for (int i = 0; same && i < (int)theta.size(); ++i) {
    same = linCmtSameBits(theta(i), wsp.hessTh[(size_t)from*7 + i]);
  }
  return same;
}

// A row linCmtB() restores: serve the record's Hessians.  hessHave is 1 for
// a solved record, 2 for one marked NA; a record that inherits from an NA
// one is NA too.  With nothing solved yet the record is still at the
// parameter-free initial conditions -- the first record, or records at the
// same time as it (an observation at the dose time): every step that
// advances the amounts goes through linCmtBhessStep, which marks it -- so its
// amount Hessians are zero.
static inline void linCmtBhessRestore(linB_t &lcb, rx_solve *rx,
                                      rx_solving_options_ind *ind,
                                      rx_solving_options *op, linCmtBind &wsp, int idx,
                                      int ncmt, int oral0,
                                      Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta) {
  if (!linCmtHessOn(lcb, rx)) return;
  double *slot = linCmtBhessSlot(wsp, idx, ncmt, oral0);
  int from = linCmtBhessFrom(wsp, ind, idx);
  if (from >= 0 && wsp.hessHave[from] == 2) {
    wsp.hessCur = -1;
    return;
  }
  // Has a replace, multiply or reset record, or a dose at the same time,
  // changed the amounts since the step, or does this record have another
  // volume?  The concentration's Hessian reads both, so a step of length 0 then
  // gives the Hessians as they are now.
  int m = ncmt + oral0, n = 2*ncmt + oral0;
  std::vector<double> copy;
  const double *H = NULL;
  if (from >= 0) {
    H = &wsp.hessHist[(size_t)from*wsp.hessStride];
  } else {
    std::fill(slot, slot + wsp.hessStride, 0.0); // zeros, not marked solved
    H = slot;
  }
  if (!linCmtBhessEvents(ind, op, from < 0 ? 0 : from, idx, idx, m, n, H, copy,
                         wsp.hessStride)) {
    wsp.hessCur = -1;
    return;
  }
  // rxode2 adds a dose to the row of the record it stepped to, so the amount the
  // step ended with is the kept one, not getAdvan(from)
  const bool same = copy.empty() && linCmtBhessSameStep(wsp, from, (getAdvan(idx))[oral0], theta);
  if (same || !linCmtSensIsAD(RXS(rx, sensType))) {
    wsp.hessCur = from < 0 ? idx : from;
    return;
  }
  wsp.hessEv.resize(wsp.hessStride);
  Eigen::Matrix<double, Eigen::Dynamic, 1> th0 = theta;
  Eigen::Matrix<double, Eigen::Dynamic, 1> fx;
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> J;
  lcb.lc.setDt(0.0);
  lcb.lc.setPtr(getAdvan(idx), getLinRate, IND(ind, linCmtSave));
  lcb.lc.linCmtFwdHess(th0, H, true, fx, J, wsp.hessEv.data(),
                       wsp.hessEv.data() + (size_t)m*n*n);
  wsp.hessCur = -2;
}

// Is record idx one of rxode2's steady-state dosing records?  Only an encoded
// dose (evid >= 100) has a wh0: the start record rxode2 adds when a subject's
// data begin after time 0 (evid 9) would read as EVID0_SS0.
static inline bool linCmtSsAt(rx_solving_options_ind *ind, int idx) {
  int wh, cmt, wh100, whI, wh0;
  const int evid = getEvid(ind, IND(ind, ix)[idx]);
  if (evid < 100) return false;
  getWh(evid, &wh, &cmt, &wh100, &whI, &wh0);
  return wh0 == EVID0_SS || wh0 == EVID0_SS0 || wh0 == EVID0_SS2 || wh0 == EVID0_SS20 ||
    wh0 == EVID0_SSINF;
}

// The record being solved.  A steady-state pass runs with ind->idx at the
// infusion's start or stop record; its result belongs to the dosing record,
// the one after ind->solvedIdx.  That is 0 for the first two records (and -1
// when an mtime() makes rxode2 run the first one again).
static inline int linCmtBrecord(const linCmtBind &wsp, rx_solving_options_ind *ind, int idx) {
  if (!IND(ind, doSS)) return idx;
  const int solved = IND(ind, solvedIdx);
  if (solved != 0) return solved + 1;
  return linCmtSsAt(ind, 0) && !wsp.seqFirstDone ? 0 : 1;
}

// The history of the solve before belongs to its parameters: start over.
static inline void linCmtBseqClear(linCmtBind &wsp, rx_solving_options_ind *ind) {
  std::fill(wsp.hessHave.begin(), wsp.hessHave.end(), (unsigned char)0);
  std::fill(wsp.rateAfterHave.begin(), wsp.rateAfterHave.end(), (unsigned char)0);
  wsp.hessCur = -1;
  wsp.hessLast = -1;
  wsp.hessUnsupported = -1;
  wsp.seqRec = -1;
  wsp.seqFirstDone = false;
  const int w = IND(ind, linCmtOriginHistW);
  if (w <= 0) return;
  const int m = (w - 2 - RX_LINCMT_VARY_N)/(2*RX_LINCMT_ORIGIN_MAX + 7);
  for (int i = 0; i < IND(ind, linCmtOriginHistCap); ++i) {
    IND(ind, linCmtOriginHist)[(size_t)i*w + m*RX_LINCMT_ORIGIN_MAX] = 0.0;
  }
}

// Has rxode2 started a new solve of the subject since the last call?  It marks
// the start of one, and an EVID 3 reset, with ind->linCmtOriginIdx = -1
// (`start`).  ind->solvedIdx never decreases within a solve, and a reset
// always comes with a later one.
static inline bool linCmtBnewSolve(const linCmtBind &wsp, rx_solving_options_ind *ind,
                                   int idx, bool start) {
  const int solved = max2(IND(ind, solvedIdx), 0);
  if (wsp.seqSolved < 0 || solved < wsp.seqSolved) return true;
  if (!start) return false;
  // a new solve starts at record 0; the same record later on: a reset, whose initial amounts rxode2 has
  // evaluated in between (cmt(0) in the model)
  if (solved == 0 && wsp.seqSolved == 0) return true;
  for (int i = wsp.seqSolved + 1; i <= idx; ++i) {
    if (linCmtResetAt(ind, i)) return false;
  }
  return true;
}

// Does this call start a new advance?  One is known by its record, its
// steady-state stage and its start time; steady-state passes all start on the
// 0..ii clock, so there by the amounts it starts from too.
static inline bool linCmtBseqStep(linCmtBind &wsp, rx_solving_options_ind *ind, int rec,
                                  const double *a, int m) {
  bool same = rec == wsp.seqRec && IND(ind, linSS) == wsp.seqSs &&
    linCmtSameBits(IND(ind, tprior), wsp.seqPrior);
  for (int j = 0; same && IND(ind, doSS) && j < m; ++j) same = linCmtSameBits(a[j], wsp.seqA[j]);
  wsp.seqRec = rec;
  wsp.seqSs = IND(ind, linSS);
  wsp.seqPrior = IND(ind, tprior);
  std::copy(a, a + m, wsp.seqA);
  return !same;
}

static inline void linCmtBrateAfterSet(linCmtBind &wsp, rx_solving_options_ind *ind,
                                       rx_solving_options *op, int idx) {
  const int w = OPT(op, numLin);
  if (w <= 0 || OPT(op, linCmtOriginMask) == 0) return;
  if ((int)wsp.rateAfterHave.size() <= idx) {
    const int n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : 0;
    wsp.rateAfterHave.resize(max2(n, idx + 1), 0);
  }
  if (wsp.rateAfter.size() < wsp.rateAfterHave.size()*w) {
    wsp.rateAfter.resize(wsp.rateAfterHave.size()*w, 0.0);
  }
  const double *r = getLinRate;
  std::copy(r, r + w, &wsp.rateAfter[(size_t)idx*w]);
  wsp.rateAfterHave[idx] = 1;
}

// The calc_lhs pass of a first record that was advanced (a steady state); in
// the output pass, which looks the same, ind->linCmtAlast is NULL
static inline bool linCmtBseqFirst(const linCmtBind &wsp, rx_solving_options_ind *ind,
                                   int idx, int solved, bool lhs) {
  return lhs && idx == 0 && solved == 0 && wsp.seqRec == 0 &&
    IND(ind, linCmtAlast) != NULL;
}

// Follow rxode2 through the subject's solve, at every value call of a record
// it has not finished: an advance, or the calc_lhs pass after the record's own
// events (_rxFlag 11), whose rates the lag reads need later.  A record without
// that pass has the rates the next one's first advance sees.  Only for a model
// that reads one of these: it moves or scales a linCmt() dose, or has a Hessian.
static inline void linCmtBseqNote(linCmtBind &wsp, rx_solving_options_ind *ind,
                                  rx_solving_options *op, int idx, int m) {
  const int solved = max2(IND(ind, solvedIdx), 0);
  const bool lhs = IND(ind, _rxFlag) == 11;
  const bool first = linCmtBseqFirst(wsp, ind, idx, solved, lhs);
  if (first) wsp.seqFirstDone = true;
  if (!first && !IND(ind, doSS) && IND(ind, solvedIdx) >= idx) return;
  const bool start = IND(ind, linCmtOriginIdx) == -1;
  if (linCmtBnewSolve(wsp, ind, idx, start)) linCmtBseqClear(wsp, ind);
  if (start) {
    IND(ind, linCmtOriginIdx) = -2;
    wsp.seqRec = -1;
    wsp.hessLast = -1;
  }
  wsp.seqSolved = solved;
  if (lhs) {
    linCmtBrateAfterSet(wsp, ind, op, idx);
    return;
  }
  const double *a = IND(ind, linCmtAlast) == NULL ? getAdvan(solved) : IND(ind, linCmtAlast);
  wsp.seqFresh = linCmtBseqStep(wsp, ind, linCmtBrecord(wsp, ind, idx), a, m);
  if (wsp.seqFresh && !IND(ind, doSS) &&
      !(solved < (int)wsp.rateAfterHave.size() && wsp.rateAfterHave[solved])) {
    linCmtBrateAfterSet(wsp, ind, op, solved);
  }
}

// Parameters that change between steps (time-varying covariates): the
// quadratic carry is an expansion around one parameter vector, so the
// subject's Hessians are NA from the change on.  Then records this step's.
static inline void linCmtBhessTheta(linCmtBind &wsp,
                                    Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta) {
  int n = theta.size() < 7 ? (int)theta.size() : 7;
  if (wsp.hessLast >= 0 && wsp.hessUnsupported == 0) {
    for (int i = 0; i < n; i++) {
      if (!linCmtSameBits(theta(i), wsp.hessTheta[i])) {
        wsp.hessUnsupported = 1;
        break;
      }
    }
  }
  for (int i = 0; i < n; i++) wsp.hessTheta[i] = theta(i);
}

// The Hessians the running advance starts from, NULL: zeros.
static inline const double *linCmtBhessPrev(const linCmtBind &wsp) {
  if (wsp.hessFrom == -2) return wsp.hessEntry.data();
  return wsp.hessFrom >= 0 ? &wsp.hessHist[(size_t)wsp.hessFrom*wsp.hessStride] : NULL;
}

// A row linCmtB() solves, called with the kernel state set for the row and
// before the Jacobian (a steady-state re-solve may overwrite the prior
// amounts).  ad: the row takes the AD Jacobian path.
static inline bool linCmtBhessStep(linB_t &lcb, linCmtBind &wsp, rx_solve *rx,
                                   rx_solving_options_ind *ind,
                                   rx_solving_options *op, int idx,
                                   int ncmt, int oral0, bool ad,
                                   Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta) {
  if (!linCmtHessOn(lcb, rx)) return false;
  idx = wsp.seqRec;  // the record, which a steady-state pass's ind->idx need not be
  if (wsp.hessUnsupported < 0) {
    wsp.hessUnsupported = linCmtSecondOrderUnsupported(ind, op, 0);
  }
  double *slot = linCmtBhessSlot(wsp, idx, ncmt, oral0);
  linCmtBhessTheta(wsp, theta);
  if (!ad || !linCmtSensIsAD(RXS(rx, sensType)) || wsp.hessUnsupported) {
    wsp.hessHave[idx] = 2; // NA, and so is anything inheriting from it
    wsp.hessCur = -1;
    return false;
  }
  int m = ncmt + oral0, n = 2*ncmt + oral0;
  // The prior Hessians are those of the last step taken.  The solver always
  // advances from the most recent state -- record by record (in place, so
  // the buffer pointer does not say which step wrote it), through same-time
  // records it copies forward, through steady-state iterations on one
  // record, and from a steady-state bolus's closed-form pass into its
  // advance -- exactly as the Jacobian it carries.  None yet in this solve or
  // since a reset: the parameter-free initial conditions.  It can be this
  // record's own slot, which the step overwrites, so that is copied first; a
  // repeated call of one advance starts from the same Hessians.
  if (wsp.seqFresh) {
    wsp.hessFrom = (wsp.hessLast >= 0 && wsp.hessLast < (int)wsp.hessHave.size() &&
                    wsp.hessHave[wsp.hessLast] == 1) ? wsp.hessLast : -1;
    if (wsp.hessFrom == idx) {
      wsp.hessEntry.assign(slot, slot + wsp.hessStride);
      wsp.hessFrom = -2;
    }
  }
  const double *Hprev = linCmtBhessPrev(wsp);
  std::vector<double> HprevCopy;
  if (wsp.hessFrom >= 0 &&
      !linCmtBhessEvents(ind, op, wsp.hessFrom, idx - 1, idx, m, n, Hprev, HprevCopy,
                         wsp.hessStride)) {
    wsp.hessUnsupported = 1;
    wsp.hessHave[idx] = 2;
    wsp.hessCur = -1;
    return false;
  }
  Eigen::Matrix<double, Eigen::Dynamic, 1> th0 = theta;
  // the pass's value and Jacobian land in the row's fx / J: the first-order pass reads them
  lcb.lc.linCmtFwdHess(th0, Hprev, true, lcb.fx, lcb.J, slot, slot + (size_t)m*n*n);
  wsp.hessHave[idx] = 1;
  wsp.hessCen[idx] = lcb.fx(oral0);
  memcpy(&wsp.hessTh[(size_t)idx*7], wsp.hessTheta, sizeof(wsp.hessTheta));
  wsp.hessCur = idx;
  wsp.hessLast = idx;
  return true;
}

// The steady-state kind of the solve in progress (0 when it iterates doses): the closed-form kinds of linCmtB.
static inline lck::Rec linCmtTapeSsKind(rx_solving_options_ind *ind, int idx, bool *lagged = NULL) {
  lck::Rec k;
  k.dt = k.rd = k.rc = k.tau = k.tinf = k.amt = 0.0;
  k.ss = k.cmt = k.carry = 0;
  if (IND(ind, linSS) == linCmtSsInf8) {
    k.ss = 3;
  } else if (IND(ind, linSS) == linCmtSsInf) {
    k.ss = 2; k.tau = IND(ind, linSStau); k.tinf = IND(ind, linSSvar);
  } else if (IND(ind, linSS) == linCmtSsBolus) {
    k.ss = 1; k.tau = IND(ind, linSStau); k.amt = IND(ind, linSSvar); k.cmt = IND(ind, linSSbolusCmt);
  }
  // ss = 2 (superposition): the steady state is added to the amounts the record found
  if (k.ss != 0) {
    int wh, cmt, wh100, whI, wh0;
    getWh(getEvid(ind, IND(ind, ix)[idx]), &wh, &cmt, &wh100, &whI, &wh0);
    k.carry = wh0 == EVID0_SS2 || wh0 == EVID0_SS20;
    if (lagged != NULL) *lagged = wh0 == EVID0_SS0 || wh0 == EVID0_SS20;  // the dose follows the record after a lag
  }
  return k;
}

// The model of the solve a tape row is made of: its parameters (theta layout) and the amounts it starts from
struct LinCmtTapeModel { int ncmt, oral0, trans; const double *th, *a; };

// The record of a solve inside a steady-state dose: an infusion's passes run with ind->idx at its stop record
static inline int linCmtTapeRecord(linCmtBind &wsp, rx_solving_options_ind *ind, int idx) {
  if (!IND(ind, doSS) || linCmtSsAt(ind, idx)) return idx;
  const int solved = IND(ind, solvedIdx);
  if (solved > 0) return solved + 1;
  // ind->solvedIdx is 0 for the first two records.  With a steady state at both, a closed form starts the second one,
  // and any other solve at a record that is no steady-state dose may be of either (refused)
  const lck::TapeSs &p = wsp.tapeSs;
  // Nor is it known whose a closed form is once the first one was iterated (refused)
  if (!p.on && IND(ind, linSS) != 0 && wsp.tapeIter == 1 && linCmtSsAt(ind, 1)) wsp.tapeBad = 1;
  if (!p.on || p.idx > 1) return linCmtSsAt(ind, 0) ? 0 : 1;
  const bool second = p.idx == 0 && linCmtSsAt(ind, 1);
  if (second && IND(ind, linSS) != 0) return 1;
  if (second) wsp.tapeBad = 1;
  return p.idx;
}

// The closed-form solve of a steady-state dose (k): the pending steady state, kept until its row is written.
static inline void linCmtTapeSsStart(linCmtBind &wsp, rx_solving_options_ind *ind, int idx, const double *r,
                                     const LinCmtTapeModel &m, const lck::Rec &k, bool lagged) {
  // behind another record's iterated steady state, which has no row (iterations of its own may come first)
  if (wsp.tapeIter != 0 && wsp.tapeIter != idx + 1) wsp.tapeBad = 1;
  lck::TapeSs &p = wsp.tapeSs;
  p = lck::TapeSs();
  p.on = 1; p.idx = idx; p.trans = m.trans; p.rec = k;
  std::copy(m.th, m.th + 2*m.ncmt + m.oral0, p.th);
  std::copy(m.a, m.a + m.ncmt + m.oral0, p.from);
  // the rates the closed form used (rxode2 may switch an infinite infusion off after it): one into the depot wins
  // over one into central (linCmtSteadyInf())
  p.rec.rd = m.oral0 && r[0] > 0.0 ? r[0] : 0.0;
  p.rec.rc = !m.oral0 ? r[0] : (p.rec.rd > 0.0 ? 0.0 : r[1]);
  p.none = k.ss == 1 ? k.amt <= 0.0 : !(p.rec.rd > 0.0 || p.rec.rc > 0.0);
  p.lagged = lagged;
  p.start = IND(ind, tprior); p.end = IND(ind, tout);
  wsp.tapeIter = 0;
}

// A solve inside a steady-state dose (doSS) has no row of its own.  The closed-form solve (the kind) is kept for the
// record's zero-length row, written when the next solve starts from the dose's amounts (linCmtTapeSsRow).  rxode2
// makes up to three more advances after it (the trough, and the way to the record when the dose follows it after a
// lag, lck::TapeSs::tail()), and iterates to the same steady state when the closed form gives no positive amount (a
// dose or rate of zero or less).  Any other iterated solve means that rxode2 did not take a closed form, which the tape
// does not follow (refused).
static inline void linCmtTapeSsSolve(linCmtBind &wsp, rx_solving_options_ind *ind, int idx, double t,
                                     const double *r, const LinCmtTapeModel &m) {
  bool lagged = false;
  const lck::Rec k = linCmtTapeSsKind(ind, idx, &lagged);
  lck::TapeSs &p = wsp.tapeSs;
  if (k.ss != 0) {
    linCmtTapeSsStart(wsp, ind, idx, r, m, k, lagged);
  } else if (p.on && p.idx == idx && p.evaluated(t, IND(ind, tprior), IND(ind, tout))) {
    return;
  } else if (p.on && p.idx == idx && (p.none || p.trough < 3)) {
    p.trough++;
    p.start = IND(ind, tprior); p.end = IND(ind, tout);
    p.sum += p.end - p.start;
  } else {
    if (p.on) wsp.tapeBad = 1;  // more advances than follow a closed form: its row is lost
    p.on = 0;
    if (wsp.tapeIter == 0) wsp.tapeIter = idx + 1;
  }
}

// the solves of a steady-state dose (iterations, the closed form, the advances after it) have no row of their own.
// Nor has a reset record: nothing of the interval up to it is left, and with cmt(0) rxode2 calls again there for the
// initial amounts; the next row drops what was there
static inline bool linCmtTapeSkip(linCmtBind &wsp, rx_solving_options_ind *ind, int idx, double t, const double *r,
                                  const LinCmtTapeModel &m) {
  const bool ss = IND(ind, doSS) != 0;
  const bool reset = idx >= 0 && getEvid(ind, IND(ind, ix)[idx]) == 3;
  wsp.tapeSkip = reset || ss || (wsp.tapeSs.on && wsp.tapeSs.idx == idx);
  if (ss) linCmtTapeSsSolve(wsp, ind, idx, t, r, m);
  return wsp.tapeSkip != 0;
}

// What the records between the previous tape row (record from) and this one (to) leave of each amount, as
// lck::Rec::drop (the share removed): a reset (EVID 3) of (from, to], a replace, multiply or compartment off of
// [from, to), since a record's own replace or multiply applies after its row and a reset before it.  Everything
// added (doses, replaced values) is the row's dose: before - (1 - drop) after.  false: a record of which
// linCmtTapeApplied() does not know.
static inline bool linCmtTapeDrop(rx_solving_options_ind *ind, int from, int to, int n, int off, lck::Rec &rec) {
  double keep[lck::TAPE_N] = {1.0, 1.0, 1.0, 1.0};
  for (int j = from; j <= to; ++j) {
    const int raw = IND(ind, ix)[j], ev = getEvid(ind, raw);
    if (ev == 3 && j > from) std::fill(keep, keep + lck::TAPE_N, 0.0);
    if (ev < 100 || j == to) continue;
    int wh, cmt, wh100, whI, wh0;
    getWh(ev, &wh, &cmt, &wh100, &whI, &wh0);
    const int c = cmt - off;
    if (c < 0 || c >= n) continue;
    if (wh0 == EVID0_OFF) keep[c] = 0.0;
    if (whI != EVIDF_REPLACE && whI != EVIDF_MULT) continue;
    double f;
    const int applied = linCmtTapeApplied(ind, j, &f);
    if (applied < 0) return false;
    if (applied > 0) keep[c] *= whI == EVIDF_REPLACE ? 0.0 : f * getDose(ind, raw);
  }
  for (int c = 0; c < n; ++c) rec.drop[c] = 1.0 - keep[c];
  return true;
}

// A steady-state dose into the depot while central is off: rxode2's closed form fills the held central compartment
// as if it were on (the iterated and the ODE steady state leave it empty).  Refused until the forward solve has it
static inline bool linCmtTapeSsHeld(const lck::Rec &k, rx_solving_options_ind *ind, rx_solving_options *op,
                                    int oral0) {
  if (!oral0 || !(linCmtOffMask(ind, op, oral0) & 2)) return false;
  return k.ss == 1 ? k.cmt == 0 : k.rd != 0.0;
}

// 1 when the amounts behind the steady-state row w are those of its kind (linCmtAdjHook.cpp)
extern "C" int linCmtTapeSsOk(const lck::TapeRow *w, const lck::TapeSs *p, int ncmt, int oral);

// The row of a closed-form steady-state record, written once the next solve starts: no interval (dt = 0), its end the
// amounts the solve had right behind the record, so an observation at the dose's time reads it.  It replaces the
// record's own rows (the advances to the dose) for ss = 1 and follows them for a carried steady state.  Records at its
// time act in the order of the solve: those behind it belong to the next row; those before a carried one (without an
// own row) get a row of no length that ends with the solve's amounts before the steady state.
static inline void linCmtTapeSsRow(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int n,
                                   int oral0) {
  lck::TapeRow w = lck::TapeRow();
  w.idx = wsp.tapeSs.idx;
  wsp.tapeSs.on = 0;
  const bool own = !wsp.tape.empty() && wsp.tape.back().idx == w.idx, carry = wsp.tapeSs.rec.carry != 0;
  if (linCmtTapeSsHeld(wsp.tapeSs.rec, ind, op, oral0)) wsp.tapeBad = 1;
  if (carry && !own) {  // the amounts the record found: the previous record's, the initial ones at the first record
    const double *a = w.idx > 0 ? getAdvan(w.idx - 1) : NULL;
    for (int i = 0; i < n; ++i) w.before[i] = w.after[i] = a != NULL ? a[i] : linCmtOriginIni0(ind, op, i);
    if (!wsp.tape.empty() && !linCmtTapeDrop(ind, wsp.tape.back().idx, w.idx, n, OPT(op, linOffset), w.rec)) {
      wsp.tapeBad = 1;
    }
    wsp.tape.push_back(w);
  }
  w.rec = wsp.tapeSs.rec;  // rates: those of the closed-form solve
  w.rec.dt = 0.0;
  w.rec.tail = wsp.tapeSs.tail();
  if (!wsp.tape.empty()) std::copy(wsp.tape.back().after, wsp.tape.back().after + lck::TAPE_N, w.before);
  const double *a = getAdvan(w.idx);
  std::copy(a, a + n, w.after);
  if (!linCmtTapeSsOk(&w, &wsp.tapeSs, n - oral0, oral0)) wsp.tapeBad = 1;
  while (!carry && !wsp.tape.empty() && wsp.tape.back().idx == w.idx) wsp.tape.pop_back();
  wsp.tape.push_back(w);
}

// Is the solve of record idx that of the last row once more?  A record takes one solve for each piece between the doses
// rxode2 pushed into its interval (a steady state's, after a lag), and each has its own row and start
static inline bool linCmtTapeAgain(const linCmtBind &wsp, rx_solving_options_ind *ind, int idx) {
  if (wsp.tape.empty() || wsp.tape.back().idx != idx) return false;
  return wsp.tape.back().rec.ss != 0 || linCmtSameBits(IND(ind, tprior), wsp.tapeFrom);
}

// One tape row of the solve: the amounts on entry, the interval, the rates and the steady-state kind.
static inline void linCmtTapePush(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int idx,
                                  double _t, const double *r, const LinCmtTapeModel &m) {
  const int oral0 = m.oral0, n = m.ncmt + oral0;
  const bool oral = oral0 != 0;
  const double *a = m.a;
  idx = linCmtTapeRecord(wsp, ind, idx);
  wsp.tapeOff = OPT(op, linOffset); wsp.tapeN = n;
  if (wsp.tapeSs.on && wsp.tapeSs.idx != idx) linCmtTapeSsRow(wsp, ind, op, n, oral0);
  if (linCmtTapeSkip(wsp, ind, idx, _t, r, m)) return;
  if (wsp.tapeIter) { wsp.tapeBad = 1; wsp.tapeIter = 0; }
  lck::TapeRow w;
  w.idx = idx;
  w.rec = linCmtTapeSsKind(ind, idx);
  w.rec.dt = _t - IND(ind, tprior);
  w.rec.rd = oral ? r[0] : 0.0;
  w.rec.rc = oral ? r[1] : r[0];
  w.rec.off = linCmtOffMask(ind, op, oral0);
  for (int i = 0; i < lck::TAPE_N; ++i) w.before[i] = i < n ? a[i] : 0.0;
  for (int i = 0; i < lck::TAPE_N; ++i) w.after[i] = 0.0;
  // a row solved again keeps what it dropped the first time
  const bool again = linCmtTapeAgain(wsp, ind, idx);
  wsp.tapeFrom = IND(ind, tprior);
  if (again) std::copy(wsp.tape.back().rec.drop, wsp.tape.back().rec.drop + lck::TAPE_N, w.rec.drop);
  else if (!wsp.tape.empty() && !linCmtTapeDrop(ind, wsp.tape.back().idx, idx, n, OPT(op, linOffset), w.rec)) {
    wsp.tapeBad = 1;
  }
  if (again) wsp.tape.back() = w; else wsp.tape.push_back(w);
}

// The amounts the row's interval ended with (the kernel's output buffer), for the row just pushed.
static inline void linCmtTapeAfter(linCmtBind &wsp, rx_solving_options_ind *ind, int idx, int n) {
  if (wsp.tapeSkip || wsp.tape.empty() || wsp.tape.back().idx != idx) return;
  const double *s = IND(ind, linCmtSave);
  for (int i = 0; i < n && s != NULL; ++i) wsp.tape.back().after[i] = s[i];
}

// A solve with the tape on whose model reads no linCmt() derivative (set by the caller of the sweep around its solve,
// on the main thread): the rows are solved for their amounts only.
static std::atomic<int> linCmtTapeValue{0};  // the solving threads read it
extern "C" void linCmtAdjValueOnly(int on) {
  linCmtTapeValue = on;
}

// Keep the parameters (theta) the row idx is advanced with.
static inline void linCmtSolveThSave(linCmtBind &wsp, int idx,
                                     const Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta) {
  if ((int)wsp.solveThHave.size() <= idx) {
    wsp.solveTh.resize((size_t)(idx + 1)*7, 0.0);
    wsp.solveThHave.resize(idx + 1, 0);
  }
  double *st = &wsp.solveTh[(size_t)idx*7];
  const int nth = (int)theta.size();
  memcpy(st, theta.data(), (size_t)nth*sizeof(double));
  for (int i = nth; i < 7; i++) st[i] = 0.0;
  wsp.solveThHave[idx] = 1;
}

// Fill the row's fx/J: restore an already-solved idx (or the lhs pass),
// otherwise advance the kernel from the previous state over dt and take
// the Jacobian.  ind->tprior is the prior solved time, ind->tout the time
// solved, _t the requested time (with ODE solving not necessarily tout).
static inline void linCmtBsolveRow(linB_t &lcb, linCmtBind &wsp, rx_solve *rx,
                                   rx_solving_options_ind *ind,
                                   rx_solving_options *op, int id, int idx, double _t,
                                   double *a, const double *r, int ncmt, int oral0, int trans,
                                   Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta,
                                   Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &thetaSens) {
  if ((!IND(ind, doSS) && IND(ind, solvedIdx) >= idx) || IND(ind, _rxFlag) == 11) {
    lcBump(linCmtValRestN);
    double *acur = getAdvan(idx);
    lcb.lc.restoreJacTo(acur, lcb.J);
    lcb.lc.restoreFxTo(acur, lcb.fx);
    linCmtBhessRestore(lcb, rx, ind, op, wsp, idx, ncmt, oral0, theta);
    return;
  }
  lcBump(linCmtValCompN);
  if (wsp.tapeOn) linCmtTapePush(wsp, ind, op, idx, _t, r, LinCmtTapeModel{ncmt, oral0, trans, theta.data(), a});
  lcb.lc.setDt(IND(ind, doSS) ? (IND(ind, tout) - IND(ind, tprior)) : (_t - IND(ind, tprior)));
  if (IND(ind, linCmtHparIndex) < -1 && idx >= 0) {
    // the parameters this record is advanced with (the eta-space carry
    // matches its interval's parameters against them)
    linCmtSolveThSave(wsp, idx, theta);
  }
  bool adRow = RXS(rx, ndiff) != 0 && IND(ind, linCmtHparIndex) < -1;
  const bool hessDone = linCmtBhessStep(lcb, wsp, rx, ind, op, idx, ncmt, oral0, adRow, theta);
  if (adRow && wsp.tapeOn && linCmtTapeValue) {  // nothing reads the row's derivatives: the sweep gives them
    lcb.lc.valuePass(thetaSens, lcb.fx);
    return;
  }
  if (adRow) {
    linCmtBjac(lcb, wsp, rx, ind, RXS(rx, sensType), id, idx, theta, thetaSens, hessDone);
    return;
  }
  if (RXS(rx, ndiff) != 0 && IND(ind, linCmtHparIndex) >= 0) {
    thetaSens(IND(ind, linCmtHparIndex), 0) += IND(ind, linCmtH);
  }
  lcb.lc.linAcalcAlast(lcb.yp, lcb.g, theta);
  lcb.lc.calcFx(thetaSens);
  lcb.lc.fHCalcJac(thetaSens, IND(ind, linH), lcb.fx, lcb.Js);
}

// Store the row in the individual's value memo; this thread slot now holds
// the individual's row.
static inline void linCmtBmemoStore(linB_t &lcb, linCmtBind &wsp,
                                    rx_solving_options_ind *ind, int idx, double _t,
                                    double p1, double v1, double p2, double p3,
                                    double p4, double p5, double ka, double val) {
  wsp.memoIdx = idx; wsp.memoT = _t;
  wsp.memoFlag = IND(ind, _rxFlag); wsp.memoDoSS = (int)IND(ind, doSS);
  wsp.memoHpar = IND(ind, linCmtHparIndex);
  wsp.memoH = IND(ind, linCmtH); wsp.memoHV = IND(ind, linCmtHV);
  wsp.memoArgs[0] = p1; wsp.memoArgs[1] = v1; wsp.memoArgs[2] = p2;
  wsp.memoArgs[3] = p3; wsp.memoArgs[4] = p4; wsp.memoArgs[5] = p5;
  wsp.memoArgs[6] = ka;
  wsp.memoVal = val;
  lcb.memoOwner = &wsp;
}

// The thin value path left J/Jg stale for this row; a call-form query
// consumes them -- restore once, lazily.
static inline void linCmtBliteRestore(linB_t &lcb, linCmtBind &wsp,
                                      rx_solving_options_ind *ind,
                                      rx_solving_options *op, int idx,
                                      int ncmt, int oral0,
                                      double p1, double v1, double p2, double p3,
                                      double p4, double p5, double ka) {
  Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> >
    theta(getLinCmtDoubleAddr(lcb, linCmtBaddrTheta), lcb.lc.getNpars());
  linCmtFillTheta(theta, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);
  double *acur = getAdvan(idx);
  lcb.lc.restoreJacTo(acur, lcb.J);
  lcb.lc.restoreFxTo(acur, lcb.fx);
  lcb.lc.getJacCp(lcb.J, lcb.fx, theta, lcb.Jg);
  lcb.jgStale = false;
  wsp.liteIdx = -1;
}

// Kernel state for a row from prior amounts a: theta scaling, steady-state
// setup, the rate (cached for which1 = -3) and the pointers.  Returns the
// rate.
static inline double *linCmtBrowState(linB_t &lcb, rx_solve *rx,
                                      rx_solving_options_ind *ind,
                                      rx_solving_options *op, int id, int idx,
                                      Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta,
                                      Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &thetaSens,
                                      double *a) {
  if (id == 0 && IND(ind, linH)[0] == 0) {
    lcb.lc.resetFlags();
  }
  lcb.lc.setId(id);
  // isAD (unscaled thetaSens + passthrough trueTheta) is used by every AD
  // jacobian path: forward-mode (3/30/auto), reverse-mode (31). The finite
  // difference methods keep the scaled path.
  lcb.lc.sensTheta(theta, thetaSens, linCmtSensIsAD(RXS(rx, sensType)), RXS(rx, linCmtScale));
  linCmtBsetupSs(lcb.lc, ind);
  double *r = getLinRate;
  linCmtBcacheRate(ind, op, idx, r);
  lcb.lc.setPtr(a, r, IND(ind, linCmtSave));
  return r;
}

// Thin value path (the dydt/calc_lhs consolidation, linCmtB only): an
// already-solved row's value re-execution (the calc_lhs walk and the
// output pass) needs only fx and the concentration scaling -- skip
// sensTheta, the SS setup, the rate cache, the m x npars Jacobian
// restore and getJacCp.  J/Jg are left stale for the row and restored
// lazily if a call-form query (carry sentinel/read) follows.
// FD-perturbed evaluations keep the full path.  Inside the solve
// (linCmtAlast set: the calc_lhs pass after each interval) the row also
// leaves the kernel state the restore path would -- theta, the rate cache
// and pointers -- for any sentinel that follows; the per-origin cache
// there needs the full path.
static inline bool linCmtBliteOk(rx_solving_options_ind *ind,
                                 rx_solving_options *op, int idx) {
  return (IND(ind, linCmtAlast) == NULL || OPT(op, linCmtOriginMask) == 0) &&
    IND(ind, linCmtHparIndex) < -1 &&
    ((!IND(ind, doSS) && IND(ind, solvedIdx) >= idx) || IND(ind, _rxFlag) == 11);
}

static double linCmtBlite(linB_t &lcb, linCmtBind &wsp, rx_solve *rx,
                          rx_solving_options_ind *ind, rx_solving_options *op,
                          int id, int idx, double _t, int ncmt, int oral0,
                          double p1, double v1, double p2, double p3,
                          double p4, double p5, double ka) {
  Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> >
    thetaL(getLinCmtDoubleAddr(lcb, linCmtBaddrTheta), lcb.lc.getNpars());
  linCmtFillTheta(thetaL, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);
  if (IND(ind, linCmtAlast) != NULL) {
    Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> >
      thetaSensL(getLinCmtDoubleAddr(lcb, linCmtBaddrThetaSens), lcb.numSens);
    linCmtBrowState(lcb, rx, ind, op, id, idx, thetaL, thetaSensL,
                    IND(ind, linCmtAlast));
  }
  lcb.lc.restoreFxTo(getAdvan(idx), lcb.fx);
  linCmtBhessRestore(lcb, rx, ind, op, wsp, idx, ncmt, oral0, thetaL);
  double val = lcb.lc.adjustF(lcb.fx, thetaL, IND(ind, linCmtHV));
  lcBump(linCmtValLiteN);
  wsp.liteIdx = idx;
  linCmtBmemoStore(lcb, wsp, ind, idx, _t, p1, v1, p2, p3, p4, p5, ka, val);
  return val;
}

// Is this a call at a reset record before the reset is done?  The interval up to it leaves nothing, and
// with cmt(0) in the model rxode2 evaluates the initial amounts there.  A row kept from such a call would be
// read for the records at the reset's time.
static inline bool linCmtBeforeReset(rx_solving_options_ind *ind, int idx) {
  return idx >= 0 && getEvid(ind, IND(ind, ix)[idx]) == 3 && IND(ind, linCmtOriginIdx) >= 0;
}

// Keep the per-origin decomposition (which1 = -9/-10) in step, but only on
// a row that is GENUINELY being solved -- never on a restore/lhs re-query
// (it would advance the state twice) and never on an H-perturbed
// evaluation (its amounts belong to a perturbed parameter, not the solve).
// Opt-in: a model that moves or scales no linCmt() dose pays nothing.
static void linCmtBoriginRow(linB_t &lcb, rx_solving_options_ind *ind,
                             rx_solving_options *op, int idx, double *a, double *r,
                             Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &thetaSens,
                             int ncmt, int oral0, int trans, double dt, bool origins) {
  if (IND(ind, doSS) || IND(ind, solvedIdx) < idx) {
    if (linCmtBeforeReset(ind, idx)) return;
    // trueTheta(thetaSens) is what linCmtBsolveRow() just advanced the
    // amounts with, H perturbation and ndiff masking included, so the rows
    // stay in step with them on every pass -- an H-optimization probe solve
    // included, which is a genuine solve of its own (iniSubject() runs
    // before it) and must not be left without a decomposition.
    // trueTheta() takes a Matrix, and thetaSens is a Map over lcb's buffer.
    Eigen::Matrix<double, Eigen::Dynamic, 1> tsOrig = thetaSens;
    if ((OPT(op, linCmtOriginMask) >> 8) != 0 && _lcDoseRec != NULL && _lcIndIi != NULL) {
      const LinCmtFwdIv v{idx, IND(ind, tprior), dt, a, r, lcb.fx};
      linCmtFwdRow(linCmtBindGet(ind).fwd, lcb.lc, ind, op, v, lcb.lc.trueTheta(tsOrig), ncmt, oral0, trans);
      if (!origins) { IND(ind, linCmtOriginIdx) = idx; return; }
    }
    linCmtOriginAdvance(lcb.lc, ind, op, a, lcb.fx, r,
                        lcb.lc.trueTheta(tsOrig), ncmt, oral0, trans);
  } else {
    // A restored row advances nothing, but the FIRST record of a subject
    // only ever restores -- its amounts are still the initial conditions --
    // and the output pass has no other way to learn that its decomposition
    // is a real, empty one.  Cache it once; a later restore of an index the
    // solve has already moved past must not overwrite what it recorded.
    int mOrig = ncmt + oral0;
    double *slot = (mOrig > 0 && mOrig <= RX_LINCMT_ORIGIN_MAX) ?
      linCmtOriginSlot(ind, idx, RX_LINCMT_ORIGIN_SLOTW(mOrig), 1) : NULL;
    if (slot != NULL && slot[mOrig*RX_LINCMT_ORIGIN_MAX] == 0.0) {
      // the entry state, as the rows: the identity before any advance
      const linCmtBind &b = linCmtBindGet(ind);
      double P[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX], lj[RX_LINCMT_ORIGIN_MAX*7] = {0};
      if (IND(ind, linCmtOriginSeeded) == 0) {
        linCmtOriginPident(P);
      } else {
        memcpy(P, b.originP, sizeof(P));
        memcpy(lj, b.lagJ, sizeof(lj));
      }
      // lagMixed -1: this slot is written once and kept across solves, so the read decides
      // from the initial amounts then
      linCmtOriginCacheRow(ind, idx, mOrig, IND(ind, linCmtOrigin), P,
                           IND(ind, linCmtOriginSeeded), lj, -1, b.vary);
    }
  }
}

// The full row: kernel state, the solve (or restore) with its Jacobian, the
// per-origin decomposition and the concentration gradient.
static double linCmtBrow(linB_t &lcb, linCmtBind &wsp, rx_solve *rx,
                         rx_solving_options_ind *ind, rx_solving_options *op,
                         int id, int idx, double _t, int ncmt, int oral0, int trans,
                         double p1, double v1, double p2, double p3,
                         double p4, double p5, double ka) {
  Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> >
    theta(getLinCmtDoubleAddr(lcb, linCmtBaddrTheta), lcb.lc.getNpars());
  linCmtFillTheta(theta, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);
  Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> >
    thetaSens(getLinCmtDoubleAddr(lcb, linCmtBaddrThetaSens), lcb.numSens);
  double *a = (IND(ind, linCmtAlast) == NULL) ? getAdvan(IND(ind, solvedIdx)) : IND(ind, linCmtAlast);
  double *r = linCmtBrowState(lcb, rx, ind, op, id, idx, theta, thetaSens, a);

  linCmtBsolveRow(lcb, wsp, rx, ind, op, id, idx, _t, a, r, ncmt, oral0, trans, theta, thetaSens);
  if (wsp.tapeOn) linCmtTapeAfter(wsp, ind, idx, ncmt + oral0);
  if (OPT(op, linCmtOriginMask) != 0 && IND(ind, _rxFlag) != 11) {
    // the per-origin rows are for a model that reads them or the lag; one without any derivative flag may
    const int nd = RXS(rx, ndiff);
    linCmtBoriginRow(lcb, ind, op, idx, a, r, thetaSens, ncmt, oral0, trans, _t - IND(ind, tprior),
                     (nd & diffOrigin) != 0 || (nd & (diffHess - 1)) == 0);
  }
  lcb.jgStale = true;
  double val = lcb.lc.adjustF(lcb.fx, theta, IND(ind, linCmtHV));
  // fx/J are fresh for this row; no lazy restore may overwrite them
  wsp.liteIdx = -1;
  linCmtBmemoStore(lcb, wsp, ind, idx, _t, p1, v1, p2, p3, p4, p5, ka, val);
  return val;
}

// linCmtB() past the value memo: sentinels and reads, a reshape, the thin
// value path and the row solve.  Kept out of line so the memo hit -- most of
// the calls a fit makes -- does not pay this frame.
static LINCMT_NOINLINE double linCmtBbody(linB_t &lcb, linCmtBind &wsp, rx_solve *rx,
                                          rx_solving_options_ind *ind, int id, int idx,
                                          double _t, int ncmt, int oral0,
                                          int which1, int which2, int trans,
                                          double p1, double v1, double p2, double p3,
                                          double p4, double p5, double ka) {
  rx_solving_options *op = RXS(rx, op);
  // the subject's first record starts a solve: the last one's rates are stale
  if (idx == 0) wsp.rateIdx = -1;
  if (which1 != -1 || which2 != -1) {
    if (wsp.liteIdx == idx) {
      linCmtBliteRestore(lcb, wsp, ind, op, idx, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);
    }
    double out;
    if (linCmtBquery(lcb, wsp, rx, ind, op, idx, _t, ncmt, oral0, which1, which2, trans,
                     p1, v1, p2, p3, p4, p5, ka, &out)) {
      return out;
    }
  } else if (!lcb.lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff))) {
    linCmtBsetModel(lcb, wsp, ncmt, oral0, trans, IND(ind, linSS), rx);
  } else {
    // linCmtB() already missed the value memo
    lcb.lc.setSsType(IND(ind, linSS));
  }
  if (OPT(op, linCmtOriginMask) != 0 || linCmtHessOn(lcb, rx)) {
    linCmtBseqNote(wsp, ind, op, idx, ncmt + oral0);
  }
  if (which1 == -1 && which2 == -1 && linCmtBliteOk(ind, op, idx)) {
    return linCmtBlite(lcb, wsp, rx, ind, op, id, idx, _t, ncmt, oral0,
                       p1, v1, p2, p3, p4, p5, ka);
  }
  return linCmtBrow(lcb, wsp, rx, ind, op, id, idx, _t, ncmt, oral0, trans,
                    p1, v1, p2, p3, p4, p5, ka);
}

// Second-order reads (see linCmtBhessStep), defined at the end of this file.
static double linCmtBhessRead(linCmtBind &wsp, int ncmt, int oral0,
                              int which1, int which2);
// eta-space second-order carry sentinels (which1 = -30 .. -39)
static double linCmtBetaSentinel(rx_solve *rx, rx_solving_options_ind *ind,
                                 linCmtBind &wsp, double _t, int ncmt, int oral0,
                                 int which1, int which2, int trans,
                                 double p1, double v1, double p2, double p3,
                                 double p4, double p5, double ka);

// The last-row value memo test of linCmtB(): every input the value depends on, bitwise.
static inline bool linCmtBmemoArgs(const linCmtBind &wsp, double p1, double v1, double p2,
                                   double p3, double p4, double p5, double ka) {
  return linCmtSameBits(wsp.memoArgs[0], p1) && linCmtSameBits(wsp.memoArgs[1], v1) &&
    linCmtSameBits(wsp.memoArgs[2], p2) && linCmtSameBits(wsp.memoArgs[3], p3) &&
    linCmtSameBits(wsp.memoArgs[4], p4) && linCmtSameBits(wsp.memoArgs[5], p5) &&
    linCmtSameBits(wsp.memoArgs[6], ka);
}
static inline bool linCmtBmemoHit(const linB_t &lcb, const linCmtBind &wsp,
                                  rx_solving_options_ind *ind, int idx, double _t,
                                  double p1, double v1, double p2, double p3,
                                  double p4, double p5, double ka) {
  return lcb.memoOwner == &wsp && wsp.memoIdx == idx && linCmtSameBits(wsp.memoT, _t) &&
    (wsp.memoFlag == IND(ind, _rxFlag) || IND(ind, _rxFlag) == 11) &&
    wsp.memoDoSS == (int)IND(ind, doSS) &&
    wsp.memoHpar == IND(ind, linCmtHparIndex) &&
    linCmtSameBits(wsp.memoH, IND(ind, linCmtH)) &&
    linCmtSameBits(wsp.memoHV, IND(ind, linCmtHV)) &&
    linCmtBmemoArgs(wsp, p1, v1, p2, p3, p4, p5, ka);
}

extern "C" double linCmtB(rx_solve *rx, int id,
                          double _t, int linCmt,
                          int ncmt, int oral0,
                          int which1, int which2,
                          int trans,
                          double p1, double v1,
                          double p2, double p3,
                          double p4, double p5,
                          // Oral parameters
                          double ka) {
  (void)linCmt;
  // Per-thread linCmtB state (matching linCmtA pattern for thread safety)
  rx_solving_options_ind *ind = RX_IND(rx, id);
  // The individual's own carried state: window + value memo.  Because it
  // belongs to the individual, none of the keys below need the subject id
  // any more -- this block IS the subject.
  linCmtBind &wsp = linCmtBindGet(ind);
  // second-order reads come first: a model makes dozens per row and they need no thread slot
  if (which1 == -20 || which1 == -21) {
    return linCmtBhessRead(wsp, ncmt, oral0, which1, which2);
  }
  int _tid = lcIndThread(ind, (int)__linCmtB.size());
  linB_t &lcb = __linCmtB[_tid];
  lcb.lc.off_ = linCmtOffMask(ind, RXS(rx, op), oral0);
  // Diagnostic only (linCmtBThreads()).  The plain read in front of the
  // atomic matters: this is on the entry of a function a FOCEi fit calls
  // upwards of a million times per objective evaluation, and the only
  // transition is 0 -> 1, so a racy read costs at worst one redundant
  // store and never a wrong answer.
  if (_tid < RX_LINCMTB_THREAD_SEEN && !linCmtBThreadSeen[_tid]) {
#pragma omp atomic write
    linCmtBThreadSeen[_tid] = 1;
  }
  if (which1 <= -29 && which1 >= -39) {
    return linCmtBetaSentinel(rx, ind, wsp, _t, ncmt, oral0, which1, which2, trans,
                              p1, v1, p2, p3, p4, p5, ka);
  }
  int idx = IND(ind, idx);
  if (which1 == -1 && which2 == -1 &&
      lcb.lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff))) {
    // Last-row value memo: the generated model executes this value call
    // many times per row (compute phase and restore path alike); a repeat
    // with an identical key returns the cached result with J/Jg/fx left
    // standing for the reads.  The key covers every input the value
    // depends on; sentinels and reshapes invalidate (see linCmtBquery /
    // linCmtBsetModel).  Doubles compare bitwise: rxode2 leaves
    // ind->linCmtH NaN on AD solves, which never equals itself.  The output pass
    // (_rxFlag 11) restores the amounts the solve stored, so it hits the row
    // the solve (or its calc_lhs pass) memoised.  The row's
    // fx/J/Jg live with the thread slot, so the hit also needs this slot to
    // hold this individual's row.
    if (linCmtBmemoHit(lcb, wsp, ind, idx, _t, p1, v1, p2, p3, p4, p5, ka)) {
      lcBump(linCmtMemoHitN);
      // the calc_lhs pass of the record just advanced: its events may have changed the rates
      if (IND(ind, _rxFlag) == 11 && wsp.memoFlag != 11) {
        rx_solving_options *op = RXS(rx, op);
        if (OPT(op, linCmtOriginMask) != 0) linCmtBseqNote(wsp, ind, op, idx, ncmt + oral0);
      }
      return wsp.memoVal;
    }
  }
  const double ans = linCmtBbody(lcb, wsp, rx, ind, id, idx, _t, ncmt, oral0, which1, which2,
                                 trans, p1, v1, p2, p3, p4, p5, ka);
  linCmtBpubHessRx(rx, wsp);
  return ans;
}

// Second-order reads (see linCmtBhessStep).  Offsets of which2 = row*49 + k*7 + l (-20) and
// k*7 + l (-21) in the record's block, for the shape (ncmt, oral0).
static void linCmtBhessTables(linCmtBind &wsp, int ncmt, int oral0) {
  const int m = ncmt + oral0, n = 2*ncmt + oral0;
  wsp.hessOff.assign((size_t)m*49, -1);
  wsp.hessOffC.assign(49, -1);
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < n; ++l) {
      for (int r = 0; r < m; ++r) wsp.hessOff[(size_t)r*49 + k*7 + l] = r*n*n + k + l*n;
      wsp.hessOffC[k*7 + l] = m*n*n + k + l*n;  // concentration block
    }
  }
  wsp.hessKey = 2*ncmt + oral0;
  wsp.hessKeyStride = m*n*n + n*n;
}

static double linCmtBhessRead(linCmtBind &wsp, int ncmt, int oral0,
                              int which1, int which2) {
  if (__builtin_expect(wsp.hessKey != 2*ncmt + oral0, 0)) linCmtBhessTables(wsp, ncmt, oral0);
  if (wsp.hessCur == -1 || wsp.hessStride != wsp.hessKeyStride) return NA_REAL;
  const std::vector<int> &tab = which1 == -20 ? wsp.hessOff : wsp.hessOffC;
  if ((unsigned)which2 >= tab.size()) return NA_REAL;
  const int off = tab[which2];
  if (off < 0) return NA_REAL;
  const double *row = wsp.hessCur < 0 ? wsp.hessEv.data() :
    &wsp.hessHist[(size_t)wsp.hessCur*wsp.hessStride];
  return row[off];
}

// ---- eta-space second-order carry (time-varying parameters) ---------------
//
// The quadratic carry of linCmtBhessStep() is an expansion around one
// parameter vector, so it does not follow parameters that change between
// records.  This carry is in eta instead: each row brings its own local
// parameter model and the step is differentiated through it
// (linCmtStan::linCmtEtaStep), giving the exact d/deta and d2/deta2 of the
// amounts and the concentration, whatever the parameters do between rows.
// Driven by sentinels the generated model emits once per row, in order:
//
//   which1 = -30, which2 = k*16 + a          set dp_k/deta_a        (value: p2)
//   which1 = -31, which2 = (k*16 + a)*16 + b set d2p_k/deta_a deta_b (value: p2)
//   which1 = -32                             advance to this row (args = p)
//   which1 = -33, which2 = a                 read dC/deta_a
//   which1 = -34, which2 = a*16 + b          read d2C/deta_a deta_b
//   which1 = -35, which2 = r*16 + a          read d(amount r)/deta_a
//   which1 = -36, which2 = (r*16 + a)*16 + b read d2(amount r)/deta_a deta_b
//   which1 = -37, which2 = c*16 + a          set dF_c/deta_a        (value: p2)
//   which1 = -38, which2 = (c*16 + a)*16 + b set d2F_c/deta_a deta_b (value: p2)
//   which1 = -39, which2 = E                 use stride E in place of 16
//
// 16 is the default stride, so at most 16 directions.  A model with more
// emits -39 with its direction count E (1 .. RX_LINCMT_ETA_STRIDE_MAX) on
// every row before the row's sets, and encodes every which2 above with E for
// 16.  A change of stride drops the carry, and an invalid one reads NA;
// either reads NA for the rest of the pass, until the next pass starts over
// with a valid stride.
//
// A bolus into linear compartment c on a row enters as F_c(eta)*amt: after
// the advance to that row its eta derivatives, amt*dF_c and amt*d2F_c, are
// the jump added to the carried state (the solved amounts already hold
// the dose).  F and its derivatives are set on the row, before the
// advance; they are row-local, so the generated model sets them on every
// row.
//
// Every input is row-local: the advance clears them once used, so an entry
// a row does not set is 0, never a value left by an earlier row, pass or
// model.  The direction count is the highest one set since the pass began,
// so callers may order and number their directions differently.
//
// k is the full parameter slot (p1, v1, p2, p3, p4, p5, ka at 2*ncmt).  The
// advance takes the interval from its own previous invocation and the prior
// amounts from the record it last advanced to, as the first-order carry
// (which1 = -5) does; a record index not after the last one advanced is a
// new pass (each record advances once per pass).  Reads
// are NA for subjects whose doses take paths this does not follow (steady
// state, modeled lag/rate/duration (the origin redistribution)).

// The eta-space carry's buffers (allocated on first use).
static inline void linCmtBetaAlloc(linCmtBind &wsp) {
  const int E = wsp.etaE;
  if (!wsp.etaG.empty()) return;
  wsp.etaG.assign((size_t)7*E, 0.0);
  wsp.etaGG.assign((size_t)7*E*E, 0.0);
  wsp.etaS1.assign((size_t)4*E, 0.0);
  wsp.etaS2.assign((size_t)4*E*E, 0.0);
  wsp.etaC1.assign((size_t)E, 0.0);
  wsp.etaC2.assign((size_t)E*E, 0.0);
  wsp.etaF1.assign((size_t)4*E, 0.0);
  wsp.etaF2.assign((size_t)4*E*E, 0.0);
}

// A first-order input (which1 = -30 per slot, -37 per compartment):
// which2 = row*E + a; ignored under a refused stride (which1 = -39).
static inline void linCmtBetaSet1(linCmtBind &wsp, std::vector<double> &v, int rows,
                                  int which2, double val) {
  const int E = wsp.etaE;
  int r = which2 / E, a = which2 % E;
  if (which2 < 0 || r >= rows || wsp.etaEbad) return;
  v[r*E + a] = val;
  if (a + 1 > wsp.etaNrow) wsp.etaNrow = a + 1;
}

// A second-order input (which1 = -31 per slot, -38 per compartment),
// symmetric: which2 = (row*E + a)*E + b.
static inline void linCmtBetaSet2(linCmtBind &wsp, std::vector<double> &v, int rows,
                                  int which2, double val) {
  const int E = wsp.etaE;
  int b = which2 % E, ra = which2 / E, a = ra % E, r = ra / E;
  if (which2 < 0 || r >= rows || wsp.etaEbad) return;
  v[(r*E + a)*E + b] = val;
  v[(r*E + b)*E + a] = val;
  int mx = a > b ? a : b;
  if (mx + 1 > wsp.etaNrow) wsp.etaNrow = mx + 1;
}

// The carry's reads (which1 = -33 .. -36), NA once it is not valid.
static inline double linCmtBetaRead(const linCmtBind &wsp, int m, int which1, int which2) {
  const int E = wsp.etaE;
  if (!wsp.etaValid || which2 < 0) return NA_REAL;
  // a first-order carry never computed the second-order values
  if (wsp.etaOrder == 1 && (which1 == -34 || which1 == -36)) return NA_REAL;
  switch (which1) {
  case -33: return which2 < E ? wsp.etaC1[which2] : NA_REAL;
  case -34: return which2 < E*E ? wsp.etaC2[which2] : NA_REAL;
  case -35: return which2 / E < m ? wsp.etaS1[which2] : NA_REAL;
  default:  return which2 / (E*E) < m ? wsp.etaS2[which2] : NA_REAL;
  }
}

// Start the carry over when a new pass begins (the record not after the
// last one advanced -- each record advances once per pass, so a one-record
// subject's next solve is a new pass -- the time going back, a reset
// record); returns whether it did.
static inline bool linCmtBetaRestart(linCmtBind &wsp, rx_solving_options_ind *ind,
                                     int idx, double _t) {
  bool restart = wsp.etaPrevIdx < 0 || idx <= wsp.etaPrevIdx ||
    (!ISNAN(wsp.etaTlast) && _t < wsp.etaTlast) ||
    (idx >= 0 && getEvid(ind, IND(ind, ix)[idx]) == 3);
  if (!restart) return false;
  std::fill(wsp.etaS1.begin(), wsp.etaS1.end(), 0.0);
  std::fill(wsp.etaS2.begin(), wsp.etaS2.end(), 0.0);
  wsp.etaTlast = NAN;
  wsp.etaHavePrev = 0;
  // a new pass re-detects, in order, every record the carry cannot follow;
  // only what the subject-level scan refused stays refused
  wsp.etaValid = (wsp.etaScan || wsp.etaEbad) ? 0 : 1;
  return true;
}

// The interval's parameters and local parameter model.  The solve advanced
// the interval with this row's parameters, or under locf with the previous
// row's (solveTh records which).  th comes in as this row's and may be
// replaced; *Guse and *GGuse point at the model to use (Gcur/GGcur, this
// row's own, or the previous row's).
static inline bool linCmtSameBitsN(const double *a, const double *b, int n) {
  for (int i = 0; i < n; i++) {
    if (!linCmtSameBits(a[i], b[i])) return false;
  }
  return true;
}

// The parameters the solve advanced row idx's interval with, or NULL when
// there is no carry to attribute (none, invalid, a zero interval, unknown).
static inline const double *linCmtBetaSolveTh(linCmtBind &wsp, int idx, double dt,
                                              int nE) {
  if (nE <= 0 || !wsp.etaValid || dt == 0.0 || idx < 0 ||
      idx >= (int)wsp.solveThHave.size() || !wsp.solveThHave[idx]) {
    return NULL;
  }
  return &wsp.solveTh[(size_t)idx*7];
}

static inline void linCmtBetaInterval(linCmtBind &wsp, int idx, double dt, int nE,
                                      Eigen::Matrix<double, -1, 1> &th,
                                      const std::vector<double> &Gcur,
                                      const std::vector<double> &GGcur,
                                      const double **Guse, const double **GGuse) {
  double Pcur[7];
  for (int i = 0; i < 7; i++) Pcur[i] = i < th.size() ? th(i) : 0.0;
  *Guse = Gcur.data();
  *GGuse = GGcur.data();
  const double *sth = linCmtBetaSolveTh(wsp, idx, dt, nE);
  if (sth != NULL) {
    int n = (int)th.size();
    bool cur = linCmtSameBitsN(sth, Pcur, n);
    bool prev = wsp.etaHavePrev != 0 && linCmtSameBitsN(sth, wsp.etaPprev, n);
    if (!cur && prev) {
      // the solve advanced this interval with the previous row's parameters
      // (locf): use that row's local parameter model
      for (int i = 0; i < th.size(); i++) th(i) = wsp.etaPprev[i];
      *Guse = wsp.etaGprev.data();
      *GGuse = wsp.etaGGprev.data();
    } else if (!cur) {
      wsp.etaValid = 0; // parameters the carry cannot attribute
    }
  }
  memcpy(wsp.etaPprev, Pcur, sizeof(Pcur));
  wsp.etaHavePrev = 1;
}

// One eta derivative of a dosed compartment through its dose record: a
// bolus adds amt times F's, a replace sets it to that, a multiply scales it
// by the factor (amt).
static inline void linCmtBetaJump(double &s, double f, int whI, double amt) {
  if (whI == EVIDF_MULT) {
    s *= amt;
  } else if (whI == EVIDF_REPLACE) {
    s = amt*f;
  } else {
    s += amt*f;
  }
}

// The dose record on this row, applied after its step (amounts first, the
// depot included when oral).  A multiply with a modeled F (factor F*amt,
// whose value the carry does not have) and an infusion with a modeled F
// are refused.
// Whether a dose into compartment c changes the carry (a bolus, a replace or
// a multiply); marks the carry invalid when the dose is one it cannot follow
// (a modeled F on an infusion, a multiply of a modeled or origin amount).
static inline bool linCmtBetaEventCarries(linCmtBind &wsp, rx_solving_options *op,
                                          int c, int whI, int wh0, int nE) {
  const int E = wsp.etaE;
  bool anyF = false;
  for (int a = 0; a < nE && !anyF; a++) anyF = wsp.etaF1[c*E + a] != 0.0;
  bool bolus = whI == EVIDF_NORMAL && wh0 == EVID0_REGULAR;
  if (!bolus && whI != EVIDF_REPLACE && whI != EVIDF_MULT) {
    if (anyF) wsp.etaValid = 0; // a modeled F on an infusion
    return false;
  }
  if (whI == EVIDF_MULT && (anyF || (OPT(op, linCmtOriginMask) & (1 << c)) != 0)) {
    wsp.etaValid = 0;
    return false;
  }
  return true;
}

static inline void linCmtBetaEvent(linCmtBind &wsp, rx_solving_options_ind *ind,
                                   rx_solving_options *op, int idx, int m, int nE) {
  const int E = wsp.etaE;
  if (idx < 0) return;
  int evid = getEvid(ind, IND(ind, ix)[idx]);
  int wh, cmt, wh100, whI, wh0;
  getWh(evid, &wh, &cmt, &wh100, &whI, &wh0);
  int c = cmt - OPT(op, linOffset);
  if (evid < 100 || c < 0 || c >= m) return; // not an encoded dose record
  if (!linCmtBetaEventCarries(wsp, op, c, whI, wh0, nE)) return;
  double amt = getDose(ind, IND(ind, ix)[idx]);
  for (int a = 0; a < nE; a++) {
    linCmtBetaJump(wsp.etaS1[c*E + a], wsp.etaF1[c*E + a], whI, amt);
    for (int b = 0; b < nE; b++) {
      linCmtBetaJump(wsp.etaS2[(c*E + a)*E + b], wsp.etaF2[(c*E + a)*E + b], whI, amt);
    }
  }
}

// True when the row, time, parameters and inputs equal the last advance's.  Otherwise
// the signature is stored for the next call.
static inline bool linCmtBetaRepeats(linCmtBind &wsp, int idx, double _t, double p1, double v1,
                                     double p2, double p3, double p4, double p5, double ka) {
  std::vector<double> &sig = wsp.etaScratch;
  sig.assign({(double)idx, _t, p1, v1, p2, p3, p4, p5, ka, (double)wsp.etaOrder, (double)wsp.etaE});
  for (const std::vector<double> *v : {&wsp.etaG, &wsp.etaGG, &wsp.etaF1, &wsp.etaF2}) {
    sig.insert(sig.end(), v->begin(), v->end());
  }
  if (wsp.etaSig.size() == sig.size() && wsp.etaPrevIdx >= 0 &&
      memcmp(wsp.etaSig.data(), sig.data(), sig.size()*sizeof(double)) == 0) {
    return true;
  }
  wsp.etaSig.swap(sig);
  return false;
}

// The row's inputs are used: the next row sets its own (an input it leaves out is 0)
static inline void linCmtBetaInputsDone(linCmtBind &wsp) {
  wsp.etaNrow = 0;
  for (std::vector<double> *v : {&wsp.etaG, &wsp.etaGG, &wsp.etaF1, &wsp.etaF2}) std::fill(v->begin(), v->end(), 0.0);
}

// The subject's second-order support, scanned once per solve.
static inline void linCmtBetaScan(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op) {
  if (wsp.etaScan < 0) {
    wsp.etaScan = linCmtSecondOrderUnsupported(ind, op, 1);
    if (wsp.etaScan) wsp.etaValid = 0;
  }
}

// The -32 advance: one step of the carry from the previous record.
static inline void linCmtBetaAdvance(rx_solving_options_ind *ind, rx_solving_options *op,
                                     linCmtBind &wsp, double _t, int ncmt, int oral0,
                                     int trans, double p1, double v1, double p2, double p3,
                                     double p4, double p5, double ka) {
  const int E = wsp.etaE;
  linCmtBetaScan(wsp, ind, op);
  int idx = IND(ind, idx);
  // The solve's dydt() and the output function both run this advance for a record
  // (and so does a read-back pass of a one-record subject): with the same row, time,
  // parameters and inputs the second advance would restart the carry and lose the
  // first one's values.  It gives the same values, so it is skipped.
  if (linCmtBetaRepeats(wsp, idx, _t, p1, v1, p2, p3, p4, p5, ka)) {
    linCmtBetaInputsDone(wsp);
    return;
  }
  bool restart = linCmtBetaRestart(wsp, ind, idx, _t);
  wsp.etaN = (restart || wsp.etaNrow > wsp.etaN) ? wsp.etaNrow : wsp.etaN;
  wsp.etaNrow = 0;
  double dt = ISNAN(wsp.etaTlast) ? 0.0 : (_t - wsp.etaTlast);
  int from = (wsp.etaPrevIdx >= 0 && !restart) ? wsp.etaPrevIdx : idx;
  wsp.etaTlast = _t;
  wsp.etaPrevIdx = idx;
  int nE = wsp.etaN;
  stan::math::linCmtStan lc(ncmt, oral0, trans, true, linCmtNormal, 0);
  lc.off_ = linCmtOffMask(ind, op, oral0);
  Eigen::Matrix<double, -1, 1> th(lc.getNpars());
  linCmtFillTheta(th, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);
  // this row's local parameter model becomes the previous one for the next
  // interval
  std::vector<double> Gcur, GGcur;
  Gcur.swap(wsp.etaG);
  GGcur.swap(wsp.etaGG);
  std::fill(wsp.etaC1.begin(), wsp.etaC1.end(), 0.0);
  std::fill(wsp.etaC2.begin(), wsp.etaC2.end(), 0.0);
  const double *Guse = NULL, *GGuse = NULL;
  linCmtBetaInterval(wsp, idx, dt, nE, th, Gcur, GGcur, &Guse, &GGuse);
  if (nE > 0 && wsp.etaValid) {
    const double *A = getAdvan(from);
    const double *r = linCmtBcarryRate(ind, op, idx);
    lc.setRate(const_cast<double*>(r));
    lc.setDt(dt);
    std::vector<double> S1n((size_t)4*E, 0.0), S2n((size_t)4*E*E, 0.0);
    double val = 0.0;
    lc.linCmtEtaStep(th, A, nE, E, Guse, GGuse,
                     wsp.etaS1.data(), wsp.etaS2.data(), S1n.data(), S2n.data(),
                     wsp.etaC1.data(), wsp.etaC2.data(), &val, wsp.etaOrder);
    wsp.etaS1.swap(S1n);
    wsp.etaS2.swap(S2n);
  }
  // after the step has used the previous row's model (Guse may point at it)
  wsp.etaGprev.swap(Gcur);
  wsp.etaGGprev.swap(GGcur);
  if (nE > 0 && wsp.etaValid) linCmtBetaEvent(wsp, ind, op, idx, ncmt + oral0, nE);
  // the next row sets its own inputs (the old previous row's buffers reused)
  wsp.etaG.swap(Gcur);
  wsp.etaGG.swap(GGcur);
  wsp.etaG.assign((size_t)7*E, 0.0);
  wsp.etaGG.assign((size_t)7*E*E, 0.0);
  linCmtBetaInputsDone(wsp);
}

// which1 = -39: the direction stride.  A new stride drops the carry and its
// inputs, which are encoded with the old one; before the pass's first
// advance it is the pass's stride.
static inline double linCmtBetaStride(linCmtBind &wsp, int which2) {
  if (which2 < 1 || which2 > RX_LINCMT_ETA_STRIDE_MAX) {
    // the row's which2 are encoded with a stride this cannot decode
    wsp.etaEbad = 1;
    wsp.etaValid = 0;
    return NA_REAL;
  }
  // a pass this refused stays refused (linCmtBetaRestart() starts the next)
  wsp.etaEbad = 0;
  if (which2 == wsp.etaE) return 0.0;
  wsp.etaE = which2;
  std::vector<double> *bufs[] = {&wsp.etaG, &wsp.etaGG, &wsp.etaS1, &wsp.etaS2,
                                 &wsp.etaC1, &wsp.etaC2, &wsp.etaF1, &wsp.etaF2,
                                 &wsp.etaGprev, &wsp.etaGGprev};
  for (std::vector<double> *v : bufs) std::vector<double>().swap(*v);
  linCmtBetaAlloc(wsp);
  wsp.etaN = 0;
  wsp.etaNrow = 0;
  wsp.etaHavePrev = 0;
  // inside a pass the carried state is gone: refuse the rest of the pass
  if (wsp.etaPrevIdx >= 0) wsp.etaValid = 0;
  return 0.0;
}

static double linCmtBetaSentinel(rx_solve *rx, rx_solving_options_ind *ind,
                                 linCmtBind &wsp, double _t, int ncmt, int oral0,
                                 int which1, int which2, int trans,
                                 double p1, double v1, double p2, double p3,
                                 double p4, double p5, double ka) {
  // every model's layout starts with -39, which puts the order back to 2; -29 follows it
  if (which1 == -39) {
    wsp.etaOrder = 2;
    return linCmtBetaStride(wsp, which2);
  }
  // -29: the model's carry order (1 or 2), fixed by its layout
  if (which1 == -29) {
    wsp.etaOrder = which2 == 1 ? 1 : 2;
    return 0.0;
  }
  linCmtBetaAlloc(wsp);
  switch (which1) {
  case -30: linCmtBetaSet1(wsp, wsp.etaG, 7, which2, p2); return 0.0;
  case -31: linCmtBetaSet2(wsp, wsp.etaGG, 7, which2, p2); return 0.0;
  case -37: linCmtBetaSet1(wsp, wsp.etaF1, 4, which2, p2); return 0.0;
  case -38: linCmtBetaSet2(wsp, wsp.etaF2, 4, which2, p2); return 0.0;
  case -33: case -34: case -35: case -36:
    return linCmtBetaRead(wsp, ncmt + oral0, which1, which2);
  case -32:
    linCmtBetaAdvance(ind, RXS(rx, op), wsp, _t, ncmt, oral0, trans,
                      p1, v1, p2, p3, p4, p5, ka);
    return 0.0;
  default:
    return NA_REAL;
  }
}

// The subject's adjoint tape: on = 1 starts a fresh one, 0 frees it.  linCmtAdjTapeRows gives the rows.
extern "C" void linCmtAdjTape(rx_solving_options_ind *ind, int on) {
  linCmtBind &wsp = linCmtBindGet(ind);
  wsp.tape.clear();
  wsp.tapeBad = wsp.tapeSkip = wsp.tapeIter = 0;
  wsp.tapeSs = lck::TapeSs();
  if (!on) std::vector<lck::TapeRow>().swap(wsp.tape);
  wsp.tapeOn = on;
  wsp.memoIdx = -1;  // a memo hit would skip the row's push
}
extern "C" const void *linCmtAdjTapeRows(rx_solving_options_ind *ind, int *n) {
  linCmtBind &wsp = linCmtBindGet(ind);
  // tapeSs.on: a last steady-state dose no solve started from has no row (an observation at its time would miss it)
  *n = (wsp.tapeBad || wsp.tapeIter || wsp.tapeSs.on) ? 0 : (int)wsp.tape.size();
  return wsp.tape.data();
}

// The costate sweep of the subject's tape (linCmtAdjApi.h): 1 ok, 0 with args->why set.
// the subject's tape rows, or NULL with why set
static const void *linCmtAdjUsable(rx_solving_options_ind *ind, int *n, int *why) {
  const void *rows = linCmtAdjTapeRows(ind, n);
  if (*n > 0) return rows;
  const linCmtBind &wsp = linCmtBindGet(ind);
  *why = wsp.tapeBad || wsp.tapeIter || wsp.tapeSs.on ? 4 : 3;  // a record the tape does not follow, or no tape
  return NULL;
}
extern "C" int linCmtAdjObsDose(const void *rows, int nt, const lck::DoseRec *ev, int nEv, linCmtAdjObsArgs *a);
// linCmtAdjObs with dose parameters among the lanes: the dosing records apart, up to the last observation
static int linCmtAdjObsDoseInd(rx_solving_options_ind *ind, const void *rows, int nt, linCmtAdjObsArgs *a) {
  const linCmtBind &wsp = linCmtBindGet(ind);
  LinCmtDoseList l{ind, {}, {}, true};
  if (_lcDoseRec == NULL) { a->why = 4; return 0; }
  rx_solving_options *op = RXS(getRxSolve_(), op);
  for (int c = 0; c < wsp.tapeN; ++c) {  // the initial amounts, before the first record
    const double v = linCmtOriginIni0(ind, op, c);
    if (v != 0.0) l.ini.push_back(lck::DoseRec{-1, lck::DoseRec::ON, c, v, 0.0, -1});
  }
  l.initial(-1);
  for (int j = 0; a->nObs > 0 && j < a->obsRow[a->nObs - 1]; ++j)
    if (!l.add(j, wsp.tapeN, wsp.tapeOff)) { a->why = 4; return 0; }
  return linCmtAdjObsDose(rows, nt, l.rec.data(), (int)l.rec.size(), a);
}
extern "C" int linCmtAdjObsRows(const void *rows, int nt, const double *keep, linCmtAdjObsArgs *a);
// the observations are records of the subject, in order; checked before anything reads the records
static bool linCmtAdjObsRowsOk(rx_solving_options_ind *ind, const linCmtAdjObsArgs *a) {
  if (a->nObs <= 0 || a->obsRow == NULL) return false;
  const int n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : INT_MAX;
  for (int o = 0, last = 0; o < a->nObs; ++o) {
    if (a->obsRow[o] < last || a->obsRow[o] >= n) return false;
    last = a->obsRow[o];
  }
  return true;
}
extern "C" int linCmtAdjObs(rx_solving_options_ind *ind, linCmtAdjObsArgs *a) {
  if (!linCmtAdjObsRowsOk(ind, a)) { a->why = 1; return 0; }
  int n = 0;
  const void *rows = linCmtAdjUsable(ind, &n, &a->why);
  if (rows == NULL) return 0;
  if (a->nLane > 0 && a->lane && a->lane[a->nLane - 1] >= lck::LANE_DOSE) return linCmtAdjObsDoseInd(ind, rows, n, a);
  // A record at the time of an event is not solved (no row): it reads the last row before it, of whose central amount
  // the events between leave the share keep (1 - drop, as for a row); what they add has no derivative
  const linCmtBind &wsp = linCmtBindGet(ind);
  const lck::TapeRow *tr = (const lck::TapeRow*)rows;
  const int c = a->oral;  // the central amount
  std::vector<double> keep(a->nObs > 0 ? a->nObs : 0, 1.0);
  for (int o = 0, k = -1; o < a->nObs; ++o) {
    while (k + 1 < n && tr[k + 1].idx <= a->obsRow[o]) ++k;
    if (k < 0 || tr[k].idx >= a->obsRow[o]) continue;
    lck::Rec r;
    if (!linCmtTapeDrop(ind, tr[k].idx, a->obsRow[o], wsp.tapeN, wsp.tapeOff, r)) { a->why = 4; return 0; }
    keep[o] = 1.0 - r.drop[c];
  }
  return linCmtAdjObsRows(rows, n, keep.data(), a);
}
extern "C" int linCmtAdjObsLayout(void) { return LINCMT_ADJ_OBS_LAYOUT; }
