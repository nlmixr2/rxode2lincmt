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
#include "linCmtAdj.h"
#include "linCmtRec.h"
#include "linCmtAdjApi.h"
#include "linCmtSensType.h"
#include "linCmtExt.h"

LCK_SHARED_J72(template);
namespace lck {
  // micro constants from the theta layout, in any scalar type of the kernel
  template <class T> Micro<T> adjMicro(int ncmt, int oral, int trans, const T *th, int off = 0) {
    Eigen::Matrix<T, Eigen::Dynamic, 1> p(2 * ncmt);
    for (int i = 0; i < 2 * ncmt; ++i) p[i] = th[i];
    const Eigen::Matrix<T, Eigen::Dynamic, 2> g = stan::math::macros2micros(p, ncmt, trans);
    return microOf<T>(ncmt, oral, g, oral ? th[2 * ncmt] : T(0.0), off);
  }

  Micro<double> adjMicroD(int ncmt, int oral, int trans, const double *th, int off) {
    return adjMicro<double>(ncmt, oral, trans, th, off);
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

// The linCmt() compartments rxode2 has turned off (lck::Micro::off); with an rxode2 whose table does not give
// ind->on, 0.  A steady state solve holds nothing: with central off it is lck::OFF_SS, where only the depot fills.
static inline int linCmtOffMask(rx_solving_options_ind *ind, rx_solving_options *op, int oral0) {
  // oral0 is the model's: a call with another one is refused further down
  if (oral0 < 0 || oral0 > 1 || !LC_HAS(ind, on) || IND(ind, on) == NULL) return 0;
  const int *on = IND(ind, on) + OPT(op, linOffset);
  if (IND(ind, linSS) != 0) return on[oral0] ? 0 : lck::OFF_SS;
  return (oral0 && !on[0] ? 1 : 0) | (on[oral0] ? 0 : 2);
}

// What wh0 of a dosing record says about a steady state: the one place that reads it.  getWh() gives ss = 3 as ss = 1.
struct lcSsFlag {
  bool any, adds, lagged, constant;  // adds: ss = 2, on top of what is there; lagged: the dose is a later record
};
static inline lcSsFlag linCmtSsFlag(int wh0) {
  const bool adds = wh0 == EVID0_SS2 || wh0 == EVID0_SS20, lagged = wh0 == EVID0_SS0 || wh0 == EVID0_SS20;
  return lcSsFlag{adds || lagged || wh0 == EVID0_SS || wh0 == EVID0_SSINF, adds, lagged, wh0 == EVID0_SSINF};
}

// One record of the event table, by its raw index: the one place that decodes an evid.  cmt: the compartment in the
// linCmt() block (off: where it begins), outside 0 .. m - 1 for any other; -1 for a record that is no encoded dose
// (such as the start record rxode2 adds when a subject's data begin after time 0, evid 9).
struct linCmtDose {
  int evid, cmt, whI, wh0;
  lcSsFlag ss;
};
static inline linCmtDose linCmtDoseOf(rx_solving_options_ind *ind, int raw, int off = 0) {
  linCmtDose d = {getEvid(ind, raw), -1, EVIDF_NORMAL, 0, {false, false, false, false}};
  if (d.evid < 100) return d;
  int wh, cmt, wh100;
  getWh(d.evid, &wh, &cmt, &wh100, &d.whI, &d.wh0);
  d.cmt = cmt - off;
  d.ss = linCmtSsFlag(d.wh0);
  return d;
}

// the kind of dose the evid flag whI starts, or STOP
static int linCmtStarts(int whI) {
  switch (whI) {
  case EVIDF_NORMAL: return lck::DoseRec::BOLUS;
  case EVIDF_REPLACE: return lck::DoseRec::REPLACE;
  case EVIDF_MULT: return lck::DoseRec::MULT;
  case EVIDF_INF_RATE: return lck::DoseRec::FIXED_RATE;
  case EVIDF_INF_DUR: return lck::DoseRec::FIXED_DUR;
  case EVIDF_MODEL_RATE_ON: return lck::DoseRec::MODEL_RATE;
  case EVIDF_MODEL_DUR_ON: return lck::DoseRec::MODEL_DUR;
  default: return lck::DoseRec::STOP;
  }
}

// What the record d does to the amounts of the m compartments, as a kind of DoseRec: a dose, STOP for the stop of a
// modeled infusion, PUSHED for a record that a steady state replaces, -1: nothing, -2: not known.  A steady state has
// the kind of its dose, or STEADY when that follows after a lag.
static int linCmtKind(const linCmtDose &d, int m) {
  if (d.evid == 3) return lck::DoseRec::RESET;
  if (d.cmt < 0 || d.cmt >= m || d.wh0 == EVID0_PHANTOM) return -1;
  if (d.wh0 == EVID0_OFF) return lck::DoseRec::OFF;
  if (d.wh0 == EVID0_ONDOSE) return lck::DoseRec::ON;
  if (d.wh0 == EVID0_INFRM) return lck::DoseRec::PUSHED;
  if (d.ss.lagged) return lck::DoseRec::STEADY;
  if (!d.ss.any && d.wh0 != EVID0_REGULAR) return -2;
  return linCmtStarts(d.whI);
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
// lags).  The mask returned is a bitmask over the linCmt() block of the physical
// compartments actually dosed (bit c = block index c, 0 = depot when oral),
// matching op->linCmtLagMask: `cmt` out of getWh() is the 0-based index into
// the full state vector and the linCmt() block starts at op->linOffset, so
// block index c = cmt - op->linOffset.  Doses into a mixed model's ODE
// compartments fall outside the block and are ignored -- they do not feed the
// linear system, and neither does a plain zero bolus: it puts nothing into
// the compartment, so it cannot break the shared-delay assumption and must
// not be allowed to refuse an otherwise answerable regimen.  ONLY that shape
// (and a record that is no dose, such as a turn-off) is skipped -- a zero
// `amt` on a rate/duration record is an infinite infusion, and on a replace or
// multiply record it sets the compartment to zero; both genuinely dose.
//
// The scan covers the individual's WHOLE regimen: an EVID 3 reset between a
// lagged and an unlagged dose means the two never coexist in the system, but
// resets are not in ind->idose and this does not window on them, so such a
// regimen is refused rather than answered.  That is the conservative
// direction (a loud NA, not a wrong number).
//
// Returns the mask.
// `unsplit` (optional) reports whether the regimen
// carries a record the decomposition cannot follow at all -- one that changes
// a compartment holding several origins' mass in a way the amounts alone
// cannot divide among them, so the whole decomposition, not just one row of
// it, stops being recoverable (see linCmtBorigin()):
//
//   REPLACE / MULTIPLY  rewrites or rescales a compartment outright (the
//     amounts follow it, linCmtWalkShares(); the dose times do not).
//   ss = 2 (EVID0_SS2 / EVID0_SS20)  ADDS a steady state to whatever was
//     already there, so the result is neither a fresh SS solution to
//     attribute to the SS compartment nor a dose the amounts reveal.
//   a compartment turned off, or an infusion that an ss = 2 record can end (4)
//     at a time of the data: what is left of the doses does not move with them
//     any more.
static inline int linCmtUnsplit(const linCmtDose &d, int kind) {  // of one record; 8: an infusion
  if (kind == lck::DoseRec::OFF) return 4;
  if (kind == -1 || kind == lck::DoseRec::ON) return 0;
  const bool rewrites = d.whI == EVIDF_REPLACE || d.whI == EVIDF_MULT;
  return (rewrites ? 1 : 0) | (d.ss.adds ? 2 : 0) | (!rewrites && d.whI != EVIDF_NORMAL ? 8 : 0);
}
// 8 for a dose record of an infusion whose rate f() leaves alone, so that f() moves its stop
static inline int linCmtRated(const linCmtDose &d, int m) {
  return d.cmt >= 0 && d.cmt < m && (d.whI == EVIDF_INF_RATE || d.whI == EVIDF_MODEL_RATE_ON) ? 8 : 0;
}

static inline int linCmtDoseScan(rx_solving_options_ind *ind,
                                 rx_solving_options *op, int *unsplit = NULL) {
  const int nLin = OPT(op, numLin) < 31 ? OPT(op, numLin) : 31;
  int mask = 0, rm = 0, rated = 0;
  for (int i = 0; i < IND(ind, ndoses); ++i) {
    const linCmtDose d = linCmtDoseOf(ind, IND(ind, idose)[i], OPT(op, linOffset));
    const int kind = linCmtKind(d, nLin);
    rm |= linCmtUnsplit(d, kind);
    rated |= linCmtRated(d, nLin);
    if (kind == -1 || kind == lck::DoseRec::OFF || kind == lck::DoseRec::ON) continue;  // no dose of the system
    if (!(d.whI == EVIDF_NORMAL && d.wh0 == EVID0_REGULAR &&
          getDoseNumber(ind, i) == 0.0)) {
      mask |= (1 << d.cmt);
    }
  }
  if (unsplit != NULL) *unsplit = (rm & 7) | ((rm & 2) != 0 && (rm & 8) != 0 ? 4 : 0) | rated;
  return mask;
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
  double added = 0.0; // the last advance was of an added steady state: the rows lack what was there
  double th[7] = {0}; // the parameters of the last advance
};
#define RX_LINCMT_VARY_N ((int)(sizeof(linCmtVary)/sizeof(double)))

// Per-idx cache of the per-origin decomposition of the linCmt() amounts
// (ind->linCmtOrigin), keyed and grown exactly like linCmtBRateSlot() above
// and read back for the same reason: the output pass re-queries an index the
// live state has already moved past.  A slot is
// RX_LINCMT_ORIGIN_SLOTW(m, nj) wide: the m*RX_LINCMT_ORIGIN_MAX decomposition,
// the m*RX_LINCMT_ORIGIN_MAX propagator of the initial amounts
// (linCmtBind::originP), whether the lag Jacobians were decided
// (linCmtBind::lagMixed, -1 not decided), the row's linCmtVary, the nj Jacobians
// (m*7 each) of the lagged doses' amounts (linCmtBind::lagJ, linCmtLagBlocks()),
// and last the `seeded` state that produced it all (0: never written; a new
// solve clears it).  That state has to travel WITH the row rather than be read
// off ind->linCmtOriginSeeded, because the output pass runs after iniSubject()
// has cleared the live flag -- which is the very reason this cache exists.
#define RX_LINCMT_ORIGIN_SLOTP(m) ((m)*RX_LINCMT_ORIGIN_MAX)
#define RX_LINCMT_ORIGIN_SLOTF(m) (2*(m)*RX_LINCMT_ORIGIN_MAX)
#define RX_LINCMT_ORIGIN_SLOTV(m) (2*(m)*RX_LINCMT_ORIGIN_MAX + 1)
#define RX_LINCMT_ORIGIN_SLOTJ(m) (RX_LINCMT_ORIGIN_SLOTV(m) + RX_LINCMT_VARY_N)
#define RX_LINCMT_ORIGIN_SLOTW(m, nj) (RX_LINCMT_ORIGIN_SLOTJ(m) + 7*(m)*(nj) + 1)
#define RX_LINCMT_LAGJ_MAX (RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX*7)

// The lag Jacobians carried: one for each lagged compartment once two or more
// are lagged (their sum is the lagged doses'; which1 = -17 / -18 read one), else
// one for the lagged compartment.
static inline int linCmtLagBlocks(int lagMask, int m) {
  int n = 0;
  for (int q = 0; q < m; ++q) n += (lagMask >> q) & 1;
  return n < 2 ? 1 : n;
}

// The compartments whose doses Jacobian `b` follows.
static inline int linCmtLagBlockMask(int lagMask, int m, int b) {
  if (linCmtLagBlocks(lagMask, m) == 1) return lagMask;
  for (int q = 0; q < m; ++q) if ((lagMask & (1 << q)) && b-- == 0) return 1 << q;
  return 0;
}

// The Jacobian that follows compartment q alone, -1 without.
static inline int linCmtLagBlockOf(int lagMask, int m, int q) {
  for (int b = 0; b < linCmtLagBlocks(lagMask, m); ++b) {
    if (linCmtLagBlockMask(lagMask, m, b) == (1 << q)) return b;
  }
  return -1;
}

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

// the calls that solved a steady state
typedef stan::math::linCmtStan::etaSsStage lcSsStage;
typedef std::vector<lcSsStage> lcSsSeq;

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

// While rxode2 is asked for something it can evaluate the model's f(), alag(), rate() or dur(), which calls linCmtB()
// again and leaves ind->_rxFlag at that evaluation; for a time it also leaves ind->cmt at the record's compartment.
// Such a call is no step of the solve (linCmtBsolveNo()), and the one that asks goes on as what it was.
static bool &linCmtAsks(rx_solving_options_ind *ind);
struct linCmtAsk {
  rx_solving_options_ind *ind;
  const int flag, cmt;
  const bool was;
  explicit linCmtAsk(rx_solving_options_ind *i) :
    ind(i), flag(IND(i, _rxFlag)), cmt(IND(i, cmt)), was(linCmtAsks(i)) {
    linCmtAsks(ind) = true;
  }
  ~linCmtAsk() {
    linCmtAsks(ind) = was;
    IND(ind, _rxFlag) = flag;
    IND(ind, cmt) = cmt;
  }
  linCmtAsk(const linCmtAsk&) = delete;
  linCmtAsk& operator=(const linCmtAsk&) = delete;
};

// the time of raw record raw
static inline double linCmtTime(rx_solving_options_ind *ind, int raw) {
  const linCmtAsk ask(ind);
  return getTime(raw, ind);
}

// rxode2's own account of the dosing record at sorted position at (_lcDoseRec, -1 without), *f its f()
static inline int linCmtTold(rx_solving_options_ind *ind, int at, double *f) {
  *f = NA_REAL;
  if (_lcDoseRec == NULL) return -1;
  const linCmtAsk ask(ind);
  return _lcDoseRec(ind, at, f);
}

// What the solve did with the dosing record at sorted position at, as rxode2 tells it: 1 applied, *f its f(); 0 not
// applied (a reset or a steady-state dose cancelled it); -1 not known (or an rxode2 that does not tell).
static inline int linCmtApplied(rx_solving_options_ind *ind, int at, double *f) {
  if (linCmtTold(ind, at, f) == -2) return 0;
  return std::isnan(*f) ? -1 : 1;
}

// Record d (linCmtKind()) as an event of the list with the f() the solve gave it, or of kind -1: the solve did not
// apply it (never a steady state, whose record rxode2 lists with the doses it replaces).  rxode2 holds a
// turned-off compartment at op->inits (not cmt(0)).
static lck::DoseRec linCmtEvent(rx_solving_options_ind *ind, rx_solving_options *op, int at, const linCmtDose &d,
                                int m) {
  lck::DoseRec r{at, linCmtKind(d, m), max2(d.cmt, 0), 0.0, 0.0, -1};
  if (r.type < 0 || r.type == lck::DoseRec::RESET || r.type == lck::DoseRec::ON) return r;
  if (linCmtApplied(ind, at, &r.f) == 0 && !d.ss.any) r.type = -1;
  if (r.type != lck::DoseRec::OFF) r.amt = getDose(ind, IND(ind, ix)[at]);
  else if (OPT(op, inits) != NULL) r.amt = OPT(op, inits)[OPT(op, linOffset) + d.cmt];
  return r;
}

// The one walk over the records: from the rest of record `at` (-1: before the first) to record idx, as the solve takes
// them.  v(j, true): what acts before the interval that ends at record j, a reset; v(j, false): everything else of j,
// for the records up to `last`.  false: v gave false.
template <class Visit> static inline bool linCmtWalk(int at, int last, int idx, Visit v) {
  bool ok = at < 0 || at > last || v(at, false);
  for (int j = at + 1; ok && j <= idx; ++j) ok = v(j, true) && (j > last || v(j, false));
  return ok;
}

static inline double linCmtOriginIni0(rx_solving_options_ind *ind, rx_solving_options *op, int j);

// The dosing records of the solve as the event list of linCmtAdjDose.h
struct LinCmtDoseList {
  rx_solving_options_ind *ind;
  std::vector<lck::DoseRec> rec;
  std::vector<std::pair<int, int> > open;  // the running infusions: position in rec, raw record
  std::vector<lck::DoseRec> ini;           // the initial amounts (the adjoint), which a reset puts back
  void initial(int at) {
    for (lck::DoseRec r : ini) { r.at = at; rec.push_back(r); }
  }
  std::vector<lck::SsDose> ss;             // the steady states (the adjoint)
  std::vector<int> skip;                   // the raw records that belong to a steady state (linCmtFwdSsRead())
  bool steady = false;                     // there was one: the records rxode2 pushed are its own
  bool skips(int raw) const { return std::find(skip.begin(), skip.end(), raw) != skip.end(); }

  // the start of the infusion that the stop at sorted position `at` ends, by the solve's own pairing (infusions of
  // one rate can overlap, and a shorter one stops first); -1 without
  int startOf(int at) {
    double f;
    const int on = linCmtTold(ind, at, &f);
    for (size_t i = 0; i < open.size(); ++i) {
      if (open[i].second != on) continue;
      const int start = open[i].first;
      open.erase(open.begin() + i);
      return start;
    }
    return -1;
  }
  void infusion(int raw, lck::DoseRec& r) {
    const bool modeled = r.type == lck::DoseRec::MODEL_RATE || r.type == lck::DoseRec::MODEL_DUR;
    if (r.type == lck::DoseRec::STOP || (!modeled && r.amt < 0.0)) {
      r.type = lck::DoseRec::STOP;
      r.on = startOf(r.at);
      return;
    }
    if (modeled) r.rate = -getDose(ind, raw + 1);  // rxode2 keeps the rate in the record of the stop, which follows
    if (r.type == lck::DoseRec::MODEL_DUR && (!R_FINITE(r.rate) || r.rate == 0.0)) {
      r.type = lck::DoseRec::ZERO_DUR;             // rxode2 gives such a dose as a bolus
      return;
    }
    open.push_back(std::make_pair((int)rec.size(), raw));
  }
  // The record d at sorted position at, with the f() the solve gave it.  Its kind, STEADY for a steady state (not an
  // event of rec), PUSHED for a record that is part of one; -1: it does nothing, as in the solve; -2: a kind the list
  // does not follow
  int add(int at, const linCmtDose& d, rx_solving_options *op, int n) {
    const int raw = IND(ind, ix)[at], kind = linCmtKind(d, n);
    if (kind < 0) return kind;
    if (kind == lck::DoseRec::PUSHED || (raw < 0 && steady) || skips(raw)) return lck::DoseRec::PUSHED;
    lck::DoseRec r = linCmtEvent(ind, op, at, d, n);
    if (r.type < 0) return -1;
    if (d.ss.any) { steady = true; return lck::DoseRec::STEADY; }
    if (r.type >= lck::DoseRec::FIXED_RATE && r.type <= lck::DoseRec::STOP) infusion(raw, r);
    rec.push_back(r);
    if (r.type == lck::DoseRec::RESET) initial(at);
    return r.type;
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
    Seq(rx_solving_options_ind *ind, int oral, const int *lane, const double *val, int n, int dirs = 0) :
      b(q, oral, lane, val, n, true, dirs), list{ind, {}, {}} {}
  };
  std::unique_ptr<Seq> s;
  int m = 0, n = 0;                       // amounts, lanes
  int lane[16];
  int at = -1, solved = -1;               // the record the state stands at, the last solved one
  int done = -1;                          // the last record whose own events have acted
  bool bad = false;                       // a record the list does not follow, or amounts that differ from the solve's
  int trans = 1;
  double from = NAN, end = NAN;           // the last solved interval, on the solve's clock
  bool ssNew = false;                     // the last one is not yet compared with the solve's amounts
  Vec x, xEnd;                            // the amounts before and after the interval of record `solved`
  std::vector<Vec> T, tEnd;
  std::vector<double> hist;               // [record][lane][amount]
  std::vector<unsigned char> have;
  // the weights of the records (linCmtFwdWeight()): [record][slot], their directions
  std::vector<double> w;
  std::vector<unsigned char> wHave;
  int wN = 0;
  // dirs > 0: the lanes are that many directions; moded: that is settled
  int dirs = 0, oral = 0;
  bool moded = false;
  rx_solving_options_ind *ind = NULL;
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
  int hessStride = 0, hessCur = -1;
  // offsets of the which1 = -20 / -21 reads in the record's Hessian block (-1: out of range), per
  // model shape key = 2*ncmt + oral0 (the read is the cheapest call a model makes: no divisions)
  std::vector<int> hessOff, hessOffC;
  int hessKey = -1, hessKeyStride = 0;
  // -1 not yet checked; 1 when this subject's doses take carry paths the
  // Hessian does not follow (origin redistribution, added steady state).
  int hessUnsupported = -1;
  int hessSs = -1;   // record whose steady state is being solved: its Hessians follow (linCmtBhessSs())
  int hessLast = -1; // record of the last second-order step taken
  // adjoint tape (linCmtAdjTape): off by default, so a normal solve pays one branch per row
  // tapeBad: a record the tape does not follow (refused); tapeSkip: the solve just begun has no row; tapeSs: the
  // record whose steady state waits for its row (-1 none)
  int tapeOn = 0, tapeBad = 0, tapeSkip = 0, tapeSs = -1, tapeTrans = 0;
  double tapeFrom = NAN;  // the time the last row starts from
  std::vector<lck::TapeRow> tape;
  // where the running advance starts from (linCmtBhessEntry()): a record's block, -1 zeros, -2 hessEntry (a
  // changed or overwritten block), -3 not known (NA)
  int hessFrom = -1;
  std::vector<double> hessEntry;
  // Where rxode2 is in this subject's solve (linCmtBseqNote()): ind->solvedIdx at the last call,
  // then the advance being taken.  One record can take several: the pieces between doses rxode2
  // pushed into its interval, and the passes of a steady state.
  int seqSolved = -1, seqRec = -1, seqSs = 0, seqDoSS = 0;
  bool asks = false;  // rxode2 is being asked something (linCmtAsk)
  // linCmtDoseScan() of the first scanN doses, once per solve (linCmtDosed()); -1: not yet
  int scanN = -1, scanMask = 0, scanUnsplit = 0;
  // The solve everything here is of (linCmtBsolveNo())
  unsigned int solveNo = 0;
  // This call repeats the advance the one before started (linCmtBseqStep()), for example
  // the value read again after a sentinel: the histories of the steps (ssRec) have it.
  bool sameStep = false;
  // what it started from: the amounts and the infusion rates (depot, central)
  double seqPrior = NAN, seqA[RX_LINCMT_ORIGIN_MAX] = {0}, seqRate[2] = {0, 0};
  // rxode2's preSolve() starts an advance: it sets ind->linCmtAlast, ind->tprior and ind->tout, and in a
  // steady state calls linCmtBindFree().  The first and last of the running one, and whether that call
  // came since (linCmtBnoAdvance())
  const double *seqAt = NULL;
  double seqTout = NAN;
  bool seqNew = true;
  int rateIdx = -1; // record whose interval's rate linCmtBcacheRate() cached last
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
  // What the solve advanced each record's interval with (linCmtBadvanceKeep()), whatever reads it later: the
  // parameters and the rates (depot, central; have: they are set), and 1 + the compartments turned off (0: no
  // interval).  A steady state is not an interval: ssRec has it.  after: the rates behind the record's own events
  // (haveAfter: they are set, linCmtBrateAfter()).
  struct iv_s {
    double th[7], rate[2], after[2];
    unsigned char have, off, haveAfter;
  };
  std::vector<iv_s> iv;
  // the previous row's local parameter model (p, dp/deta, d2p/deta2): which
  // row's parameters govern an interval depends on the covariate
  // interpolation, so the advance uses the one the solve actually used
  double etaPprev[7] = {0, 0, 0, 0, 0, 0, 0};
  std::vector<double> etaGprev, etaGGprev;
  int etaHavePrev = 0;
  // The carry on entry to an added steady state's record (idx, -1 none).  The
  // solve evaluates that record twice, after its interval and after its steady
  // state, and each advance starts from here (linCmtBetaEntry).
  struct etaEntry_s {
    int idx = -1, N = 0, prevIdx = -1, valid = 1, havePrev = 0;
    double Tlast = NAN, Pprev[7] = {0, 0, 0, 0, 0, 0, 0};
    std::vector<double> S1, S2, Gprev, GGprev;
  } etaEntry;
  // How the solve found each record's steady state (linCmtBssRecord()), the one source of its second derivatives
  // (linCmtBssSolve()).  state 0 none, 1 the calls of a closed form, 2 iterated: the last whole cycle and what
  // followed it, with the amounts it ended in.  Of an iteration also the cycles made (turns), each with the amounts it
  // started from (its bolus among them), the time before it and its stages (kinds: the different ones; an infusion
  // longer than its interval takes some cycles to overlap), how long the whole ones took (span), and the amounts'
  // Jacobian at the first (startJ).
  struct ssRec_s {
    struct turn_s { double a[4], span; int kind; };
    std::vector<turn_s> turns;
    int made = 0;  // how linCmtBssSolve() got the amounts: linCmtBssReps()
    std::vector<std::vector<stan::math::linCmtStan::etaSsStage> > kinds;
    double span = 0.0;
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> startJ;
    stan::math::linCmtStan::etaSs ss;
    int state = 0;
    double end[4] = {0, 0, 0, 0};
    // the amounts' Jacobian before an added one (ss = 2), after the interval to its record (linCmtBssPart)
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> priorJ;
  };
  std::vector<ssRec_s> ssRec;
  int ssRecIdx = -1;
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
  double lagJ[RX_LINCMT_LAGJ_MAX] = {0};
  double lagJOut[RX_LINCMT_LAGJ_MAX] = {0};
  int lagN = 0;  // the doubles of both in use
  int lagMixed = -1;
  linCmtVary vary, varyOut;
  int originFrom = -1; // record the decomposition is advanced from
  int originSs = -1;   // record whose steady state the decomposition is in (linCmtOriginSsDone())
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
static inline bool linCmtSameBitsN(const double *a, const double *b, int n) {
  for (int i = 0; i < n; i++) {
    if (!linCmtSameBits(a[i], b[i])) return false;
  }
  return true;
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

static bool &linCmtAsks(rx_solving_options_ind *ind) { return linCmtBindGet(ind).asks; }

// linCmtDoseScan(), read again only when rxode2 has pushed doses, or at every call without the solves' number
static inline int linCmtDosed(rx_solving_options_ind *ind, rx_solving_options *op, int *unsplit = NULL) {
  linCmtBind &b = linCmtBindGet(ind);
  if (b.scanN != IND(ind, ndoses) || _lcIndSolveNo == NULL) {
    b.scanMask = linCmtDoseScan(ind, op, &b.scanUnsplit);
    b.scanN = IND(ind, ndoses);
  }
  if (unsplit != NULL) *unsplit = b.scanUnsplit;
  return b.scanMask;
}

// rxode2 calls this both to reset the subject's state at a steady-state solve
// and, after linCmtFreeInd(), to release it.  A reset drops what belongs to one row: the
// value memo and the step's marks.  The histories stay, as the state buffers do: a
// steady-state solve advances through them.
extern "C" void linCmtBindFree(rx_solving_options_ind *ind) {
  linCmtBind *b = (linCmtBind*)(IND(ind, linCmtBind));
  if (b == NULL) return;
  if (b->finalFree) {
    delete b;
    IND(ind, linCmtBind) = NULL;
    return;
  }
  b->memoIdx = b->liteIdx = b->rateIdx = -1;
  b->sameStep = false;
  b->seqNew = true;
  b->seqPrior = IND(ind, tprior);
  b->seqTout = IND(ind, tout);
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

//' Whether linCmtB(which1 = -15) reads a steady state's part of the Jacobian
//'
//' nlmixr2est's first-order carry needs it at steady-state records.
//' @return `TRUE`
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtCarrySsPart)]]
bool linCmtCarrySsPart() {
  return true;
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
  int unsplit;
  const int dosed = linCmtDosed(ind, op, &unsplit);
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
  return rate == NULL || (unsplit & 4) != 0;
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

static inline void linCmtOriginIni(rx_solving_options_ind *ind, rx_solving_options *op, int m, double *a) {
  for (int j = 0; j < m; ++j) a[j] = linCmtOriginIni0(ind, op, j);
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
                                       const double *lj, int nj, int lagMixed,
                                       const linCmtVary &vary) {
  if (m <= 0 || m > RX_LINCMT_ORIGIN_MAX) return;
  double *slot = linCmtOriginSlot(ind, idx, RX_LINCMT_ORIGIN_SLOTW(m, nj), 1);
  if (slot == NULL) return;
  std::copy(lj, lj + m*7*nj, slot + RX_LINCMT_ORIGIN_SLOTJ(m));
  slot[RX_LINCMT_ORIGIN_SLOTF(m)] = (double)lagMixed;
  memcpy(slot + RX_LINCMT_ORIGIN_SLOTV(m), &vary, sizeof(vary));
  std::copy(O, O + m*RX_LINCMT_ORIGIN_MAX, slot);
  slot[RX_LINCMT_ORIGIN_SLOTW(m, nj) - 1] = (seeded == 2) ? 2.0 : 1.0;
  std::copy(P, P + m*RX_LINCMT_ORIGIN_MAX, slot + RX_LINCMT_ORIGIN_SLOTP(m));
}

// linCmtWalkShares() on the decomposition: compartment c of every row, and of
// what its dose-time derivative has beside -dA/dt, takes the factor of its
// amount; a reset (c = -1) drops the rows and starts over.
static inline void linCmtOriginEvent(double *O, double *P, linCmtVary &v, int m, int c, double keep) {
  const int st = RX_LINCMT_ORIGIN_MAX;
  if (c < 0) {
    std::fill(O, O + st*m, 0.0);
    linCmtOriginPident(P);
    v = linCmtVary();
    return;
  }
  for (int q = 0; q < m; ++q) {
    O[q*st + c] *= keep;
    P[q*st + c] *= keep;
    v.e[q*st + c] *= keep;
  }
}

// linCmtWalk() for what moves with the amounts and has no dose parameter of its own: f(c, keep) at a record that leaves
// the share keep of compartment c (lck::doseMap()), f(-1, 0) at a reset.  false: at one that is not known, a multiply
// with a modeled input on the compartment, when rxode2 does not tell its f() or the caller differentiates in that
// input (evOwn); for evTold, any replace or multiply rxode2 does not tell of.
enum linCmtEvNeed { evKernel, evOwn, evTold };
static inline bool linCmtEvKnown(const lck::DoseRec &r, linCmtEvNeed need, bool modeled) {
  const bool told = !std::isnan(r.f) || r.type == lck::DoseRec::OFF;
  if (!told && need == evTold) return false;
  return r.type != lck::DoseRec::MULT || !modeled || (told && need != evOwn);
}
template <class F>
static inline bool linCmtWalkShares(rx_solving_options_ind *ind, rx_solving_options *op,
                                    int from, int last, int idx, int m, linCmtEvNeed need, F f) {
  return linCmtWalk(from, last, idx, [&](int j, bool own) {
    const linCmtDose rec = linCmtDoseOf(ind, IND(ind, ix)[j], OPT(op, linOffset));
    const int kind = linCmtKind(rec, m);
    if ((kind == lck::DoseRec::RESET) != own) return true;
    if (own) f(-1, 0.0);
    if (kind != lck::DoseRec::OFF && kind != lck::DoseRec::REPLACE && kind != lck::DoseRec::MULT) return true;
    const lck::DoseRec r = linCmtEvent(ind, op, j, rec, m);
    if (r.type < 0) return true;
    if (!linCmtEvKnown(r, need, (OPT(op, linCmtOriginMask) & (1 << r.cmt)) != 0)) return false;
    double keep, d;
    lck::doseMap(r, std::isnan(r.f) ? 1.0 : r.f, keep, d);
    f(r.cmt, keep);
    return true;
  });
}

// The record linCmtWalkShares() starts from for a decomposition with no advance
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
  if (b.sameStep) return;
  if (IND(ind, linCmtOriginIdx) >= 0) {
    memcpy(IND(ind, linCmtOrigin), IND(ind, linCmtOriginOut), sizeof(IND(ind, linCmtOrigin)));
    IND(ind, linCmtOriginSeeded) = IND(ind, linCmtOriginOutSeeded);
    memcpy(b.originP, b.originPOut, sizeof(b.originP));
    std::copy(b.lagJOut, b.lagJOut + b.lagN, b.lagJ);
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
  const int lm = OPT(op, linCmtLagMask);
  for (int b = 0; lj != NULL && b < linCmtLagBlocks(lm, m); ++b) {
    // the steady state's Jacobian is the whole state's: it belongs to the lagged doses or not
    // (from the kernel on jets: the row's J is not computed on every row, nor in every direction)
    const int mask = linCmtLagBlockMask(lm, m, b);
    const bool lagged = (mask & (1 << q0)) != 0;
    double *l = lj + b*m*7;
    std::fill(l, l + m*7, 0.0);
    if (lagged) linCmtOriginSsJac(lc, th, trans, fx, m, l);
    // An infusion running through the reset restarts with it: an unlagged one after a lagged
    // reset then adds what moves with the lag, a lagged one after an unlagged reset what does
    // not (the reset time is fixed), and the lagged rows hold neither: the reads are NA from here.
    if (linCmtLagRateRunning(rate, mask, m, oral0, !lagged)) l[0] = NA_REAL;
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
  const int dosed = linCmtDosed(ind, op);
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

// The same where the rows are not known (seeded 2: a lost decomposition, or the solve of an added steady state, whose
// passes leave out the amounts there): neither is what a change adds, or has added before
static inline void linCmtVaryOf(stan::math::linCmtStan &lc, linCmtVary &v,
                                const Eigen::Matrix<double, Eigen::Dynamic, 1> &th, int trans, const double *O, int m,
                                int seeded) {
  if ((seeded == 2 || v.added != 0.0) && v.have != 0.0 && (v.rows != 0.0 || !linCmtVarySame(v, th))) {
    std::fill(v.e, v.e + RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX, NA_REAL);
    v.rows = (double)((1 << m) - 1);
    O = NULL;
  }
  linCmtVaryTo(lc, v, th, trans, O, m);
}

static inline int linCmtSsKind(rx_solving_options_ind *ind, int idx);

// For an advance, before the doses are booked: one at the change is delayed under the new parameters.  The
// passes of a steady state meet at an infusion's start or stop, which moves with the lag; its closed form starts over.
static inline void linCmtVaryStep(stan::math::linCmtStan &lc, rx_solving_options_ind *ind, int idx, linCmtVary &v,
                                  const Eigen::Matrix<double, Eigen::Dynamic, 1> &th, int trans, const double *O,
                                  int m, int seeded) {
  const bool closed = IND(ind, linSS) != 0, added = (closed || IND(ind, doSS)) && linCmtSsKind(ind, idx) == 2;
  if (closed && !added) v = linCmtVary();
  if ((int)th.size() == 2*lc.ncmt_ + lc.oral0_) {
    linCmtVaryOf(lc, v, th, trans, IND(ind, doSS) ? NULL : O, m, added ? 2 : seeded);
  }
  v.added = added;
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
    if (lj != NULL) std::fill(lj, lj + m*7*linCmtLagBlocks(OPT(op, linCmtLagMask), m), 0.0);
  }
  for (int j = 0; j < m; ++j) {
    double sum = linCmtOriginIniAmt(ind, op, P, m, j);
    for (int q = 0; q < m; ++q) sum += O[q*st + j];
    O[j*st + j] += aPrev[j] - sum;
  }
  if ((int)th.size() != 2*ncmt + oral0) return 2;
  for (int b = 0; lj != NULL && b < linCmtLagBlocks(OPT(op, linCmtLagMask), m); ++b) {
    linCmtOriginLagStep(lc, O, linCmtLagBlockMask(OPT(op, linCmtLagMask), m, b), rate, th, trans, m,
                        lj + b*m*7);
  }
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

// Are the lag Jacobians carried?  For a mixed regimen (lagged doses beside others), and, for a model that asks for
// derivatives, once two compartments are lagged: each one's own.
static inline bool linCmtLagCarried(int lagMixed, int nj, int ndiff) {
  return lagMixed == 1 || (nj > 1 && ndiff != 0);
}

// An advance of a steady state's solve: the decomposition is in it from here (linCmtOriginSsDone())
static inline void linCmtOriginSsNote(rx_solving_options_ind *ind, linCmtBind &b, int idx) {
  if (IND(ind, doSS)) b.originSs = idx;
}

static inline void linCmtOriginAdvance(stan::math::linCmtStan &lc,
                                       rx_solving_options_ind *ind,
                                       rx_solving_options *op,
                                       const double *aPrev,
                                       const Eigen::Matrix<double, Eigen::Dynamic, 1> &fx,
                                       const double *rate,
                                       const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                                       int ncmt, int oral0, int trans, int ndiff) {
  const int m = ncmt + oral0;
  if (m <= 0 || m > RX_LINCMT_ORIGIN_MAX) return;
  const int nj = linCmtLagBlocks(OPT(op, linCmtLagMask), m);
  linCmtBind &b = linCmtBindGet(ind);
  const int idx = b.seqRec;  // the record, which a steady-state pass's ind->idx need not be
  linCmtOriginRollForward(ind, b, idx);
  // decided again at the first advance of each solve: the initial amounts can change with theta
  if (b.lagMixed < 0 || IND(ind, linCmtOriginSeeded) == 0) b.lagMixed = linCmtLagMixed(ind, op, m);
  double *lj = linCmtLagCarried(b.lagMixed, nj, ndiff) ? b.lagJOut : NULL;
  b.lagN = nj*m*7;
  std::copy(b.lagJ, b.lagJ + b.lagN, b.lagJOut);
  double *O = IND(ind, linCmtOriginOut);
  memcpy(O, IND(ind, linCmtOrigin), sizeof(IND(ind, linCmtOriginOut)));
  double *P = b.originPOut;
  memcpy(P, b.originP, sizeof(b.originPOut));
  b.originPSet = 1;
  int sIn = IND(ind, linCmtOriginSeeded), sOut;
  b.varyOut = sIn == 0 ? linCmtVary() : b.vary;
  if (sIn == 0) linCmtOriginPident(P);
  // a reset, replace or multiply record acts on the rows as on the amounts
  const int from = b.originFrom >= 0 ? b.originFrom : linCmtOriginStart(ind, idx);
  if (!linCmtWalkShares(ind, op, from, idx - 1, idx, m, evOwn, [&](int c, double keep) {
        linCmtOriginEvent(O, P, b.varyOut, m, c, keep);
        if (c < 0 && sIn == 2) sIn = 1;
      })) {
    sIn = 2;
  }
  linCmtVaryStep(lc, ind, idx, b.varyOut, th, trans, O, m, sIn);
  if (IND(ind, linSS) != 0) {
    sOut = linCmtOriginSeedSs(lc, ind, op, O, P, fx, m, oral0, lj, rate, th, trans);
  } else if (sIn == 2) {
    // Poisoned by an earlier record whose origin could not be identified;
    // there is nothing to attribute the amounts to any more.
    sOut = 2;
  } else {
    sOut = linCmtOriginStep(lc, ind, op, O, P, aPrev, rate, th, ncmt, oral0, trans, m, sIn, lj,
                            b.varyOut);
  }
  IND(ind, linCmtOriginOutSeeded) = sOut;
  linCmtOriginCacheRow(ind, idx, m, O, P, sOut, b.lagJOut, nj, b.lagMixed, b.varyOut);
  linCmtOriginSsNote(ind, b, idx);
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
  int unsplit;
  linCmtDosed(ind, op, &unsplit);
  // the amounts follow a replace or multiply; their dose-time derivative does
  // not (the amounts it discards moved with the delay too)
  return doseTime ? (unsplit & 7) == 0 : (unsplit & 2) == 0;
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
 *  When which1 is -17 or -18, the second derivatives by one compartment's own
 *  lag are returned, for a model that lags several linCmt() compartments:
 *  -17 with a parameter (which2 = (q*8 + out)*7 + k), -18 with the lag itself
 *  (which2 = q*8 + out).  See linCmtBoriginLag2() below.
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
    dt = idx > 0 ? _t - linCmtTime(ind, IND(ind, ix)[idx - 1]) : 0.0;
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
  if (wh0 == EVID0_OFF) whI = EVIDF_REPLACE;  // turned off: rxode2 empties the compartment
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

// Record idx's steady state: 0 none, 1 one that replaces the state (ss = 1, 3
// and a constant infusion), 2 one added to it (ss = 2).  The record that stops
// a steady state's infusion has its flag too, with a negative rate: 0.
static inline int linCmtSsKind(rx_solving_options_ind *ind, int idx) {
  if (idx < 0) return 0;
  const linCmtDose d = linCmtDoseOf(ind, IND(ind, ix)[idx]);
  if (!d.ss.any || (d.whI != EVIDF_NORMAL && getDose(ind, IND(ind, ix)[idx]) <= 0)) return 0;
  return d.ss.adds ? 2 : 1;
}

// The -5 advance up to its transition matrix.  A reset (EVID 3, which an
// EVID 4 begins with) and a steady state that replaces the state zero the
// compartments and with them the cumulative Jacobian, so every carry column
// (the carried sensitivities, their trackers, the amounts column) restarts
// from 0, as after iniSubject().
// Tlast restarts too: the next row advances zero columns, so its interval
// does not matter, and a reset shifts the solve's time.  A steady state's own
// part of the row is read with which1 = -15.  It is solved with the record's
// own parameters, which can differ from those of the intervals on both sides
// (thNow is an interval's), so the subject leaves the constant-theta fast
// path there for the pass.  Otherwise the previous record's replace or
// multiply applies, and the fast path may skip the advance.  Returns true
// when the row takes no M.
static inline bool linCmtBcarryPre(rx_solving_options_ind *ind, rx_solving_options *op,
                                   int idx, int m, const lcCarryV &v,
                                   const double *thNow, double _t) {
  // mode 3: linCmtCarryLiveTest()'s hand drive, whose idx is no record
  bool records = IND(ind, linCmtCarryVarying) != 3;
#pragma omp atomic
  linCmtCarryAdvCallsN++;
  const bool reset = records && idx >= 0 && getEvid(ind, IND(ind, ix)[idx]) == 3;
  const int ssKind = records ? linCmtSsKind(ind, idx) : 0;
  if (ssKind != 0) IND(ind, linCmtCarryVarying) = 2;
  if (reset || ssKind == 1) {
    for (int p = 0; p < v.npair; ++p) {
      for (int r = 0; r < m; ++r) v.at(r, p) = 0.0;
    }
    IND(ind, linCmtCarryTlast) = reset ? NAN : _t;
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

// the pad states of each of the nAll solve rows, set to -1
static void lcCarryProbeFillPad(std::vector<double> &solve, int nAll, int neq, int pad) {
  for (int i = 0; i < nAll; ++i) {
    for (int j = 0; j < pad; ++j) solve[(size_t)i*neq + j] = -1.0;
  }
}

// nonzero when a pad state of a solve row was written
static int lcCarryProbeBadPad(const std::vector<double> &solve, int nAll, int neq, int pad) {
  for (int i = 0; i < nAll; ++i) {
    for (int j = 0; j < pad; ++j) {
      if (solve[(size_t)i*neq + j] != -1.0) return 1;
    }
  }
  return 0;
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
  lcCarryProbeFillPad(solve, nAll, neq, pad);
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
  if (lcCarryProbeBadPad(solve, nAll, neq, pad)) {
    UNPROTECT(1);
    Rf_error("carryEventProbe: a non-carry state was written");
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
// B: the rows before those doses, vary: the cached record's; returns the seeded
// state (0 or 2: NA).
static inline int linCmtOriginUnsolved(rx_solving_options_ind *ind, rx_solving_options *op,
                                       int idx, int m, double *O, double *P,
                                       double *LJ, int *lagMixed, double *B, linCmtVary &vary) {
  const int st = RX_LINCMT_ORIGIN_MAX;
  const int nj = linCmtLagBlocks(OPT(op, linCmtLagMask), m);
  const int w = RX_LINCMT_ORIGIN_SLOTW(m, nj);
  *lagMixed = -1;
  if (OPT(op, linCmtOriginMask) == 0) return 0;
  bool reset;
  const int from = linCmtOriginCached(ind, idx, w, w - 1, &reset);
  const double *slot = linCmtOriginSlot(ind, from, w, 0);
  if (slot != NULL) memcpy((void*)&vary, slot + RX_LINCMT_ORIGIN_SLOTV(m), sizeof(vary));
  const bool first = reset || linCmtTime(ind, IND(ind, ix)[idx]) == linCmtTime(ind, IND(ind, ix)[0]);
  if (slot == NULL && !first) return 0;
  if (slot != NULL && slot[w - 1] == 2.0) return 2;
  std::fill(O, O + st*st, 0.0);
  std::fill(LJ, LJ + m*7*nj, 0.0);
  linCmtOriginPident(P);
  if (slot != NULL) {
    std::copy(slot, slot + m*st, O);
    std::copy(slot + RX_LINCMT_ORIGIN_SLOTJ(m), slot + RX_LINCMT_ORIGIN_SLOTJ(m) + m*7*nj, LJ);
    *lagMixed = (int)slot[RX_LINCMT_ORIGIN_SLOTF(m)];
    std::fill(P, P + st*st, 0.0);
    std::copy(slot + RX_LINCMT_ORIGIN_SLOTP(m), slot + RX_LINCMT_ORIGIN_SLOTP(m) + m*st, P);
  }
  // the reset, replace and multiply records since the cached one
  const int start = from >= 0 ? from : linCmtOriginStart(ind, idx);
  if (!linCmtWalkShares(ind, op, start, idx, idx, m, evOwn, [&](int c, double keep) {
        linCmtOriginEvent(O, P, vary, m, c, keep);
        if (c < 0) std::fill(LJ, LJ + m*7*nj, 0.0);  // nothing lagged is left
      })) {
    return 2;
  }
  std::copy(O, O + st*st, B);
  const double *A = getAdvan(idx);
  for (int j = 0; j < m; ++j) {
    double sum = linCmtOriginIniAmt(ind, op, P, m, j);
    for (int q = 0; q < m; ++q) sum += O[q*st + j];
    O[j*st + j] += A[j] - sum;
  }
  return 1;
}

// The infusion rates the lag reads take at a re-queried record: those in force
// after its own events, which the solve left in linCmtBind::iv.  They are not the
// rates of the interval that ends at the record (linCmtBRateSlot(), the
// carry's) at an infusion's start or stop.  Only the subject's first record can
// lack an entry (its calc_lhs pass looks like a re-query): the rates are 0
// there until it doses, else the next record's.
static inline const double *linCmtBrateAfter(linCmtBind &b, rx_solving_options_ind *ind,
                                             rx_solving_options *op, int idx) {
  static const double none[RX_LINCMT_ORIGIN_MAX] = {0};
  for (int i = idx; i < (int)b.iv.size(); ++i) {
    if (b.iv[i].haveAfter) return b.iv[i].after;
    if (i == 0 && getEvid(ind, IND(ind, ix)[0]) < 100) return none;
  }
  return linCmtBRateSlot(ind, idx, OPT(op, numLin), 0);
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
  double uO[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX], uB[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX] = {0};
  double uP[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX];
  double uJ[RX_LINCMT_LAGJ_MAX];
};

// A re-queried row: the per-idx caches, or the record built from the last advanced one.
static inline void linCmtOriginViewCached(rx_solving_options_ind *ind, rx_solving_options *op,
                                          int idx, int m, linCmtOriginView &v) {
  v.O = linCmtOriginSlot(ind, idx,
                         RX_LINCMT_ORIGIN_SLOTW(m, linCmtLagBlocks(OPT(op, linCmtLagMask), m)), 0);
  v.seeded = (v.O == NULL) ? 0 :
    (int)v.O[RX_LINCMT_ORIGIN_SLOTW(m, linCmtLagBlocks(OPT(op, linCmtLagMask), m)) - 1];
  v.P = v.O == NULL ? NULL : v.O + RX_LINCMT_ORIGIN_SLOTP(m);
  v.LJ = v.O == NULL ? NULL : v.O + RX_LINCMT_ORIGIN_SLOTJ(m);
  v.lagMixed = v.O == NULL ? -1 : (int)v.O[RX_LINCMT_ORIGIN_SLOTF(m)];
  v.base = v.O;
  if (v.O != NULL) memcpy((void*)&v.vary, v.O + RX_LINCMT_ORIGIN_SLOTV(m), sizeof(v.vary));
  if (v.seeded != 0 || m <= 0 || m > RX_LINCMT_ORIGIN_MAX) return;
  v.seeded = linCmtOriginUnsolved(ind, op, idx, m, v.uO, v.uP, v.uJ, &v.lagMixed, v.uB, v.vary);
  v.base = v.uB;
  v.O = v.uO;
  v.P = v.uP;
  v.LJ = v.uJ;
}

static inline void linCmtOriginViewFill(rx_solving_options_ind *ind, rx_solving_options *op,
                                        int idx, int ncmt, int oral0, linCmtOriginView &v) {
  const bool reQuery = (!IND(ind, doSS) && IND(ind, solvedIdx) >= idx);
  // the solve's own calc_lhs pass at a record it did not advance (one at the
  // time of the record before it): the live rows lack the doses since
  const bool tied = !reQuery && !IND(ind, doSS) && IND(ind, _rxFlag) == 11 &&
    IND(ind, linCmtOriginIdx) != idx;
  v.rate = linCmtBlagRate(ind, op, idx);
  if (reQuery || tied) {
    const int m = ncmt + oral0;
    linCmtOriginViewCached(ind, op, idx, m, v);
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
  if (v.base == NULL || v.seeded == 0 || v.vary.have == 0.0 ||
      !linCmtFillTheta(th, lc.ncmt_, lc.oral0_, p1, v1, p2, p3, p4, p5, ka)) {
    return 0.0;
  }
  linCmtVaryOf(lc, v.vary, th, trans, v.base, m, v.seeded);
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
  if (!lv.ok) return &lv;
  const int nj = linCmtLagBlocks(OPT(op, linCmtLagMask), m);
  for (int i = 0; i < m*7; ++i) {
    lv.lj[i] = 0.0;
    for (int b = 0; b < nj; ++b) lv.lj[i] += v.LJ[b*m*7 + i];
    lv.ok = lv.ok && std::isfinite(lv.lj[i]);
  }
  if (!lv.ok) return &lv;
  linCmtLagAmounts(v.O, OPT(op, linCmtLagMask), m, lv.a);
  linCmtLagRate(v.rate, OPT(op, linCmtLagMask), m, oral0, lv.rl);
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

// Can -17 / -18 be asked of this model: two lagged compartments, derivatives, and for -17 a parameter `k` the kernel
// differentiates.
static inline bool linCmtBlag2Served(stan::math::linCmtStan &lc, rx_solving_options *op, int ndiff, int ncmt,
                                     int oral0, int which1, int k) {
  const int m = ncmt + oral0;
  return ndiff != 0 && m <= RX_LINCMT_ORIGIN_MAX && linCmtLagBlocks(OPT(op, linCmtLagMask), m) > 1 &&
    k < 2*ncmt + oral0 && linCmtBlagSlotDiffed(lc.effDiff(), ncmt, oral0, which1 == -17 ? -12 : -14, k);
}

// The read of one compartment's doses: row q of the decomposition (`row`), its Jacobian `lj` (m rows of 7) and its own
// rate, through the reads of -12 / -13 / -14.
static double linCmtBlag2Row(stan::math::linCmtStan &lc, const double *row, const double *lj, const double *rate,
                             const Eigen::Matrix<double, Eigen::Dynamic, 1> &th, int trans, int q, int which1,
                             int out, int k) {
  const int m = lc.ncmt_ + lc.oral0_;
  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> RowJ;
  const Eigen::VectorXd a = Eigen::Map<const Eigen::VectorXd>(row, m);
  const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> J = Eigen::Map<const RowJ>(lj, m, 7);
  if (!J.allFinite()) return NA_REAL;
  double rl[RX_LINCMT_ORIGIN_MAX];
  linCmtLagRate(rate, 1 << q, m, lc.oral0_, rl);
  const bool conc = out == RX_LINCMT_ORIGIN_CONC;
  if (which1 == -18) {
    return linCmtBlagSecond(lc, a, th, trans, rl, lc.oral0_ ? th(2*lc.ncmt_) : 0.0, conc ? -3 : out);
  }
  return linCmtBlagMixed(lc, a, J, th, trans, rl, conc ? -12 : -13, conc ? k : out*7 + k);
}

// which1 = -17 / -18: the second derivatives by the lag L_q of compartment q's
// own doses, in a model that lags two or more linCmt() compartments:
//
//   which1 = -17, which2 = (q*8 + out)*7 + k   d2 (output) / dL_q dtheta_k
//   which1 = -18, which2 = q*8 + out           d2 (output) / dL_q^2
//
// q and out as for -9, k the parameter's slot as for -12; d2 / dL_q dL_r is 0 for
// q != r.  These are the reads -12 / -13 / -14 of compartment q's doses alone:
// their amounts are row q of the decomposition and their Jacobian is carried
// beside it.  NA where -9 is, for a q that is not lagged, without a second lagged
// compartment or derivatives, and once a parameter changed while row q held an amount.
static double linCmtBoriginLag2(linB_t &lcb, rx_solving_options_ind *ind, rx_solving_options *op, int ndiff,
                                int idx, int ncmt, int oral0, int which1, int which2, int trans,
                                double p1, double v1, double p2, double p3, double p4, double p5, double ka) {
  const int m = ncmt + oral0;
  const bool mixed = which1 == -17 && which2 >= 0;
  const int k = mixed ? which2 % 7 : 0;
  if (!linCmtBlag2Served(lcb.lc, op, ndiff, ncmt, oral0, which1, k)) return NA_REAL;
  linCmtOriginView v;
  linCmtOriginViewFill(ind, op, idx, ncmt, oral0, v);
  int q, out;
  if (v.rate == NULL || v.LJ == NULL ||
      !linCmtOriginDecode(lcb.lc, v.O, v.seeded, ncmt, oral0, mixed ? which2/7 : which2, trans, &q, &out) ||
      !linCmtOriginFollows(ind, op, true)) {
    return NA_REAL;
  }
  const int b = linCmtLagBlockOf(OPT(op, linCmtLagMask), m, q);
  Eigen::Matrix<double, Eigen::Dynamic, 1> th(lcb.lc.getNpars());
  if (b < 0 || !linCmtFillTheta(th, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka)) return NA_REAL;
  const double val = linCmtBlag2Row(lcb.lc, v.O + q*RX_LINCMT_ORIGIN_MAX, v.LJ + b*m*7, v.rate, th, trans,
                                    q, which1, out, k);
  return val + linCmtVaryRead(lcb.lc, v, m, 1 << q, out == RX_LINCMT_ORIGIN_CONC ? -1 : out, trans, true,
                              p1, v1, p2, p3, p4, p5, ka);
}

// The reads by compartment: which1 = -9 .. -11, and -17 / -18.
static inline bool linCmtBisOriginRead(int which1) {
  return (which1 <= -9 && which1 >= -11) || which1 == -17 || which1 == -18;
}

static inline double linCmtBoriginDispatch(linB_t &lcb, rx_solving_options_ind *ind, rx_solving_options *op,
                                           int ndiff, int idx, int ncmt, int oral0, int which1, int which2, int trans,
                                           double p1, double v1, double p2, double p3, double p4, double p5,
                                           double ka) {
  if (which1 >= -11) {
    return linCmtBoriginQuery(lcb, ind, op, idx, ncmt, oral0, which1, which2, trans, p1, v1, p2, p3, p4, p5, ka);
  }
  return linCmtBoriginLag2(lcb, ind, op, ndiff, idx, ncmt, oral0, which1, which2, trans, p1, v1, p2, p3, p4, p5, ka);
}

// Has the subject an infusion whose rate f() leaves alone?  Then the amounts that arrived through a compartment
// (which1 = -10) are not its f() derivative: the stop moves with f(), which only the walk over the records follows.
static inline bool linCmtFixedRate(rx_solving_options_ind *ind, rx_solving_options *op) {
  int unsplit;
  linCmtDosed(ind, op, &unsplit);
  return (unsplit & 8) != 0;
}

// A read of the dose lanes, *which2 as -16's: -16 itself, and -10 of such a subject, whose q*8 + out is the f() lane
// of q in -16's (4*q + kind)*8 + out
static inline bool linCmtBisDoseRead(rx_solving_options_ind *ind, rx_solving_options *op, int which1, int *which2) {
  if (which1 == -16) return true;
  if (which1 != -10 || *which2 < 0 || !linCmtFixedRate(ind, op)) return false;
  *which2 += 3 * (*which2 / RX_LINCMT_ORIGIN_W2) * RX_LINCMT_ORIGIN_W2;
  return true;
}

// The compartments and kinds of the dose lanes: those the model reads by -16, and for such an infusion f() of the
// compartments it reads by -10.
static inline int linCmtFwdLanes(rx_solving_options_ind *ind, rx_solving_options *op, int m) {
  const int origin = OPT(op, linCmtOriginMask);
  int lanes = origin >> 8;
  if ((origin & 0xFF) != 0 && linCmtFixedRate(ind, op)) {
    for (int q = 0; q < m; ++q) if (origin & (1 << q)) lanes |= 1 << (4 * q + lck::DOSE_F);
  }
  return lanes;
}

// Is the walk over the records carried: does the solver list them, and is a lane read?
static inline bool linCmtFwdRuns(rx_solving_options_ind *ind, rx_solving_options *op, int m) {
  return _lcDoseRec != NULL && _lcIndIi != NULL && linCmtFwdLanes(ind, op, m) != 0;
}

#include "linCmtDoseFwd.h"

static void linCmtBsolveStart(linCmtBind &wsp, rx_solving_options_ind *ind, int idx);

static double linCmtBdoseSens(linB_t &lcb, linCmtBind &wsp, rx_solve *rx, rx_solving_options_ind *ind, int idx,
                              int ncmt, int oral0, int which2, int trans, double p1, double v1, double p2, double p3,
                              double p4, double p5, double ka) {
  // without the solves' number a row of the solve before could be read; the passes of a steady state have no row
  if (_lcIndSolveNo == NULL || _lcDoseRec == NULL || _lcIndIi == NULL) return NA_REAL;
  if (IND(ind, doSS) || !lcb.lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff))) return NA_REAL;
  Eigen::Matrix<double, Eigen::Dynamic, 1> th(lcb.lc.getNpars());
  if (!linCmtFillTheta(th, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka)) return NA_REAL;
  linCmtBsolveStart(wsp, ind, idx);
  return linCmtFwdRead(wsp, lcb.lc, ind, RXS(rx, op), idx, th, ncmt, oral0, trans, which2);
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

// which1 = -15, which2 = row + m*col (as -4): the part of the amounts'
// Jacobian that record idx's steady state brought, 0 on any other record.
// The interval before the record and its steady state are solved with
// different parameters when a covariate changes at the record, so a carry
// chain-rules the two parts separately.  A steady state solved by iteration
// has one derivative here too, so the first-order carry is not exact when its
// infusion's stop record has other parameters than its start.
static double linCmtBssPart(linB_t &lcb, linCmtBind &wsp, rx_solving_options_ind *ind,
                            rx_solving_options *op, int idx, int ncmt, int oral0, int which2) {
  const int m = linCmtCarryM(ncmt, oral0);
  if (m == 0 || which2 < 0 || which2 / m >= 2*ncmt + oral0) return NA_REAL;
  const int kind = linCmtSsKind(ind, idx), row = which2 % m, col = which2 / m;
  // while the record is being solved its steady state is not in getAdvan() yet
  if (kind == 0 || IND(ind, doSS) || (IND(ind, solvedIdx) < idx && IND(ind, _rxFlag) != 11)) return 0.0;
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> J;
  lcb.lc.restoreJacTo(getAdvan(idx), J);
  const double x = J(row, col);
  if (kind == 1 || idx == 0) return x;
  // added: less what the interval before it ended in
  if (linCmtTime(ind, IND(ind, ix)[idx]) == linCmtTime(ind, IND(ind, ix)[idx - 1])) {
    lcb.lc.restoreJacTo(getAdvan(idx - 1), J);
    return x - J(row, col);
  }
  if (idx >= (int)wsp.ssRec.size() || wsp.ssRec[idx].priorJ.rows() != m) return NA_REAL;
  return x - wsp.ssRec[idx].priorJ(row, col);
}

// Keep the Jacobian of the interval before an added steady state.
static inline void linCmtBssKeepJ(const linB_t &lcb, linCmtBind &wsp,
                                  rx_solving_options_ind *ind, int idx) {
  if (idx < 0 || IND(ind, doSS) || IND(ind, linCmtHparIndex) >= -1 ||
      IND(ind, solvedIdx) >= idx || IND(ind, _rxFlag) == 11 || linCmtSsKind(ind, idx) != 2) {
    return;
  }
  if ((int)wsp.ssRec.size() <= idx) wsp.ssRec.resize(idx + 1);
  if (wsp.ssRec[idx].state != 0) return; // its steady state is solved already
  wsp.ssRec[idx].priorJ = lcb.J;
}

// After a step: that Jacobian, or the amounts an iterated steady state has come to.
static inline void linCmtBssKeep(const linB_t &lcb, linCmtBind &wsp, rx_solving_options_ind *ind, int idx) {
  linCmtBssKeepJ(lcb, wsp, ind, idx);
  const int at = wsp.ssRecIdx;
  if (!IND(ind, doSS) || at < 0 || at >= (int)wsp.ssRec.size() || wsp.ssRec[at].state == 0) return;
  linCmtBind::ssRec_s &rec = wsp.ssRec[at];
  for (int i = 0; i < 4 && i < lcb.fx.size(); i++) rec.end[i] = lcb.fx(i);
  if (rec.state == 2) rec.ss.seq.back().dt = lcb.lc.dt_;  // beside ODEs a call can stop within it
}

// Where the decomposition does not give the dose-time derivative (NA: a replace, a multiply, ss = 2, a compartment
// turned off): that of the jump rule, the sum of the lanes of alag() (-16) of the compartments a -3 or -9 is about.
static double linCmtBlagLanes(linB_t &lcb, linCmtBind &wsp, rx_solve *rx, rx_solving_options_ind *ind, int idx,
                              int ncmt, int oral0, int which1, int which2, int trans, double p1, double v1, double p2,
                              double p3, double p4, double p5, double ka) {
  if (which1 == -3 ? !linCmtBlagWhich2Ok(which1, which2, ncmt + oral0, 0) : which2 < 0) return NA_REAL;
  const int mask = which1 == -3 ? OPT(RXS(rx, op), linCmtLagMask) : 1 << which2 / RX_LINCMT_ORIGIN_W2;
  const int out = which1 == -3 && which2 == -3 ? RX_LINCMT_ORIGIN_CONC : which2 % RX_LINCMT_ORIGIN_W2;
  double sum = mask == 0 || mask >= 1 << (ncmt + oral0) ? NA_REAL : 0.0;
  for (int q = 0; q < ncmt + oral0; ++q) {
    if ((mask & (1 << q)) == 0) continue;
    sum += linCmtBdoseSens(lcb, wsp, rx, ind, idx, ncmt, oral0, (4*q + lck::DOSE_LAG)*RX_LINCMT_ORIGIN_W2 + out,
                           trans, p1, v1, p2, p3, p4, p5, ka);
  }
  return sum;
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
  } else if (linCmtBisDoseRead(ind, op, which1, &which2)) {
    *out = linCmtBdoseSens(lcb, wsp, rx, ind, idx, ncmt, oral0, which2, trans, p1, v1, p2, p3, p4, p5, ka);
  } else if (linCmtBisOriginRead(which1)) {
    *out = linCmtBoriginDispatch(lcb, ind, op, RXS(rx, ndiff), idx, ncmt, oral0, which1, which2, trans,
                                 p1, v1, p2, p3, p4, p5, ka);
  } else if (which1 == -15) {
    *out = linCmtBssPart(lcb, wsp, ind, op, idx, ncmt, oral0, which2);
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
  if ((which1 == -3 || which1 == -9) && std::isnan(*out)) {
    *out = linCmtBlagLanes(lcb, wsp, rx, ind, idx, ncmt, oral0, which1, which2, trans, p1, v1, p2, p3, p4, p5, ka);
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
// linCmt() doses use origin redistribution (modeled F/lag/rate/dur) or
// replace/multiply records.

// Doses whose input the second-order carries do not follow.  The parameter-space
// carry (eta = false) follows them all: replace and multiply records by
// linCmtBhessEvents(), a steady state by linCmtBhessSs(), and a modeled
// lag, rate or duration as the values rxode2 solved with (the derivative with
// respect to those is not a carried column; the dose-time reads -3/-9 give the
// first order).  The eta-space carry moves the dose with the eta (its lag and
// rate jump channels are the estimator's), so it refuses a modeled input timing;
// replace, multiply and steady-state records it applies itself
// (linCmtBetaSentinel()).  A modeled bioavailability is not among them: it
// scales a dose amount, which carries no dependence on the PK parameters (the
// eta-space carry adds its own eta dependence as a jump).  rxode2 sets
// linCmtOriginMask for any modeled input, F included, so that mask is not the
// test.  Neither follows an added steady state (ss = 2) with an rxode2 that does
// not tell its looks at the rates there from a step (linCmtBsolveNo()).
static inline int linCmtSecondOrderUnsupported(rx_solving_options_ind *ind,
                                               rx_solving_options *op, bool eta) {
  if (eta && OPT(op, linCmtLagMask) != 0) return 1;
  for (int i = 0; i < IND(ind, ndoses); ++i) {
    const linCmtDose d = linCmtDoseOf(ind, IND(ind, idose)[i]);
    if (d.ss.adds && _lcIndSolveNo == NULL) return 1;
    if (eta && (d.whI == EVIDF_MODEL_DUR_ON || d.whI == EVIDF_MODEL_DUR_OFF ||
                d.whI == EVIDF_MODEL_RATE_ON || d.whI == EVIDF_MODEL_RATE_OFF)) {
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
    wsp.hessStride = stride;
  }
  if ((int)wsp.hessHave.size() <= idx) {
    wsp.hessHist.resize((size_t)(idx + 1)*stride, 0.0);
    wsp.hessHave.resize(idx + 1, 0);
    wsp.hessCen.resize(idx + 1, 0.0);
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

// linCmtWalkShares() on the carried Hessians: they change as the amounts do.
// H (`from`'s, or zeros) is copied to `copy` before its first change.
static inline bool linCmtBhessEvents(rx_solving_options_ind *ind, rx_solving_options *op,
                                     int from, int last, int idx, int m, int n,
                                     const double *&H, std::vector<double> &copy,
                                     int stride) {
  return linCmtWalkShares(ind, op, from, last, idx, m, evKernel, [&](int c, double keep) {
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
  return central == wsp.hessCen[from] && linCmtSameBitsN(theta.data(), wsp.iv[from].th, (int)theta.size());
}

// a call of a steady state's solution as linCmtStan replays it (with central off an iterated one too fills only the
// depot)
static inline lcSsStage linCmtSsStage(rx_solving_options_ind *ind, double dt, const double *r, int oral0, int off,
                                      const Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta) {
  lcSsStage st = {IND(ind, linSS), off & 2 ? lck::OFF_SS : off, IND(ind, linSSvar), IND(ind, linSStau),
                  IND(ind, tprior), dt, {r[0], oral0 ? r[1] : 0.0}, {0}, false};
  std::copy(theta.data(), theta.data() + theta.size(), st.th);
  return st;
}

// An iteration goes on at the time `from`: is its running cycle complete?  The clock is back at the start then (or
// these are the steps of a constant infusion, which has no cycle).
static inline double linCmtSsLength(const lcSsSeq &c) {
  double dt = 0.0;
  for (const lcSsStage &st : c) dt += st.dt;
  return dt;
}

static inline bool linCmtSsAlike(const lcSsSeq &x, const lcSsSeq &y) {
  return x.size() == y.size() && std::equal(x.begin(), x.end(), y.begin(), [](const lcSsStage &a, const lcSsStage &b) {
    return a.dt == b.dt && a.rate[0] == b.rate[0] && a.rate[1] == b.rate[1] && a.dose == b.dose;
  });
}

static inline void linCmtSsTurn(linCmtBind::ssRec_s &rec, double from) {
  lcSsSeq &seq = rec.ss.seq;
  if (seq.empty() || (from > seq.back().from && seq.size() < 8)) return;
  rec.span += linCmtSsLength(seq);
  size_t k = 0;
  while (k < rec.kinds.size() && !linCmtSsAlike(rec.kinds[k], seq)) ++k;
  if (k == rec.kinds.size()) rec.kinds.push_back(seq);
  if (!rec.turns.empty()) rec.turns.back().kind = (int)k;
  rec.ss.cycle.swap(seq);
  seq.clear();
}

// A cycle starts from the m amounts a.  Those of an earlier one: rxode2 went back to it (its accelerated iteration
// found no steady state), so what came after that one led nowhere.
static inline void linCmtSsTurnFrom(linCmtBind::ssRec_s &rec, const double *a, int m) {
  size_t i = 0;
  while (i < rec.turns.size() && !linCmtSameBitsN(rec.turns[i].a, a, m)) ++i;
  if (i < rec.turns.size()) rec.span = rec.turns[i].span;
  rec.turns.resize(i);
  linCmtBind::ssRec_s::turn_s t = {{0.0, 0.0, 0.0, 0.0}, rec.span, -1};
  std::copy(a, a + m, t.a);
  rec.turns.push_back(t);
}

// An iteration takes a step from the amounts a at the time `from` of its clock
static inline void linCmtSsTurns(const stan::math::linCmtStan &lc, linCmtBind::ssRec_s &rec, double from,
                                 const double *a) {
  linCmtSsTurn(rec, from);
  if (rec.turns.empty()) lc.restoreJacTo(a, rec.startJ);
  if (rec.ss.seq.empty()) linCmtSsTurnFrom(rec, a, lc.ncmt_ + lc.oral0_);
}

// Has rxode2 dropped the closed form it asked for?  The next call does not start from its amounts then (it iterates for
// a dose below zero, whose closed form it does not take)
static inline bool linCmtSsDropped(const linCmtBind::ssRec_s &rec, bool closed, const double *a, int m) {
  if (closed) return true;                // for a new one
  return rec.state == 1 && rec.ss.seq.size() == 1 && !linCmtSameBitsN(a, rec.end, m);
}

// Record a call of a steady state's solution (linCmtBind::ssRec): a closed form starts it, a later call at the same
// record adds an advance; without one (doSS, linSS normal, nothing started) it is the iteration rxode2 makes on its
// 0 .. ii clock, of which the last whole cycle stays.  An interval to a record clears what an earlier pass left there.
static inline void linCmtBssRecord(const stan::math::linCmtStan &lc, linCmtBind &wsp, rx_solving_options_ind *ind,
                                   int idx, double dt, const double *a, const double *r, int oral0, int off,
                                   const Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta) {
  if (idx < 0 || IND(ind, linCmtHparIndex) >= -1) return;
  const bool closed = IND(ind, linSS) != linCmtNormal;
  if (!closed && !IND(ind, doSS)) {  // an interval
    if (idx != wsp.ssRecIdx && idx < (int)wsp.ssRec.size()) wsp.ssRec[idx].state = 0;
    return;
  }
  if ((int)wsp.ssRec.size() <= idx) wsp.ssRec.resize(idx + 1);
  linCmtBind::ssRec_s &rec = wsp.ssRec[idx];
  if (idx != wsp.ssRecIdx || linCmtSsDropped(rec, closed, a, lc.ncmt_ + oral0)) {
    rec.ss = stan::math::linCmtStan::etaSs();
    rec.state = closed ? 1 : 2;
    rec.turns.clear();
    rec.kinds.clear();
    rec.span = 0.0;
  }
  if (IND(ind, linSS) == linCmtSsBolus) { rec.ss.cmt = IND(ind, linSSbolusCmt); rec.ss.amt = IND(ind, linSSvar); }
  wsp.ssRecIdx = idx;
  lcSsStage st = linCmtSsStage(ind, dt, r, oral0, off, theta);
  if (rec.state == 2) linCmtSsTurns(lc, rec, st.from, a);
  st.dose = rec.state == 1 || rec.ss.seq.empty();
  rec.ss.seq.push_back(st);
}

// The bolus of record idx (d), as the solve gave it.  false: a modeled f() that rxode2 does not tell.
static inline bool linCmtSsDose(stan::math::linCmtStan::etaSs &ss, rx_solving_options_ind *ind,
                                rx_solving_options *op, int idx, const linCmtDose &d) {
  if (d.whI != EVIDF_NORMAL) return true;
  double f;
  linCmtApplied(ind, idx, &f);
  if (std::isnan(f)) {
    if (OPT(op, linCmtOriginMask) & (1 << d.cmt)) return false;
    f = 1.0;
  }
  ss.cmt = d.cmt;
  ss.amt = f*getDose(ind, IND(ind, ix)[idx]);
  return true;
}

// Bring the record of a steady state to its one form (linCmtStan::etaSs): a repeated bolus and an iterated one as the
// whole cycle and what followed, an infusion as its closed form.  false: no whole cycle, or iterated with a modeled f()
// and an rxode2 that does not tell its value.
static bool linCmtBssClose(linCmtBind::ssRec_s &rec, rx_solving_options_ind *ind, rx_solving_options *op, int idx) {
  if (rec.state == 1 && !rec.ss.seq.empty() && rec.ss.seq[0].type == linCmtSsBolus) {
    lcSsStage st = rec.ss.seq[0];  // the state right after a dose, which the next advance starts with
    st.type = linCmtNormal;
    st.dt = st.tau;
    st.rate[0] = st.rate[1] = 0.0;
    rec.ss.cycle.assign(1, st);
    rec.ss.seq.erase(rec.ss.seq.begin());
  }
  if (rec.state != 2) return rec.state == 1;
  if (rec.ss.seq.empty() && rec.ss.cycle.empty()) return false;
  const int raw = IND(ind, ix)[idx];
  const linCmtDose d = linCmtDoseOf(ind, raw, OPT(op, linOffset));
  if (d.ss.constant) {
    if (rec.ss.seq.back().type != linCmtSsInf8) rec.span += linCmtSsLength(rec.ss.seq);
    rec.ss.seq = {rec.ss.seq.back()};
    rec.ss.seq[0].type = linCmtSsInf8;
    rec.ss.cycle.clear();
    return true;
  }
  const double ii = raw >= 0 && _lcIndIi != NULL ? _lcIndIi(ind, raw) : linCmtSsLength(rec.ss.cycle);
  const auto whole = [&](const lcSsSeq &c) { return ii > 0.0 && std::fabs(linCmtSsLength(c) - ii) <= 1e-10*ii; };
  if (whole(rec.ss.seq)) linCmtSsTurn(rec, -INFINITY);
  return linCmtSsDose(rec.ss, ind, op, idx, d) && whole(rec.ss.cycle);
}

// The cycles an iteration made instead of the periodic state (linCmtStan::etaSs::reps), from the amounts A0 it found.
// false: none, or not from nothing and without the derivatives of A0 (S0, H0).
static bool linCmtSsMade(const linCmtBind::ssRec_s &rec, int m, double *A0, const double *S0, const double *H0,
                         stan::math::linCmtStan::etaSs &made) {
  made = rec.ss;
  made.reps = (int)rec.turns.size() - (made.seq.empty() ? 0 : 1);
  if (!made.seq.empty() && made.seq[0].type == linCmtSsInf8) {  // a constant rate: one step over all of them
    made.cycle = {made.seq[0]};
    made.cycle[0].type = linCmtNormal;
    made.cycle[0].dt = rec.span;
    made.seq.clear();
    made.reps = 1;
  } else {                                // the last kind again and again, what came before it once
    int n = made.reps;
    while (n > 0 && rec.turns[n - 1].kind == rec.turns[made.reps - 1].kind) --n;
    for (int i = 0; i < n; ++i) {
      const lcSsSeq &c = rec.kinds[rec.turns[i].kind];
      made.lead.insert(made.lead.end(), c.begin(), c.end());
    }
    made.reps -= n;
  }
  if (made.reps <= 0 || rec.turns.empty()) return false;
  std::copy(rec.turns[0].a, rec.turns[0].a + m, A0);
  if (made.cmt >= 0 && (made.lead.empty() ? made.cycle : made.lead)[0].dose) {
    A0[made.cmt] -= made.amt;
    if (std::fabs(A0[made.cmt]) <= 1e-12*std::fabs(made.amt)) A0[made.cmt] = 0.0;
  }
  if (std::all_of(A0, A0 + m, [](double x) { return x == 0.0; })) return true;
  made.A0 = A0; made.S0 = S0; made.H0 = H0;
  return S0 != NULL;
}

// The steady state of record idx with its first and second derivatives in nE directions, for the carried Hessians and
// the eta-space carry alike; S0, H0 (NULL: not known): those of the amounts the record found, which an iteration
// started from.  false: not known, with other parameters than p0, or stopped before it was one in a way that the cycles
// it made do not give.
static bool linCmtBssSolve(stan::math::linCmtStan &lc, linCmtBind &wsp, rx_solving_options_ind *ind,
                           rx_solving_options *op, int idx, const Eigen::Matrix<double, Eigen::Dynamic, 1> &p0, int nE,
                           int E, const double *G, const double *GG, const double *R1, const double *R2, double *A,
                           double *S1, double *S2, const double *S0 = NULL, const double *H0 = NULL,
                           int order = 2) {
  if (idx >= (int)wsp.ssRec.size() || !linCmtBssClose(wsp.ssRec[idx], ind, op, idx)) return false;
  linCmtBind::ssRec_s &rec = wsp.ssRec[idx];
  rec.made = -1;
  double in = std::fabs(rec.ss.amt);  // what the doses bring in
  for (const lcSsSeq *c : {&rec.ss.cycle, &rec.ss.seq}) {
    for (const lcSsStage &st : *c) {
      if (!linCmtSameBitsN(st.th, p0.data(), (int)p0.size())) return false;
      in += (std::fabs(st.rate[0]) + std::fabs(st.rate[1]))*st.dt;
    }
  }
  lc.linCmtEtaSsStep(p0, nE, E, G, GG, rec.ss, R1, R2, A, S1, S2, order);
  const int m = lc.ncmt_ + lc.oral0_;
  const auto same = [&]() { return linCmtFwdSame(Eigen::Map<LinCmtDoseFwd::Vec>(A, m), rec.end, true, in); };
  if (rec.state == 1 || same()) {
    rec.made = 0;
    return true;
  }
  // stopped before it was a steady state
  stan::math::linCmtStan::etaSs made;
  double A0[4];
  if (!linCmtSsMade(rec, m, A0, S0, H0, made)) return false;
  lc.linCmtEtaSsStep(p0, nE, E, G, GG, made, R1, R2, A, S1, S2, order);
  if (!same()) return false;
  if (made.lead.empty()) rec.made = made.reps;
  return true;
}

// The cycles that rxode2's iteration for record idx made before it stopped, all alike; 0: it came to the steady state,
// -1: not known, or not all alike.
static int linCmtBssReps(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int idx, int ncmt,
                         int oral0, int trans) {
  if (idx >= (int)wsp.ssRec.size() || wsp.ssRec[idx].state != 2 || !linCmtBssClose(wsp.ssRec[idx], ind, op, idx)) {
    return 0;
  }
  const stan::math::linCmtStan::etaSs &ss = wsp.ssRec[idx].ss;
  stan::math::linCmtStan lc(ncmt, oral0, trans, true, linCmtNormal, 0);
  const std::vector<double> none(4*7, 0.0);
  double A[4], S1[4], S2[4];
  const Eigen::Matrix<double, Eigen::Dynamic, 1> th =
    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, 1> >((ss.cycle.empty() ? ss.seq : ss.cycle)[0].th,
                                                                2*ncmt + oral0);
  linCmtBssSolve(lc, wsp, ind, op, idx, th, 1, 1, none.data(), none.data(), NULL, NULL, A, S1, S2, none.data(),
                 none.data(), 1);
  return wsp.ssRec[idx].made;
}

// The lag Jacobian `lj` (m rows of 7) of the periodic state of iterated steady-state record idx, by the parameters the
// solve had there (linCmtBssSolve()); NaN in lj[0]: not known.
static void linCmtOriginSsPeriodicJac(linCmtBind &b, rx_solving_options_ind *ind, rx_solving_options *op, int idx,
                                      int ncmt, int oral0, int trans, int nd, double *lj) {
  const stan::math::linCmtStan::etaSs &ss = b.ssRec[idx].ss;
  const int m = ncmt + oral0, n = 2*ncmt + oral0;
  if (ss.seq.empty() && ss.cycle.empty()) {
    lj[0] = NA_REAL;
    return;
  }
  stan::math::linCmtStan lc(ncmt, oral0, trans, true, linCmtNormal, nd);
  const Eigen::Matrix<double, Eigen::Dynamic, 1> th =
    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, 1> >((ss.seq.empty() ? ss.cycle : ss.seq)[0].th, n);
  std::vector<double> G((size_t)n*n, 0.0), GG((size_t)n*n*n, 0.0), S1((size_t)m*n), S2((size_t)m*n*n);
  for (int i = 0; i < n; ++i) G[(size_t)i*(n + 1)] = 1.0;
  double A[4];
  if (!linCmtBssSolve(lc, b, ind, op, idx, th, n, n, G.data(), GG.data(), NULL, NULL, A, S1.data(), S2.data())) {
    lj[0] = NA_REAL;
    return;
  }
  for (int j = 0; j < m; ++j) std::copy(&S1[(size_t)j*n], &S1[(size_t)j*n] + n, lj + j*7);
}

// Move every row of the decomposition into row q0.
static inline void linCmtOriginGather(double *O, int q0, int m) {
  for (int q = 0; q < m; ++q) {
    if (q == q0) continue;
    for (int j = 0; j < m; ++j) {
      O[q0*RX_LINCMT_ORIGIN_MAX + j] += O[q*RX_LINCMT_ORIGIN_MAX + j];
      O[q*RX_LINCMT_ORIGIN_MAX + j] = 0.0;
    }
  }
}

// The lag Jacobians after the iterated steady state of record idx, whose doses went into q0.
static void linCmtOriginSsLag(linCmtBind &b, rx_solving_options_ind *ind, rx_solving_options *op, int idx, int q0,
                              int ncmt, int oral0, int trans, int nd) {
  const int m = ncmt + oral0, lm = OPT(op, linCmtLagMask), nj = linCmtLagBlocks(lm, m);
  if (!linCmtLagCarried(b.lagMixed, nj, nd) || idx >= (int)b.ssRec.size() || b.ssRec[idx].state != 2) return;
  std::fill(b.lagJOut, b.lagJOut + nj*m*7, 0.0);
  for (int k = 0; k < nj; ++k) {
    if (linCmtLagBlockMask(lm, m, k) & (1 << q0)) {
      linCmtOriginSsPeriodicJac(b, ind, op, idx, ncmt, oral0, trans, nd, b.lagJOut + k*m*7);
    }
  }
}

// The decomposition after the steady state of a record that replaces the state, once that is solved: everything came
// through the record's compartment q0, whatever the passes of an iteration booked where (rxode2 jumps between them),
// and the lag Jacobians are those of the periodic state.
static void linCmtOriginSsDone(rx_solving_options_ind *ind, rx_solving_options *op, int ncmt, int oral0, int trans,
                               int nd) {
  linCmtBind &b = linCmtBindGet(ind);
  const int idx = b.originSs, m = ncmt + oral0;
  if (idx < 0) return;
  b.originSs = -1;
  if (linCmtSsKind(ind, idx) != 1 || IND(ind, linCmtOriginOutSeeded) != 1) return;
  const int q0 = linCmtDoseOf(ind, IND(ind, ix)[idx], OPT(op, linOffset)).cmt;
  if (q0 < 0 || q0 >= m) return;
  double *O = IND(ind, linCmtOriginOut);
  linCmtOriginGather(O, q0, m);
  std::fill(b.originPOut, b.originPOut + RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX, 0.0);
  linCmtOriginSsLag(b, ind, op, idx, q0, ncmt, oral0, trans, nd);
  std::fill(b.varyOut.e, b.varyOut.e + RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX, 0.0);
  b.varyOut.rows = 0.0;
  linCmtOriginCacheRow(ind, idx, m, O, b.originPOut, 1, b.lagJOut, linCmtLagBlocks(OPT(op, linCmtLagMask), m),
                       b.lagMixed, b.varyOut);
}

// The Hessians a step to record idx starts from, NULL: zeros.
static inline const double *linCmtBhessPrev(const linCmtBind &wsp) {
  if (wsp.hessFrom == -2) return wsp.hessEntry.data();
  return wsp.hessFrom >= 0 ? &wsp.hessHist[(size_t)wsp.hessFrom*wsp.hessStride] : NULL;
}

// Settle them, once for all calls of one step: those of the last step taken, after the events before record idx.  The
// step can overwrite their block, so its own is copied.  false: not known.
static inline bool linCmtBhessEntry(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int idx,
                                    int ncmt, int oral0) {
  const int last = wsp.hessLast;
  const int have = last >= 0 && last < (int)wsp.hessHave.size() ? wsp.hessHave[last] : 0;
  wsp.hessFrom = have == 1 ? last : have == 2 ? -3 : -1;
  if (wsp.hessFrom < 0) return wsp.hessFrom == -1;
  const double *H = linCmtBhessPrev(wsp);
  if (last == idx) {
    wsp.hessEntry.assign(H, H + wsp.hessStride);
    H = wsp.hessEntry.data();
  }
  if (!linCmtBhessEvents(ind, op, last, idx - 1, idx, ncmt + oral0, 2*ncmt + oral0, H, wsp.hessEntry, wsp.hessStride)) {
    wsp.hessFrom = -3;
  } else if (H == wsp.hessEntry.data()) {
    wsp.hessFrom = -2;
  }
  return wsp.hessFrom != -3;
}

// The derivatives S0 and H0 (zeros so far) of the amounts that steady-state record idx found, in the directions dir.
// false: not known, or not needed (neither added nor iterated)
static bool linCmtBhessFound(const stan::math::linCmtStan &lc, linCmtBind &wsp, rx_solving_options_ind *ind,
                             rx_solving_options *op, int idx, bool added, int *dir, double *S0, double *H0) {
  const bool iterated = idx < (int)wsp.ssRec.size() && wsp.ssRec[idx].state == 2;
  if (!(added || iterated) || !linCmtBhessEntry(wsp, ind, op, idx, lc.ncmt_, lc.oral0_)) return false;
  const int m = lc.ncmt_ + lc.oral0_, n = 2*lc.ncmt_ + lc.oral0_;
  const double *H = linCmtBhessPrev(wsp);
  if (H != NULL) std::copy(H, H + (size_t)m*n*n, H0);
  for (int k = lc.hessIndices(dir); iterated && k-- > 0;) {
    for (int i = 0; i < m; ++i) S0[(size_t)i*n + dir[k]] = wsp.ssRec[idx].startJ(i, dir[k]);
  }
  return true;
}

// The Hessians of the steady state that was being solved, once it is complete: the second derivatives of
// linCmtBssSolve() in the directions of the parameters, plus those before the record for an added one (ss = 2).  The
// concentration's follow from the amounts at a read (hessCen, linCmtBhessRestore()).
static void linCmtBhessSs(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int ncmt, int oral0,
                          int trans, int nd) {
  const int idx = wsp.hessSs, m = ncmt + oral0, n = 2*ncmt + oral0;
  if (idx < 0) return;
  wsp.hessSs = -1;
  stan::math::linCmtStan lc(ncmt, oral0, trans, true, linCmtNormal, nd);
  std::vector<double> G((size_t)n*n, 0.0), GG((size_t)n*n*n, 0.0), S1((size_t)m*n), S2((size_t)m*n*n);
  int dir[7];
  for (int k = lc.hessIndices(dir); k-- > 0;) G[(size_t)dir[k]*(n + 1)] = 1.0;
  const Eigen::Matrix<double, Eigen::Dynamic, 1> th =
    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, 1> >(wsp.hessTheta, n);
  double A[4];
  const bool added = linCmtSsKind(ind, idx) == 2;
  std::vector<double> S0((size_t)m*n, 0.0), H0((size_t)m*n*n, 0.0);
  const bool found = linCmtBhessFound(lc, wsp, ind, op, idx, added, dir, S0.data(), H0.data());
  const bool ok = linCmtBssSolve(lc, wsp, ind, op, idx, th, n, n, G.data(), GG.data(), NULL, NULL, A, S1.data(),
                                 S2.data(), found ? S0.data() : NULL, H0.data()) && (found || !added);
  double *slot = linCmtBhessSlot(wsp, idx, ncmt, oral0);
  for (size_t k = 0; ok && k < S2.size(); k++) slot[k] = S2[k] + (double)added*H0[k];
  wsp.hessHave[idx] = ok ? 1 : 2;
  wsp.hessCen[idx] = NAN;
  wsp.hessLast = idx;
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
  if (!IND(ind, doSS)) linCmtBhessSs(wsp, ind, op, ncmt, oral0, lcb.lc.trans_, RXS(rx, ndiff));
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

// Does the steady-state pass at ind->idx belong to record 1?  It runs at the record itself, or at the start or stop of
// its infusion.  Record 1 can also be the stop of record 0's, which has no steady state of its own (linCmtSsKind()).
static inline bool linCmtBsecond(rx_solving_options_ind *ind) {
  const int *ix = IND(ind, ix), raw = ix[1], idx = IND(ind, idx);
  if (linCmtSsKind(ind, 1) == 0) return false;
  if (idx < 2) return idx == 1;
  const linCmtDose d = linCmtDoseOf(ind, raw);
  const int now = ix[idx], start = d.ss.lagged ? linCmtFwdFind(ind, raw, d.cmt, d.whI, getDose(ind, raw)) : raw;
  return start >= 0 && d.whI != EVIDF_NORMAL && (now == start || now == linCmtFwdStopOf(ind, 1, start, d.whI));
}

// The record being solved.  A steady-state pass runs with ind->idx at the
// infusion's start or stop record; its result belongs to the dosing record,
// the one after ind->solvedIdx.  That is 0 for the first two records (and -1
// when an mtime() makes rxode2 run the first one again).
static inline int linCmtBrecord(rx_solving_options_ind *ind, int idx) {
  if (!IND(ind, doSS)) return idx;
  const int solved = IND(ind, solvedIdx);
  if (solved != 0) return solved + 1;
  const int n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : 1;
  return !linCmtDoseOf(ind, IND(ind, ix)[0]).ss.any || (n > 1 && linCmtBsecond(ind)) ? 1 : 0;
}

// The history of the solve before belongs to its parameters: start over.
static inline void linCmtBseqClear(linCmtBind &wsp, rx_solving_options_ind *ind) {
  std::fill(wsp.hessHave.begin(), wsp.hessHave.end(), (unsigned char)0);
  wsp.hessCur = -1;
  wsp.hessLast = -1;
  wsp.scanN = -1;
  wsp.hessUnsupported = -1;
  wsp.hessSs = -1;
  for (linCmtBind::iv_s &x : wsp.iv) x.have = x.off = x.haveAfter = 0;
  wsp.seqSolved = wsp.seqRec = -1;
  wsp.seqAt = NULL;
  wsp.rateIdx = -1;
  wsp.memoIdx = wsp.liteIdx = -1;
  wsp.ssRecIdx = -1;
  for (linCmtBind::ssRec_s &r : wsp.ssRec) r.state = 0;
  linCmtFwdForget(wsp.fwd);
  wsp.originSs = -1;
  const int w = IND(ind, linCmtOriginHistW);
  if (w <= 0) return;
  for (int i = 0; i < IND(ind, linCmtOriginHistCap); ++i) {
    IND(ind, linCmtOriginHist)[(size_t)i*w + w - 1] = 0.0;
  }
}

// Start over when rxode2's number of the subject's solve is another one than that of what is kept: the first thing a
// call does.  false: the call is no step of the solve -- rxode2 only looks at the rates of a steady state (number 0),
// evaluates them at a dose it pushed itself, which has no record (idx < 0), or answers a question (linCmtAsk).
static inline bool linCmtBsolveNo(linCmtBind &wsp, rx_solving_options_ind *ind) {
  if (_lcIndSolveNo != NULL) {
    const unsigned int no = _lcIndSolveNo(ind);
    if (no == 0) return false;
    if (no != wsp.solveNo) {
      wsp.solveNo = no;
      linCmtBseqClear(wsp, ind);
      linCmtBpubHess(wsp);
    }
  }
  return (IND(ind, idx) >= 0 || IND(ind, doSS)) && !wsp.asks;
}

// With an rxode2 that does not number the solves: has it started a new one since the last call?  It marks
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

// Are the amounts a and the infusion rates r those the running advance started from?  The rates tell an infusion
// started into empty compartments, which leaves the amounts as they are.
static inline bool linCmtBseqFrom(const linCmtBind &wsp, const double *a, const double *r, int m, int oral0) {
  for (int j = 0; j < m; ++j) {
    if (!linCmtSameBits(a[j], wsp.seqA[j])) return false;
  }
  return linCmtSameBits(r[0], wsp.seqRate[0]) && (!oral0 || linCmtSameBits(r[1], wsp.seqRate[1]));
}

// Does this call start a new advance?  One is known by its record, its
// steady-state stage and its start time; steady-state passes all start on the
// 0..ii clock, so there by what it starts from too.  An interval's
// advance and the steady state after it can agree in all of these.
static inline bool linCmtBseqStep(linCmtBind &wsp, rx_solving_options_ind *ind, int rec,
                                  const double *a, const double *r, int m, int oral0) {
  const bool ss = IND(ind, doSS);
  bool same = !(ss && wsp.seqNew) && rec == wsp.seqRec && IND(ind, linSS) == wsp.seqSs &&
    (int)IND(ind, doSS) == wsp.seqDoSS && linCmtSameBits(IND(ind, tprior), wsp.seqPrior);
  if (same && ss) same = linCmtBseqFrom(wsp, a, r, m, oral0);
  wsp.seqRec = rec;
  wsp.seqSs = IND(ind, linSS);
  wsp.seqDoSS = (int)IND(ind, doSS);
  wsp.seqPrior = IND(ind, tprior);
  if (!ss) wsp.seqTout = IND(ind, tout);  // the model moves it in a steady state
  wsp.seqAt = IND(ind, linCmtAlast);
  wsp.seqNew = false;
  std::copy(a, a + m, wsp.seqA);
  std::copy(r, r + 1 + oral0, wsp.seqRate);
  return !same;
}

// Is the model evaluated for an advance (its right-hand side or the Jacobian of that), not for its outputs?
static inline bool linCmtInRhs(rx_solving_options_ind *ind) {
  return IND(ind, _rxFlag) == 1 || IND(ind, _rxFlag) == 2;
}

// Has preSolve() started an advance since the last one noted here?
static inline bool linCmtBadvanceNew(const linCmtBind &wsp, rx_solving_options_ind *ind, bool ss) {
  if (ss) return wsp.seqNew;
  return IND(ind, linCmtAlast) != wsp.seqAt || !linCmtSameBits(IND(ind, tprior), wsp.seqPrior) ||
    !linCmtSameBits(IND(ind, tout), wsp.seqTout);
}

// Does the model's right-hand side (or its Jacobian) run outside an advance?  rxode2 evaluates it at a dose's own
// record too (the jumps of its event sensitivities, an infusion's phases of a steady state): the advance before is
// complete then, what it started from replaced by what it ended in, and preSolve() has started no other.
static inline bool linCmtBnoAdvance(const linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op,
                                    int idx, int m, int oral0) {
  const bool ss = IND(ind, doSS);
  if (!linCmtInRhs(ind) || (!ss && IND(ind, solvedIdx) >= idx)) return false;
  const double *a = IND(ind, linCmtAlast);
  if (a == NULL) return true; // before the solve's first
  if (_lcIndSolveNo == NULL && IND(ind, linCmtOriginIdx) == -1) return false; // linCmtBsolveInfer() sees it first
  if (linCmtBadvanceNew(wsp, ind, ss)) return false;
  return (ss && !wsp.seqDoSS) || !linCmtBseqFrom(wsp, a, getLinRate, m, oral0);
}

static inline void linCmtBrateAfterSet(linCmtBind &wsp, rx_solving_options_ind *ind,
                                       rx_solving_options *op, int idx, int oral0) {
  if (OPT(op, linCmtOriginMask) == 0) return;
  if ((int)wsp.iv.size() <= idx) wsp.iv.resize(idx + 1);
  const double *r = getLinRate;
  std::copy(r, r + 1 + oral0, wsp.iv[idx].after);
  wsp.iv[idx].haveAfter = 1;
}

// The calc_lhs pass of a first record that was advanced (a steady state); in
// the output pass, which looks the same, ind->linCmtAlast is NULL
static inline bool linCmtBseqFirst(const linCmtBind &wsp, rx_solving_options_ind *ind,
                                   int idx, int solved, bool lhs) {
  return lhs && idx == 0 && solved == 0 && wsp.seqRec == 0 &&
    IND(ind, linCmtAlast) != NULL;
}

// The same for an rxode2 without the number, at the first call that sees it.  The output pass (every record is solved
// then) starts none.  A reset as the second record looks like a new solve: what a steady state before it had is NA.
static void linCmtBsolveInfer(linCmtBind &wsp, rx_solving_options_ind *ind, int idx, bool start) {
  if (!linCmtBnewSolve(wsp, ind, idx, start)) return;
  linCmtBseqClear(wsp, ind);
  if (idx < 1 || !linCmtResetAt(ind, 1) || !linCmtDoseOf(ind, IND(ind, ix)[0]).ss.any) return;
  if (!wsp.hessHave.empty()) wsp.hessHave[0] = 2;
  if (!wsp.ssRec.empty()) wsp.ssRec[0].state = 2;
}

// Note where the solve is and, at its start or after a reset, that the next step continues none
static void linCmtBsolveStart(linCmtBind &wsp, rx_solving_options_ind *ind, int idx) {
  const int solved = max2(IND(ind, solvedIdx), 0), n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : 0;
  const bool start = IND(ind, linCmtOriginIdx) == -1, infer = _lcIndSolveNo == NULL;
  // the model runs on record 0 before anything is solved, with ind->solvedIdx 0 as after it
  const bool first = infer && (wsp.seqSolved < 0 || solved < wsp.seqSolved || (start && solved == 0 && n > 1));
  if (!first && !IND(ind, doSS) && IND(ind, solvedIdx) >= idx) return;
  if (infer) linCmtBsolveInfer(wsp, ind, idx, start);
  if (start) {
    IND(ind, linCmtOriginIdx) = -2;
    wsp.seqRec = -1;
    wsp.hessLast = -1;
  }
  wsp.seqSolved = solved;
}

// Follow rxode2 through the subject's solve, at every value call of a record
// it has not finished: an advance, or the calc_lhs pass after the record's own
// events (_rxFlag 11), whose rates the lag reads need later.  A record without
// that pass has the rates the next one's first advance sees.
static inline void linCmtBseqNote(linCmtBind &wsp, rx_solving_options_ind *ind,
                                  rx_solving_options *op, int idx, int m, int oral0) {
  const int solved = max2(IND(ind, solvedIdx), 0);
  const bool lhs = IND(ind, _rxFlag) == 11;
  const bool first = linCmtBseqFirst(wsp, ind, idx, solved, lhs);
  if (!first && !IND(ind, doSS) && IND(ind, solvedIdx) >= idx) return;
  linCmtBsolveStart(wsp, ind, idx);
  if (lhs) {
    linCmtBrateAfterSet(wsp, ind, op, idx, oral0);
    return;
  }
  const double *a = IND(ind, linCmtAlast) == NULL ? getAdvan(solved) : IND(ind, linCmtAlast);
  wsp.sameStep = !linCmtBseqStep(wsp, ind, linCmtBrecord(ind, idx), a, getLinRate, m, oral0);
  if (!wsp.sameStep && !IND(ind, doSS) && !(solved < (int)wsp.iv.size() && wsp.iv[solved].haveAfter)) {
    linCmtBrateAfterSet(wsp, ind, op, solved, oral0);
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

// A row linCmtB() solves, called with the kernel state set for the row and
// before the Jacobian (a steady-state re-solve may overwrite the prior
// amounts).  ad: the row takes the AD Jacobian path.  The prior Hessians are
// those of the last step taken: the solver always advances from the most recent
// state -- record by record (in place, so the buffer pointer does not say which
// step wrote it) and through same-time records it copies forward -- exactly as
// the Jacobian it carries.  None yet in this solve or since a reset: the
// parameter-free initial conditions.  The calls that solve a steady state take no
// such step (linCmtBhessSs()).
static inline bool linCmtBhessStep(linB_t &lcb, linCmtBind &wsp, rx_solve *rx,
                                   rx_solving_options_ind *ind,
                                   rx_solving_options *op, int ncmt, int oral0, bool ad,
                                   Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta) {
  if (!linCmtHessOn(lcb, rx)) return false;
  const int idx = wsp.seqRec;  // the record, which a steady-state pass's ind->idx need not be
  const bool ss = IND(ind, doSS) || IND(ind, linSS) != linCmtNormal;
  if (wsp.hessUnsupported < 0) {
    wsp.hessUnsupported = linCmtSecondOrderUnsupported(ind, op, false);
  }
  if (!ss || idx != wsp.hessSs) linCmtBhessSs(wsp, ind, op, ncmt, oral0, lcb.lc.trans_, RXS(rx, ndiff));
  double *slot = linCmtBhessSlot(wsp, idx, ncmt, oral0);
  linCmtBhessTheta(wsp, theta);
  const bool ok = ad && linCmtSensIsAD(RXS(rx, sensType)) && !wsp.hessUnsupported;
  if (ok && ss) {
    wsp.hessSs = idx;
    wsp.hessCur = -1;
    return false;
  }
  if (!ok || !(wsp.sameStep ? wsp.hessFrom != -3 : linCmtBhessEntry(wsp, ind, op, idx, ncmt, oral0))) {
    wsp.hessHave[idx] = 2; // NA, and so is anything inheriting from it
    wsp.hessCur = -1;
    if (ok) wsp.hessLast = idx;
    return false;
  }
  const int m = ncmt + oral0, n = 2*ncmt + oral0;
  Eigen::Matrix<double, Eigen::Dynamic, 1> th0 = theta;
  // the pass's value and Jacobian land in the row's fx / J: the first-order pass reads them
  lcb.lc.linCmtFwdHess(th0, linCmtBhessPrev(wsp), true, lcb.fx, lcb.J, slot, slot + (size_t)m*n*n);
  wsp.hessHave[idx] = 1;
  wsp.hessCen[idx] = lcb.fx(oral0);
  wsp.hessCur = idx;
  wsp.hessLast = idx;
  return true;
}

// What the records between the previous tape row (record from) and this one (to) leave of each amount
// (linCmtWalkShares()), as lck::Rec::drop, the share removed.  Everything added (doses, replaced values) is the row's
// dose: before - (1 - drop) after.  false: a record that is not known.
static inline bool linCmtTapeDrop(rx_solving_options_ind *ind, rx_solving_options *op, int from, int to, int n,
                                  lck::Rec &rec) {
  double keep[lck::TAPE_N] = {1.0, 1.0, 1.0, 1.0};
  if (!linCmtWalkShares(ind, op, from, to - 1, to, n, evTold, [&](int c, double k) {
        if (c < 0) std::fill(keep, keep + lck::TAPE_N, 0.0);
        else keep[c] *= k;
      })) {
    return false;
  }
  for (int c = 0; c < n; ++c) rec.drop[c] = 1.0 - keep[c];
  return true;
}

// A stage of a steady state's solution (linCmtStan::etaSsStage) as one of the tape, with the bolus amt at its start
static inline lck::Stage linCmtTapeStage(const lcSsStage &st, int oral0, double amt) {
  return lck::Stage{st.dt, {oral0 ? st.rate[0] : 0.0, st.rate[oral0]}, amt};
}

// Does the tape record k give the amounts the solve had right behind its record (after), from those the record found
// (before, read for an added one)?  Not where rxode2 iterated and stopped before it was a steady state, nor with a step
// back in time (an infusion with an f() below zero).
static inline bool linCmtTapeSsForward(const lck::Rec &k) {
  const auto ahead = [](const std::vector<lck::Stage> &v) {
    return std::all_of(v.begin(), v.end(), [](const lck::Stage &s) { return s.dt >= 0.0; });
  };
  if (k.cyc.empty() && k.ss == 2 && k.tinf < 0.0) return false;
  return ahead(k.lead) && ahead(k.cyc) && ahead(k.tail);
}
static inline bool linCmtTapeSsSame(const lck::Rec &k, const double *th, const double *before, const double *after,
                                    int n, int oral0, int trans) {
  if (!linCmtTapeSsForward(k)) return false;
  lck::Disp<double> dp;
  lck::makeDisp(dp, lck::adjMicroD((n - oral0), oral0, trans, th, k.off));
  double y[lck::MS] = {0.0};
  std::copy(before, before + n, y);
  lck::recStart(dp, k, y);
  double in = std::fabs(k.amt);
  for (int i = 0; i < n; ++i) in += std::fabs(before[i]);
  for (const lck::Stage &s : k.cyc) in += std::fabs(s.d) + (std::fabs(s.b[0]) + std::fabs(s.b[1]))*s.dt;
  return linCmtFwdSame(Eigen::Map<LinCmtDoseFwd::Vec>(y, n), after, true, in);
}

// The fields of a steady state's tape record that its closed form reads, from its first stage s
static inline void linCmtTapeSsClosed(const stan::math::linCmtStan::etaSs &ss, const lcSsStage &s, int oral0,
                                      lck::Rec &k) {
  const bool bolus = ss.cmt >= 0;
  k.ss = bolus ? 1 : s.type == linCmtSsInf8 ? 3 : 2;
  k.tau = s.tau; k.off = s.off;
  if (bolus) {
    k.cmt = ss.cmt;
    k.amt = ss.amt;
    return;
  }
  k.tinf = s.var;
  k.rd = oral0 ? s.rate[0] : 0.0;
  k.rc = k.rd != 0.0 ? 0.0 : s.rate[oral0];  // the closed form of a depot infusion has no central rate
}

// The stages behind a closed form lead to a dose that follows after a lag.  The first one of a bolus starts with the
// dose that the closed form (the state right after it) has already
static inline void linCmtTapeSsLag(const stan::math::linCmtStan::etaSs &ss, int oral0, lck::Rec &k) {
  for (size_t i = ss.cmt >= 0 ? 0 : 1; i < ss.seq.size(); ++i) {
    if (ss.seq[i].dt > 0.0) k.tail.push_back(linCmtTapeStage(ss.seq[i], oral0, i == 0 ? 0.0 : k.amt));
  }
}

// An iterated steady state (ss, or the cycles made of one that stopped early): the cycle as it was made, the stages
// after it, and the dose of the record itself
static inline bool linCmtTapeSsIterated(const stan::math::linCmtStan::etaSs &ss, int oral0, bool lagged,
                                        lck::Rec &k) {
  if (ss.cycle.size() > (size_t)lck::CYC_N) return false;
  const bool bolus = ss.cmt >= 0;
  const auto put = [&](const lcSsSeq &from, std::vector<lck::Stage> &to) {
    to.clear();
    for (const lcSsStage &st : from) to.push_back(linCmtTapeStage(st, oral0, st.dose && bolus ? k.amt : 0.0));
  };
  k.tau = linCmtSsLength(ss.cycle);
  k.reps = ss.reps;
  put(ss.lead, k.lead);
  put(ss.cycle, k.cyc);
  put(ss.seq, k.tail);
  if (bolus && !lagged) k.tail.push_back(lck::Stage{0.0, {0.0, 0.0}, k.amt});
  return true;
}

// Record idx's steady state, from the one record of it (linCmtBssClose()), as a tape record of no length: its closed
// form, or the cycle rxode2 iterated, then the way to the record where its dose follows after a lag.  th: the
// parameters of its solves.  false: not known.
static inline bool linCmtTapeSsRec(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int idx,
                                   int oral0, lck::Rec &k, const double *&th) {
  const lcSsFlag flag = linCmtDoseOf(ind, IND(ind, ix)[idx]).ss;
  if (idx >= (int)wsp.ssRec.size() || wsp.ssRec[idx].state == 0) return false;
  if (!linCmtBssClose(wsp.ssRec[idx], ind, op, idx)) return false;
  const linCmtBind::ssRec_s &rec = wsp.ssRec[idx];
  const stan::math::linCmtStan::etaSs &ss = rec.ss;
  if (ss.cycle.empty() && ss.seq.empty()) return false;
  const lcSsStage &s = ss.cycle.empty() ? ss.seq[0] : ss.cycle[0];
  th = s.th;
  linCmtTapeSsClosed(ss, s, oral0, k);
  k.carry = flag.adds;  // ss = 2: added to the amounts the record found
  if (rec.state == 2 && k.ss != 3) return linCmtTapeSsIterated(ss, oral0, flag.lagged, k);
  if (flag.lagged) linCmtTapeSsLag(ss, oral0, k);
  return true;
}

static inline void linCmtTapeAdd(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int n,
                                 lck::TapeRow &w) {
  if (!wsp.tape.empty() && !linCmtTapeDrop(ind, op, wsp.tape.back().idx, w.idx, n, w.rec)) wsp.tapeBad = 1;
  wsp.tape.push_back(w);
}

// The iteration stopped before it was a steady state: the cycles it made (linCmtSsMade()) in the place of the periodic
// state in k.  false: they do not give the amounts of the row w either
static bool linCmtTapeSsMade(linCmtBind &wsp, rx_solving_options_ind *ind, const lck::TapeRow &w, const double *th,
                             int n, int oral0, lck::Rec &k) {
  if (wsp.ssRec[w.idx].state != 2) return false;
  stan::math::linCmtStan::etaSs made;
  double A0[4];
  return linCmtSsMade(wsp.ssRec[w.idx], n, A0, A0, NULL, made) &&
    linCmtTapeSsIterated(made, oral0, linCmtDoseOf(ind, IND(ind, ix)[w.idx]).ss.lagged, k) &&
    linCmtTapeSsSame(k, th, w.before, w.after, n, oral0, wsp.tapeTrans);
}

// The amounts of the solve before and behind the steady-state record of row w.  Before: those at the end of its
// interval (own: it has a row), else the previous record's or the initial ones
static inline void linCmtTapeSsFound(const linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op,
                                     bool own, int n, lck::TapeRow &w) {
  const double *b = own ? wsp.tape.back().after : w.idx > 0 ? getAdvan(w.idx - 1) : NULL, *a = getAdvan(w.idx);
  for (int i = 0; i < n; ++i) w.before[i] = b != NULL ? b[i] : linCmtOriginIni0(ind, op, i);
  std::copy(a, a + n, w.after);
}

// The row of a steady-state record, written once the next solve starts: no interval (dt = 0), its end the amounts the
// solve had right behind the record, so an observation at the dose's time reads it.  It replaces the record's own row
// (the advance to the dose) for ss = 1 and follows it where the amounts the record found matter. Records at its time
// act in the order of the solve: those behind it belong to the next row; those before a carried one (without an own
// row) get a row of no length that ends with the solve's amounts before the steady state.
static inline void linCmtTapeSsRow(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int n,
                                   int oral0) {
  lck::TapeRow w = lck::TapeRow();
  lck::Rec k = lck::Rec();
  w.idx = wsp.tapeSs;
  wsp.tapeSs = -1;
  const double *th = NULL;
  if (!linCmtTapeSsRec(wsp, ind, op, w.idx, oral0, k, th)) { wsp.tapeBad = 1; return; }
  const bool own = !wsp.tape.empty() && wsp.tape.back().idx == w.idx;
  linCmtTapeSsFound(wsp, ind, op, own, n, w);
  if (!linCmtTapeSsSame(k, th, w.before, w.after, n, oral0, wsp.tapeTrans) &&
      !linCmtTapeSsMade(wsp, ind, w, th, n, oral0, k)) {
    wsp.tapeBad = 1;
  }
  const bool keeps = k.carry || k.reps > 0;
  if (keeps && !own) {
    lck::TapeRow f = w;
    std::copy(w.before, w.before + n, f.after);
    linCmtTapeAdd(wsp, ind, op, n, f);
  }
  w.rec = k;
  while (!keeps && !wsp.tape.empty() && wsp.tape.back().idx == w.idx) wsp.tape.pop_back();
  wsp.tape.push_back(w);
}

// One tape row per step of the solve: the amounts on entry, the interval and the rates; a row solved again keeps what
// it dropped the first time.  A record takes one step for each piece between the doses rxode2 pushed into its
// interval (a steady state's, after a lag), and each has its own row.  The solves of a steady-state dose have no row
// of their own (linCmtTapeSsRow()).  Nor has a reset record: nothing of the interval up to it is left, and with
// cmt(0) rxode2 calls again there for the initial amounts; the next row drops what was there.
static inline void linCmtTapeStep(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int idx,
                                  double _t, const double *a, const double *r, int n, int oral0) {
  if (!wsp.tapeOn) return;
  wsp.tapeSkip = 1;
  if (wsp.sameStep) return;
  const int at = wsp.seqRec;  // the record, which a steady-state pass's ind->idx need not be
  if (wsp.tapeSs >= 0 && wsp.tapeSs != at) linCmtTapeSsRow(wsp, ind, op, n, oral0);
  if (IND(ind, doSS)) wsp.tapeSs = at;
  if (wsp.tapeSs == at || (idx >= 0 && linCmtResetAt(ind, idx))) return;
  wsp.tapeSkip = 0;
  lck::TapeRow w = lck::TapeRow();
  w.idx = idx;
  w.rec.dt = _t - IND(ind, tprior);
  w.rec.rd = oral0 ? r[0] : 0.0;
  w.rec.rc = r[oral0];
  w.rec.off = linCmtOffMask(ind, op, oral0);
  std::copy(a, a + n, w.before);
  const bool again = !wsp.tape.empty() && wsp.tape.back().idx == idx &&
    (wsp.tape.back().rec.ss != 0 || linCmtSameBits(IND(ind, tprior), wsp.tapeFrom));
  wsp.tapeFrom = IND(ind, tprior);
  if (!again) { linCmtTapeAdd(wsp, ind, op, n, w); return; }
  std::copy(wsp.tape.back().rec.drop, wsp.tape.back().rec.drop + lck::TAPE_N, w.rec.drop);
  wsp.tape.back() = w;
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
static inline bool linCmtTapeAmounts(const linCmtBind &wsp) {
  return wsp.tapeOn == 2 || (wsp.tapeOn && linCmtTapeValue);
}

// The compartments turned off over the interval that ends at ind->idx.  rxode2's ind->on is as of where the
// solve is now: after the record's own events, or after the last record in the output passes.  So a record the
// solve has advanced to reads what that advance had; the advance itself, and a steady state, read ind->on.
static inline int linCmtBoff(const linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op,
                             int oral0) {
  const int idx = IND(ind, idx);
  const bool kept = !IND(ind, doSS) && IND(ind, linSS) == linCmtNormal && idx >= 0 && idx < (int)wsp.iv.size() &&
    wsp.iv[idx].off;
  return kept ? wsp.iv[idx].off - 1 : linCmtOffMask(ind, op, oral0);
}

// An advance: the turned-off compartments of the kernel, and what is read after the interval (linCmtBind::iv).
static inline void linCmtBadvanceKeep(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op,
                                      stan::math::linCmtStan &lc, int idx, int oral0, const double *r,
                                      const Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta) {
  lc.off_ = linCmtOffMask(ind, op, oral0);
  if (IND(ind, doSS) || IND(ind, linSS) != linCmtNormal || idx < 0) return;
  if ((int)wsp.iv.size() <= idx) wsp.iv.resize(idx + 1);
  linCmtBind::iv_s &x = wsp.iv[idx];
  x.off = (unsigned char)(1 + lc.off_);
  if (IND(ind, linCmtHparIndex) >= -1) return;
  x.have = 1;
  std::fill(std::copy(theta.data(), theta.data() + theta.size(), x.th), x.th + 7, 0.0);
  x.rate[0] = r[0];
  x.rate[1] = oral0 ? r[1] : 0.0;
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
    wsp.ssRecIdx = -1;
    double *acur = getAdvan(idx);
    lcb.lc.restoreJacTo(acur, lcb.J);
    lcb.lc.restoreFxTo(acur, lcb.fx);
    linCmtBhessRestore(lcb, rx, ind, op, wsp, idx, ncmt, oral0, theta);
    return;
  }
  lcBump(linCmtValCompN);
  const double dt = IND(ind, doSS) ? (IND(ind, tout) - IND(ind, tprior)) : (_t - IND(ind, tprior));
  lcb.lc.setDt(dt);
  // a repeated read of this step is recorded already
  if (wsp.tapeOn) wsp.tapeTrans = lcb.lc.trans_;
  linCmtTapeStep(wsp, ind, op, idx, _t, a, r, ncmt + oral0, oral0);
  if (!wsp.sameStep) linCmtBssRecord(lcb.lc, wsp, ind, wsp.seqRec, dt, a, r, oral0, lcb.lc.off_, theta);
  linCmtBadvanceKeep(wsp, ind, op, lcb.lc, idx, oral0, r, theta);
  bool adRow = RXS(rx, ndiff) != 0 && IND(ind, linCmtHparIndex) < -1;
  const bool hessDone = linCmtBhessStep(lcb, wsp, rx, ind, op, ncmt, oral0, adRow, theta);
  if (adRow && linCmtTapeAmounts(wsp)) {  // nothing reads the row's derivatives: the sweep gives them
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
  wsp.ssRecIdx = -1;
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
                             int ncmt, int oral0, int trans, double dt, bool origins, int ndiff) {
  if (!IND(ind, doSS)) linCmtOriginSsDone(ind, op, ncmt, oral0, lcb.lc.trans_, ndiff);
  if (IND(ind, doSS) || IND(ind, solvedIdx) < idx) {
    if (linCmtBeforeReset(ind, idx)) return;
    // trueTheta(thetaSens) is what linCmtBsolveRow() just advanced the
    // amounts with, H perturbation and ndiff masking included, so the rows
    // stay in step with them on every pass -- an H-optimization probe solve
    // included, which is a genuine solve of its own (iniSubject() runs
    // before it) and must not be left without a decomposition.
    // trueTheta() takes a Matrix, and thetaSens is a Map over lcb's buffer.
    Eigen::Matrix<double, Eigen::Dynamic, 1> tsOrig = thetaSens;
    if (linCmtFwdRuns(ind, op, ncmt + oral0)) {
      const LinCmtFwdIv v{idx, IND(ind, tprior), dt, a, r, lcb.fx};
      linCmtFwdRow(linCmtBindGet(ind), lcb.lc, ind, op, v, lcb.lc.trueTheta(tsOrig), ncmt, oral0, trans);
      if (!origins && (OPT(op, linCmtOriginMask) >> 8) != 0) { IND(ind, linCmtOriginIdx) = idx; return; }
    }
    linCmtOriginAdvance(lcb.lc, ind, op, a, lcb.fx, r,
                        lcb.lc.trueTheta(tsOrig), ncmt, oral0, trans, ndiff);
  } else {
    // A restored row advances nothing, but the FIRST record of a subject
    // only ever restores -- its amounts are still the initial conditions --
    // and the output pass has no other way to learn that its decomposition
    // is a real, empty one.  Cache it once; a later restore of an index the
    // solve has already moved past must not overwrite what it recorded.
    int mOrig = ncmt + oral0;
    double *slot = (mOrig > 0 && mOrig <= RX_LINCMT_ORIGIN_MAX) ?
      linCmtOriginSlot(ind, idx,
                       RX_LINCMT_ORIGIN_SLOTW(mOrig, linCmtLagBlocks(OPT(op, linCmtLagMask), mOrig)), 1) : NULL;
    if (slot != NULL &&
        slot[RX_LINCMT_ORIGIN_SLOTW(mOrig, linCmtLagBlocks(OPT(op, linCmtLagMask), mOrig)) - 1] == 0.0) {
      // the entry state, as the rows: the identity before any advance
      const linCmtBind &b = linCmtBindGet(ind);
      double P[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX], lj[RX_LINCMT_LAGJ_MAX] = {0};
      if (IND(ind, linCmtOriginSeeded) == 0) {
        linCmtOriginPident(P);
      } else {
        memcpy(P, b.originP, sizeof(P));
        memcpy(lj, b.lagJ, sizeof(lj));
      }
      // lagMixed -1: this slot is written once and kept across solves, so the read decides
      // from the initial amounts then
      linCmtOriginCacheRow(ind, idx, mOrig, IND(ind, linCmtOrigin), P,
                           IND(ind, linCmtOriginSeeded), lj,
                           linCmtLagBlocks(OPT(op, linCmtLagMask), mOrig), -1, b.vary);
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
  linCmtBssKeep(lcb, wsp, ind, idx);
  if (OPT(op, linCmtOriginMask) != 0 && IND(ind, _rxFlag) != 11) {
    // the per-origin rows are for a model that reads them or the lag; one without any derivative flag may
    const int nd = RXS(rx, ndiff);
    linCmtBoriginRow(lcb, ind, op, idx, a, r, thetaSens, ncmt, oral0, trans, _t - IND(ind, tprior),
                     (nd & diffOrigin) != 0 || (nd & (diffHess - 1)) == 0, RXS(rx, ndiff));
  }
  lcb.jgStale = true;
  double val = lcb.lc.adjustF(lcb.fx, theta, IND(ind, linCmtHV));
  // fx/J are fresh for this row; no lazy restore may overwrite them
  wsp.liteIdx = -1;
  linCmtBmemoStore(lcb, wsp, ind, idx, _t, p1, v1, p2, p3, p4, p5, ka, val);
  return val;
}

// A call that is no step of the solve (linCmtBsolveNo(), linCmtBnoAdvance()) changes nothing.  A read of the row
// standing in the thread slot is answered from it, the value with the concentration of the amounts just solved, and
// any other read, which would need a step, with NA.
static LINCMT_NOINLINE double linCmtBlook(linB_t &lcb, const linCmtBind &wsp, rx_solve *rx,
                                          rx_solving_options_ind *ind, int ncmt, int oral0,
                                          int which1, int which2, int trans, double p1, double v1, double p2,
                                          double p3, double p4, double p5, double ka) {
  double out;
  if (lcb.lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff)) && linCmtBread(lcb, which1, which2, &out)) return out;
  if (which1 != -1 || which2 != -1) return NA_REAL;
  Eigen::Matrix<double, Eigen::Dynamic, 1> th(2*ncmt + oral0);
  if (!linCmtFillTheta(th, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka)) return NA_REAL;
  // of a finished record its own amount; no advance yet, or none since a reset: the initial one
  const int idx = IND(ind, idx);
  const double *save = IND(ind, linCmtSave);
  rx_solving_options *op = RXS(rx, op);
  if (idx >= 0 && !IND(ind, doSS) && IND(ind, solvedIdx) >= idx) save = getAdvan(idx);
  const bool ini = wsp.seqRec < 0 || IND(ind, linCmtOriginIdx) == -1;
  const double a = ini ? linCmtOriginIni0(ind, op, oral0) : save[oral0];
  if (lcb.lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff))) return a / lcb.lc.getVc(th);
  return a / stan::math::linCmtStan(ncmt, oral0, trans, true, linCmtNormal, 0).getVc(th);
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
  if (linCmtBnoAdvance(wsp, ind, op, idx, ncmt + oral0, oral0)) {
    return linCmtBlook(lcb, wsp, rx, ind, ncmt, oral0, which1, which2, trans, p1, v1, p2, p3, p4, p5, ka);
  }
  linCmtBseqNote(wsp, ind, op, idx, ncmt + oral0, oral0);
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

static inline void linCmtBsawThread(int _tid) {
  // Diagnostic only (linCmtBThreads()).  The plain read in front of the
  // atomic matters: this is on the entry of a function a FOCEi fit calls
  // upwards of a million times per objective evaluation, and the only
  // transition is 0 -> 1, so a racy read costs at worst one redundant
  // store and never a wrong answer.
  if (_tid < RX_LINCMTB_THREAD_SEEN && !linCmtBThreadSeen[_tid]) {
#pragma omp atomic write
    linCmtBThreadSeen[_tid] = 1;
  }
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
  const bool step = linCmtBsolveNo(wsp, ind);
  // second-order reads come first: a model makes dozens per row, they need no thread slot and change nothing
  if (which1 == -20 || which1 == -21) {
    return linCmtBhessRead(wsp, ncmt, oral0, which1, which2);
  }
  int _tid = lcIndThread(ind, (int)__linCmtB.size());
  linB_t &lcb = __linCmtB[_tid];
  if (!step) {
    return linCmtBlook(lcb, wsp, rx, ind, ncmt, oral0, which1, which2, trans, p1, v1, p2, p3, p4, p5, ka);
  }
  lcb.lc.off_ = linCmtBoff(wsp, ind, RXS(rx, op), oral0);
  linCmtBsawThread(_tid);
  if (which1 <= -29 && which1 >= -39) {
    return linCmtBetaSentinel(rx, ind, wsp, _t, ncmt, oral0, which1, which2, trans,
                              p1, v1, p2, p3, p4, p5, ka);
  }
  int idx = IND(ind, idx);
  wsp.sameStep = false;
  if (which1 == -1 && which2 == -1 &&
      lcb.lc.isSame(ncmt, oral0, trans, RXS(rx, ndiff))) {
    // Last-row value memo: the generated model executes this value call
    // many times per row (compute phase and restore path alike); a repeat
    // with an identical key returns the cached result with J/Jg/fx left
    // standing for the reads.  The key covers every input the value
    // depends on; a reshape invalidates it (linCmtBsetModel), and after a
    // sentinel (linCmtBquery) the value is solved again as the same step.
    // Doubles compare bitwise: rxode2 leaves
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
        if (OPT(op, linCmtOriginMask) != 0) linCmtBseqNote(wsp, ind, op, idx, ncmt + oral0, oral0);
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
// The reads are for the model's output: in an ODE's right-hand side, which runs many times between two records, they
// are NA.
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
// new pass (each record advances once per pass).  A steady-state record
// replays the kernel calls that solved it (linCmtBetaSsStep), added to the
// carried state when it is an added steady state (ss = 2).  Reads are NA for
// subjects whose doses take paths this does not follow: a steady state solved
// without a closed form, a modeled lag, rate or duration, and a modeled F on
// an infusion or on a multiply.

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

// The carry's reads (which1 = -33 .. -36), NA once it is not valid, and in a right-hand side: the carry takes one step
// per record.
static inline double linCmtBetaRead(const linCmtBind &wsp, rx_solving_options_ind *ind, int m, int which1,
                                    int which2) {
  const int E = wsp.etaE;
  if (!wsp.etaValid || which2 < 0 || linCmtInRhs(ind)) return NA_REAL;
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

// The interval the solve advanced to record idx, or NULL when there is no
// carry to attribute (none, invalid, a zero interval, unknown).  added: it is
// followed by an added steady state, which needs it.
static inline const linCmtBind::iv_s *linCmtBetaSolveIv(linCmtBind &wsp, int idx, double dt, int nE, bool added) {
  if (nE <= 0 || !wsp.etaValid || dt == 0.0 || idx < 0) return NULL;
  if (idx < (int)wsp.iv.size() && wsp.iv[idx].have) return &wsp.iv[idx];
  if (added) wsp.etaValid = 0;
  return NULL;
}

// A row's parameters and local parameter model.
struct lcEtaModel {
  Eigen::Matrix<double, -1, 1> th;
  const double *G, *GG;
};

// The covariates rxode2 solves an interval with (_lcOpLocf): those of the record at its end (nocb), of the
// one before it (locf), a mean of the two (linear, midpoint), or not told.
enum { linCmtCovNext = 0, linCmtCovLast = 1, linCmtCovMean = 2, linCmtCovUnknown = 3 };
static inline int linCmtCovKind(rx_solving_options *op) {
  return _lcOpLocf != NULL ? _lcOpLocf(op) : linCmtCovUnknown;
}

// The previous row's local model, and is it this row's too?  Equal parameters can have other derivatives
// (cl = tv + eta * WT at eta = 0).
static inline bool linCmtBetaPrevIsCur(const linCmtBind &wsp, const lcEtaModel &cur) {
  const size_t E = wsp.etaE;
  return linCmtSameBitsN(cur.th.data(), wsp.etaPprev, (int)cur.th.size()) &&
    std::equal(cur.G, cur.G + 7*E, wsp.etaGprev.begin()) && std::equal(cur.GG, cur.GG + 7*E*E, wsp.etaGGprev.begin());
}

// Can the parameters of a kernel call be told to be this row's (isCur) or the previous one's (isPrev)?
static inline bool linCmtBetaTold(const linCmtBind &wsp, const lcEtaModel &cur, int kind, bool isCur, bool isPrev) {
  if (!isCur && !isPrev) return false;
  if (kind != linCmtCovMean && !(kind == linCmtCovUnknown && isCur && isPrev)) return true;
  return wsp.etaHavePrev == 0 || linCmtBetaPrevIsCur(wsp, cur);
}

// The local model of a kernel call that used the parameters sth (NULL: this row's) with the covariates kind:
// this row's or the previous row's; invalid when it is not known to be one's.
static inline lcEtaModel linCmtBetaPick(linCmtBind &wsp, const double *sth, const lcEtaModel &cur, int kind) {
  const int n = (int)cur.th.size();
  if (sth == NULL) return cur;
  const bool isCur = linCmtSameBitsN(sth, cur.th.data(), n);
  const bool isPrev = wsp.etaHavePrev != 0 && linCmtSameBitsN(sth, wsp.etaPprev, n);
  if (!linCmtBetaTold(wsp, cur, kind, isCur, isPrev)) {
    wsp.etaValid = 0; // parameters the carry cannot attribute
    return cur;
  }
  if (isCur && !(isPrev && kind == linCmtCovLast)) return cur;
  lcEtaModel prev = {cur.th, wsp.etaGprev.data(), wsp.etaGGprev.data()};
  for (int i = 0; i < n; i++) prev.th(i) = wsp.etaPprev[i];
  return prev;
}

// Whether the row's F on linear compartment c has an eta derivative.
static inline bool linCmtBetaAnyF(const linCmtBind &wsp, int c, int nE) {
  const int E = wsp.etaE;
  for (int a = 0; a < nE; a++) {
    if (wsp.etaF1[c*E + a] != 0.0) return true;
    for (int b = 0; b < nE; b++) {
      if (wsp.etaF2[(c*E + a)*E + b] != 0.0) return true;
    }
  }
  return false;
}

// S1, S2: the eta derivatives of x+ = keep x + d from those of x and of F (F1, F2); dk = d keep / dF, df = d x+ / dF
static inline void linCmtBetaMap(double *S1, double *S2, const double *F1, const double *F2, int nE, int E, double keep,
                                 double dk, double df) {
  for (int a = 0; a < nE; a++) {
    for (int b = 0; b < nE; b++) S2[a*E + b] = keep*S2[a*E + b] + df*F2[a*E + b] + dk*(F1[a]*S1[b] + F1[b]*S1[a]);
  }
  for (int a = 0; a < nE; a++) S1[a] = keep*S1[a] + df*F1[a];
}

// The dose record on this row, applied after its step: x+ = keep x + d of its compartment (lck::doseMap()) with F(eta).
// x: the amounts before it (first: the initial ones, nothing is before the record).  Not followed (invalid): a modeled
// F on an infusion, and a multiply with a modeled input whose F rxode2 does not tell.
static inline void linCmtBetaEvent(linCmtBind &wsp, rx_solving_options_ind *ind,
                                   rx_solving_options *op, int idx, int m, int nE, bool first, double *x) {
  if (idx < 0) return;
  if (first) linCmtOriginIni(ind, op, m, x);
  const int E = wsp.etaE;
  const lck::DoseRec r = linCmtEvent(ind, op, idx, linCmtDoseOf(ind, IND(ind, ix)[idx], OPT(op, linOffset)), m);
  if (r.type < 0 || r.type == lck::DoseRec::RESET) return;
  const int c = r.cmt;
  const bool anyF = linCmtBetaAnyF(wsp, c, nE), mult = r.type == lck::DoseRec::MULT;
  const bool inf = r.type >= lck::DoseRec::FIXED_RATE && r.type <= lck::DoseRec::STOP, told = !std::isnan(r.f);
  const bool modeled = anyF || (OPT(op, linCmtOriginMask) & (1 << c)) != 0;
  if ((inf && anyF) || (mult && !told && modeled)) wsp.etaValid = 0;
  double keep, d, keep0, d0;
  lck::doseMap(r, 0.0, keep0, d0);
  lck::doseMap(r, 1.0, keep, d);
  const double dk = keep - keep0, df = dk*x[c] + d - d0;  // by F, in which both are linear
  keep = keep0 + dk*(told ? r.f : 1.0);
  linCmtBetaMap(&wsp.etaS1[c*E], &wsp.etaS2[c*E*E], &wsp.etaF1[c*E], &wsp.etaF2[c*E*E], nE, E, keep, dk, df);
}

// True when the row, time, parameters, inputs and what is known of the row's steady state equal the last advance's.
// Otherwise the signature is stored for the next call.
static inline bool linCmtBetaRepeats(linCmtBind &wsp, int idx, double _t, double p1, double v1,
                                     double p2, double p3, double p4, double p5, double ka) {
  std::vector<double> &sig = wsp.etaScratch;
  sig.assign({(double)idx, _t, p1, v1, p2, p3, p4, p5, ka, (double)wsp.etaOrder, (double)wsp.etaE});
  if (idx >= 0 && idx < (int)wsp.ssRec.size()) {
    const linCmtBind::ssRec_s &rec = wsp.ssRec[idx];
    sig.insert(sig.end(), {(double)rec.state, rec.end[0], rec.end[1]});
  }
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
    wsp.etaScan = linCmtSecondOrderUnsupported(ind, op, true);
    if (wsp.etaScan) wsp.etaValid = 0;
  }
}

// The interval step of the carry: from record `from` over dt (An, S1n, S2n).
static inline void linCmtBetaInterval(stan::math::linCmtStan &lc, linCmtBind &wsp,
                                      rx_solving_options_ind *ind, rx_solving_options *op,
                                      int idx, int from, double dt, int nE, bool added, const lcEtaModel &cur,
                                      double *An, std::vector<double> &S1n, std::vector<double> &S2n) {
  const linCmtBind::iv_s *iv = linCmtBetaSolveIv(wsp, idx, dt, nE, added);
  const lcEtaModel md = linCmtBetaPick(wsp, iv == NULL ? NULL : iv->th, cur, linCmtCovKind(op));
  if (!wsp.etaValid) return;
  // turned off as the solve had it over this interval (a steady state's stages set their own)
  lc.off_ = iv != NULL ? iv->off - 1 : 0;
  lc.setRate(const_cast<double*>(iv != NULL ? iv->rate : linCmtBcarryRate(ind, op, idx)));
  lc.setDt(dt);
  lc.linCmtEtaStep(md.th, getAdvan(from), nE, wsp.etaE, md.G, md.GG,
                   wsp.etaS1.data(), wsp.etaS2.data(), An, S1n.data(), S2n.data(), wsp.etaOrder);
}

// The eta gradient R1 and Hessian R2 of a steady-state record's amount
// relative to the solved one (F*amt); empty without a modeled F.  A modeled F
// on an infusion changes its rate or duration: not followed (invalid).
static inline void linCmtBetaSsRatio(linCmtBind &wsp, rx_solving_options_ind *ind,
                                     rx_solving_options *op, int idx, int m, int nE,
                                     const stan::math::linCmtStan::etaSs &ss,
                                     std::vector<double> &R1, std::vector<double> &R2) {
  const int E = wsp.etaE;
  const int c = linCmtDoseOf(ind, IND(ind, ix)[idx], OPT(op, linOffset)).cmt;
  if (c < 0 || c >= m || !linCmtBetaAnyF(wsp, c, nE)) return;
  const double amt = getDose(ind, IND(ind, ix)[idx]);
  const double f = amt != 0.0 ? ss.amt/amt : 0.0;
  if (ss.cmt < 0 || f == 0.0 || !R_FINITE(f)) {
    wsp.etaValid = 0;
    return;
  }
  R1.assign(wsp.etaF1.begin() + c*E, wsp.etaF1.begin() + (c + 1)*E);
  R2.assign(wsp.etaF2.begin() + c*E*E, wsp.etaF2.begin() + (c + 1)*E*E);
  for (double &x : R1) x /= f;
  for (double &x : R2) x /= f;
}

// Steady-state record idx (linCmtBssSolve()) in the place of the amounts An and their eta derivatives S1n, S2n that the
// record found (found: they are known), or added to them.  An infusion
// that still runs at the record is not followed: those before the record stop between the records the carry is called
// at.
static inline void linCmtBetaSsStep(stan::math::linCmtStan &lc, linCmtBind &wsp,
                                    rx_solving_options_ind *ind, rx_solving_options *op,
                                    int idx, int m, int nE, const lcEtaModel &cur, bool found, bool added,
                                    double *An, std::vector<double> &S1n, std::vector<double> &S2n) {
  linCmtBind::ssRec_s &rec = wsp.ssRec[idx];
  const lcSsSeq &c = rec.ss.cycle;
  if (!linCmtBssClose(rec, ind, op, idx) || (!c.empty() && (c.back().rate[0] != 0.0 || c.back().rate[1] != 0.0))) {
    wsp.etaValid = 0;
    return;
  }
  // the record's own covariates, whatever the interpolation
  const lcEtaModel md = linCmtBetaPick(wsp, (c.empty() ? rec.ss.seq : c)[0].th, cur, linCmtCovNext);
  std::vector<double> R1, R2, S1s(S1n.size(), 0.0), S2s(S2n.size(), 0.0);
  linCmtBetaSsRatio(wsp, ind, op, idx, m, nE, rec.ss, R1, R2);
  if (!wsp.etaValid) return;
  double As[4] = {0, 0, 0, 0};
  if (!linCmtBssSolve(lc, wsp, ind, op, idx, md.th, nE, wsp.etaE, md.G, md.GG, R1.empty() ? NULL : R1.data(),
                      R2.empty() ? NULL : R2.data(), As, S1s.data(), S2s.data(),
                      found ? S1n.data() : NULL, S2n.data(), wsp.etaOrder)) {
    wsp.etaValid = 0;
  }
  const double keep = added;  // 0: in the place of what the record found
  for (int i = 0; i < m; i++) An[i] = keep*An[i] + As[i];
  for (size_t i = 0; i < S1n.size(); i++) S1n[i] = keep*S1n[i] + S1s[i];
  for (size_t i = 0; i < S2n.size(); i++) S2n[i] = keep*S2n[i] + S2s[i];
}

// The amounts a steady-state record finds (An, S1n, S2n), after its interval.  false: not known, which only an added
// one and an iteration that stopped early need
static inline bool linCmtBetaFound(stan::math::linCmtStan &lc, linCmtBind &wsp, rx_solving_options_ind *ind,
                                   rx_solving_options *op, int idx, int from, double dt, int nE, bool added,
                                   const lcEtaModel &cur, double *An, std::vector<double> &S1n,
                                   std::vector<double> &S2n) {
  if (from == idx || (!added && wsp.ssRec[idx].state != 2)) return true;
  const int valid = wsp.etaValid;
  linCmtBetaInterval(lc, wsp, ind, op, idx, from, dt, nE, true, cur, An, S1n, S2n);
  const bool found = wsp.etaValid;
  if (!added) wsp.etaValid = valid;
  return found;
}

// One step of the carry to record idx: its interval, unless a steady state
// other than an added one (ss = 2) discards it, then its steady state.  An:
// the amounts it ends in, before the record's dose.
static inline void linCmtBetaStep(stan::math::linCmtStan &lc, linCmtBind &wsp,
                                  rx_solving_options_ind *ind, rx_solving_options *op,
                                  int idx, int from, double dt, int m, int nE,
                                  const lcEtaModel &cur, double *An) {
  const bool ss = idx >= 0 && idx < (int)wsp.ssRec.size() && wsp.ssRec[idx].state != 0;
  const bool added = ss && linCmtSsKind(ind, idx) == 2;
  const int E = wsp.etaE;
  std::vector<double> S1n((size_t)4*E, 0.0), S2n((size_t)4*E*E, 0.0);
  if (!ss) {
    linCmtBetaInterval(lc, wsp, ind, op, idx, from, dt, nE, false, cur, An, S1n, S2n);
  } else {
    const bool found = linCmtBetaFound(lc, wsp, ind, op, idx, from, dt, nE, added, cur, An, S1n, S2n);
    linCmtBetaSsStep(lc, wsp, ind, op, idx, m, nE, cur, found, added, An, S1n, S2n);
  }
  if (!wsp.etaValid) return;
  if (added && from == idx) std::copy(getAdvan(idx), getAdvan(idx) + m, An);  // a first record: its amounts have it
  wsp.etaS1.swap(S1n);
  wsp.etaS2.swap(S2n);
}

// At an added steady state's record: keep the carry, or on a second advance of
// the record go back to it.
static inline void linCmtBetaEntry(linCmtBind &wsp, rx_solving_options_ind *ind, int idx) {
  linCmtBind::etaEntry_s &e = wsp.etaEntry;
  if (linCmtSsKind(ind, idx) != 2) return;
  const bool back = e.idx == idx && wsp.etaPrevIdx == idx && e.S1.size() == wsp.etaS1.size();
  const auto at = [back](auto &live, auto &kept) { if (back) live = kept; else kept = live; };
  at(wsp.etaN, e.N); at(wsp.etaPrevIdx, e.prevIdx); at(wsp.etaValid, e.valid);
  at(wsp.etaHavePrev, e.havePrev); at(wsp.etaTlast, e.Tlast);
  for (int i = 0; i < 7; i++) at(wsp.etaPprev[i], e.Pprev[i]);
  at(wsp.etaS1, e.S1); at(wsp.etaS2, e.S2); at(wsp.etaGprev, e.Gprev); at(wsp.etaGGprev, e.GGprev);
  e.idx = idx;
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
  linCmtBetaEntry(wsp, ind, idx);
  bool restart = linCmtBetaRestart(wsp, ind, idx, _t);
  wsp.etaN = (restart || wsp.etaNrow > wsp.etaN) ? wsp.etaNrow : wsp.etaN;
  wsp.etaNrow = 0;
  double dt = ISNAN(wsp.etaTlast) ? 0.0 : (_t - wsp.etaTlast);
  int from = (wsp.etaPrevIdx >= 0 && !restart) ? wsp.etaPrevIdx : idx;
  wsp.etaTlast = _t;
  wsp.etaPrevIdx = idx;
  int nE = wsp.etaN;
  stan::math::linCmtStan lc(ncmt, oral0, trans, true, linCmtNormal, 0);
  Eigen::Matrix<double, -1, 1> th(lc.getNpars());
  linCmtFillTheta(th, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka);
  // this row's local parameter model becomes the previous one for the next
  // interval
  std::vector<double> Gcur, GGcur;
  Gcur.swap(wsp.etaG);
  GGcur.swap(wsp.etaGG);
  std::fill(wsp.etaC1.begin(), wsp.etaC1.end(), 0.0);
  std::fill(wsp.etaC2.begin(), wsp.etaC2.end(), 0.0);
  const lcEtaModel cur = {th, Gcur.data(), GGcur.data()};
  double An[4] = {0, 0, 0, 0};
  if (nE > 0 && wsp.etaValid) linCmtBetaStep(lc, wsp, ind, op, idx, from, dt, ncmt + oral0, nE, cur, An);
  if (nE > 0 && wsp.etaValid) {
    lc.linCmtEtaConc(th, An[oral0], nE, E, cur.G, cur.GG,
                     wsp.etaS1.data(), wsp.etaS2.data(), wsp.etaC1.data(), wsp.etaC2.data(), wsp.etaOrder);
    linCmtBetaEvent(wsp, ind, op, idx, ncmt + oral0, nE, from == idx, An);
  }
  // after the step has used the previous row's model
  for (int i = 0; i < 7; i++) wsp.etaPprev[i] = i < th.size() ? th(i) : 0.0;
  wsp.etaHavePrev = 1;
  wsp.etaGprev.swap(Gcur);
  wsp.etaGGprev.swap(GGcur);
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

// -39: every model's layout starts with the stride, which puts the carry order back to 2; -29 follows it with the
// model's order (1 or 2)
static inline double linCmtBetaLayout(linCmtBind &wsp, int which1, int which2) {
  if (which1 == -29) {
    wsp.etaOrder = which2 == 1 ? 1 : 2;
    return 0.0;
  }
  wsp.etaOrder = 2;
  return linCmtBetaStride(wsp, which2);
}

static double linCmtBetaSentinel(rx_solve *rx, rx_solving_options_ind *ind,
                                 linCmtBind &wsp, double _t, int ncmt, int oral0,
                                 int which1, int which2, int trans,
                                 double p1, double v1, double p2, double p3,
                                 double p4, double p5, double ka) {
  if (which1 == -39 || which1 == -29) return linCmtBetaLayout(wsp, which1, which2);
  if (which1 == -37 && which2 < 0) {
    linCmtBsolveStart(wsp, ind, IND(ind, idx));
    linCmtFwdWeight(wsp.fwd, ind, IND(ind, idx), -1 - which2, p2);
    return 0.0;
  }
  linCmtBetaAlloc(wsp);
  switch (which1) {
  case -30: linCmtBetaSet1(wsp, wsp.etaG, 7, which2, p2); return 0.0;
  case -31: linCmtBetaSet2(wsp, wsp.etaGG, 7, which2, p2); return 0.0;
  case -37: linCmtBetaSet1(wsp, wsp.etaF1, 4, which2, p2); return 0.0;
  case -38: linCmtBetaSet2(wsp, wsp.etaF2, 4, which2, p2); return 0.0;
  case -33: case -34: case -35: case -36:
    return linCmtBetaRead(wsp, ind, ncmt + oral0, which1, which2);
  case -32:
    linCmtBetaAdvance(ind, RXS(rx, op), wsp, _t, ncmt, oral0, trans,
                      p1, v1, p2, p3, p4, p5, ka);
    return 0.0;
  default:
    return NA_REAL;
  }
}

// The subject's adjoint tape: on = 1 starts a fresh one, 2 one of a model that reads no linCmt() derivative (its rows
// are solved for their amounts only), 0 frees it.  linCmtAdjTapeRows gives the rows.
extern "C" void linCmtAdjTape(rx_solving_options_ind *ind, int on) {
  linCmtBind &wsp = linCmtBindGet(ind);
  wsp.tape.clear();
  wsp.tapeBad = wsp.tapeSkip = 0;
  wsp.tapeSs = -1;
  if (!on) std::vector<lck::TapeRow>().swap(wsp.tape);
  wsp.tapeOn = on;
  wsp.memoIdx = -1;  // a memo hit would skip the row's push
}
extern "C" const void *linCmtAdjTapeRows(rx_solving_options_ind *ind, int *n) {
  linCmtBind &wsp = linCmtBindGet(ind);
  // tapeSs: a last steady-state dose no solve started from has no row (an observation at its time would miss it)
  *n = wsp.tapeBad || wsp.tapeSs >= 0 ? 0 : (int)wsp.tape.size();
  return wsp.tape.data();
}

// The row of an observation that reads the central amount right behind a dosing record.  Such a record is not solved
// (no time passes), so the solve left no row; here it gets one of length 0 with the solve's amounts at the record, and
// the events before it are read like those of any other row.  1 added to rows, 0 not needed, -1 an event is not known.
static int linCmtTapeObsRow(rx_solving_options_ind *ind, rx_solving_options *op, int idx, int m, int central,
                            std::vector<lck::TapeRow> &rows) {
  lck::TapeRow w = lck::TapeRow();
  w.idx = idx;
  double was = 0.0;
  if (!rows.empty()) {
    was = rows.back().after[central];
    if (rows.back().idx == idx) return 0;
    if (!linCmtTapeDrop(ind, op, rows.back().idx, idx, m, w.rec)) return -1;
  }
  const double *a = getAdvan(idx);
  if (w.rec.drop[central] == 0.0 && a[central] == was) return 0;  // no event moved the central amount
  std::copy(a, a + m, w.before);
  std::copy(a, a + m, w.after);
  rows.push_back(w);
  return 1;
}

// The rows of the subject's tape with those.  0, or why it is refused.
static int linCmtTapeObs(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int m, int central,
                         const int *obsRow, int nObs, std::vector<lck::TapeRow> &rows) {
  size_t k = 0;    // the next row of the solve
  int added = 0;   // the last row is no row of the solve: the next one drops what follows it
  bool bad = wsp.tapeBad != 0;
  rows.clear();
  const auto upTo = [&](int idx) {
    for (; k < wsp.tape.size() && wsp.tape[k].idx <= idx; ++k, added = 0) {
      lck::TapeRow w = wsp.tape[k];
      if (added && w.rec.ss == 0) bad = !linCmtTapeDrop(ind, op, rows.back().idx, w.idx, m, w.rec) || bad;
      rows.push_back(w);
    }
  };
  for (int o = 0; o < nObs; ++o) {
    upTo(obsRow[o]);
    const int row = linCmtTapeObsRow(ind, op, obsRow[o], m, central, rows);
    if (row < 0) return 4;
    if (row > 0) added = 1;
  }
  upTo(INT_MAX);
  return bad ? 4 : rows.empty() ? 3 : 0;
}

// the observations are records of the subject, in order; checked before anything reads the records
static bool linCmtObsRowsOk(rx_solving_options_ind *ind, const int *obsRow, int nObs) {
  if (nObs <= 0 || obsRow == NULL) return false;
  const int n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : INT_MAX;
  for (int o = 0, last = 0; o < nObs; ++o) {
    if (obsRow[o] < last || obsRow[o] >= n) return false;
    last = obsRow[o];
  }
  return true;
}
// is a dose parameter among the lanes (they are behind the slots)?
template <class Args> static bool linCmtDoseLanes(const Args *a) {
  return a->nLane > 0 && a->lane && a->lane[a->nLane - 1] >= lck::LANE_DOSE;
}
// the sorted position behind the last record at the time of the one at `at` (to rounding)
static int linCmtTimeEnd(rx_solving_options_ind *ind, int at) {
  const int n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : 0;
  const double t = linCmtTime(ind, IND(ind, ix)[at]);
  int end = at + 1;
  while (end < n && lck::sameTime(t, linCmtTime(ind, IND(ind, ix)[end]))) ++end;
  return end;
}
// The sweep over the dosing records that come apart (dose parameters), up to the last observation.
template <class Args, class Run>
static int linCmtTapeDoseRun(rx_solving_options_ind *ind, Args *a, linCmtBind &wsp, rx_solving_options *op, int m,
                             Run run, bool ties) {
  // a record the tape does not follow, or no tape
  a->why = wsp.tapeBad || _lcDoseRec == NULL ? 4 : 3;
  if (a->why == 4 || wsp.tape.empty()) return 0;
  LinCmtDoseList l;
  l.ind = ind;
  const int last = a->obsRow[a->nObs - 1];
  if (!linCmtFwdAll(l, wsp, op, m, a->oral, ties ? linCmtTimeEnd(ind, last) : last)) { a->why = 4; return 0; }
  for (lck::DoseRec &r : l.rec) if (ties && r.at >= 0) r.time = linCmtTime(ind, IND(ind, ix)[r.at]);
  l.rec.reserve(1);  // never NULL: that is the sweep without dose parameters
  return run(wsp.tape.data(), (int)wsp.tape.size(), l.rec.data(), (int)l.rec.size(),
             l.ss.data(), a);
}
// A sweep (run, linCmtAdjHook.cpp) over the subject's tape: 1 ok, 0 with a->why set.  With dose parameters the dosing
// records come apart, up to the last observation (ties: and those behind it at its time; they get their times).
template <class Args, class Run>
static int linCmtTapeRun(rx_solving_options_ind *ind, Args *a, Run run, bool ties = false) {
  a->why = 1;
  const int m = a->ncmt + a->oral;
  if (m < 1 || m > lck::TAPE_N || (a->oral & ~1) != 0 || !linCmtObsRowsOk(ind, a->obsRow, a->nObs)) return 0;
  linCmtBind &wsp = linCmtBindGet(ind);
  rx_solving_options *op = RXS(getRxSolve_(), op);
  if (wsp.tapeSs >= 0 && a->obsRow[a->nObs - 1] > wsp.tapeSs) linCmtTapeSsRow(wsp, ind, op, m, a->oral);
  if (!linCmtDoseLanes(a)) {
    static thread_local std::vector<lck::TapeRow> rows;
    a->why = linCmtTapeObs(wsp, ind, op, m, a->oral, a->obsRow, a->nObs, rows);
    return a->why == 0 ? run(rows.data(), (int)rows.size(), NULL, 0, NULL, a) : 0;
  }
  return linCmtTapeDoseRun(ind, a, wsp, op, m, run, ties);
}
extern "C" int linCmtAdjObsTape(const void *rows, int nt, const lck::DoseRec *ev, int nEv, const lck::SsDose *ss,
                                linCmtAdjObsArgs *a);
extern "C" int linCmtAdjObs(rx_solving_options_ind *ind, linCmtAdjObsArgs *a) {
  return linCmtTapeRun(ind, a, linCmtAdjObsTape);
}
extern "C" int linCmtAdjObsLayout(void) { return LINCMT_ADJ_OBS_LAYOUT; }
extern "C" int linCmtThirdTape(const void *rows, int nt, const lck::DoseRec *ev, int nEv, const lck::SsDose *ss,
                               const double *time, linCmtThirdArgs *a);
extern "C" int linCmtThird(rx_solving_options_ind *ind, linCmtThirdArgs *a) {
  const auto run = [ind](const void *rows, int nt, const lck::DoseRec *ev, int nEv, const lck::SsDose *ss,
                         linCmtThirdArgs *b) {
    std::vector<double> time(ev == NULL ? 0 : b->nObs);  // of the observations
    for (size_t o = 0; o < time.size(); ++o) time[o] = linCmtTime(ind, IND(ind, ix)[b->obsRow[o]]);
    return linCmtThirdTape(rows, nt, ev, nEv, ss, time.data(), b);
  };
  return linCmtTapeRun(ind, a, run, true);
}
extern "C" int linCmtThirdLayout(void) { return LINCMT_THIRD_LAYOUT; }
