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
#include <vector>
#include "lcOmp.h"
#include "lcHost.h"
#include "linCmt.h"
#include "linCmtSensType.h"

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

// What does this individual's REGIMEN look like, as far as the dose-time
// sensitivity (linCmtB which1 = -3) is concerned?
//
// Steady-state infusion:
//
// The dose-time sensitivity (linCmtB which1 = -3) needs dA/dt, which includes
// the infusion rate feeding the LINEAR system (ind->InfusionRate +
// op->linOffset), so only a steady-state infusion into a linCmt() compartment
// matters -- one into a mixed model's ODE compartment never touches that
// slice and must not refuse the answer.  A regular (non-SS) infusion's rate is recovered at
// output time via the linCmtRateHist cache (see linCmtBRateSlot() /
// linCmtBdoseTime() below, nlmixr2/rxode2#1236).  A steady-state infusion
// establishes its amounts analytically (handleSSinf8()/solveSSinf(), setting
// ind->linSS only transiently around that single call) and, for a one-shot
// SS dose with no following schedule, deliberately leaves ind->InfusionRate
// at 0 afterward -- the closed-form amount is exact but is not the limit of
// an ongoing rate, so -dA/dt is not well defined by the cache at the SS
// dose's own index; report NA there instead of a value that depends on
// solve-order happenstance.  A steady-state BOLUS (linCmtSsBolus) never
// touches InfusionRate and is unaffected -- it stays exact (see
// test-lincmt-dose-time-sens.R).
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
// `ssInfMask` (optional, may be NULL) narrows the steady-state-infusion
// answer to the compartments it actually reaches, which the PER-COMPARTMENT
// modes (which1 = -9/-10) can use to refuse only the affected origin instead
// of the whole model.  `unsplit` (optional) reports whether the regimen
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
                                  int *ssInfMask = NULL, int *unsplit = NULL) {
  int mask = 0, ss = 0, ssMask = 0, rm = 0;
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
      ssMask |= (1 << c);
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
  if (ssInfMask != NULL) *ssInfMask = ssMask;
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

// Per-idx cache of the per-origin decomposition of the linCmt() amounts
// (ind->linCmtOrigin), keyed and grown exactly like linCmtBRateSlot() above
// and read back for the same reason: the output pass re-queries an index the
// live state has already moved past.  A slot is
// RX_LINCMT_ORIGIN_SLOTW(m) wide: the m*RX_LINCMT_ORIGIN_MAX decomposition,
// the `seeded` state that produced it, then the m*RX_LINCMT_ORIGIN_MAX
// propagator of the initial amounts (linCmtBind::originP).  That state has to travel
// WITH the row rather than be read off ind->linCmtOriginSeeded, because the
// output pass runs after iniSubject() has cleared the live flag -- which is
// the very reason this cache exists.
#define RX_LINCMT_ORIGIN_SLOTW(m) (2*(m)*RX_LINCMT_ORIGIN_MAX + 1)
#define RX_LINCMT_ORIGIN_SLOTP(m) ((m)*RX_LINCMT_ORIGIN_MAX + 1)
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

#define RX_LINWIN_MAXM 4
#define RX_LINWIN_MAXP 7
#define RX_LINWIN_DELTAS 4
#define RX_LINWIN_MISSRUN 8
// One slot outside the round-robin, used only while the give-up guard has
// disarmed the speculative memo: it holds the CURRENT row's gap so that
// row's own repeat executions are served, without the guard ever reading it
// as evidence that the design reuses an interval.
#define RX_LINWIN_SOLO RX_LINWIN_DELTAS
#define RX_LINWIN_SLOTS (RX_LINWIN_DELTAS + 1)

typedef stan::math::fvar<double> linCmtFv;

// The theta-only constants of the closed form (the elimination constant, or
// the eigen-decomposition L/C of the 2/3-cmt system, plus ka) and their
// derivatives in every parameter direction, computed once per theta-keyed
// window (theta is constant across it) so that each row needs only the
// dt-dependent tail of the kernel.
typedef struct {
  int valid;
  int ncmt, oral0, trans, npars;
  double theta[RX_LINWIN_MAXP];
  double k10, dk10[RX_LINWIN_MAXP];
  double ka, dka[RX_LINWIN_MAXP];
  double L[3], dL[RX_LINWIN_MAXP][3];
  double C[3][3][3], dC[RX_LINWIN_MAXP][3][3][3];
  // Delta-keyed memo of the tail's dt-dependent exponentials: for a row
  // gap delta, E_i = exp(-L_i*delta) (k10 plays L for 1-cmt) plus
  // exp(-ka*delta) when oral, with the tangent in every direction built
  // with the exact fvar operation order -- a hit is bitwise identical to
  // recomputation.  Sized from measured gap reuse (uniform designs: 1
  // distinct delta; interleaved q24h dosing: <= 4).  Round-robin
  // replacement; reset whenever the window refills.
  int deltaMemoOn;
  // Give-up guard: a design with no gap reuse pays the build with no hit
  // ever -- after RX_LINWIN_MISSRUN consecutive misses the window stops
  // building INTO THE ROUND-ROBIN (any hit resets the run; a window refill
  // re-arms).  While disarmed the cache still holds only the gaps of the
  // stretch that tripped it, so a later regular stretch's gap could never
  // enter it -- lastDelta re-arms on a row whose gap repeats the previous
  // row's, which is what a regular stretch produces on its second row and
  // what a genuinely irregular one never does.
  //
  // What the guard must NOT give up is the reuse that is there whatever
  // the schedule: one row is looked up several times under one theta, and
  // disarming used to make each of those executions recompute.  The solo
  // slot (RX_LINWIN_SOLO, outside the round-robin and never reported as
  // crossRow) holds the current row's gap while disarmed, so an irregular
  // design builds per ROW rather than per EXECUTION.
  //
  // All of that evidence is about the DESIGN, so it has to be gathered
  // per ROW rather than per call.  One row reaches this code several
  // times -- the generated model runs the value line from dydt and from
  // calc_lhs, and a fit's inner problem re-walks a subject many times --
  // and each of those executions looks the same gap up again.  Counting
  // a re-execution as a repeat made every design look regular inside a
  // fit: the guard never disarmed, and a matrix was built for gaps that
  // never actually recur.  lastIdx gates the bookkeeping to genuinely
  // new rows, and deltaIdx records which row put a gap into the cache so
  // a hit from a different row can be told apart from that same row
  // asking a second time.
  int missRun;
  double lastDelta;
  int lastIdx;
  int nDelta, deltaNext;
  double delta[RX_LINWIN_SLOTS];
  int deltaIdx[RX_LINWIN_SLOTS];
  double expL[RX_LINWIN_SLOTS][3];
  double dExpL[RX_LINWIN_SLOTS][RX_LINWIN_MAXP][3];
  double expKa[RX_LINWIN_SLOTS];
  double dExpKa[RX_LINWIN_SLOTS][RX_LINWIN_MAXP];
  // EXPLORATION ONLY (RX_LINCMT_PHI): the interval's state-transition
  // matrix Phi(delta) and its per-direction tangents, assembled by
  // probing the tail kernel with unit-basis prior states (so the entries
  // are exact by construction, no new closed-form algebra) and cached
  // alongside the exponentials.  A row then propagates with 2*m*m plain
  // double multiply-adds per direction instead of an fvar tail pass.
  // Phi is reused only within one subject: the window itself is per
  // THREAD and outlives a subject, so a matrix carried across subjects
  // would make "which rows propagate through Phi" depend on how subjects
  // happened to be handed to threads, and with it the last digits of the
  // result.  Keying the cache to the current subject keeps a solve
  // identical whatever the thread count, for one build per subject.
  int phiId, phiLastIdx;
  int phiBuilt[RX_LINWIN_SLOTS];
  // The closed-form assembly (linCmtPhiAnalyticRow) caches into the same
  // phi/dPhi storage but under its own built flag: a solve never mixes the
  // two routes, and keeping the flags apart means a later solve at the same
  // theta cannot pick up the other route's rounding.
  //
  // phiANd is the direction mask those cached matrices were built with.  A
  // built matrix only carries the columns the mask asked for, and the window
  // key does NOT include the mask -- a fit alternates models (inner, pred)
  // that share a shape and a theta but request different directions, so
  // without this a matrix built for the narrower mask would be reused for
  // the wider one and the extra directions would read whatever was there.
  // The probe-built route is not exposed to this because it discards its
  // matrices at the start of every subject of every solve.
  int phiABuilt[RX_LINWIN_SLOTS];
  int phiANd;
  double phi[RX_LINWIN_SLOTS][RX_LINWIN_MAXM][RX_LINWIN_MAXM];
  double dPhi[RX_LINWIN_SLOTS][RX_LINWIN_MAXP][RX_LINWIN_MAXM][RX_LINWIN_MAXM];
} linCmtWin;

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

typedef struct linCmtBind_s {
  // Theta-keyed window of hoisted constants for the amortized sequential
  // row Jacobian (linCmtSeqTailJac); refilled on a theta or shape change.
  linCmtWin win{};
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
  std::vector<double> hessEv; // a restored row's Hessians at its own amounts
  std::vector<unsigned char> hessHave;
  std::vector<double> hessCen; // central amount each step ended with, before the record's dose
  int hessStride = 0, hessCur = -1;
  // -1 not yet checked; 1 when this subject's doses take carry paths the
  // Hessian does not follow (origin redistribution, added steady state).
  int hessUnsupported = -1;
  int hessLast = -1; // record of the last second-order step taken
  int rateIdx = -1; // record whose interval's rate linCmtBcacheRate() cached last
  // adjoint tape (linCmtAdjTape): off by default, so a normal solve pays one branch per row
  // tapeBad: a steady state the tape cannot follow (refused); tapeSkip: the solve just begun has no row; tapeIter: an
  // iterated steady state is running; tapeSs: the closed-form steady state waiting for its row
  int tapeOn = 0, tapeBad = 0, tapeSkip = 0, tapeIter = 0;
  int tapeOff = 0, tapeN = 0;  // compartment number of the first linCmt() amount, number of amounts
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
  double etaTlast = NAN;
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
  int originFrom = -1; // record the decomposition is advanced from
} linCmtBind;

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

static inline linCmtBind &linCmtBindGet(rx_solving_options_ind *ind) {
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
    if (!b->finalFree && (b->hessStride > 0 || !b->etaS1.empty() || b->originPSet)) {
      linCmtBind keep;
      keep.hessHist.swap(b->hessHist);
      keep.hessEv.swap(b->hessEv);
      keep.hessHave.swap(b->hessHave);
      keep.hessCen.swap(b->hessCen);
      keep.hessStride = b->hessStride;
      keep.hessCur = b->hessCur;
      keep.hessLast = b->hessLast;
      keep.hessUnsupported = b->hessUnsupported;
      memcpy(keep.hessTheta, b->hessTheta, sizeof(keep.hessTheta));
      keep.etaN = b->etaN; keep.etaNrow = b->etaNrow;
      keep.etaPrevIdx = b->etaPrevIdx;
      keep.etaValid = b->etaValid; keep.etaScan = b->etaScan;
      keep.etaTlast = b->etaTlast; keep.etaE = b->etaE;
      keep.etaEbad = b->etaEbad;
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
      keep.originFrom = b->originFrom;
      *b = std::move(keep);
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

// ---- amortized sequential row Jacobian ------------------------------------
//
// The theta-only constants of the closed form (k10, or the 2/3-cmt
// eigen-decomposition, and ka) and their derivatives are taken once per
// theta-keyed window by forward-mode passes (linCmtWinFill) and each
// ordinary row evaluates only the dt-dependent tail of the kernel
// (linCmtStanNTail) -- no tape, no allocation -- one forward pass per
// requested direction (linCmtSeqTailJac).  Steady-state rows and the FD
// families keep the full evaluator.

static int linCmtWinN = 0, linCmtSeqTailN = 0, linCmtSeqFullN = 0;
// Rows whose tail took the single multi-direction (dualN) pass.
static int linCmtSeqDualN = 0;
static int linCmtValCompN = 0, linCmtValRestN = 0, linCmtMemoHitN = 0;
static int linCmtValLiteN = 0;
static int linCmtExpBuildN = 0, linCmtExpHitN = 0, linCmtExpSoloN = 0;
static int linCmtPhiBuildN = 0;
static int linCmtPhiRowN = 0;
// Rows propagated through the closed-form (analytic) transition matrix.
static int linCmtPhiARowN = 0;
// -1: follow the per-window RX_LINCMT_DELTA_MEMO latch; 0/1: force.
static int linCmtDeltaMemoForce = -1;

//' Force the delta-keyed exponential memo on or off (tests/benchmarks)
//'
//' @param on integer: 1 forces the memo on, 0 forces it off, -1 (the
//'   default) follows the RX_LINCMT_DELTA_MEMO environment latch read at
//'   window-fill time
//' @return the previous setting, invisibly usable to restore it
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtDeltaMemo)]]
int linCmtDeltaMemo(int on = -1) {
  int prev = linCmtDeltaMemoForce;
  linCmtDeltaMemoForce = on;
  return prev;
}

//' Read (and optionally reset) the amortized linCmt() sequential counters
//'
//' @param reset logical; when TRUE zero the counters after reading
//' @return named integer vector: windows (window-constant recomputations),
//'   seqTailRows (rows evaluated from the window's dt-dependent tail),
//'   seqFullRows (rows that fell back to the full forward evaluator),
//'   valueCompute (value executions that solved the row),
//'   valueRestore (value executions that restored an already-solved row),
//'   memoHit (value executions short-circuited by the last-row memo),
//'   valueLite (already-solved value re-executions served by the thin
//'   fx-plus-scaling path with the Jacobian restore skipped),
//'   expBuild (delta-keyed exponential-memo builds: one per distinct row
//'   gap per theta window), expHit (rows whose exponentials came from the
//'   delta memo; disable with RX_LINCMT_DELTA_MEMO=off), expSolo (of
//'   those builds, the ones that went to the within-row slot the guard
//'   keeps serving after it stops speculating), dualRows (rows
//'   whose tail took one multi-direction pass, linCmtSensType="ADm"),
//'   phiAnalyticRows (rows propagated through the closed-form transition
//'   matrix; RX_LINCMT_PHI=2)
//' @keywords internal
//' @export
// [[Rcpp::export(.linCmtSeqStats)]]
IntegerVector linCmtSeqStats(bool reset = false) {
  IntegerVector r = IntegerVector::create(_["windows"] = linCmtWinN,
                                          _["seqTailRows"] = linCmtSeqTailN,
                                          _["seqFullRows"] = linCmtSeqFullN,
                                          _["valueCompute"] = linCmtValCompN,
                                          _["valueRestore"] = linCmtValRestN,
                                          _["memoHit"] = linCmtMemoHitN,
                                          _["valueLite"] = linCmtValLiteN,
                                          _["expBuild"] = linCmtExpBuildN,
                                          _["expHit"] = linCmtExpHitN,
                                          _["phiBuild"] = linCmtPhiBuildN,
                                          _["phiRows"] = linCmtPhiRowN,
                                          _["dualRows"] = linCmtSeqDualN,
                                          _["phiAnalyticRows"] = linCmtPhiARowN,
                                          _["expSolo"] = linCmtExpSoloN);
  if (reset) {
    linCmtWinN = linCmtSeqTailN = linCmtSeqFullN = 0;
    linCmtValCompN = linCmtValRestN = linCmtMemoHitN = 0;
    linCmtValLiteN = 0;
    linCmtExpBuildN = linCmtExpHitN = linCmtExpSoloN = 0;
    linCmtPhiBuildN = linCmtPhiRowN = 0;
    linCmtSeqDualN = linCmtPhiARowN = 0;
  }
  return r;
}

// Window constants and their derivative in each parameter direction, by
// npars forward-mode passes through macros2micros and the
// eigen-decomposition (once per window; the per-row cost is in the tail).
static void linCmtWinFill(stan::math::linCmtStan &lc, linCmtWin &w,
                             const double *thetaD, int ncmt, int oral0, int trans) {
  int npars = lc.getNpars();
  w.ncmt = ncmt; w.oral0 = oral0; w.trans = trans; w.npars = npars;
  for (int j = 0; j < npars; j++) w.theta[j] = thetaD[j];
  Eigen::Matrix<linCmtFv, Eigen::Dynamic, 1> thetaF(npars);
  for (int j = 0; j < npars; j++) {
    for (int i = 0; i < npars; i++) thetaF(i, 0) = linCmtFv(thetaD[i], i == j ? 1.0 : 0.0);
    Eigen::Matrix<linCmtFv, Eigen::Dynamic, 2> gF =
      stan::math::macros2micros(thetaF, ncmt, trans);
    linCmtFv kaV = oral0 ? thetaF(ncmt*2, 0) : linCmtFv(0.0, 0.0);
    w.dka[j] = kaV.d_;
    if (j == 0) w.ka = kaV.val_;
    if (ncmt == 1) {
      w.dk10[j] = gF(0, 1).d_;
      if (j == 0) w.k10 = gF(0, 1).val_;
    } else if (ncmt == 2) {
      stan::math::solComp2struct<linCmtFv> s =
        stan::math::computeSolComp2(gF(0, 1), gF(1, 0), gF(1, 1));
      for (int i = 0; i < 2; i++) {
        w.dL[j][i] = s.L(i, 0).d_;
        if (j == 0) w.L[i] = s.L(i, 0).val_;
        for (int r = 0; r < 2; r++) {
          w.dC[j][0][r][i] = s.C1(r, i).d_;
          w.dC[j][1][r][i] = s.C2(r, i).d_;
          if (j == 0) {
            w.C[0][r][i] = s.C1(r, i).val_;
            w.C[1][r][i] = s.C2(r, i).val_;
          }
        }
      }
    } else {
      stan::math::solComp3struct<linCmtFv> s =
        stan::math::computeSolComp3(gF(0, 1), gF(1, 0), gF(1, 1), gF(2, 0), gF(2, 1));
      for (int i = 0; i < 3; i++) {
        w.dL[j][i] = s.L(i, 0).d_;
        // a failed decomposition leaves L unset: NaN bands the row
        // (linCmtSeqTailJac) onto the full path, as in linCmtStan3
        if (j == 0) w.L[i] = s.success ? s.L(i, 0).val_ : NAN;
        for (int r = 0; r < 3; r++) {
          w.dC[j][0][r][i] = s.C1(r, i).d_;
          w.dC[j][1][r][i] = s.C2(r, i).d_;
          w.dC[j][2][r][i] = s.C3(r, i).d_;
          if (j == 0) {
            w.C[0][r][i] = s.C1(r, i).val_;
            w.C[1][r][i] = s.C2(r, i).val_;
            w.C[2][r][i] = s.C3(r, i).val_;
          }
        }
      }
    }
  }
  w.valid = 1;
  // A new window invalidates the delta memo (its tangents embed dL/dka).
  w.nDelta = 0;
  w.deltaNext = 0;
  w.missRun = 0;
  w.lastDelta = NA_REAL;
  w.lastIdx = -1;
  w.delta[RX_LINWIN_SOLO] = NA_REAL;
  w.phiId = -1;
  w.phiLastIdx = -1;
  for (int s = 0; s < RX_LINWIN_SLOTS; s++) w.phiBuilt[s] = w.phiABuilt[s] = 0;
  w.phiANd = -1;
  {
    const char *e = getenv("RX_LINCMT_DELTA_MEMO");
    w.deltaMemoOn = !(e != NULL && e[0] == 'o' && e[1] == 'f' && e[2] == 'f');
  }
#pragma omp atomic
  linCmtWinN++;
}

// Find (or build) the delta memo slot for this row's gap.  The build uses
// the exact operation order of the fvar tail evaluation (u = (-L)*delta;
// E = exp(u); dE_j = ((-dL_j)*delta)*E), so a memo hit is bitwise
// identical to recomputing the exponentials inside the tail.
// crossRow reports a hit from a DIFFERENT row than the one that cached
// the gap -- the only evidence that the interval actually recurs in the
// design, and so the only thing allowed to re-arm the guard or engage a
// transition matrix.  A row asking again (several executions per row in a
// solve, many more across a fit's inner re-walks) still reuses the cached
// exponentials, which is free and bitwise identical; it just is not
// evidence.
static int linCmtWinDeltaSlot(linCmtWin &w, double delta, int idx, int *hit,
                              int *crossRow) {
  *hit = 0;
  *crossRow = 0;
  int newRow = (idx != w.lastIdx);
  for (int s = 0; s < w.nDelta; s++) {
    if (memcmp(&w.delta[s], &delta, sizeof(double)) == 0) {
      *hit = 1;
      if (newRow) {
        *crossRow = (w.deltaIdx[s] != idx);
        w.missRun = 0;
        w.lastDelta = delta; // keep the re-arm detector's "previous gap" exact
        w.lastIdx = idx;
      }
#pragma omp atomic
      linCmtExpHitN++;
      return s;
    }
  }
  // Miss.  A row whose gap repeats the previous row's is the signature of
  // a regular stretch; an irregular one never produces it, so re-arming on
  // it costs a genuinely irregular design nothing (it keeps building only
  // where reuse is actually returning).  A stretch that resumes with a
  // gap PAIR rather than a single repeated gap stays disarmed -- the
  // cached gaps are stale and no consecutive repeat appears; that residual
  // case only forgoes hits, it is never wrong.
  int deltaRepeat = newRow && (memcmp(&w.lastDelta, &delta, sizeof(double)) == 0);
  int solo = 0;
  if (newRow) {
    w.lastDelta = delta;
    w.lastIdx = idx;
    if (w.missRun >= RX_LINWIN_MISSRUN) {
      if (deltaRepeat) w.missRun = 0; // reuse is back: re-arm
      else solo = 1;                  // no cross-row reuse: stop speculating
    } else {
      w.missRun++;
    }
  } else if (w.missRun >= RX_LINWIN_MISSRUN) {
    solo = 1; // disarmed: a re-execution is not evidence to re-arm on
  }
  int s;
  if (solo) {
    // Disarmed, so nothing here may claim the interval recurs -- but a row
    // is looked up several times under one theta (once per linCmtB() call
    // the model generates, and again on a fit's inner re-walks), and those
    // repeats are reuse that is present whatever the schedule.  The solo
    // slot serves them, so an irregular design builds its exponentials --
    // and, under linCmtSensPhi = 2, assembles its transition matrix -- once
    // per ROW instead of once per EXECUTION.  It stays outside the
    // round-robin the scan above walks and never reports crossRow, so the
    // guard's reading of the design, and with it the probe-built route's
    // engage rule, are exactly as before.
    if (memcmp(&w.delta[RX_LINWIN_SOLO], &delta, sizeof(double)) == 0) {
      *hit = 1;
#pragma omp atomic
      linCmtExpHitN++;
      return RX_LINWIN_SOLO;
    }
    s = RX_LINWIN_SOLO;
#pragma omp atomic
    linCmtExpSoloN++;
  } else {
    s = w.deltaNext;
    w.deltaNext = (w.deltaNext + 1) % RX_LINWIN_DELTAS;
    if (w.nDelta < RX_LINWIN_DELTAS) w.nDelta++;
  }
  w.delta[s] = delta;
  w.deltaIdx[s] = idx;
  w.phiBuilt[s] = w.phiABuilt[s] = 0;
  int nL = (w.ncmt == 1) ? 1 : w.ncmt;
  for (int i = 0; i < nL; i++) {
    double Lv = (w.ncmt == 1) ? w.k10 : w.L[i];
    double E = exp((-Lv)*delta);
    w.expL[s][i] = E;
    for (int j = 0; j < w.npars; j++) {
      double dLv = (w.ncmt == 1) ? w.dk10[j] : w.dL[j][i];
      w.dExpL[s][j][i] = ((-dLv)*delta)*E;
    }
  }
  if (w.oral0) {
    double E = exp((-w.ka)*delta);
    w.expKa[s] = E;
    for (int j = 0; j < w.npars; j++) {
      w.dExpKa[s][j] = ((-w.dka[j])*delta)*E;
    }
  }
#pragma omp atomic
  linCmtExpBuildN++;
  return s;
}

// Assemble the interval's state-transition matrix Phi(delta) and its
// per-direction tangents by probing the tail kernel with unit-basis prior
// states and a zero rate.  Column c is exactly the tail's response to
// yp = e_c, so the entries need no new closed-form algebra and inherit the
// kernel's own arithmetic; a row of the same interval then propagates with
// plain double multiply-adds instead of an fvar tail pass per direction.
// Both forms evaluate the same exact closed-form solution -- only the
// order in which the products are accumulated differs (Phi is summed
// first, then applied), so the two can disagree in the last few digits
// with neither being the more correct.  Infusion rows are affine rather
// than linear in the prior state and keep the tail path.
// RX_LINCMT_PHI is a benchmarking force only (unset = follow the
// rxSolve(linCmtSensPhi=) control): -1 unset, 0 off, 1 probe-built matrix,
// 2 closed-form (analytic) matrix.
static int linCmtPhiForce() {
  static int mode = -2;
  if (mode == -2) {
    const char *e = getenv("RX_LINCMT_PHI");
    mode = (e == NULL) ? -1 : atoi(e);
  }
  return mode;
}

static void linCmtPhiBuild(stan::math::linCmtStan &lc, linCmtWin &w, int dSlot,
                           int ncmt, int oral0, int npars, int nd) {
  int m = ncmt + oral0;
  double zeroRate[RX_LINWIN_MAXM] = {0.0, 0.0, 0.0, 0.0};
  double *origRate = lc.rate_;
  lc.rate_ = zeroRate;
  bool haveVal = false;
  int nL = (ncmt == 1) ? 1 : ncmt;
  for (int j = 0; j < npars; j++) {
    int bit = (oral0 && j == 2*ncmt) ? diffKa : (diffP1 << j);
    if ((nd & bit) == 0) continue;
    linCmtFv kaV(w.ka, w.dka[j]);
    linCmtFv k10(w.k10, w.dk10[j]);
    stan::math::solComp2struct<linCmtFv> s2;
    stan::math::solComp3struct<linCmtFv> s3;
    if (ncmt == 2) {
      for (int i = 0; i < 2; i++) {
        s2.L(i, 0) = linCmtFv(w.L[i], w.dL[j][i]);
        for (int r = 0; r < 2; r++) {
          s2.C1(r, i) = linCmtFv(w.C[0][r][i], w.dC[j][0][r][i]);
          s2.C2(r, i) = linCmtFv(w.C[1][r][i], w.dC[j][1][r][i]);
        }
      }
    } else if (ncmt == 3) {
      for (int i = 0; i < 3; i++) {
        s3.L(i, 0) = linCmtFv(w.L[i], w.dL[j][i]);
        for (int r = 0; r < 3; r++) {
          s3.C1(r, i) = linCmtFv(w.C[0][r][i], w.dC[j][0][r][i]);
          s3.C2(r, i) = linCmtFv(w.C[1][r][i], w.dC[j][1][r][i]);
          s3.C3(r, i) = linCmtFv(w.C[2][r][i], w.dC[j][2][r][i]);
        }
      }
    }
    linCmtFv preEv[RX_LINWIN_MAXM];
    for (int i = 0; i < nL; i++) {
      preEv[i] = linCmtFv(w.expL[dSlot][i], w.dExpL[dSlot][j][i]);
    }
    preEv[nL] = oral0 ? linCmtFv(w.expKa[dSlot], w.dExpKa[dSlot][j]) :
      linCmtFv(0.0, 0.0);
    for (int c = 0; c < m; c++) {
      linCmtFv yp[RX_LINWIN_MAXM], ret[RX_LINWIN_MAXM];
      for (int r = 0; r < m; r++) yp[r] = linCmtFv(r == c ? 1.0 : 0.0, 0.0);
      for (int r = 0; r < RX_LINWIN_MAXM; r++) ret[r] = linCmtFv(0.0, 0.0);
      if (ncmt == 1) lc.linCmtStan1Tail<linCmtFv>(k10, yp, kaV, ret, preEv);
      else if (ncmt == 2) lc.linCmtStan2Tail<linCmtFv>(s2, yp, kaV, ret, preEv);
      else lc.linCmtStan3Tail<linCmtFv>(s3, yp, kaV, ret, preEv);
      for (int r = 0; r < m; r++) {
        if (!haveVal) w.phi[dSlot][r][c] = ret[r].val_;
        w.dPhi[dSlot][j][r][c] = ret[r].d_;
      }
    }
    haveVal = true;
  }
  lc.rate_ = origRate;
  w.phiBuilt[dSlot] = 1;
#pragma omp atomic
  linCmtPhiBuildN++;
}

// Closed-form row propagation: the analytic gradient of the tail.
//
// The tail is affine in the prior state -- read straight off
// linCmtStanNTail(): with n = ncmt disposition compartments,
//
//   ret = Phi(dt) yp + b(dt)
//   Phi[r][oral0+c] = sum_i C[c][r][i] E_i          (disposition source c)
//   Phi[r][0]       = ka * sum_i C[0][r][i] Ea_i    (depot source, oral)
//   Phi[0][0]       = expa,  Phi[0][c != 0] = 0     (oral)
//   b[r]            = -rDepot*(C1 Ea)_r + R*(C1 Rm)_r
//   b[0]            = rDepot*(1 - expa)/ka
//
// with Ea_i = (E_i - expa)/(ka - L_i) and Rm_i = (1 - E_i)/L_i.  Every
// tangent is then one line in quantities the theta-keyed window already
// holds (dL, dC, dka, dk10) plus the interval exponentials' own tangents:
//
//   dEa_i = ((dE_i - dExpa) - Ea_i*(dka - dL_i)) / (ka - L_i)
//   dRm_i = ((-dE_i)*L_i - (1 - E_i)*dL_i) / (L_i*L_i)
//
// linCmtPhiBuild() below gets the same matrices by PROBING the kernel with
// unit-basis prior states, which costs m kernel evaluations per direction --
// more than a whole row's tail -- so it may only be paid on an interval
// that demonstrably recurs, and it has to exclude rate-bearing rows.  The
// closed form costs about one kernel evaluation, so it can be assembled for
// an interval that never recurs; measured, the two are complementary and
// this path uses both facts:
//
//   * Phi is rate-free, so it is CACHED in the delta-memo slot exactly as
//     the probe-built one is.  Where intervals repeat, a row still costs
//     only the multiply-adds -- that reuse is worth more than any build.
//   * Where the interval does NOT repeat (or the memo has stopped
//     building), the matrix is assembled into locals for this row alone,
//     which the probe could never afford.  That is where the win is.
//   * b carries the depot and infusion terms.  It depends on the row's
//     rates rather than on theta, so it is built per row -- only on rows
//     that actually carry a rate -- and rate-bearing rows need not be
//     excluded.
//
// Whether the matrix came from the cache or was just built, it is the same
// deterministic function of the window constants and the interval, computed
// by the same code, so a row's result does not depend on the cache state.
// That is why this path needs none of the per-subject restart the probe
// path needs to stay independent of how subjects were handed to threads.
//
// This is the same closed form summed in a different order (Phi first, then
// applied), exactly as the probe-built matrix already shipped is: floating-
// point addition is not associative, so it can differ from the row-by-row
// tail in the last few digits, with neither more correct.  The kernels'
// branch structure is reproduced verbatim -- the one compartment degenerate
// ka == k10 limit, its sqrt(DBL_EPSILON) infusion test, and the R > 0.0
// test of the two and three compartment kernels -- because those are
// behavior, not tidiness.
// The interval's exponentials and their tangents, indexed by PARAMETER (the
// window's own layout).  A delta-memo hit supplies them; a miss builds them
// with the memo's own operation order, so a row's result does not depend on
// whether the memo happened to hold the gap.
//
// Filled LAZILY.  A cached matrix on a row with no rate needs none of this,
// and that is the common case on a regular design -- computing it eagerly
// would put three exponentials back on every row the cache exists to spare.
typedef struct {
  double E[3], dE[RX_LINWIN_MAXP][3], expa, dexpa[RX_LINWIN_MAXP];
  int have;
} linCmtRowExp;

static void linCmtRowExpFill(linCmtRowExp &e, const linCmtWin &w, int ncmt,
                             int oral0, int nL, int dSlot, const int *jIdx,
                             int nreq, double dt) {
  e.have = 1;
  const int cached = (dSlot >= 0);
  for (int i = 0; i < nL; i++) {
    if (cached) {
      e.E[i] = w.expL[dSlot][i];
      for (int s = 0; s < nreq; s++) e.dE[jIdx[s]][i] = w.dExpL[dSlot][jIdx[s]][i];
    } else {
      double Lv = (ncmt == 1) ? w.k10 : w.L[i];
      e.E[i] = exp((-Lv)*dt);
      for (int s = 0; s < nreq; s++) {
        int j_ = jIdx[s];
        double dLv = (ncmt == 1) ? w.dk10[j_] : w.dL[j_][i];
        e.dE[j_][i] = ((-dLv)*dt)*e.E[i];
      }
    }
  }
  if (oral0) {
    if (cached) {
      e.expa = w.expKa[dSlot];
      for (int s = 0; s < nreq; s++) e.dexpa[jIdx[s]] = w.dExpKa[dSlot][jIdx[s]];
    } else {
      e.expa = exp((-w.ka)*dt);
      for (int s = 0; s < nreq; s++) e.dexpa[jIdx[s]] = ((-w.dka[jIdx[s]])*dt)*e.expa;
    }
  }
}

#define RX_LINCMT_GET_E()                                               \
  if (!e.have)                                                          \
    linCmtRowExpFill(e, w, ncmt, oral0, nL, dSlot, jIdx, nreq, dt)

// One compartment: k10 is the only eigenvalue and C is 1, so the disposition
// block is a scalar.  Oral adds the depot column, which is where the kernel's
// degenerate ka == k10 limit lives -- reproduced, not tidied, because it is
// behavior.
static void linCmtPhiAssemble1(const linCmtWin &w, const linCmtRowExp &e,
                               int oral0, const int *jIdx, int nreq, double dt,
                               double (*phi)[RX_LINWIN_MAXM],
                               double (*dphi)[RX_LINWIN_MAXM][RX_LINWIN_MAXM]) {
  const double *E = e.E;
  const double (*dE)[3] = e.dE;
  const double expa = e.expa;
  const double *dexpa = e.dexpa;
  phi[oral0][oral0] = E[0];
  for (int s = 0; s < nreq; s++) dphi[jIdx[s]][oral0][oral0] = dE[jIdx[s]][0];
  if (oral0) {
    phi[0][0] = expa;
    for (int s = 0; s < nreq; s++) dphi[jIdx[s]][0][0] = dexpa[jIdx[s]];
    const double ka10 = w.ka - w.k10;
    if (fabs(ka10) <= sqrt(DBL_EPSILON)) {
      // the ka == k10 limit: ret[1] += (yp[0]*k10 - rate[0]) * dt * E
      phi[1][0] = w.k10*dt*E[0];
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        dphi[j][1][0] = (w.dk10[j]*dt)*E[0] + (w.k10*dt)*dE[j][0];
      }
    } else {
      const double T = (E[0] - expa)/ka10;
      phi[1][0] = w.ka*T;
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        const double dT = ((dE[j][0] - dexpa[j]) - T*(w.dka[j] - w.dk10[j]))/ka10;
        dphi[j][1][0] = w.dka[j]*T + w.ka*dT;
      }
    }
  }
}

// Two and three compartments: Phi's disposition block is the spectral sum
// sum_i C_c[r][i] E_i, and the depot column ka * sum_i C_1[r][i] Ea_i with
// Ea_i = (E_i - expa)/(ka - L_i).
static void linCmtPhiAssembleN(const linCmtWin &w, const linCmtRowExp &e,
                               int ncmt, int oral0, const int *jIdx, int nreq,
                               double dt, double (*phi)[RX_LINWIN_MAXM],
                               double (*dphi)[RX_LINWIN_MAXM][RX_LINWIN_MAXM]) {
  const int n = ncmt;
  const double *E = e.E;
  const double (*dE)[3] = e.dE;
  const double expa = e.expa;
  const double *dexpa = e.dexpa;
  for (int r = 0; r < n; r++) {
    for (int c = 0; c < n; c++) {
      double v = 0.0;
      for (int i = 0; i < n; i++) v += w.C[c][r][i]*E[i];
      phi[oral0 + r][oral0 + c] = v;
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        double dv = 0.0;
        for (int i = 0; i < n; i++) {
          dv += w.dC[j][c][r][i]*E[i] + w.C[c][r][i]*dE[j][i];
        }
        dphi[j][oral0 + r][oral0 + c] = dv;
      }
    }
  }
  if (oral0) {
    double Ea[3], dEa[RX_LINWIN_MAXP][3];
    for (int i = 0; i < n; i++) {
      const double den = w.ka - w.L[i];
      Ea[i] = (E[i] - expa)/den;
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        dEa[j][i] = ((dE[j][i] - dexpa[j]) - Ea[i]*(w.dka[j] - w.dL[j][i]))/den;
      }
    }
    for (int r = 0; r < n; r++) {
      double P = 0.0;
      for (int i = 0; i < n; i++) P += w.C[0][r][i]*Ea[i];
      phi[oral0 + r][0] = w.ka*P;
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        double dP = 0.0;
        for (int i = 0; i < n; i++) {
          dP += w.dC[j][0][r][i]*Ea[i] + w.C[0][r][i]*dEa[j][i];
        }
        dphi[j][oral0 + r][0] = w.dka[j]*P + w.ka*dP;
      }
    }
    phi[0][0] = expa;
    for (int s = 0; s < nreq; s++) dphi[jIdx[s]][0][0] = dexpa[jIdx[s]];
  }
}

// Phi(delta) and its tangent in each requested direction, from the window's
// eigenvalues and spectral matrices.  Column oral0+c is the response to a
// unit of disposition compartment c, column 0 (oral only) the response to a
// unit in the depot.
static void linCmtPhiAssemble(const linCmtWin &w, linCmtRowExp &e, int ncmt,
                              int oral0, int m, int nL, int dSlot,
                              const int *jIdx, int nreq, double dt,
                              double (*phi)[RX_LINWIN_MAXM],
                              double (*dphi)[RX_LINWIN_MAXM][RX_LINWIN_MAXM]) {
  RX_LINCMT_GET_E();
  for (int r = 0; r < m; r++) {
    for (int c = 0; c < m; c++) {
      phi[r][c] = 0.0;
      for (int s = 0; s < nreq; s++) dphi[jIdx[s]][r][c] = 0.0;
    }
  }
  if (ncmt == 1) linCmtPhiAssemble1(w, e, oral0, jIdx, nreq, dt, phi, dphi);
  else linCmtPhiAssembleN(w, e, ncmt, oral0, jIdx, nreq, dt, phi, dphi);
}

// One compartment: the infusion's approach to steady state is
// R*(1 - E)/k10, and the depot transfer carries the same degenerate
// ka == k10 limit the transition matrix does.
static void linCmtPhiAffine1(const linCmtWin &w, const linCmtRowExp &e,
                             int oral0, const int *jIdx, int nreq, double dt,
                             double rDepot, double R, double *bv,
                             double (*dbv)[RX_LINWIN_MAXM]) {
  const double *E = e.E;
  const double (*dE)[3] = e.dE;
  const double expa = e.expa;
  const double *dexpa = e.dexpa;
  if (rDepot != 0.0) {
    const double ka10 = w.ka - w.k10;
    if (fabs(ka10) <= sqrt(DBL_EPSILON)) {
      bv[1] += -rDepot*dt*E[0];
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        dbv[j][1] += -rDepot*dt*dE[j][0];
      }
    } else {
      const double T = (E[0] - expa)/ka10;
      bv[1] += -rDepot*T;
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        const double dT = ((dE[j][0] - dexpa[j]) - T*(w.dka[j] - w.dk10[j]))/ka10;
        dbv[j][1] += -rDepot*dT;
      }
    }
  }
  if (fabs(R) > sqrt(DBL_EPSILON)) {
    const double k2 = w.k10*w.k10;
    bv[oral0] += R*((1.0 - E[0])/w.k10);
    for (int s = 0; s < nreq; s++) {
      const int j = jIdx[s];
      dbv[j][oral0] += R*(((-dE[j][0])*w.k10 - (1.0 - E[0])*w.dk10[j])/k2);
    }
  }
}

// Two and three compartments: the same two terms summed over the spectral
// decomposition, with Rm_i = (1 - E_i)/L_i in place of the scalar form.
static void linCmtPhiAffineN(const linCmtWin &w, const linCmtRowExp &e,
                             int ncmt, int oral0, const int *jIdx, int nreq,
                             double dt, double rDepot, double R, double *bv,
                             double (*dbv)[RX_LINWIN_MAXM]) {
  const int n = ncmt;
  const double *E = e.E;
  const double (*dE)[3] = e.dE;
  const double expa = e.expa;
  const double *dexpa = e.dexpa;
  if (rDepot != 0.0) {
    double Ea[3], dEa[RX_LINWIN_MAXP][3];
    for (int i = 0; i < n; i++) {
      const double den = w.ka - w.L[i];
      Ea[i] = (E[i] - expa)/den;
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        dEa[j][i] = ((dE[j][i] - dexpa[j]) - Ea[i]*(w.dka[j] - w.dL[j][i]))/den;
      }
    }
    for (int r = 0; r < n; r++) {
      double P = 0.0;
      for (int i = 0; i < n; i++) P += w.C[0][r][i]*Ea[i];
      bv[oral0 + r] += -rDepot*P;
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        double dP = 0.0;
        for (int i = 0; i < n; i++) {
          dP += w.dC[j][0][r][i]*Ea[i] + w.C[0][r][i]*dEa[j][i];
        }
        dbv[j][oral0 + r] += -rDepot*dP;
      }
    }
  }
  if (R > 0.0) {
    double Rm[3], dRm[RX_LINWIN_MAXP][3];
    for (int i = 0; i < n; i++) {
      const double L2 = w.L[i]*w.L[i];
      Rm[i] = (1.0 - E[i])/w.L[i];
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        dRm[j][i] = ((-dE[j][i])*w.L[i] - (1.0 - E[i])*w.dL[j][i])/L2;
      }
    }
    for (int r = 0; r < n; r++) {
      double v = 0.0;
      for (int i = 0; i < n; i++) v += w.C[0][r][i]*Rm[i];
      bv[oral0 + r] += R*v;
      for (int s = 0; s < nreq; s++) {
        const int j = jIdx[s];
        double dv = 0.0;
        for (int i = 0; i < n; i++) {
          dv += w.dC[j][0][r][i]*Rm[i] + w.C[0][r][i]*dRm[j][i];
        }
        dbv[j][oral0 + r] += R*dv;
      }
    }
  }
}

static void linCmtPhiAffine(const linCmtWin &w, linCmtRowExp &e, int ncmt,
                            int oral0, int m, int nL, int dSlot,
                            const int *jIdx, int nreq, double dt,
                            const double *rate, double rDepot, double R,
                            double *bv, double (*dbv)[RX_LINWIN_MAXM]) {
  RX_LINCMT_GET_E();
  const double expa = e.expa;
  const double *dexpa = e.dexpa;
  for (int r = 0; r < m; r++) {
    bv[r] = 0.0;
    for (int s = 0; s < nreq; s++) dbv[jIdx[s]][r] = 0.0;
  }
  if (rDepot != 0.0) {
    const double ka2 = w.ka*w.ka;
    bv[0] += rDepot*(1.0 - expa)/w.ka;
    for (int s = 0; s < nreq; s++) {
      const int j = jIdx[s];
      dbv[j][0] += rDepot*((-dexpa[j])*w.ka - (1.0 - expa)*w.dka[j])/ka2;
    }
  }
  if (ncmt == 1) linCmtPhiAffine1(w, e, oral0, jIdx, nreq, dt, rDepot, R, bv, dbv);
  else linCmtPhiAffineN(w, e, ncmt, oral0, jIdx, nreq, dt, rDepot, R, bv, dbv);
}

#undef RX_LINCMT_GET_E

static bool linCmtPhiAnalyticRow(linB_t &lcb, linCmtWin &w, int ncmt, int oral0,
                                 int npars, int nd, int dSlot, int m,
                                 const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &J,
                                 const double *ypv, double dt, const double *rate) {
  const int nL = (ncmt == 1) ? 1 : ncmt;
  int jIdx[RX_LINWIN_MAXP];
  int nreq = 0;
  for (int j = 0; j < npars; j++) {
    int bit = (oral0 && j == 2*ncmt) ? diffKa : (diffP1 << j);
    if ((nd & bit) == 0) continue;
    jIdx[nreq++] = j;
  }
  if (nreq == 0) return false; // nothing requested: let the caller decide

  // A cached matrix carries only the columns its mask asked for; a wider
  // mask has to rebuild.
  if (w.phiANd != nd) {
    for (int i = 0; i < RX_LINWIN_SLOTS; i++) w.phiABuilt[i] = 0;
    w.phiANd = nd;
  }
  double phiLoc[RX_LINWIN_MAXM][RX_LINWIN_MAXM];
  double dphiLoc[RX_LINWIN_MAXP][RX_LINWIN_MAXM][RX_LINWIN_MAXM];
  const bool cached = (dSlot >= 0);
  double (*phi)[RX_LINWIN_MAXM] = cached ? w.phi[dSlot] : phiLoc;
  double (*dphi)[RX_LINWIN_MAXM][RX_LINWIN_MAXM] = cached ? w.dPhi[dSlot] : dphiLoc;
  linCmtRowExp e;
  e.have = 0;
  e.expa = 0.0;

  if (!cached || !w.phiABuilt[dSlot]) {
    linCmtPhiAssemble(w, e, ncmt, oral0, m, nL, dSlot, jIdx, nreq, dt,
                      phi, dphi);
    if (cached) w.phiABuilt[dSlot] = 1;
  }

  double bv[RX_LINWIN_MAXM], dbv[RX_LINWIN_MAXP][RX_LINWIN_MAXM];
  const double rDepot = oral0 ? rate[0] : 0.0;
  const double R = rate[oral0] + rDepot;
  const bool affine = (rDepot != 0.0) ||
    (ncmt == 1 ? (fabs(R) > sqrt(DBL_EPSILON)) : (R > 0.0));
  if (affine)
    linCmtPhiAffine(w, e, ncmt, oral0, m, nL, dSlot, jIdx, nreq, dt, rate,
                    rDepot, R, bv, dbv);

  for (int r = 0; r < m; r++) {
    double v = affine ? bv[r] : 0.0;
    for (int c = 0; c < m; c++) v += phi[r][c]*ypv[c];
    lcb.fx(r, 0) = v;
    lcb.lc.Asave_[r] = v;
  }
  for (int s = 0; s < nreq; s++) {
    const int j = jIdx[s];
    for (int r = 0; r < m; r++) {
      double d = affine ? dbv[j][r] : 0.0;
      for (int c = 0; c < m; c++) d += phi[r][c]*J(c, j) + dphi[j][r][c]*ypv[c];
      lcb.Js(r, s) = d;
    }
  }
  return true;
}

// Multi-directional (dualN) row tail: the same window+tail evaluation the
// per-direction fvar loop below performs, but with every requested direction
// carried as a separate tangent through ONE pass.  The closed form -- the
// exponentials on a delta-memo miss, the divisions of the depot transfer,
// the whole kernel arithmetic -- is therefore evaluated once per row instead
// of once per direction.  dualN mirrors each stan/math/fwd rule's operation
// order, and the kernel is the identical template, so slot si here computes
// exactly what the fvar pass for that direction computes: results are
// bitwise identical, not merely equal to round-off.
// The window's eigen-decomposition, seeded into the dual spectral structures:
// the VALUES once for the row, then one TANGENT per requested direction into
// that direction's slot.  Only the eigen-decomposition is laid out per
// compartment count, so keeping the ncmt branch here leaves the caller
// reading as the sequence it is -- seed, evaluate, unpack.
template <int N>
static void linCmtDualSpectralValue(const linCmtWin &w, int ncmt,
                                    stan::math::solComp2struct<stan::math::dualN<N> > &s2,
                                    stan::math::solComp3struct<stan::math::dualN<N> > &s3) {
  typedef stan::math::dualN<N> dv;
  if (ncmt == 2) {
    for (int i = 0; i < 2; i++) {
      s2.L(i, 0) = dv(w.L[i]);
      for (int r = 0; r < 2; r++) {
        s2.C1(r, i) = dv(w.C[0][r][i]);
        s2.C2(r, i) = dv(w.C[1][r][i]);
      }
    }
  } else if (ncmt == 3) {
    for (int i = 0; i < 3; i++) {
      s3.L(i, 0) = dv(w.L[i]);
      for (int r = 0; r < 3; r++) {
        s3.C1(r, i) = dv(w.C[0][r][i]);
        s3.C2(r, i) = dv(w.C[1][r][i]);
        s3.C3(r, i) = dv(w.C[2][r][i]);
      }
    }
  }
}

template <int N>
static void linCmtDualSpectralTangent(const linCmtWin &w, int ncmt, int j, int si,
                                      stan::math::solComp2struct<stan::math::dualN<N> > &s2,
                                      stan::math::solComp3struct<stan::math::dualN<N> > &s3) {
  if (ncmt == 2) {
    for (int i = 0; i < 2; i++) {
      s2.L(i, 0).d_[si] = w.dL[j][i];
      for (int r = 0; r < 2; r++) {
        s2.C1(r, i).d_[si] = w.dC[j][0][r][i];
        s2.C2(r, i).d_[si] = w.dC[j][1][r][i];
      }
    }
  } else if (ncmt == 3) {
    for (int i = 0; i < 3; i++) {
      s3.L(i, 0).d_[si] = w.dL[j][i];
      for (int r = 0; r < 3; r++) {
        s3.C1(r, i).d_[si] = w.dC[j][0][r][i];
        s3.C2(r, i).d_[si] = w.dC[j][1][r][i];
        s3.C3(r, i).d_[si] = w.dC[j][2][r][i];
      }
    }
  }
}

template <int N>
static bool linCmtSeqTailDualN(linB_t &lcb, linCmtWin &w, int ncmt, int oral0,
                               int npars, int nd, int dSlot, int m,
                               const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &J,
                               const double *ypv) {
  typedef stan::math::dualN<N> dv;
  stan::math::linCmtStan &lc = lcb.lc;
  int nL = (ncmt == 1) ? 1 : ncmt;
  dv kaV(w.ka), k10(w.k10);
  stan::math::solComp2struct<dv> s2;
  stan::math::solComp3struct<dv> s3;
  // Window constants: values once, tangents per requested slot below.
  linCmtDualSpectralValue<N>(w, ncmt, s2, s3);
  dv preEv[RX_LINWIN_MAXM];
  const dv *preE = NULL;
  if (dSlot >= 0) {
    for (int i = 0; i < nL; i++) preEv[i] = dv(w.expL[dSlot][i]);
    preEv[nL] = oral0 ? dv(w.expKa[dSlot]) : dv(0.0);
    preE = preEv;
  }
  dv yp[RX_LINWIN_MAXM], ret[RX_LINWIN_MAXM];
  for (int c = 0; c < m; c++) yp[c] = dv(ypv[c]);
  for (int c = 0; c < RX_LINWIN_MAXM; c++) ret[c] = dv(0.0);
  // Tangent slots, in the canonical requested order updateJfromJs expects.
  int si = 0;
  for (int j = 0; j < npars; j++) {
    int bit = (oral0 && j == 2*ncmt) ? diffKa : (diffP1 << j);
    if ((nd & bit) == 0) continue;
    if (si >= N) return false;
    kaV.d_[si] = w.dka[j];
    k10.d_[si] = w.dk10[j];
    linCmtDualSpectralTangent<N>(w, ncmt, j, si, s2, s3);
    if (dSlot >= 0) {
      for (int i = 0; i < nL; i++) preEv[i].d_[si] = w.dExpL[dSlot][j][i];
      if (oral0) preEv[nL].d_[si] = w.dExpKa[dSlot][j];
    }
    for (int c = 0; c < m; c++) yp[c].d_[si] = J(c, j);
    si++;
  }
  if (si != N) return false;
  if (ncmt == 1) lc.linCmtStan1Tail<dv>(k10, yp, kaV, ret, preE);
  else if (ncmt == 2) lc.linCmtStan2Tail<dv>(s2, yp, kaV, ret, preE);
  else lc.linCmtStan3Tail<dv>(s3, yp, kaV, ret, preE);
  for (int c = 0; c < m; c++) {
    lcb.fx(c, 0) = ret[c].v_;
    lc.Asave_[c] = ret[c].v_;
    for (int i = 0; i < N; i++) lcb.Js(c, i) = ret[c].d_[i];
  }
  return true;
}

// EXPLORATION ONLY (RX_LINCMT_ABLATE, default 0 = off): ablation levels
// used to measure what share of a sensitivity row is the per-direction
// fvar work, i.e. the ceiling of a transition-matrix propagation that
// would replace it with plain-double multiply-adds.  1 skips the Tail
// kernel, 2 skips the whole per-direction body (constant fill, yp/preE
// construction and the kernel).  Both produce WRONG (but finite and
// bounded) derivatives -- timing counterfactuals, never a solve mode.
static int linCmtAblateMode() {
  static int mode = -1;
  if (mode < 0) {
    const char *e = getenv("RX_LINCMT_ABLATE");
    mode = (e == NULL) ? 0 : atoi(e);
  }
  return mode;
}

// Sequential window+tail row Jacobian (the amortization the hybrid's
// observation phase already uses, applied to EVERY ordinary row): the
// theta-only constants (k10 or the eigen-decomposition L/C, and ka) and
// their tangents come from the theta-keyed window, so each requested
// direction evaluates only the dt-dependent tail -- no macros2micros and
// no eigen-decomposition per row.  Mathematically identical to
// linCmtFwdJac under the AD path (isAD passthrough); steady-state rows
// never come here (the SS kernels are not factored into constants+tail),
// and any other shape falls back to the full evaluator.  Outputs match
// linCmtFwdJac exactly: fx, the masked Js (columns in canonical requested
// order, as updateJfromJs expects) and the Asave_ amounts for the next
// row's carry.
static bool linCmtSeqTailJac(linB_t &lcb, linCmtBind &wsp, int phiCtl,
                             int subjId, int idx, int dual) {
  stan::math::linCmtStan &lc = lcb.lc;
  if (lc.type_ != linCmtNormal) return false;
  int ncmt = lc.ncmt_, oral0 = lc.oral0_, trans = lc.trans_;
  int npars = lc.getNpars();
  if (npars > RX_LINWIN_MAXP || ncmt + oral0 > RX_LINWIN_MAXM) return false;
  int m = ncmt + oral0;
  const double *thetaD = getLinCmtDoubleAddr(lcb, linCmtBaddrTheta);
  linCmtWin &w = wsp.win;
  if (!w.valid || w.ncmt != ncmt || w.oral0 != oral0 || w.trans != trans ||
      w.npars != npars || memcmp(w.theta, thetaD, npars*sizeof(double)) != 0) {
    linCmtWinFill(lc, w, thetaD, ncmt, oral0, trans);
  }
  {
    // The window's tails use the closed forms; a row in a confluence band
    // (nlmixr2/rxode2lincmt#18) takes the full path, which routes it through
    // the generator.  Same rule as linCmtStan{1,2,3}.
    double L[3];
    if (ncmt == 1) L[0] = w.k10;
    else for (int i = 0; i < ncmt; i++) L[i] = w.L[i];
    if (lc.dt_ > 0.0 &&
        stan::math::linCmtStan::linCmtRateBand(L, ncmt, oral0 != 0, w.ka, true, lc.dt_)) {
      return false;
    }
  }
  // One delta-memo lookup per row; every requested direction reuses the
  // slot (the exponentials are shared, only the tangent differs by j).
  int memoOn = (linCmtDeltaMemoForce >= 0) ? linCmtDeltaMemoForce : w.deltaMemoOn;
  int dHit = 0, dCross = 0;
  int dSlot = memoOn ? linCmtWinDeltaSlot(w, lc.dt_, idx, &dHit, &dCross) : -1;
  // double Alast reconstruction once per row (shared by every direction);
  // J's columns align with linCmtFillTheta's order (ka last when oral).
  lc.restoreJacTo(lc.A_, lc.fwdJ_);
  const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> &J = lc.fwdJ_;
  double AlastA[RX_LINWIN_MAXM], ypv[RX_LINWIN_MAXM];
  for (int c = 0; c < m; c++) {
    double s = lc.A_[c];
    for (int k = 0; k < npars; k++) s -= J(c, k)*thetaD[k];
    AlastA[c] = s;
    double v = AlastA[c];
    for (int k = 0; k < npars; k++) v += J(c, k)*thetaD[k];
    ypv[c] = v;
  }
  int nd = lc.numDiff_;
  if (nd == 0) nd = 127;
  int si = 0;
  bool first = true;
  const int ablate = linCmtAblateMode();
  lcb.fx.resize(m);
  // Engage rule: a transition matrix only pays for itself when it is
  // REUSED, and the evidence for that is a delta-memo hit from a
  // DIFFERENT row (dCross) -- that, and only that, says this interval
  // recurs in the design under this theta.  A hit from the same row
  // asking again is not evidence: one row reaches here several times in a
  // solve and far more across a fit's inner re-walks, and treating those
  // as reuse engaged a matrix on gaps that never recur.  So Phi is
  // assembled on the first cross-row hit for a slot and reused
  // thereafter, and never on a miss -- a design whose intervals never
  // repeat builds no Phi at all, in a fit as in a single solve, so it
  // cannot be slowed down by this path.  Infusion rows are affine rather
  // than linear in the prior state and keep the tail below.
  int phiForce = linCmtPhiForce();
  int phiOn = (phiForce >= 0) ? phiForce : phiCtl;
  // ... and a row index that has not advanced means a new solve reached
  // this window, even when the subject identifier happens to repeat.
  // Closed-form assembly: cheap enough for every ordinary row, so it needs
  // neither a delta-memo hit nor evidence that the interval recurs, and it
  // carries the depot and infusion terms rather than excluding them.
  if (phiOn == 2) {
    if (linCmtPhiAnalyticRow(lcb, w, ncmt, oral0, npars, nd, dSlot, m, J, ypv,
                             lc.dt_, lc.rate_)) {
#pragma omp atomic
      linCmtPhiARowN++;
      return true;
    }
    return false; // nothing requested
  }
  if (phiOn == 1 && (w.phiId != subjId || idx < w.phiLastIdx)) {
    // Start every pass over a subject from the same blank interval state,
    // so that the answer to "has this interval been seen before" -- and
    // with it which rows propagate through a matrix and which evaluate the
    // tail -- is a property of the design and not of what ran before.
    //
    // The window used to be per THREAD, which is what made this necessary:
    // without it a subject inherited whichever intervals the previous
    // subject on that thread had cached, so the last digits of a solve
    // moved with the thread count.  The window now belongs to the
    // INDIVIDUAL, so that particular hazard is gone by construction and the
    // subject-id half of this test can never fire twice; what remains is
    // the per-pass restart (idx moving backwards), which is still the thing
    // that keeps repeated passes over one subject identical.
    w.phiId = subjId;
    w.nDelta = 0;
    w.deltaNext = 0;
    w.missRun = 0;
    w.lastDelta = NA_REAL;
    w.lastIdx = -1;
    w.delta[RX_LINWIN_SOLO] = NA_REAL;
    for (int i = 0; i < RX_LINWIN_SLOTS; i++) w.phiBuilt[i] = w.phiABuilt[i] = 0;
    dHit = dCross = 0;
    dSlot = memoOn ? linCmtWinDeltaSlot(w, lc.dt_, idx, &dHit, &dCross) : -1;
  }
  if (phiOn == 1) w.phiLastIdx = idx;
  if (phiOn == 1 && dSlot >= 0 && (dCross || w.phiBuilt[dSlot])) {
    bool rateFree = true;
    for (int c = 0; c < m; c++) {
      if (lc.rate_[c] != 0.0) { rateFree = false; break; }
    }
    if (rateFree) {
      if (!w.phiBuilt[dSlot]) {
        linCmtPhiBuild(lc, w, dSlot, ncmt, oral0, npars, nd);
      }
      for (int j = 0; j < npars; j++) {
        int bit = (oral0 && j == 2*ncmt) ? diffKa : (diffP1 << j);
        if ((nd & bit) == 0) continue;
        for (int r = 0; r < m; r++) {
          double d = 0.0;
          for (int c = 0; c < m; c++) {
            d += w.phi[dSlot][r][c]*J(c, j) + w.dPhi[dSlot][j][r][c]*ypv[c];
          }
          if (first) {
            double v = 0.0;
            for (int c = 0; c < m; c++) v += w.phi[dSlot][r][c]*ypv[c];
            lcb.fx(r, 0) = v;
            lc.Asave_[r] = v;
          }
          lcb.Js(r, si) = d;
        }
        first = false;
        si++;
      }
      if (first) return false;
#pragma omp atomic
      linCmtPhiRowN++;
      return true;
    }
  }
  // One pass carrying every requested direction, instead of the loop below.
  // Skipped under the ablation knob, which is defined only for the
  // per-direction path it is measuring.
  if (dual && ablate == 0) {
    int nreq = 0;
    for (int j = 0; j < npars; j++) {
      int bit = (oral0 && j == 2*ncmt) ? diffKa : (diffP1 << j);
      if ((nd & bit) != 0) nreq++;
    }
    bool done = false;
    switch (nreq) {
    case 1: done = linCmtSeqTailDualN<1>(lcb, w, ncmt, oral0, npars, nd, dSlot, m, J, ypv); break;
    case 2: done = linCmtSeqTailDualN<2>(lcb, w, ncmt, oral0, npars, nd, dSlot, m, J, ypv); break;
    case 3: done = linCmtSeqTailDualN<3>(lcb, w, ncmt, oral0, npars, nd, dSlot, m, J, ypv); break;
    case 4: done = linCmtSeqTailDualN<4>(lcb, w, ncmt, oral0, npars, nd, dSlot, m, J, ypv); break;
    case 5: done = linCmtSeqTailDualN<5>(lcb, w, ncmt, oral0, npars, nd, dSlot, m, J, ypv); break;
    case 6: done = linCmtSeqTailDualN<6>(lcb, w, ncmt, oral0, npars, nd, dSlot, m, J, ypv); break;
    case 7: done = linCmtSeqTailDualN<7>(lcb, w, ncmt, oral0, npars, nd, dSlot, m, J, ypv); break;
    default: break;
    }
    if (done) {
#pragma omp atomic
      linCmtSeqDualN++;
      return true;
    }
  }
  for (int j = 0; j < npars; j++) {
    int bit = (oral0 && j == 2*ncmt) ? diffKa : (diffP1 << j);
    if ((nd & bit) == 0) continue;
    if (ablate == 2) {
      // Counterfactual cost of a transition-matrix step: 2*m*m double
      // multiply-adds per direction, no fvar, no transcendentals.
      double e0 = (dSlot >= 0) ? w.expL[dSlot][0] : 0.5;
      for (int c = 0; c < m; c++) {
        double v = 0.0, d = 0.0;
        for (int r = 0; r < m; r++) {
          v += e0*ypv[r];
          d += e0*J(r, j);
        }
        if (first) { lcb.fx(c, 0) = v; lc.Asave_[c] = v; }
        lcb.Js(c, si) = d;
      }
      first = false;
      si++;
      continue;
    }
    linCmtFv kaV(w.ka, w.dka[j]);
    linCmtFv k10(w.k10, w.dk10[j]);
    stan::math::solComp2struct<linCmtFv> s2;
    stan::math::solComp3struct<linCmtFv> s3;
    if (ncmt == 2) {
      for (int i = 0; i < 2; i++) {
        s2.L(i, 0) = linCmtFv(w.L[i], w.dL[j][i]);
        for (int r = 0; r < 2; r++) {
          s2.C1(r, i) = linCmtFv(w.C[0][r][i], w.dC[j][0][r][i]);
          s2.C2(r, i) = linCmtFv(w.C[1][r][i], w.dC[j][1][r][i]);
        }
      }
    } else if (ncmt == 3) {
      for (int i = 0; i < 3; i++) {
        s3.L(i, 0) = linCmtFv(w.L[i], w.dL[j][i]);
        for (int r = 0; r < 3; r++) {
          s3.C1(r, i) = linCmtFv(w.C[0][r][i], w.dC[j][0][r][i]);
          s3.C2(r, i) = linCmtFv(w.C[1][r][i], w.dC[j][1][r][i]);
          s3.C3(r, i) = linCmtFv(w.C[2][r][i], w.dC[j][2][r][i]);
        }
      }
    }
    linCmtFv yp[RX_LINWIN_MAXM], ret[RX_LINWIN_MAXM];
    for (int c = 0; c < m; c++) yp[c] = linCmtFv(ypv[c], J(c, j));
    for (int c = 0; c < RX_LINWIN_MAXM; c++) ret[c] = linCmtFv(0.0, 0.0);
    linCmtFv preEv[RX_LINWIN_MAXM];
    const linCmtFv *preE = NULL;
    if (dSlot >= 0) {
      int nL = (ncmt == 1) ? 1 : ncmt;
      for (int i = 0; i < nL; i++) {
        preEv[i] = linCmtFv(w.expL[dSlot][i], w.dExpL[dSlot][j][i]);
      }
      preEv[nL] = oral0 ? linCmtFv(w.expKa[dSlot], w.dExpKa[dSlot][j]) :
        linCmtFv(0.0, 0.0);
      preE = preEv;
    }
    if (ablate == 1) {
      // Counterfactual: the per-direction constants are still built, only
      // the tail kernel itself is replaced by a bounded stand-in.
      double e0 = (dSlot >= 0) ? w.expL[dSlot][0] : 0.5;
      for (int c = 0; c < m; c++) {
        ret[c] = linCmtFv(e0*yp[c].val_, e0*yp[c].d_);
      }
    } else if (ncmt == 1) lc.linCmtStan1Tail<linCmtFv>(k10, yp, kaV, ret, preE);
    else if (ncmt == 2) lc.linCmtStan2Tail<linCmtFv>(s2, yp, kaV, ret, preE);
    else lc.linCmtStan3Tail<linCmtFv>(s3, yp, kaV, ret, preE);
    if (first) {
      for (int c = 0; c < m; c++) {
        lcb.fx(c, 0) = ret[c].val_;
        lc.Asave_[c] = ret[c].val_;
      }
      first = false;
    }
    for (int c = 0; c < m; c++) lcb.Js(c, si) = ret[c].d_;
    si++;
  }
  if (first) return false; // nothing requested: let the full path decide
  return true;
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
    lcC.linAcalcAlastVal(theta);
    lcC.evalValTo(theta, fx);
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

      lc.linAcalcAlastVal(theta);
      lc.evalValTo(theta, fx);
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



// linCmtB's which1 = -3 case: the dose-time (moving boundary) sensitivity.
//
// `amt` holds the amounts at the requested time from the which1=-1/which2=-1
// call the caller is required to have made, and the linear system's own
// right-hand side gives d/dL exactly (see linCmtStan::dAdt()).  `rate` is
// either the live ind->InfusionRate slice (while genuinely solving) or the
// linCmtBRateSlot() cache for that idx (a re-query, e.g. the output pass);
// see the caller in linCmtB().  The identity holds only while every dose
// feeding the linear system carries the same delay, which is a property of
// this individual's REGIMEN, so op->linCmtLagMask (which compartments the
// model lags) is compared against the compartments actually dosed: an
// individual that doses no lagged compartment (including one that doses
// none at all and runs off an initial condition) gets an exact 0, and one
// mixing lagged and unlagged doses gets NA_REAL rather than the biased
// single-delay answer (nlmixr2/rxode2#1237).  Also NA_REAL for a call that
// does not describe the model `lc` is set up for, when `rate` could not be
// recovered (NULL -- see linCmtBRateSlot()), for a steady-state infusion
// (linCmtDoseScan()), or for an out of range `which2`.
static inline double linCmtBdoseTime(stan::math::linCmtStan &lc,
                                     const Eigen::Matrix<double, Eigen::Dynamic, 1> &amt,
                                     rx_solving_options_ind *ind,
                                     rx_solving_options *op,
                                     const double *rate,
                                     int ncmt, int oral0, int which2, int trans,
                                     double p1, double v1,
                                     double p2, double p3,
                                     double p4, double p5,
                                     double ka) {
  if (lc.ncmt_ != ncmt || lc.oral0_ != oral0 || lc.trans_ != trans ||
      (int)amt.size() != ncmt + oral0) {
    return NA_REAL;
  }
  if (which2 != -3 && (which2 < 0 || which2 >= ncmt + oral0)) return NA_REAL;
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
      // here, and it is exact even for the steady-state infusion refused
      // below.)  This covers an individual with no linCmt() dose at all,
      // whose amounts are whatever the initial conditions put there -- those
      // are not delayed either, so -dA/dt would be a nonzero answer to a
      // question whose answer is 0.
      return 0.0;
    }
    if ((dosed & ~OPT(op, linCmtLagMask)) != 0) {
      // Some doses are delayed and some are not, so there is no single delay
      // to differentiate wrt.  Refuse rather than return the single-delay
      // answer, which is biased by the undelayed doses' contribution -- see
      // nlmixr2/rxode2#1237.
      return NA_REAL;
    }
  }
  if (rate == NULL) return NA_REAL;
  if (ssInf) return NA_REAL;
  Eigen::Matrix<double, Eigen::Dynamic, 1> th(lc.getNpars());
  if (!linCmtFillTheta(th, ncmt, oral0, p1, v1, p2, p3, p4, p5, ka)) {
    return NA_REAL;
  }
  Eigen::Matrix<double, Eigen::Dynamic, 2> gm =
    stan::math::macros2micros(th, ncmt, trans);
  Eigen::Matrix<double, Eigen::Dynamic, 1> dot(ncmt + oral0);
  lc.dAdt(amt, gm, ka, rate, dot);
  if (which2 == -3) return -dot(oral0, 0) / lc.getVc(th);
  if (which2 >= 0 && which2 < ncmt + oral0) return -dot(which2, 0);
  return NA_REAL;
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
                                       const double *O, const double *P, int seeded) {
  if (m <= 0 || m > RX_LINCMT_ORIGIN_MAX) return;
  double *slot = linCmtOriginSlot(ind, idx, RX_LINCMT_ORIGIN_SLOTW(m), 1);
  if (slot == NULL) return;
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
// Roll the row-entry state forward the first time a NEW row is advanced.
// Every later call for the same row recomputes from that same entry, so the
// many re-entries a mixed linCmt()+ODE model makes within one row (dydt fires
// at every internal solver step) cannot accumulate; the last call wins, which
// is where copyLinCmt() takes the amounts from too.
//
// Recomputing (rather than stepping) is what the surrounding machinery already
// does: ind->tprior is set once per event interval by preSolve(), never per
// internal step, so linCmtBsolveRow()'s dt = _t - ind->tprior spans the whole
// interval on every call and `aPrev` stays the interval's starting amounts
// until copyLinCmt() writes at the end of it.  Advancing incrementally instead
// read ~16% off on a mixed linCmt()+ODE model.  A steady-state record runs its
// SS solve and the normal advance that follows it at the SAME idx, so
// ind->linSS is part of the row's identity.
static inline void linCmtOriginRollForward(rx_solving_options_ind *ind, linCmtBind &b,
                                           int idx) {
  if (IND(ind, linCmtOriginIdx) == idx && IND(ind, linCmtOriginSS) == IND(ind, linSS)) return;
  if (IND(ind, linCmtOriginIdx) >= 0) {
    memcpy(IND(ind, linCmtOrigin), IND(ind, linCmtOriginOut), sizeof(IND(ind, linCmtOrigin)));
    IND(ind, linCmtOriginSeeded) = IND(ind, linCmtOriginOutSeeded);
    memcpy(b.originP, b.originPOut, sizeof(b.originP));
  }
  b.originFrom = IND(ind, linCmtOriginIdx);
  IND(ind, linCmtOriginIdx) = idx;
  IND(ind, linCmtOriginSS) = IND(ind, linSS);
}

// A steady-state record establishes the amounts analytically, replacing
// whatever was there, so the whole result came through the SS dose's own
// compartment, and nothing is left of the initial amounts.  Returns the
// seeded state to record (2 = the compartment could not be identified, so
// nothing may be attributed).
static inline int linCmtOriginSeedSs(rx_solving_options_ind *ind,
                                     rx_solving_options *op, double *O, double *P,
                                     const Eigen::Matrix<double, Eigen::Dynamic, 1> &fx,
                                     int m) {
  int cmt = (IND(ind, linSS) == linCmtSsBolus) ? IND(ind, linSSbolusCmt) : IND(ind, cmt);
  int q0 = cmt - OPT(op, linOffset);
  memset(O, 0, sizeof(IND(ind, linCmtOriginOut)));
  std::fill(P, P + RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX, 0.0);
  if (q0 < 0 || q0 >= m || (int)fx.size() != m) return 2;
  for (int j = 0; j < m; ++j) O[q0*RX_LINCMT_ORIGIN_MAX + j] = fx(j, 0);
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
                                   int ncmt, int oral0, int trans, int m) {
  const int st = RX_LINCMT_ORIGIN_MAX;
  for (int j = 0; j < m; ++j) {
    double sum = linCmtOriginIniAmt(ind, op, P, m, j);
    for (int q = 0; q < m; ++q) sum += O[q*st + j];
    O[j*st + j] += aPrev[j] - sum;
  }
  if ((int)th.size() != 2*ncmt + oral0) return 2;
  double ka = oral0 ? th(2*ncmt, 0) : 0.0;
  Eigen::Matrix<double, Eigen::Dynamic, 2> g =
    stan::math::macros2micros(th, ncmt, trans);
  for (int q = 0; q < m; ++q) {
    linCmtOriginCarryRow(lc, g, ka, O + q*st, linCmtOriginRateIdx(q, oral0), rate,
                         oral0, m);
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
                                       int ncmt, int oral0, int trans, int idx) {
  const int m = ncmt + oral0;
  if (m <= 0 || m > RX_LINCMT_ORIGIN_MAX) return;
  linCmtBind &b = linCmtBindGet(ind);
  linCmtOriginRollForward(ind, b, idx);
  double *O = IND(ind, linCmtOriginOut);
  memcpy(O, IND(ind, linCmtOrigin), sizeof(IND(ind, linCmtOriginOut)));
  double *P = b.originPOut;
  memcpy(P, b.originP, sizeof(b.originPOut));
  b.originPSet = 1;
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
    sOut = linCmtOriginSeedSs(ind, op, O, P, fx, m);
  } else if (sIn == 2) {
    // Poisoned by an earlier record whose origin could not be identified;
    // there is nothing to attribute the amounts to any more.
    sOut = 2;
  } else {
    sOut = linCmtOriginStep(lc, ind, op, O, P, aPrev, rate, th, ncmt, oral0, trans, m);
  }
  IND(ind, linCmtOriginOutSeeded) = sOut;
  linCmtOriginCacheRow(ind, idx, m, O, P, sOut);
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
// recovered or a steady-state infusion into q itself (its rate is not carried
// past the SS solve; see linCmtDoseScan()).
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
// divide among them -- see linCmtDoseScan().  `ssInfQ` additionally reports a
// steady-state infusion reaching origin `q`, whose rate is not carried past
// the SS solve.
static inline bool linCmtOriginFollows(rx_solving_options_ind *ind,
                                       rx_solving_options *op, int q, int *ssInfQ,
                                       bool doseTime) {
  int dosed, ssInf, ssInfMask, unsplit;
  linCmtDoseScan(ind, op, &dosed, &ssInf, &ssInfMask, &unsplit);
  if (ssInfQ != NULL) *ssInfQ = (ssInfMask & (1 << q)) != 0;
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
  int ssInfQ = 0;
  if (!linCmtOriginFollows(ind, op, q, &ssInfQ, which1 == -9)) return NA_REAL;
  if (which1 == -10) {
    return linCmtOriginAmount(lc, origin, th, oral0, q, out);
  }
  if (rate == NULL || ssInfQ) return NA_REAL;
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
  if (!linCmtOriginFollows(ind, op, j, NULL, false)) return NA_REAL;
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
  if (ncmt == 1) lc.linCmtStan1<linCmtFv>(gF, yp0, kaV, ret);
  else if (ncmt == 2) lc.linCmtStan2<linCmtFv>(gF, yp0, kaV, ret);
  else lc.linCmtStan3<linCmtFv>(gF, yp0, kaV, ret);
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
    *out = lcb.Jg(which2);
    return true;
  }
  return false;
}

// The first record from `i` stepping by `step` (-1 or 1, stopping before
// `end`) with a cached decomposition, or -1.  Past the cache's end (a NULL
// slot) nothing later is cached; earlier records may be.
static inline int linCmtOriginCached(rx_solving_options_ind *ind, int i, int step,
                                     int end, int w, int flag) {
  for (; i != end; i += step) {
    const double *s = linCmtOriginSlot(ind, i, w, 0);
    if (s == NULL) {
      if (step > 0) return -1;
    } else if (s[flag] != 0.0) {
      return i;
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
// first advance (a record at the first record's time, no cached slot yet) the
// initial-condition row is the initial amounts.  A model tracking no origin, or a later record with no
// cached decomposition to build on, stays NA.  Writes the decomposition to O
// and the initial-amount propagator to P (each RX_LINCMT_ORIGIN_MAX squared;
// no advance since the cached record leaves the propagator as it was) and
// *rateIdx the record whose cached rate
// applies here: the next advanced one, whose rate is the one in force after
// this time's events (-1: none); returns the seeded state (0 or 2: NA).
static inline int linCmtOriginUnsolved(rx_solving_options_ind *ind, rx_solving_options *op,
                                       int idx, int m, double *O, double *P,
                                       int *rateIdx) {
  const int st = RX_LINCMT_ORIGIN_MAX;
  const int w = RX_LINCMT_ORIGIN_SLOTW(m);
  *rateIdx = -1;
  if (OPT(op, linCmtOriginMask) == 0) return 0;
  const int from = linCmtOriginCached(ind, idx, -1, -1, w, m*st);
  const double *slot = linCmtOriginSlot(ind, from, w, 0);
  const bool first = getTime(IND(ind, ix)[idx], ind) == getTime(IND(ind, ix)[0], ind);
  if (slot == NULL && !first) return 0;
  if (slot != NULL && slot[m*st] == 2.0) return 2;
  const int n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : INT_MAX;
  *rateIdx = linCmtOriginCached(ind, idx + 1, 1, n, w, m*st);
  if (*rateIdx < 0) *rateIdx = from;
  std::fill(O, O + st*st, 0.0);
  linCmtOriginPident(P);
  if (slot != NULL) {
    std::copy(slot, slot + m*st, O);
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
  int reQuery = (!IND(ind, doSS) && IND(ind, solvedIdx) >= idx);
  int mOrig = ncmt + oral0;
  const double *rate = reQuery ? linCmtBRateSlot(ind, idx, OPT(op, numLin), 0) : getLinRate;
  const double *origin = reQuery ?
    linCmtOriginSlot(ind, idx, RX_LINCMT_ORIGIN_SLOTW(mOrig), 0) :
    IND(ind, linCmtOriginOut);
  int seeded = IND(ind, linCmtOriginOutSeeded);
  if (reQuery) {
    seeded = (origin == NULL) ? 0 : (int)origin[mOrig*RX_LINCMT_ORIGIN_MAX];
  }
  // the initial-amount propagator (which1 = -11), as the decomposition
  const double *P = reQuery ?
    (origin == NULL ? NULL : origin + RX_LINCMT_ORIGIN_SLOTP(mOrig)) :
    linCmtBindGet(ind).originPOut;
  double unsolved[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX];
  double unsolvedP[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX];
  if (reQuery && seeded == 0 && mOrig > 0 && mOrig <= RX_LINCMT_ORIGIN_MAX) {
    int rateIdx = -1;
    seeded = linCmtOriginUnsolved(ind, op, idx, mOrig, unsolved, unsolvedP, &rateIdx);
    origin = unsolved;
    P = unsolvedP;
    if (rateIdx >= 0) rate = linCmtBRateSlot(ind, rateIdx, OPT(op, numLin), 0);
  }
  if (which1 == -11) {
    return linCmtBoriginIni(lcb.lc, ind, op, P, seeded, ncmt, oral0, which2, trans,
                            p1, v1, p2, p3, p4, p5, ka);
  }
  return linCmtBorigin(lcb.lc, ind, op, origin, seeded, rate, ncmt, oral0,
                       which1, which2, trans, p1, v1, p2, p3, p4, p5, ka);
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
  if (which1 == -3) {
    // idx already solved -> a re-query (e.g. the output pass) where
    // ind->InfusionRate has since been cleared/moved on; use the cached rate.
    const double *rate = (!IND(ind, doSS) && IND(ind, solvedIdx) >= idx) ?
      linCmtBRateSlot(ind, idx, OPT(op, numLin), 0) : getLinRate;
    *out = linCmtBdoseTime(lcb.lc, lcb.fx, ind, op, rate, ncmt, oral0, which2,
                           trans, p1, v1, p2, p3, p4, p5, ka);
  } else if (which1 == -4) {
    *out = linCmtBtransition(lcb, rx, ind, op, idx, _t, ncmt, oral0, which2, trans,
                             p1, v1, p2, p3, p4, p5, ka);
  } else if (which1 == -9 || which1 == -10 || which1 == -11) {
    *out = linCmtBoriginQuery(lcb, ind, op, idx, ncmt, oral0, which1, which2,
                              trans, p1, v1, p2, p3, p4, p5, ka);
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
                              Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &thetaSens) {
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
  } else if (linCmtSeqTailJac(lcb, wsp, RXS(rx, linCmtSensPhi), id, idx,
                              sensType == 32)) {
#pragma omp atomic
    linCmtSeqTailN++;
  } else if (sensType == 32) {
    // Steady-state rows (and any other shape the window cannot factor into
    // constants + tail) still get the single multi-direction pass.
#pragma omp atomic
    linCmtSeqFullN++;
    lcb.lc.linCmtDualJac(thetaSens, lcb.fx, lcb.Js);
  } else {
#pragma omp atomic
    linCmtSeqFullN++;
    lcb.lc.linCmtFwdJac(thetaSens, lcb.fx, lcb.Js);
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

// Doses whose input the second-order carries do not follow: a modeled lag,
// rate or duration (they move or reshape the input in time), an added steady
// state (ss = 2), and (ssCounts) a steady-state infusion.  A modeled bioavailability
// is not among them: it scales a dose amount, which carries no dependence on
// the PK parameters (the eta-space carry adds its own eta dependence as a
// jump).  rxode2 sets linCmtOriginMask for any modeled input, F included, so
// that mask is not the test.
static inline int linCmtSecondOrderUnsupported(rx_solving_options_ind *ind,
                                               rx_solving_options *op,
                                               int ssCounts) {
  int dosed = 0, ssInf = 0;
  linCmtDoseScan(ind, op, &dosed, &ssInf);
  // Both carries apply replace and multiply records themselves
  // (linCmtBhessEvents(), linCmtBetaSentinel()); an added steady state
  // (ss = 2) neither does.
  if (ssCounts && ssInf) return 1;
  if (OPT(op, linCmtLagMask) != 0) return 1;
  for (int i = 0; i < IND(ind, ndoses); ++i) {
    int wh, cmt, wh100, whI, wh0;
    getWh(getEvid(ind, IND(ind, idose)[i]), &wh, &cmt, &wh100, &whI, &wh0);
    int c = cmt - OPT(op, linOffset);
    if ((wh0 == EVID0_SS2 || wh0 == EVID0_SS20) &&
        (ssCounts || (c >= 0 && c < OPT(op, numLin)))) return 1;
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
static thread_local int linCmtHessThread = -1;
extern "C" void linCmtSetHessThread(int on) { linCmtHessThread = on; }
static inline bool linCmtHessOn(rx_solve *rx) {
  return (RXS(rx, ndiff) & diffHess) != 0 && linCmtHessThread != 0;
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
// -1: nothing solved yet, the parameter-free initial conditions.
static inline int linCmtBhessFrom(linCmtBind &wsp, int idx) {
  for (int i = idx < (int)wsp.hessHave.size() ? idx : (int)wsp.hessHave.size() - 1;
       i >= 0; --i) {
    if (wsp.hessHave[i]) return i;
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
  if (!linCmtHessOn(rx)) return;
  double *slot = linCmtBhessSlot(wsp, idx, ncmt, oral0);
  int from = linCmtBhessFrom(wsp, idx);
  if (from >= 0 && wsp.hessHave[from] == 2) {
    wsp.hessCur = -1;
    return;
  }
  // Has a replace, multiply or reset record, or a dose at the same time,
  // changed the amounts since the step?  The concentration's Hessian reads
  // them, so a step of length 0 then gives the Hessians of the amounts as they
  // are now.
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
  double central = from < 0 ? 0.0 : wsp.hessCen[from];
  if ((copy.empty() && (getAdvan(idx))[oral0] == central) ||
      !linCmtSensIsAD(RXS(rx, sensType))) {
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

// A step at a record before the last one taken is a new solve of the
// subject (an estimator re-solves the same subject at new etas: its solver
// starts again from the first record).  The history belongs to the previous
// solve -- its parameters, its last record -- so it starts over -- also when
// it starts at the record the last one ended on (a subject with one solved
// record).  A steady-state solve repeats its record (doSS) and keeps it.
static inline void linCmtBhessNewSolve(linCmtBind &wsp, rx_solving_options_ind *ind,
                                       rx_solving_options *op, int idx) {
  if (wsp.hessLast >= 0 &&
      (idx < wsp.hessLast || (idx == wsp.hessLast && !IND(ind, doSS)))) {
    std::fill(wsp.hessHave.begin(), wsp.hessHave.end(), (char)0);
    wsp.hessLast = -1;
    wsp.hessCur = -1;
    wsp.hessUnsupported = -1;
  }
  if (wsp.hessUnsupported < 0) {
    wsp.hessUnsupported = linCmtSecondOrderUnsupported(ind, op, 0);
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
// amounts).  ad: the row takes the AD Jacobian path.
static inline void linCmtBhessStep(linB_t &lcb, linCmtBind &wsp, rx_solve *rx,
                                   rx_solving_options_ind *ind,
                                   rx_solving_options *op, int idx,
                                   int ncmt, int oral0, bool ad,
                                   Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &theta) {
  if (!linCmtHessOn(rx)) return;
  linCmtBhessNewSolve(wsp, ind, op, idx);
  double *slot = linCmtBhessSlot(wsp, idx, ncmt, oral0);
  linCmtBhessTheta(wsp, theta);
  if (!ad || !linCmtSensIsAD(RXS(rx, sensType)) || wsp.hessUnsupported) {
    wsp.hessHave[idx] = 2; // NA, and so is anything inheriting from it
    wsp.hessCur = -1;
    return;
  }
  int m = ncmt + oral0, n = 2*ncmt + oral0;
  // The prior Hessians are those of the last step taken.  The solver always
  // advances from the most recent state -- record by record (in place, so
  // the buffer pointer does not say which step wrote it), through same-time
  // records it copies forward, through steady-state iterations on one
  // record, and from a steady-state bolus's closed-form pass into its
  // advance -- exactly as the Jacobian it carries.  None yet in this solve:
  // the parameter-free initial conditions.  It can be this record's own
  // slot, which the step overwrites, so that is copied first.
  int from = (wsp.hessLast >= 0 && wsp.hessLast < (int)wsp.hessHave.size() &&
              wsp.hessHave[wsp.hessLast] == 1) ? wsp.hessLast : -1;
  std::vector<double> HprevCopy;
  const double *Hprev = NULL;
  if (from >= 0) {
    Hprev = &wsp.hessHist[(size_t)from*wsp.hessStride];
    if (from == idx) {
      HprevCopy.assign(Hprev, Hprev + wsp.hessStride);
      Hprev = HprevCopy.data();
    }
  }
  if (Hprev != NULL &&
      !linCmtBhessEvents(ind, op, from, idx - 1, idx, m, n, Hprev, HprevCopy,
                         wsp.hessStride)) {
    wsp.hessUnsupported = 1;
    wsp.hessHave[idx] = 2;
    wsp.hessCur = -1;
    return;
  }
  Eigen::Matrix<double, Eigen::Dynamic, 1> th0 = theta;
  Eigen::Matrix<double, Eigen::Dynamic, 1> fx;
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> J;
  lcb.lc.linCmtFwdHess(th0, Hprev, true, fx, J, slot, slot + (size_t)m*n*n);
  wsp.hessHave[idx] = 1;
  wsp.hessCur = idx;
  wsp.hessLast = idx;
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
#pragma omp atomic
    linCmtValRestN++;
    double *acur = getAdvan(idx);
    lcb.lc.restoreJacTo(acur, lcb.J);
    lcb.lc.restoreFxTo(acur, lcb.fx);
    linCmtBhessRestore(lcb, rx, ind, op, wsp, idx, ncmt, oral0, theta);
    return;
  }
#pragma omp atomic
  linCmtValCompN++;
  lcb.lc.setDt(IND(ind, doSS) ? (IND(ind, tout) - IND(ind, tprior)) : (_t - IND(ind, tprior)));
  if (IND(ind, linCmtHparIndex) < -1 && idx >= 0) {
    // the parameters this record is advanced with (the eta-space carry
    // matches its interval's parameters against them)
    if ((int)wsp.solveThHave.size() <= idx) {
      wsp.solveTh.resize((size_t)(idx + 1)*7, 0.0);
      wsp.solveThHave.resize(idx + 1, 0);
    }
    for (int i = 0; i < 7; i++) wsp.solveTh[(size_t)idx*7 + i] = i < theta.size() ? theta(i) : 0.0;
    wsp.solveThHave[idx] = 1;
  }
  bool adRow = RXS(rx, ndiff) != 0 && IND(ind, linCmtHparIndex) < -1;
  linCmtBhessStep(lcb, wsp, rx, ind, op, idx, ncmt, oral0, adRow, theta);
  if (adRow) {
    linCmtBjac(lcb, wsp, rx, ind, RXS(rx, sensType), id, idx, theta, thetaSens);
    if (wsp.hessCur == idx) wsp.hessCen[idx] = lcb.fx(oral0);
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
#pragma omp atomic
  linCmtValLiteN++;
  wsp.liteIdx = idx;
  linCmtBmemoStore(lcb, wsp, ind, idx, _t, p1, v1, p2, p3, p4, p5, ka, val);
  return val;
}

// Keep the per-origin decomposition (which1 = -9/-10) in step, but only on
// a row that is GENUINELY being solved -- never on a restore/lhs re-query
// (it would advance the state twice) and never on an H-perturbed
// evaluation (its amounts belong to a perturbed parameter, not the solve).
// Opt-in: a model that moves or scales no linCmt() dose pays nothing.
static void linCmtBoriginRow(linB_t &lcb, rx_solving_options_ind *ind,
                             rx_solving_options *op, int idx, double *a, double *r,
                             Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, 1> > &thetaSens,
                             int ncmt, int oral0, int trans) {
  if (IND(ind, doSS) || IND(ind, solvedIdx) < idx) {
    // trueTheta(thetaSens) is what linCmtBsolveRow() just advanced the
    // amounts with, H perturbation and ndiff masking included, so the rows
    // stay in step with them on every pass -- an H-optimization probe solve
    // included, which is a genuine solve of its own (iniSubject() runs
    // before it) and must not be left without a decomposition.
    // trueTheta() takes a Matrix, and thetaSens is a Map over lcb's buffer.
    Eigen::Matrix<double, Eigen::Dynamic, 1> tsOrig = thetaSens;
    linCmtOriginAdvance(lcb.lc, ind, op, a, lcb.fx, r,
                        lcb.lc.trueTheta(tsOrig), ncmt, oral0, trans, idx);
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
      double P[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX];
      if (IND(ind, linCmtOriginSeeded) == 0) {
        linCmtOriginPident(P);
      } else {
        memcpy(P, b.originP, sizeof(P));
      }
      linCmtOriginCacheRow(ind, idx, mOrig, IND(ind, linCmtOrigin), P,
                           IND(ind, linCmtOriginSeeded));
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
  if (OPT(op, linCmtOriginMask) != 0 && IND(ind, _rxFlag) != 11) {
    linCmtBoriginRow(lcb, ind, op, idx, a, r, thetaSens, ncmt, oral0, trans);
  }
  lcb.lc.getJacCp(lcb.J, lcb.fx, theta, lcb.Jg);
  double val = lcb.lc.adjustF(lcb.fx, theta, IND(ind, linCmtHV));
  // fx/J/Jg are fresh for this row; no lazy restore may overwrite them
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
  int _tid = lcIndThread(ind, (int)__linCmtB.size());
  linB_t &lcb = __linCmtB[_tid];
  // Diagnostic only (linCmtBThreads()).  The plain read in front of the
  // atomic matters: this is on the entry of a function a FOCEi fit calls
  // upwards of a million times per objective evaluation, and the only
  // transition is 0 -> 1, so a racy read costs at worst one redundant
  // store and never a wrong answer.
  if (_tid < RX_LINCMTB_THREAD_SEEN && !linCmtBThreadSeen[_tid]) {
#pragma omp atomic write
    linCmtBThreadSeen[_tid] = 1;
  }
  // The individual's own carried state: window + value memo.  Because it
  // belongs to the individual, none of the keys below need the subject id
  // any more -- this block IS the subject.
  linCmtBind &wsp = linCmtBindGet(ind);
  if (which1 == -20 || which1 == -21) {
    return linCmtBhessRead(wsp, ncmt, oral0, which1, which2);
  }
  if (which1 <= -30 && which1 >= -39) {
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
    // ind->linCmtH NaN on AD solves, which never equals itself.  The row's
    // fx/J/Jg live with the thread slot, so the hit also needs this slot to
    // hold this individual's row.
    if (lcb.memoOwner == &wsp && wsp.memoIdx == idx && linCmtSameBits(wsp.memoT, _t) &&
        wsp.memoFlag == IND(ind, _rxFlag) && wsp.memoDoSS == (int)IND(ind, doSS) &&
        wsp.memoHpar == IND(ind, linCmtHparIndex) &&
        linCmtSameBits(wsp.memoH, IND(ind, linCmtH)) &&
        linCmtSameBits(wsp.memoHV, IND(ind, linCmtHV)) &&
        linCmtSameBits(wsp.memoArgs[0], p1) && linCmtSameBits(wsp.memoArgs[1], v1) &&
        linCmtSameBits(wsp.memoArgs[2], p2) && linCmtSameBits(wsp.memoArgs[3], p3) &&
        linCmtSameBits(wsp.memoArgs[4], p4) && linCmtSameBits(wsp.memoArgs[5], p5) &&
        linCmtSameBits(wsp.memoArgs[6], ka)) {
#pragma omp atomic
      linCmtMemoHitN++;
      return wsp.memoVal;
    }
  }
  return linCmtBbody(lcb, wsp, rx, ind, id, idx, _t, ncmt, oral0, which1, which2,
                     trans, p1, v1, p2, p3, p4, p5, ka);
}

// Second-order reads (see linCmtBhessStep).
static double linCmtBhessRead(linCmtBind &wsp, int ncmt, int oral0,
                              int which1, int which2) {
  int m = ncmt + oral0, n = 2*ncmt + oral0;
  if (which2 < 0 || wsp.hessCur == -1 || wsp.hessStride != m*n*n + n*n) {
    return NA_REAL;
  }
  const double *row = wsp.hessCur < 0 ? wsp.hessEv.data() :
    &wsp.hessHist[(size_t)wsp.hessCur*wsp.hessStride];
  int r = 0, kl = which2;
  if (which1 == -20) {
    r = which2 / 49;
    kl = which2 % 49;
    if (r >= m) return NA_REAL;
  } else {
    row += (size_t)m*n*n; // concentration block
  }
  int k = kl / 7, l = kl % 7;
  if (k >= n || l >= n) return NA_REAL;
  return row[(size_t)r*n*n + k + l*n];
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

// The -32 advance: one step of the carry from the previous record.
static inline void linCmtBetaAdvance(rx_solving_options_ind *ind, rx_solving_options *op,
                                     linCmtBind &wsp, double _t, int ncmt, int oral0,
                                     int trans, double p1, double v1, double p2, double p3,
                                     double p4, double p5, double ka) {
  const int E = wsp.etaE;
  if (wsp.etaScan < 0) {
    wsp.etaScan = linCmtSecondOrderUnsupported(ind, op, 1);
    if (wsp.etaScan) wsp.etaValid = 0;
  }
  int idx = IND(ind, idx);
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
                     wsp.etaC1.data(), wsp.etaC2.data(), &val);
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
  std::fill(wsp.etaF1.begin(), wsp.etaF1.end(), 0.0);
  std::fill(wsp.etaF2.begin(), wsp.etaF2.end(), 0.0);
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
  if (which1 == -39) return linCmtBetaStride(wsp, which2);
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
