// The entry of the adjoint (linCmtAdjObs.h) and the R entry point that tests it against the forward lanes of the kernel
#ifndef NDEBUG
#define NDEBUG // just in case
#endif
#define USE_FC_LEN_T
#define STRICT_R_HEADERS
#ifndef R_NO_REMAP
#define R_NO_REMAP // Rinternals.h length() would clash with the standard library (macOS)
#endif
#define _(String) (String)
#include <R.h>
#include <Rinternals.h>
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>
#include <deque>
#include "linCmtAdj.h"
#include "linCmtAdjObs.h"
#include "linCmtTape.h"
#include "linCmtExt.h"
#include "linCmtAdjApi.h"
#include "linCmtRec.h"

LCK_SHARED_J72(extern template);

namespace {
  struct HookIn {
    lck::AdjIn in;
    std::vector<lck::Rec> rec;
  };
  // the parameterisations macros2micros() knows; any other leaves the rates unset
  bool transOk(int nc, int trans) {
    return trans == 1 || trans == 2 || trans == 10 || trans == 11 || (nc == 2 && trans >= 3 && trans <= 5);
  }
  // model shape, lane and set counts, slots and the record matrix
  bool hookShapeOk(int nc, int o, int trans, int nl, SEXP th, SEXP rec) {
    const bool model = nc >= 1 && nc <= 3 && (o == 0 || o == 1) && transOk(nc, trans);
    const bool counts = nl >= 1 && nl <= lck::ADJ_MAXQ;
    const int nr = Rf_isMatrix(rec) ? Rf_ncols(rec) : 0;
    const bool cols = nr == 8 || nr == 9 || nr == 13 || nr == 17 || nr == 18;
    return model && counts && cols && Rf_length(th) == 2 * nc + o;
  }
  bool hookLanesOk(SEXP lane, int nSlot) {
    for (int e = 0; e < Rf_length(lane); ++e)
      if (INTEGER(lane)[e] < 0 || INTEGER(lane)[e] >= nSlot) return false;
    return true;
  }
  // the R inputs, checked before anything is allocated ((Rf_error) would skip the destructors)
  void hookCheck(SEXP ncmt, SEXP oral, SEXP trans, SEXP th, SEXP lane, SEXP rec) {
    const int nc = INTEGER(ncmt)[0], o = INTEGER(oral)[0], nl = Rf_length(lane);
    if (!hookShapeOk(nc, o, INTEGER(trans)[0], nl, th, rec)) (Rf_error)("lcAdjObs: bad model, lanes, sets or records");
    if (!hookLanesOk(lane, 2 * nc + o)) (Rf_error)("lcAdjObs: lane out of range");
  }
  // filled in place: in.rec points into h
  void hookIn(HookIn& h, SEXP ncmt, SEXP oral, SEXP trans, SEXP th, SEXP lane, SEXP rec) {
    h.in.ncmt = INTEGER(ncmt)[0];
    h.in.oral = INTEGER(oral)[0];
    h.in.trans = INTEGER(trans)[0];
    for (int i = 0; i < Rf_length(th); ++i) h.in.th[i] = REAL(th)[i];
    h.in.nLane = Rf_length(lane);
    for (int e = 0; e < h.in.nLane; ++e) h.in.lane[e] = INTEGER(lane)[e];
    const int nr = Rf_nrows(rec), nc = Rf_ncols(rec);
    const double *m = REAL(rec);  // columns dt rd rc ss tau tinf amt cmt
    for (int k = 0; k < nr; ++k)
      h.rec.push_back(lck::Rec{m[k], m[nr + k], m[2 * nr + k], (int)m[3 * nr + k], m[4 * nr + k], m[5 * nr + k],
                               m[6 * nr + k], (int)m[7 * nr + k], nc > 8 ? (int)m[8 * nr + k] : 0});
    for (int k = 0; k < nr && nc > 17; ++k) h.rec[k].tail = m[(size_t)17 * nr + k];
    for (int k = 0; k < nr && nc > 9; ++k)
      for (int i = 0; i < 4; ++i) {
        h.rec[k].drop[i] = m[(size_t)(9 + i) * nr + k];
        if (nc > 13) h.rec[k].more[i] = m[(size_t)(13 + i) * nr + k];
      }
    h.in.rec = &h.rec;
  }

  SEXP vec(const std::vector<double>& v, int nr, int nc) {
    SEXP r = PROTECT(Rf_allocMatrix(REALSXP, nr, nc));
    for (int s = 0; s < nr; ++s)
      for (int l = 0; l < nc; ++l) REAL(r)[s + (size_t)nr * l] = v[(size_t)s * nc + l];
    UNPROTECT(1);
    return r;
  }
}  // namespace

// replay of the tape through the kernel step: the ss start of each record, then its interval; th is one theta row
// (nth rows of 7, theta layout) per record index; rep[k * (ncmt + oral) + j]
extern "C" void linCmtTapeReplay(const void *tape, int nt, int ncmt, int oral, int trans, const double *th, int nth,
                                 double *rep) {
  const lck::TapeRow *tr = (const lck::TapeRow*)tape;
  const int m = ncmt + oral;
  for (int k = 0; k < nt; ++k) {
    if (tr[k].idx < 0 || tr[k].idx >= nth) {  // no theta row for this record
      std::fill(rep + (size_t)k * m, rep + (size_t)(k + 1) * m, NAN);
      continue;
    }
    lck::Disp<double> dp;
    lck::Micro<double> mc = lck::adjMicroD(ncmt, oral, trans, th + 7 * (size_t)tr[k].idx);
    mc.off = tr[k].rec.off;
    if (mc.off & 2) { mc.h12 = mc.k12; mc.h13 = mc.k13; mc.k10 = mc.k12 = mc.k13 = 0.0; }
    lck::makeDisp(dp, mc);
    double y[lck::MS], z[lck::MS];
    for (int j = 0; j < m; ++j) y[j] = tr[k].before[j];
    lck::Rec r = tr[k].rec;
    std::fill(r.drop, r.drop + lck::TAPE_N, 0.0);  // before already is without them
    lck::recStart(dp, r, y);
    lck::propagate(dp, y, tr[k].rec.rd, tr[k].rec.rc, tr[k].rec.dt, z);
    for (int j = 0; j < m; ++j) rep[(size_t)k * m + j] = z[j];
  }
}

// Are the amounts behind the steady-state row w those of its kind?  rxode2 iterates where the closed form gives no
// positive amount: only to its tolerances, and not to the end when it runs out of doses.  What is left is judged by the
// steady state without the amounts it is added to (ss = 2); where it is zero by those the iteration started from, and
// to 1e-6 at most (rxode2's ssAtol is absolute)
extern "C" int linCmtTapeSsOk(const lck::TapeRow *w, const lck::TapeSs *p, int ncmt, int oral) {
  lck::Disp<double> dp;
  lck::makeDisp(dp, lck::adjMicroD(ncmt, oral, p->trans, p->th));
  double y[lck::MS] = {0.0}, size = 0.0, off = 0.0, from = 0.0, add = 0.0;
  const int m = ncmt + oral;
  lck::Rec own = w->rec;
  own.carry = 0;
  lck::recStart(dp, own, y);
  for (int j = 0; j < m; ++j) {
    const double c = w->rec.carry ? w->before[j] : 0.0, d = std::fabs(y[j] + c - w->after[j]);
    if (!std::isfinite(d)) return 0;
    off = std::max(off, d);
    size = std::max(size, std::fabs(y[j]));
    from = std::max(from, std::fabs(p->from[j]));
    add = std::max(add, std::fabs(c));
  }
  const double scale = p->none && size == 0.0 ? std::min(from, 1.0) : size;
  return off <= 1e-6 * scale + 1e-13 * add;  // and the rounding of the sum
}

namespace {
  // the dose that enters each interval: the amounts on entry minus the amounts the previous row ended with (a row
  // with a steady-state start keeps the dose of its own record); 0 ok, 1 a bad record index, 2 a dose into more
  // than one compartment
  // false when row k is not a valid record in order (a record has the rows of its interval, one for each piece between
  // the doses rxode2 pushed into it, then the zero-length one of its carried steady state)
  bool tapeRowOrdered(const lck::TapeRow *tr, int k) {
    if (tr[k].idx < 0) return false;
    if (k > 0 && tr[k].idx < tr[k - 1].idx) return false;
    if (k > 0 && tr[k].idx == tr[k - 1].idx && !(tr[k].rec.ss != 0 ? tr[k].rec.carry && tr[k].rec.dt == 0.0
                                                                 : tr[k].rec.dt > 0.0))
      return false;
    return true;
  }
  // the dose entering row k into r (amt, cmt); returns the number of compartments it enters
  int rowDose(const lck::TapeRow *tr, int k, int m, lck::Rec& r) {
    if (k > 0 && !lck::hasDrop(r) && std::memcmp(tr[k].before, tr[k - 1].after, sizeof(double) * m) == 0) return 0;
    int nz = 0;
    for (int j = 0; j < m; ++j) {
      const double p = k > 0 ? tr[k - 1].after[j] * (1.0 - r.drop[j]) : 0.0, d = tr[k].before[j] - p;
      if (d == 0.0 || std::fabs(d) <= 1e-9 * std::max(std::fabs(tr[k].before[j]), std::fabs(p))) continue;
      if (nz == 0) { r.amt = d; r.cmt = j; }
      else r.more[j] = d;
      ++nz;
    }
    return nz;
  }
  // several: rows with doses into several compartments are served (the sweep wants no bars of the doses), else 2
  int tapeRecs(const lck::TapeRow *tr, int nt, int m, std::vector<lck::Rec>& rec, bool several) {
    for (int k = 0; k < nt; ++k) {
      if (!tapeRowOrdered(tr, k)) return 1;
      rec[k] = tr[k].rec;
      if (rec[k].ss != 0) continue;
      const int nz = rowDose(tr, k, m, rec[k]);
      if (nz > 1 && !several) return 2;
    }
    return 0;
  }
}  // namespace

namespace {
  // the tape row of every observation (-1: none at or before it, nothing depends on a slot there)
  bool obsRows(const linCmtAdjObsArgs *a, const lck::TapeRow *tr, int nt, std::vector<int>& row) {
    int k = -1, last = -1;
    for (int o = 0; o < a->nObs; ++o) {
      if (a->obsRow[o] < last) return false;
      last = a->obsRow[o];
      while (k + 1 < nt && tr[k + 1].idx <= last) ++k;
      row[o] = k;
    }
    return true;
  }
  bool modelOk(const linCmtAdjObsArgs *a) {
    return a->ncmt >= 1 && a->ncmt <= 3 && (a->oral == 0 || a->oral == 1) && transOk(a->ncmt, a->trans) && a->th;
  }
  bool lanesOk(const linCmtAdjObsArgs *a) {
    if (a->nLane < 1 || a->nLane > lck::ADJ_MAXQ || !a->lane) return false;
    for (int e = 0; e < a->nLane; ++e)
      if (a->lane[e] < 0 || a->lane[e] >= 2 * a->ncmt + a->oral) return false;
    return true;
  }
  bool obsArgsOk(const linCmtAdjObsArgs *a) {
    return a->nObs > 0 && a->obsRow && a->seed && a->H && a->p && modelOk(a) && lanesOk(a);
  }
}  // namespace

namespace {
  // the events rebuilt here have to give the amounts of the solve (end: NaN where it has none)
  bool sameAmounts(const std::vector<double>& y, const double *end) {
    double top = 0.0, off = 0.0;
    for (size_t i = 0; i < y.size(); ++i) {
      if (std::isnan(end[i])) continue;
      top = std::max(top, std::fabs(end[i]));
      off = std::isnan(y[i]) ? INFINITY : std::max(off, std::fabs(y[i] - end[i]));
    }
    return off <= 1e-8 * top;
  }
  bool allFinite(const double *v, size_t n) {
    for (size_t i = 0; i < n; ++i)
      if (!std::isfinite(v[i])) return false;
    return true;
  }
  // what the forward run alone tells: 6 the events do not give the solve's amounts, 4 a derivative that is not finite
  int forwardWhy(const std::vector<double>& y, const double *end, const std::vector<double>& g) {
    if (end && !sameAmounts(y, end)) return 6;
    return allFinite(g.data(), g.size()) ? 0 : 4;
  }
  // both runs over the events q; row: the step of every observation (-1: none); keep (NULL: 1): what the events between
  // that step and the observation leave of the central amount, so also of its derivatives; end (NULL: no check): the
  // solve's central amount after every step; got (NULL: not wanted): the one of the run
  template <int n, class Num>
  int obsRunF(const lck::AdjIn& in, const lck::EigSys<double>& eig, const lck::DoseSeq& q, const std::vector<int>& row,
              const double *keep, const double *end, linCmtAdjObsArgs *a, double *got) {
    static thread_local lck::ObsScratch<Num> w;
    static thread_local std::vector<typename lck::ObsSweep<n, Num>::St> start;
    lck::ObsSweep<n, Num> k(in, eig, w, start, q);
    const size_t nw = row.size() * q.m;
    w.g.assign(nw, 0.0); w.wA.assign(nw, 0.0); w.wH.assign(row.size(), 0.0);
    std::vector<double> y(end || got ? q.seg.size() : 0);
    k.run(row, w.g.data(), y.empty() ? nullptr : y.data());
    if (got) std::copy(y.begin(), y.end(), got);
    const int bad = forwardWhy(y, end, w.g);
    if (bad != 0) return bad;
    for (size_t i = 0; i < nw && keep; ++i) w.g[i] *= keep[i / q.m];
    if (!a->seed(a->ctx, w.g.data(), w.wH.data(), w.wA.data())) return 5;
    for (size_t o = 0; o < row.size() && keep; ++o) {
      w.wH[o] *= keep[o];
      for (int e = 0; e < q.m; ++e) w.wA[o * q.m + e] *= keep[o];
    }
    k.sweep(row, w.wH.data(), w.wA.data(), a->H, a->p);
    // never a NaN with success
    return allFinite(a->H, (size_t)q.m * q.m) && allFinite(a->p, q.m) ? 0 : 4;
  }
  // a peripheral compartment that is fed and returns nothing (k21 = 0 or k31 = 0): no steady state, and no eigenbasis
  // while central is turned off
  bool fedSink(int ncmt, const lck::Micro<double>& m) {
    return (ncmt > 1 && m.k12 != 0.0 && m.k21 == 0.0) || (ncmt > 2 && m.k13 != 0.0 && m.k31 == 0.0);
  }
  // a return far slower than the feed: the basis of the system with central turned off is then close to singular
  bool slowReturn(int ncmt, const lck::Micro<double>& m) {
    return (ncmt > 1 && m.k12 > 100.0 * m.k21) || (ncmt > 2 && m.k13 > 100.0 * m.k31);
  }
  // refused: a steady state with such a compartment or with no interval, such a compartment while central is off
  struct Sinks { bool refused, wide; };
  Sinks sinks(const lck::AdjIn& in, const lck::DoseSeq& q, const lck::Micro<double>& m) {
    bool held = false, ss = false, noTau = false;
    for (const lck::DoseSeg& a : q.seg) {
      held = held || (a.off & 2) != 0;
      if (a.ss < 0) continue;
      const lck::Rec& r = (*in.rec)[a.ss];
      ss = true;
      noTau = noTau || (r.ss != 3 && !(r.tau > 0.0));
    }
    return Sinks{noTau || (fedSink(in.ncmt, m) && (ss || held)), held && slowReturn(in.ncmt, m)};
  }
  // the same sweep in both cases: in double-double where the eigenbasis is close to singular
  template <int n> int obsRunN(const lck::AdjIn& in, const lck::DoseSeq& q, const std::vector<int>& row,
                               const double *keep, const double *end, linCmtAdjObsArgs *a, double *got) {
    lck::EigSys<double> eig;
    lck::makeEig(lck::adjMicroD(in.ncmt, in.oral, in.trans, in.th), eig);
    // complex rates (a negative micro constant) have no real eigenbasis
    if (!allFinite(eig.mu, n) && !lck::closeEig(eig)) return 4;
    const Sinks s = sinks(in, q, eig.mc);
    if (s.refused) return 4;
    const bool dd = n > 1 && (lck::closeEig(eig) || (s.wide && !lck::signedExchange(eig)));
    // the double-double eigenbasis takes no rate above 0, which a negative k10 gives
    if (dd && eig.mc.k10 < 0.0) return 4;
    if (dd) return obsRunF<n, lck::D2>(in, eig, q, row, keep, end, a, got);
    return obsRunF<n, double>(in, eig, q, row, keep, end, a, got);
  }
  int obsRun(const lck::AdjIn& in, const lck::DoseSeq& q, const std::vector<int>& row, const double *keep,
             const double *end, linCmtAdjObsArgs *a, double *got) {
    if (in.ncmt == 1) return obsRunN<1>(in, q, row, keep, end, a, got);
    return in.ncmt == 2 ? obsRunN<2>(in, q, row, keep, end, a, got) : obsRunN<3>(in, q, row, keep, end, a, got);
  }
  // the model of the call; its slots are the first q.mk lanes
  void obsIn(const linCmtAdjObsArgs *a, const lck::DoseSeq& q, const std::vector<lck::Rec> *rec, lck::AdjIn& in) {
    in.ncmt = a->ncmt; in.oral = a->oral; in.trans = a->trans; in.nLane = q.mk; in.rec = rec;
    std::copy(a->th, a->th + 2 * a->ncmt + a->oral, in.th);
    std::copy(a->lane, a->lane + q.mk, in.lane);
  }
}  // namespace

extern "C" int linCmtAdjObsRows(const void *rows, int nt, const double *keep, linCmtAdjObsArgs *a) {
  a->why = 1;
  if (nt < 1 || !obsArgsOk(a)) return 0;
  const lck::TapeRow *tr = (const lck::TapeRow*)rows;
  static thread_local std::vector<lck::Rec> recWork;  // kept between subjects
  static thread_local std::vector<int> rowWork;
  std::vector<lck::Rec>& rec = recWork;
  std::vector<int>& row = rowWork;
  rec.resize(nt); row.resize(a->nObs);
  const int bad = tapeRecs(tr, nt, a->ncmt + a->oral, rec, true);
  if (bad != 0) { a->why = bad; return 0; }
  if (!obsRows(a, tr, nt, row)) return 0;
  static thread_local lck::DoseSeq q;
  lck::doseSeqOf(rec, a->nLane, q);
  lck::AdjIn in;
  obsIn(a, q, &rec, in);
  a->why = obsRun(in, q, row, keep, nullptr, a, nullptr);
  return a->why == 0;
}

// ---- estimated f(), alag(), rate() and dur(): the dosing records apart, with their lanes (linCmtAdjDose.h) ---
namespace {
  // slots first, then dose lanes, each once
  bool doseLanesOk(const linCmtAdjObsArgs *a, int *mk) {
    bool seen[lck::OBS_MAXQ] = {false};
    int k = 0;
    if (a->nLane > lck::OBS_MAXQ || !a->laneVal) return false;
    for (int e = 0; e < a->nLane; ++e) {
      const int l = a->lane[e];
      if (l < 0 || l >= lck::OBS_MAXQ || seen[l]) return false;
      seen[l] = true;
      if (l >= lck::LANE_DOSE) {
        if ((l - lck::LANE_DOSE) / 4 >= a->ncmt + a->oral) return false;
        continue;
      }
      if (k != e || l >= 2 * a->ncmt + a->oral) return false;
      ++k;
    }
    *mk = k;
    return true;
  }
}  // namespace

namespace {
  bool obsDoseArgsOk(const linCmtAdjObsArgs *a) {
    const bool in = a->nLane > 0 && a->nObs > 0 && a->obsRow && a->lane && a->th, out = a->seed && a->H && a->p;
    int mk = 0;
    return in && out && modelOk(a) && doseLanesOk(a, &mk);
  }
  // The rows of the tape with the dosing records ev (at: the record's sorted position; a reset acts before the row of
  // its position, everything else after it).  An observation behind an event with no row between them gets a step of
  // length 0.
  struct DoseMerge {
    const linCmtAdjObsArgs *a;
    const lck::DoseRec *ev;
    int nEv, e, o;
    lck::DoseSeq& q;
    lck::DoseBuild& b;
    std::vector<int> row;     // [obs]: its step
    std::vector<double> end;  // [step]: the solve's central amount, NaN without a row
    // the events before the step that ends at position idx; their number
    int events(int idx) {
      const int e0 = e;
      for (; e < nEv && ev[e].at + (ev[e].type == lck::DoseRec::RESET ? 0 : 1) <= idx; ++e) {
        if (!std::isnan(ev[e].f)) b.applied(ev[e], ev[e].f);  // the record's own f(), as the forward run has it
        b.event(ev[e]);
      }
      return e - e0;
    }
    // the observations before position idx
    bool obs(int idx) {
      for (; o < a->nObs && a->obsRow[o] < idx; ++o) {
        if (o > 0 && a->obsRow[o] < a->obsRow[o - 1]) return false;
        if (events(a->obsRow[o]) > 0) { b.step(0.0); end.push_back(NAN); }
        row[o] = (int)q.seg.size() - 1;
      }
      return true;
    }
  };
}  // namespace
extern "C" int linCmtAdjObsDose(const void *rows, int nt, const lck::DoseRec *ev, int nEv, linCmtAdjObsArgs *a) {
  a->why = 1;
  if (nt < 1 || !obsDoseArgsOk(a)) return 0;
  const lck::TapeRow *tr = (const lck::TapeRow*)rows;
  lck::DoseSeq q;
  lck::DoseBuild b(q, a->oral, a->lane, a->laneVal, a->nLane);
  DoseMerge m{a, ev, nEv, 0, 0, q, b, std::vector<int>(a->nObs), std::vector<double>()};
  for (int k = 0; k < nt; ++k) {
    if (!m.obs(tr[k].idx)) return 0;
    if (m.o == a->nObs) break;  // nothing behind the last observation is read, as in the list of dosing records
    if (tr[k].rec.ss != 0) { a->why = 4; return 0; }
    m.events(tr[k].idx);
    b.step(tr[k].rec.dt);
    m.end.push_back(tr[k].after[a->oral]);
  }
  if (!m.obs(INT_MAX)) return 0;
  lck::AdjIn in;
  obsIn(a, q, nullptr, in);
  a->why = obsRun(in, q, m.row, nullptr, m.end.data(), a, nullptr);
  return a->why == 0;
}

namespace {
  struct ObsHook { const double *wH, *wA; std::vector<double> g; int nObs, nLane; };
  // a refused sweep has no derivatives: all NA, the reason code as the attribute "why"
  void obsHookWhy(SEXP r, int why, ObsHook& h, std::vector<double>& H, std::vector<double>& p) {
    if (why == 0) return;
    h.g.assign((size_t)h.nObs * h.nLane, NA_REAL);
    std::fill(H.begin(), H.end(), NA_REAL);
    std::fill(p.begin(), p.end(), NA_REAL);
    Rf_setAttrib(r, Rf_install("why"), Rf_ScalarInteger(why));
  }
  int obsHookSeed(void *ctx, const double *g, double *wH, double *wA) {
    ObsHook& h = *(ObsHook*)ctx;
    const size_t n = (size_t)h.nObs * h.nLane;
    h.g.assign(g, g + n);
    std::copy(h.wH, h.wH + h.nObs, wH);
    std::copy(h.wA, h.wA + n, wA);
    return 1;
  }
}  // namespace
// one observation per record, weights wH [obs] and wA [obs][lane]: list(g, H, p) of the sweep, then of the
// second-order forward lanes
extern "C" SEXP _rxode2lincmt_lcAdjObs(SEXP ncmt, SEXP oral, SEXP trans, SEXP th, SEXP lane, SEXP rec, SEXP wH,
                                       SEXP wA) {
  const int nL = Rf_length(lane), n = Rf_nrows(rec);
  hookCheck(ncmt, oral, trans, th, lane, rec);
  if (Rf_length(wH) != n || Rf_length(wA) != n * nL) (Rf_error)("lcAdjObs: weights of the wrong length");
  HookIn h;
  hookIn(h, ncmt, oral, trans, th, lane, rec);
  std::vector<double> H((size_t)nL * nL), p(nL), g2((size_t)n * nL), H2((size_t)nL * nL, 0.0), p2(nL, 0.0);
  std::vector<int> row(n);
  for (int k = 0; k < n; ++k) row[k] = k;
  ObsHook o{REAL(wH), REAL(wA), std::vector<double>(), n, nL};
  linCmtAdjObsArgs a = linCmtAdjObsArgs();
  a.seed = obsHookSeed; a.ctx = &o; a.H = H.data(); a.p = p.data();
  lck::DoseSeq q;
  lck::doseSeqOf(h.rec, nL, q);
  const int why = obsRun(h.in, q, row, nullptr, nullptr, &a, nullptr);
  lck::Disp<lck::AdjJet2> dp;
  lck::makeDisp(dp, lck::adjSlotMicro(h.in));
  lck::Amts<lck::AdjJet2> yp, yk;
  lck::recForward(dp, h.rec, yp, yk);
  for (int k = 0; k < n; ++k)
    for (int s = 0; s < nL; ++s) {
      const lck::AdjJet2& y = yk[k][h.in.oral];
      g2[(size_t)k * nL + s] = y.g_[h.in.lane[s]];
      for (int r = 0; r < nL; ++r) {
        const double d2 = y.h_[lck::AdjJet2::at(h.in.lane[s], h.in.lane[r])];
        H2[(size_t)s * nL + r] += o.wH[k] * d2;
        p2[r] += o.wA[(size_t)k * nL + s] * d2;
      }
    }
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 6));
  obsHookWhy(r, why, o, H, p);
  SET_VECTOR_ELT(r, 0, vec(o.g, n, nL)); SET_VECTOR_ELT(r, 1, vec(H, nL, nL)); SET_VECTOR_ELT(r, 2, vec(p, 1, nL));
  SET_VECTOR_ELT(r, 3, vec(g2, n, nL)); SET_VECTOR_ELT(r, 4, vec(H2, nL, nL)); SET_VECTOR_ELT(r, 5, vec(p2, 1, nL));
  UNPROTECT(1);
  return r;
}

namespace {
  // every event of the test hook's matrix has a type, a compartment of the model and, as on, an earlier event
  bool eventsOk(SEXP ev, int nCmt) {
    const int n = Rf_nrows(ev);
    const double *m = REAL(ev);
    for (int e = 0; e < n; ++e) {
      const double type = m[n + e], cmt = m[2 * n + e], on = m[5 * n + e];
      const bool kind = type >= 0 && type <= lck::DoseRec::ON, into = cmt >= 0 && cmt < nCmt;
      if (!(kind && into && on >= -1 && on < e)) return false;
    }
    return true;
  }
}  // namespace

// Test hook of linCmtAdjObs with dose lanes: ev: matrix with the columns at (0-based step it comes before), type,
// cmt, amt, rate, on (0-based row of ev, -1); dt [step]; one observation per step.
// list(g, H, p, central amount per step)
extern "C" SEXP _rxode2lincmt_lcAdjObsDose(SEXP ncmt, SEXP oral, SEXP trans, SEXP th, SEXP lane, SEXP val,
                                           SEXP ev, SEXP dt, SEXP wH, SEXP wA) {
  const int nL = Rf_length(lane), n = Rf_length(dt), nE = Rf_nrows(ev);
  if (Rf_length(val) != nL || Rf_length(wH) != n || Rf_length(wA) != n * nL || Rf_ncols(ev) != 6)
    (Rf_error)("lcAdjObsDose: arguments of the wrong length");
  if (!eventsOk(ev, INTEGER(ncmt)[0] + INTEGER(oral)[0])) (Rf_error)("lcAdjObsDose: bad event");
  linCmtAdjObsArgs a = linCmtAdjObsArgs();
  a.ncmt = INTEGER(ncmt)[0]; a.oral = INTEGER(oral)[0]; a.trans = INTEGER(trans)[0];
  a.th = REAL(th); a.nLane = nL; a.lane = INTEGER(lane); a.laneVal = REAL(val); a.nObs = n;
  int mk = 0;
  const bool shape = modelOk(&a) && Rf_length(th) == 2 * a.ncmt + a.oral;
  if (!shape || !doseLanesOk(&a, &mk)) (Rf_error)("lcAdjObsDose: bad model or lanes");
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 4));
  {
    ObsHook o{REAL(wH), REAL(wA), std::vector<double>(), n, nL};
    std::vector<double> H((size_t)nL * nL), p(nL), y(n);
    a.seed = obsHookSeed; a.ctx = &o; a.H = H.data(); a.p = p.data();
    lck::DoseSeq q;
    lck::DoseBuild b(q, a.oral, a.lane, a.laneVal, nL);
    const double *m = REAL(ev);
    std::vector<int> row(n);
    for (int k = 0, e = 0; k < n; ++k) {
      for (; e < nE && m[e] <= k; ++e)
        b.event(lck::DoseRec{k, (int)m[nE + e], (int)m[2 * nE + e], m[3 * nE + e], m[4 * nE + e], (int)m[5 * nE + e]});
      b.step(REAL(dt)[k]);
      row[k] = k;
    }
    lck::AdjIn in;
    obsIn(&a, q, nullptr, in);
    obsHookWhy(r, obsRun(in, q, row, nullptr, nullptr, &a, y.data()), o, H, p);
    SET_VECTOR_ELT(r, 0, vec(o.g, n, nL)); SET_VECTOR_ELT(r, 1, vec(H, nL, nL)); SET_VECTOR_ELT(r, 2, vec(p, 1, nL));
    SET_VECTOR_ELT(r, 3, vec(y, 1, n));
  }
  UNPROTECT(1);
  return r;
}
