// R entry points that test the eigenbasis adjoint (linCmtAdj.h) against the forward lanes of the kernel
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
    std::vector<double> seed;
  };
  // model shape, lane and set counts, slots and the record matrix
  bool hookShapeOk(int nc, int o, int ns, int nl, SEXP th, SEXP rec) {
    const bool model = nc >= 1 && nc <= 3 && (o == 0 || o == 1);
    const bool counts = ns >= 1 && nl <= lck::ADJ_MAXQ;
    const bool cols = Rf_isMatrix(rec) && (Rf_ncols(rec) == 8 || Rf_ncols(rec) == 9 || Rf_ncols(rec) == 13 || Rf_ncols(rec) == 17);
    return model && counts && cols && Rf_length(th) == 2 * nc + o;
  }
  bool hookLanesOk(SEXP lane, int nSlot) {
    for (int e = 0; e < Rf_length(lane); ++e)
      if (INTEGER(lane)[e] < 0 || INTEGER(lane)[e] >= nSlot) return false;
    return true;
  }
  // the R inputs, checked before anything is allocated ((Rf_error) would skip the destructors)
  void hookCheck(SEXP ncmt, SEXP oral, SEXP th, SEXP lane, SEXP rec, SEXP nSet, SEXP seed) {
    const int nc = INTEGER(ncmt)[0], o = INTEGER(oral)[0], ns = INTEGER(nSet)[0], nl = Rf_length(lane);
    if (!hookShapeOk(nc, o, ns, nl, th, rec)) (Rf_error)("lcAdjEig: bad model, lanes, sets or records");
    if (!hookLanesOk(lane, 2 * nc + o)) (Rf_error)("lcAdjEig: lane out of range");
    if ((double)Rf_length(seed) != (double)ns * Rf_nrows(rec) * (nc + o) * (1 + nl))
      (Rf_error)("lcAdjEig: seed of the wrong length");
  }
  // filled in place: in.rec and in.seed point into h
  void hookIn(HookIn& h, SEXP ncmt, SEXP oral, SEXP trans, SEXP th, SEXP lane, SEXP rec, SEXP nSet, SEXP seed) {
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
    for (int k = 0; k < nr && nc > 9; ++k)
      for (int i = 0; i < 4; ++i) {
        h.rec[k].drop[i] = m[(size_t)(9 + i) * nr + k];
        if (nc > 13) h.rec[k].more[i] = m[(size_t)(13 + i) * nr + k];
      }
    h.in.rec = &h.rec;
    h.in.nSet = INTEGER(nSet)[0];
    h.seed.assign(REAL(seed), REAL(seed) + Rf_length(seed));
    h.in.seed = h.seed.data();
  }

  // the forward lanes: S per set (first order in the lanes) and its gradient in the slots
  void refN(const lck::AdjIn& in, int N, std::vector<double>& S, std::vector<double>& g) {
    using J = lck::AdjJet2;
    lck::Disp<J> dp;
    lck::makeDisp(dp, lck::adjSlotMicro(in));
    lck::Amts<J> yp, yk;
    lck::recForward(dp, *in.rec, yp, yk);
    const int nA = in.ncmt + in.oral, nr = (int)in.rec->size(), W = 1 + in.nLane;
    S.assign(in.nSet, 0.0);
    g.assign((size_t)in.nSet * N, 0.0);
    for (int s = 0; s < in.nSet; ++s)
      for (int k = 0; k < nr; ++k)
        for (int a = 0; a < nA; ++a) {
          const double *x = in.seed + (((size_t)s * nr + k) * nA + a) * W;
          const J& y = yk[k][a];
          S[s] += x[0] * y.v_;
          for (int l = 0; l < N; ++l) g[(size_t)s * N + l] += x[0] * y.g_[l];
          for (int e = 0; e < in.nLane; ++e) {
            S[s] += x[1 + e] * y.g_[in.lane[e]];
            for (int l = 0; l < N; ++l) g[(size_t)s * N + l] += x[1 + e] * y.h_[J::at(l, in.lane[e])];
          }
        }
  }
  SEXP vec(const std::vector<double>& v, int nr, int nc) {
    SEXP r = PROTECT(Rf_allocMatrix(REALSXP, nr, nc));
    for (int s = 0; s < nr; ++s)
      for (int l = 0; l < nc; ++l) REAL(r)[s + (size_t)nr * l] = v[(size_t)s * nc + l];
    UNPROTECT(1);
    return r;
  }
}  // namespace

// list(pbar [set x slot], rbar [(set * rec) x 7], ref [set x slot], S [set])
extern "C" SEXP _rxode2lincmt_lcAdjEig(SEXP ncmt, SEXP oral, SEXP trans, SEXP th, SEXP lane, SEXP rec, SEXP nSet,
                                       SEXP seed) {
  hookCheck(ncmt, oral, th, lane, rec, nSet, seed);
  HookIn h;
  hookIn(h, ncmt, oral, trans, th, lane, rec, nSet, seed);
  const int N = 2 * h.in.ncmt + h.in.oral;
  std::vector<double> pb((size_t)h.in.nSet * N, 0.0), rb((size_t)h.in.nSet * h.rec.size() * 7, 0.0);
  lck::AdjOut out;
  out.pbar = pb.data();
  out.rbar = rb.data();
  lck::adjSweep(h.in, out);
  std::vector<double> S, g;
  refN(h.in, N, S, g);
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(r, 0, vec(pb, h.in.nSet, N));
  SET_VECTOR_ELT(r, 1, vec(rb, h.in.nSet * (int)h.rec.size(), 7));
  SET_VECTOR_ELT(r, 2, vec(g, h.in.nSet, N));
  SEXP sv = PROTECT(Rf_allocVector(REALSXP, S.size()));
  for (size_t i = 0; i < S.size(); ++i) REAL(sv)[i] = S[i];
  SET_VECTOR_ELT(r, 3, sv);
  UNPROTECT(2);
  return r;
}

// replay of the tape through the kernel step: the ss start of each record, then its interval; th is one theta row
// (nth rows of 7, theta layout) per record index; rep[k * (ncmt + oral) + j]
extern "C" void linCmtTapeReplay(const void *tape, int nt, int ncmt, int oral, int trans, const double *th, int nth,
                                 double *rep) {
  const lck::TapeRow *tr = (const lck::TapeRow*)tape;
  const int m = ncmt + oral;
  (void)nth;
  for (int k = 0; k < nt; ++k) {
    lck::Disp<double> dp;
    lck::makeDisp(dp, lck::adjMicroD(ncmt, oral, trans, th + 7 * (size_t)tr[k].idx));
    double y[lck::MS], z[lck::MS];
    for (int j = 0; j < m; ++j) y[j] = tr[k].before[j];
    lck::Rec r = tr[k].rec;
    std::fill(r.drop, r.drop + lck::TAPE_N, 0.0);  // before already is without them
    lck::recStart(dp, r, y);
    lck::propagate(dp, y, tr[k].rec.rd, tr[k].rec.rc, tr[k].rec.dt, z);
    for (int j = 0; j < m; ++j) rep[(size_t)k * m + j] = z[j];
  }
}

namespace {
  // the dose that enters each interval: the amounts on entry minus the amounts the previous row ended with (a row
  // with a steady-state start keeps the dose of its own record); 0 ok, 1 a bad record index, 2 a dose into more
  // than one compartment, 4 a row the sweep does not follow: a depot
  // steady-state infusion next to a central rate (the forward steady state drops the central rate)
  // false when row k is not a valid record in order (a record has one row, or its own row then its zero-length
  // carried steady state)
  bool tapeRowOrdered(const lck::TapeRow *tr, int k) {
    if (tr[k].idx < 0) return false;
    if (k > 0 && tr[k].idx < tr[k - 1].idx) return false;
    if (k > 0 && tr[k].idx == tr[k - 1].idx && !(tr[k].rec.ss != 0 && tr[k].rec.carry && tr[k].rec.dt == 0.0))
      return false;
    return true;
  }
  // the dose entering row k into r (amt, cmt); returns the number of compartments it enters
  int tapeRecDose(const lck::TapeRow *tr, int k, int m, lck::Rec& r) {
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
  int tapeRecs(const lck::TapeRow *tr, int nt, int m, int oral, std::vector<lck::Rec>& rec, bool several) {
    for (int k = 0; k < nt; ++k) {
      if (!tapeRowOrdered(tr, k)) return 1;
      rec[k] = tr[k].rec;
      const bool ssDepotAndCentral = rec[k].ss >= 2 && oral && rec[k].rd != 0.0 && rec[k].rc != 0.0;
      if (ssDepotAndCentral) return 4;
      if (rec[k].ss != 0) continue;
      const int nz = tapeRecDose(tr, k, m, rec[k]);
      if (nz > 1 && !several) return 2;
    }
    return 0;
  }
  bool modelOk(const linCmtAdjArgs *a) {
    return a->ncmt >= 1 && a->ncmt <= 3 && (a->oral == 0 || a->oral == 1) && a->th && a->pbar;
  }
  bool lanesOk(const linCmtAdjArgs *a) {
    if (a->nLane < 0 || a->nLane > lck::ADJ_MAXQ || (a->nLane > 0 && !a->lane)) return false;
    for (int e = 0; e < a->nLane; ++e)
      if (a->lane[e] < 0 || a->lane[e] >= 2 * a->ncmt + a->oral) return false;
    return true;
  }
  bool seedsOk(const linCmtAdjArgs *a) { return a->nObs >= 0 && (a->nObs == 0 || (a->obsRow && a->seed)); }
  bool argsOk(const linCmtAdjArgs *a, int nt) {
    return nt > 0 && a->nSet >= 1 && modelOk(a) && lanesOk(a) && seedsOk(a);  // modelOk first: lanesOk reads ncmt
  }
  // the tape row that carries the state at record i: the last row at or before it; the rows are in record order.
  // A record at the time of the row before it (an observation at an infusion stop, or behind another record at one
  // time) has no row of its own (dt = 0): its state is what the last row before it ended with.  -1: no row at or
  // before it
  int tapeRowOf(const lck::TapeRow *tr, int nt, int i) {
    int lo = 0, hi = nt;
    while (lo < hi) {
      const int mid = (lo + hi) / 2;
      if (tr[mid].idx <= i) lo = mid + 1; else hi = mid;
    }
    return lo - 1;
  }
  // the observation seeds onto the tape rows (zero elsewhere); an observation record maps to its tape row
  bool denseSeed(const linCmtAdjArgs *a, const lck::TapeRow *tr, int nt, double *d) {
    const size_t blk = (size_t)(a->ncmt + a->oral) * (1 + a->nLane);
    int k0 = 0, hi = 0;  // observations come in record order: the next row is the likely one; rows < hi may have seed
    for (int o = 0; o < a->nObs; ++o) {
      const int i = a->obsRow[o];
      if (i < 0) return false;
      const int k = k0 < nt && tr[k0].idx == i && (k0 + 1 == nt || tr[k0 + 1].idx != i) ? k0 : tapeRowOf(tr, nt, i);
      if (k < 0) continue;
      const bool first = k >= hi;  // no seed yet on a row past every row seeded so far
      k0 = k + 1;
      hi = std::max(hi, k0);
      for (int s = 0; s < a->nSet; ++s) {
        const double *x = a->seed + ((size_t)s * a->nObs + o) * blk;
        double *y = d + ((size_t)s * nt + k) * blk;
        if (first) std::memcpy(y, x, sizeof(double) * blk);  // the block is still zero
        else for (size_t j = 0; j < blk; ++j) y[j] += x[j];
      }
    }
    return true;
  }
}  // namespace

// the sweep of linCmtAdjSweep on tape rows (linCmt.cpp hands over the subject's tape)
extern "C" int linCmtAdjSweepRows(const void *rows, int nt, linCmtAdjArgs *a) {
  a->why = 1;
  a->nTape = nt;
  if (!argsOk(a, nt)) return 0;
  lck::AdjIn in;
  in.ncmt = a->ncmt;
  in.oral = a->oral;
  in.trans = a->trans;
  const int N = 2 * a->ncmt + a->oral;
  for (int l = 0; l < N; ++l) in.th[l] = a->th[l];
  in.nLane = a->nLane;
  for (int e = 0; e < a->nLane; ++e) in.lane[e] = a->lane[e];
  in.nSet = a->nSet;
  const lck::TapeRow *tr = (const lck::TapeRow*)rows;
  std::vector<lck::Rec> rec(nt);
  const int bad = tapeRecs(tr, nt, a->ncmt + a->oral, a->oral, rec, false);
  if (bad != 0) {
    a->why = bad;
    return 0;
  }
  std::vector<double> seed((size_t)a->nSet * nt * (a->ncmt + a->oral) * (1 + a->nLane));  // zero
  if (!denseSeed(a, tr, nt, seed.data())) return 0;
  in.rec = &rec;
  in.seed = seed.data();
  const size_t nr = (size_t)a->nSet * nt * 7;
  std::vector<double> rb(a->rbar ? 0 : nr);  // the rbar sums are not wanted: a scratch block
  lck::AdjOut out;
  out.pbar = a->pbar;
  out.rbar = a->rbar ? a->rbar : rb.data();
  std::memset(out.pbar, 0, sizeof(double) * a->nSet * N);
  if (a->rbar) std::memset(out.rbar, 0, sizeof(double) * nr);
  lck::adjSweep(in, out);
  if (a->tapeIdx)
    for (int k = 0; k < nt; ++k) a->tapeIdx[k] = tr[k].idx;
  a->why = 0;
  return 1;
}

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
  bool obsArgsOk(const linCmtAdjObsArgs *a) {
    double none = 0.0;
    linCmtAdjArgs b = linCmtAdjArgs();
    b.ncmt = a->ncmt; b.oral = a->oral; b.th = a->th; b.nLane = a->nLane; b.lane = a->lane; b.pbar = &none;
    return a->nLane > 0 && a->nObs > 0 && a->obsRow && a->seed && a->H && a->p && modelOk(&b) && lanesOk(&b);
  }
}  // namespace

namespace {
  // both runs over the records in.rec; row: the record of every observation (-1: none); keep (NULL: 1): what the
  // events between that row and the observation leave of the central amount, so also of its derivatives
  template <int n> bool obsRunN(const lck::AdjIn& in, const std::vector<int>& row, const double *keep,
                                linCmtAdjObsArgs *a) {
    static thread_local lck::ObsScratch w;
    static thread_local std::vector<typename lck::ObsSweep<n>::St> start;
    lck::ObsSweep<n> k(in, w, start);
    const size_t nw = row.size() * in.nLane;
    w.g.assign(nw, 0.0); w.wA.assign(nw, 0.0); w.wH.assign(row.size(), 0.0);
    k.run(row, w.g.data());
    for (size_t i = 0; i < nw && keep; ++i) w.g[i] *= keep[i / in.nLane];
    if (!a->seed(a->ctx, w.g.data(), w.wH.data(), w.wA.data())) return false;
    for (size_t o = 0; o < row.size() && keep; ++o) {
      w.wH[o] *= keep[o];
      for (int e = 0; e < in.nLane; ++e) w.wA[o * in.nLane + e] *= keep[o];
    }
    k.sweep(row, w.wH.data(), w.wA.data(), a->H, a->p);
    return true;
  }
  bool obsRun(const lck::AdjIn& in, const std::vector<int>& row, const double *keep, linCmtAdjObsArgs *a) {
    if (in.ncmt == 1) return obsRunN<1>(in, row, keep, a);
    return in.ncmt == 2 ? obsRunN<2>(in, row, keep, a) : obsRunN<3>(in, row, keep, a);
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
  const int bad = tapeRecs(tr, nt, a->ncmt + a->oral, a->oral, rec, true);
  if (bad != 0) { a->why = bad; return 0; }
  if (!obsRows(a, tr, nt, row)) return 0;
  lck::AdjIn in;
  in.ncmt = a->ncmt; in.oral = a->oral; in.trans = a->trans; in.nLane = a->nLane; in.rec = &rec;
  std::copy(a->th, a->th + 2 * a->ncmt + a->oral, in.th);
  std::copy(a->lane, a->lane + a->nLane, in.lane);
  a->why = obsRun(in, row, keep, a) ? 0 : 5;
  return a->why == 0;
}

// ---- estimated f(), alag(), rate() and dur(): the dosing records apart, with their lanes (linCmtAdjDose.h) ------------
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
  template <int n> int obsDoseN(const lck::AdjIn& in, const lck::DoseSeq& q, const std::vector<int>& row,
                                const double *end, linCmtAdjObsArgs *a, double *got) {
    static thread_local lck::ObsScratch w;
    static thread_local std::vector<typename lck::ObsSweep<n>::St> start;
    lck::ObsSweep<n> k(in, w, start, &q);
    const size_t nw = row.size() * q.m;
    w.g.assign(nw, 0.0); w.wA.assign(nw, 0.0); w.wH.assign(row.size(), 0.0);
    std::vector<double> y(q.seg.size());
    k.runDose(row, w.g.data(), y.data());
    if (got) std::copy(y.begin(), y.end(), got);
    if (end && !sameAmounts(y, end)) return 6;
    if (!a->seed(a->ctx, w.g.data(), w.wH.data(), w.wA.data())) return 5;
    k.sweepDose(row, w.wH.data(), w.wA.data(), a->H, a->p);
    return 0;
  }
  // got (NULL: not wanted): the central amount at the end of every step
  int obsDose(const lck::DoseSeq& q, const std::vector<int>& row, const double *end, linCmtAdjObsArgs *a,
              double *got) {
    lck::AdjIn in;
    std::vector<lck::Rec> none;
    in.ncmt = a->ncmt; in.oral = a->oral; in.trans = a->trans; in.nLane = q.mk; in.rec = &none;
    std::copy(a->th, a->th + 2 * a->ncmt + a->oral, in.th);
    std::copy(a->lane, a->lane + q.mk, in.lane);
    if (in.ncmt == 1) return obsDoseN<1>(in, q, row, end, a, got);
    return in.ncmt == 2 ? obsDoseN<2>(in, q, row, end, a, got) : obsDoseN<3>(in, q, row, end, a, got);
  }
}  // namespace

namespace {
  bool obsDoseArgsOk(const linCmtAdjObsArgs *a) {
    const bool in = a->nLane > 0 && a->nObs > 0 && a->obsRow && a->lane && a->th, out = a->seed && a->H && a->p;
    int mk = 0;
    return in && out && a->ncmt >= 1 && a->ncmt <= 3 && (a->oral == 0 || a->oral == 1) && doseLanesOk(a, &mk);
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
      for (; e < nEv && ev[e].at + (ev[e].type == lck::DoseRec::RESET ? 0 : 1) <= idx; ++e) b.event(ev[e]);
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
    if (tr[k].rec.ss != 0) { a->why = 4; return 0; }
    m.events(tr[k].idx);
    b.step(tr[k].rec.dt);
    m.end.push_back(tr[k].after[a->oral]);
  }
  if (!m.obs(INT_MAX)) return 0;
  a->why = obsDose(q, m.row, m.end.data(), a, nullptr);
  return a->why == 0;
}

namespace {
  struct ObsHook { const double *wH, *wA; std::vector<double> g; int nObs, nLane; };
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
  SEXP one = PROTECT(Rf_ScalarInteger(1));
  const int nL = Rf_length(lane), n = Rf_nrows(rec), nA = INTEGER(ncmt)[0] + INTEGER(oral)[0];
  SEXP sd = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t)n * nA * (1 + nL)));
  std::fill(REAL(sd), REAL(sd) + Rf_xlength(sd), 0.0);
  hookCheck(ncmt, oral, th, lane, rec, one, sd);
  if (nL < 1 || Rf_length(wH) != n || Rf_length(wA) != n * nL) (Rf_error)("lcAdjObs: weights of the wrong length");
  HookIn h;
  hookIn(h, ncmt, oral, trans, th, lane, rec, one, sd);
  std::vector<double> H((size_t)nL * nL), p(nL), g2((size_t)n * nL), H2((size_t)nL * nL, 0.0), p2(nL, 0.0);
  std::vector<int> row(n);
  for (int k = 0; k < n; ++k) row[k] = k;
  ObsHook o{REAL(wH), REAL(wA), std::vector<double>(), n, nL};
  linCmtAdjObsArgs a = linCmtAdjObsArgs();
  a.seed = obsHookSeed; a.ctx = &o; a.H = H.data(); a.p = p.data();
  obsRun(h.in, row, nullptr, &a);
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
  SET_VECTOR_ELT(r, 0, vec(o.g, n, nL)); SET_VECTOR_ELT(r, 1, vec(H, nL, nL)); SET_VECTOR_ELT(r, 2, vec(p, 1, nL));
  SET_VECTOR_ELT(r, 3, vec(g2, n, nL)); SET_VECTOR_ELT(r, 4, vec(H2, nL, nL)); SET_VECTOR_ELT(r, 5, vec(p2, 1, nL));
  UNPROTECT(3);
  return r;
}

// Test hook of linCmtAdjObs with dose lanes: ev: matrix with the columns at (0-based step it comes before), type,
// cmt, amt, rate, on (0-based row of ev, -1); dt [step]; one observation per step.
// list(g, H, p, central amount per step)
extern "C" SEXP _rxode2lincmt_lcAdjObsDose(SEXP ncmt, SEXP oral, SEXP trans, SEXP th, SEXP lane, SEXP val,
                                           SEXP ev, SEXP dt, SEXP wH, SEXP wA) {
  const int nL = Rf_length(lane), n = Rf_length(dt), nE = Rf_nrows(ev);
  if (Rf_length(val) != nL || Rf_length(wH) != n || Rf_length(wA) != n * nL || Rf_ncols(ev) != 6)
    (Rf_error)("lcAdjObsDose: arguments of the wrong length");
  linCmtAdjObsArgs a = linCmtAdjObsArgs();
  a.ncmt = INTEGER(ncmt)[0]; a.oral = INTEGER(oral)[0]; a.trans = INTEGER(trans)[0];
  a.th = REAL(th); a.nLane = nL; a.lane = INTEGER(lane); a.laneVal = REAL(val); a.nObs = n;
  int mk = 0;
  if (Rf_length(th) != 2 * a.ncmt + a.oral || !doseLanesOk(&a, &mk)) (Rf_error)("lcAdjObsDose: bad model or lanes");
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
    obsDose(q, row, nullptr, &a, y.data());
    SET_VECTOR_ELT(r, 0, vec(o.g, n, nL)); SET_VECTOR_ELT(r, 1, vec(H, nL, nL)); SET_VECTOR_ELT(r, 2, vec(p, 1, nL));
    SET_VECTOR_ELT(r, 3, vec(y, 1, n));
  }
  UNPROTECT(1);
  return r;
}
