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
  // model shape, lane and set counts, slots and the record matrix
  bool hookShapeOk(int nc, int o, int nl, SEXP th, SEXP rec) {
    const bool model = nc >= 1 && nc <= 3 && (o == 0 || o == 1);
    const bool counts = nl >= 1 && nl <= lck::ADJ_MAXQ;
    const int nr = Rf_isMatrix(rec) ? Rf_ncols(rec) : 0;
    const bool cols = nr == 8 || nr == 9 || nr == 13 || nr == 17;
    return model && counts && cols && Rf_length(th) == 2 * nc + o;
  }
  bool hookLanesOk(SEXP lane, int nSlot) {
    for (int e = 0; e < Rf_length(lane); ++e)
      if (INTEGER(lane)[e] < 0 || INTEGER(lane)[e] >= nSlot) return false;
    return true;
  }
  // the R inputs, checked before anything is allocated ((Rf_error) would skip the destructors)
  void hookCheck(SEXP ncmt, SEXP oral, SEXP th, SEXP lane, SEXP rec) {
    const int nc = INTEGER(ncmt)[0], o = INTEGER(oral)[0], nl = Rf_length(lane);
    if (!hookShapeOk(nc, o, nl, th, rec)) (Rf_error)("lcAdjObs: bad model, lanes, sets or records");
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
  // than one compartment
  // false when row k is not a valid record in order (a record has one row, or its own row then its zero-length
  // carried steady state)
  bool tapeRowOrdered(const lck::TapeRow *tr, int k) {
    if (tr[k].idx < 0) return false;
    if (k > 0 && tr[k].idx < tr[k - 1].idx) return false;
    if (k > 0 && tr[k].idx == tr[k - 1].idx && !(tr[k].rec.ss != 0 && tr[k].rec.carry && tr[k].rec.dt == 0.0))
      return false;
    return true;
  }
  // than one compartment, 4 a row the sweep does not follow: a depot
  // steady-state infusion next to a central rate (the forward steady state drops the central rate)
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
  int tapeRecs(const lck::TapeRow *tr, int nt, int m, int oral, std::vector<lck::Rec>& rec, bool several) {
    for (int k = 0; k < nt; ++k) {
      if (!tapeRowOrdered(tr, k)) return 1;
      rec[k] = tr[k].rec;
      const bool ssDepotAndCentral = rec[k].ss >= 2 && oral && rec[k].rd != 0.0 && rec[k].rc != 0.0;
      if (ssDepotAndCentral) return 4;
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
    return a->ncmt >= 1 && a->ncmt <= 3 && (a->oral == 0 || a->oral == 1) && a->th;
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
  // both runs over the records in.rec; row: the record of every observation (-1: none); keep (NULL: 1): what the
  // events between that row and the observation leave of the central amount, so also of its derivatives
  template <int n, class F> bool obsRunF(const lck::AdjIn& in, const lck::EigSys<double>& eig,
                                         const std::vector<int>& row, const double *keep, linCmtAdjObsArgs *a) {
    static thread_local lck::ObsScratch<F> w;
    static thread_local std::vector<typename lck::ObsSweep<n, F>::St> start;
    lck::ObsSweep<n, F> k(in, eig, w, start);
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
  // the same sweep in both cases: in double-double where the eigenbasis is close to singular
  template <int n> bool obsRunN(const lck::AdjIn& in, const std::vector<int>& row, const double *keep,
                                linCmtAdjObsArgs *a) {
    lck::EigSys<double> eig;
    lck::makeEig(lck::adjMicroD(in.ncmt, in.oral, in.trans, in.th), eig);
    if (n > 1 && lck::closeEig(eig)) return obsRunF<n, lck::D2>(in, eig, row, keep, a);
    return obsRunF<n, double>(in, eig, row, keep, a);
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
  const int nL = Rf_length(lane), n = Rf_nrows(rec);
  hookCheck(ncmt, oral, th, lane, rec);
  if (Rf_length(wH) != n || Rf_length(wA) != n * nL) (Rf_error)("lcAdjObs: weights of the wrong length");
  HookIn h;
  hookIn(h, ncmt, oral, trans, th, lane, rec);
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
  UNPROTECT(1);
  return r;
}
