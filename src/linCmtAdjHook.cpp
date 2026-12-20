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
#include <cmath>
#include <cstring>
#include "linCmtAdj.h"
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
    return model && counts && Rf_length(th) == 2 * nc + o && Rf_isMatrix(rec) && Rf_ncols(rec) == 8;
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
    const int nr = Rf_nrows(rec);
    const double *m = REAL(rec);  // columns dt rd rc ss tau tinf amt cmt
    for (int k = 0; k < nr; ++k)
      h.rec.push_back(lck::Rec{m[k], m[nr + k], m[2 * nr + k], (int)m[3 * nr + k], m[4 * nr + k], m[5 * nr + k],
                               m[6 * nr + k], (int)m[7 * nr + k]});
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
    lck::recStart(dp, tr[k].rec, y);
    lck::propagate(dp, y, tr[k].rec.rd, tr[k].rec.rc, tr[k].rec.dt, z);
    for (int j = 0; j < m; ++j) rep[(size_t)k * m + j] = z[j];
  }
}

namespace {
  // the dose that enters each interval: the amounts on entry minus the amounts the previous row ended with (a row
  // with a steady-state start keeps the dose of its own record); 0 ok, 1 a bad record index, 2 a dose into more
  // than one compartment, 4 a row the sweep does not follow: a dose into a peripheral compartment, or a depot
  // steady-state infusion next to a central rate (the forward steady state drops the central rate)
  // the dose entering row k into r (amt, cmt); returns the number of compartments it enters
  int rowDose(const lck::TapeRow *tr, int k, int m, lck::Rec& r) {
    if (k > 0 && std::memcmp(tr[k].before, tr[k - 1].after, sizeof(double) * m) == 0) return 0;
    int nz = 0;
    for (int j = 0; j < m; ++j) {
      const double p = k > 0 ? tr[k - 1].after[j] : 0.0, d = tr[k].before[j] - p;
      if (d == 0.0 || std::fabs(d) <= 1e-9 * std::max(std::fabs(tr[k].before[j]), std::fabs(p))) continue;
      r.amt = d;
      r.cmt = j;
      ++nz;
    }
    return nz;
  }
  int tapeRecs(const lck::TapeRow *tr, int nt, int m, int oral, std::vector<lck::Rec>& rec) {
    for (int k = 0; k < nt; ++k) {
      if (tr[k].idx < 0 || (k > 0 && tr[k].idx <= tr[k - 1].idx)) return 1;
      rec[k] = tr[k].rec;
      const bool ssDepotAndCentral = rec[k].ss >= 2 && oral && rec[k].rd != 0.0 && rec[k].rc != 0.0;
      if (ssDepotAndCentral) return 4;
      if (rec[k].ss != 0) continue;
      const int nz = rowDose(tr, k, m, rec[k]);
      if (nz > 1) return 2;
      if (nz == 1 && rec[k].cmt > oral) return 4;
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
  // the tape row that carries the state at record i; the rows are in record order.  A record at the time of the
  // row before it (an observation at an infusion stop, or behind another record at one time) has no row of its own
  // (dt = 0): its state is what the last row before it ended with.  -1: no row at or before it
  int tapeRowOf(const lck::TapeRow *tr, int nt, int i) {
    int lo = 0, hi = nt;
    while (lo < hi) {
      const int mid = (lo + hi) / 2;
      if (tr[mid].idx < i) lo = mid + 1; else hi = mid;
    }
    return lo < nt && tr[lo].idx == i ? lo : lo - 1;
  }
  // the observation seeds onto the tape rows (zero elsewhere); an observation record maps to its tape row
  bool denseSeed(const linCmtAdjArgs *a, const lck::TapeRow *tr, int nt, double *d) {
    const size_t blk = (size_t)(a->ncmt + a->oral) * (1 + a->nLane);
    int k0 = 0, hi = 0;  // observations come in record order: the next row is the likely one; rows < hi may have seed
    for (int o = 0; o < a->nObs; ++o) {
      const int i = a->obsRow[o];
      if (i < 0) return false;
      const int k = k0 < nt && tr[k0].idx == i ? k0 : tapeRowOf(tr, nt, i);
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
  const int bad = tapeRecs(tr, nt, a->ncmt + a->oral, a->oral, rec);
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
