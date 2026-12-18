// R entry points that test the eigenbasis adjoint (linCmtAdj.h) against the forward lanes of the kernel
#ifndef NDEBUG
#define NDEBUG // just in case
#endif
#define USE_FC_LEN_T
#define STRICT_R_HEADERS
#define _(String) (String)
#include "linCmtAdj.h"
#include "linCmtTape.h"

namespace {
  struct HookIn {
    lck::AdjIn in;
    std::vector<lck::Rec> rec;
    std::vector<double> seed;
  };
  HookIn hookIn(SEXP ncmt, SEXP oral, SEXP trans, SEXP th, SEXP lane, SEXP rec, SEXP nSet, SEXP seed) {
    HookIn h;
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
    return h;
  }

  // the forward lanes: S per set (first order in the lanes) and its gradient in the slots
  template <int N> void refN(const lck::AdjIn& in, std::vector<double>& S, std::vector<double>& g) {
    using J = stan::math::jet<N, 2>;
    J th[7];
    for (int l = 0; l < N; ++l) th[l] = J::seed(in.th[l], l);
    lck::Disp<J> dp;
    lck::makeDisp(dp, lck::adjMicro<J>(in.ncmt, in.oral, in.trans, th));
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
  HookIn h = hookIn(ncmt, oral, trans, th, lane, rec, nSet, seed);
  lck::AdjOut out;
  lck::adjSweep(h.in, out);
  std::vector<double> S, g;
  const int N = 2 * h.in.ncmt + h.in.oral;
  switch (N) {
    case 2: refN<2>(h.in, S, g); break;
    case 3: refN<3>(h.in, S, g); break;
    case 4: refN<4>(h.in, S, g); break;
    case 5: refN<5>(h.in, S, g); break;
    case 6: refN<6>(h.in, S, g); break;
    default: refN<7>(h.in, S, g); break;
  }
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(r, 0, vec(out.pbar, h.in.nSet, N));
  SET_VECTOR_ELT(r, 1, vec(out.rbar, h.in.nSet * (int)h.rec.size(), 7));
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
    lck::makeDisp(dp, lck::adjMicro<double>(ncmt, oral, trans, th + 7 * (size_t)tr[k].idx));
    double y[lck::MS], z[lck::MS];
    for (int j = 0; j < m; ++j) y[j] = tr[k].before[j];
    lck::recStart(dp, tr[k].rec, y);
    lck::propagate(dp, y, tr[k].rec.rd, tr[k].rec.rc, tr[k].rec.dt, z);
    for (int j = 0; j < m; ++j) rep[(size_t)k * m + j] = z[j];
  }
}
