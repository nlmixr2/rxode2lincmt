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
#include <memory>
#include <numeric>
#include "linCmtAdj.h"
#include "linCmtAdjObs.h"
#include "linCmtThird.h"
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
    for (int k = 0; k < nr && nc > 17; ++k) h.rec[k].off = (int)m[(size_t)17 * nr + k];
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
    lck::makeDisp(dp, lck::adjMicroD(ncmt, oral, trans, th + 7 * (size_t)tr[k].idx, tr[k].rec.off));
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
  // false when row k is not a valid record in order (a record has the rows of its interval, one for each piece between
  // the doses rxode2 pushed into it, then the zero-length one of its carried steady state)
  bool tapeRowOrdered(const lck::TapeRow *tr, int k) {
    if (tr[k].idx < 0) return false;
    if (k > 0 && tr[k].idx < tr[k - 1].idx) return false;
    if (k == 0 || tr[k].idx > tr[k - 1].idx) return true;
    const lck::Rec& r = tr[k].rec;
    return r.ss == 0 ? r.dt > 0.0 : r.dt == 0.0 && (r.carry || r.reps > 0);
  }
  // the dose entering row k into r (amt, cmt; more): the amounts on entry minus those the previous row ended with
  void rowDose(const lck::TapeRow *tr, int k, int m, lck::Rec& r) {
    if (k > 0 && !lck::hasDrop(r) && std::memcmp(tr[k].before, tr[k - 1].after, sizeof(double) * m) == 0) return;
    int nz = 0;
    for (int j = 0; j < m; ++j) {
      const double p = k > 0 ? tr[k - 1].after[j] * (1.0 - r.drop[j]) : 0.0, d = tr[k].before[j] - p;
      if (d == 0.0 || std::fabs(d) <= 1e-9 * std::max(std::fabs(tr[k].before[j]), std::fabs(p))) continue;
      if (nz == 0) { r.amt = d; r.cmt = j; }
      else r.more[j] = d;
      ++nz;
    }
  }
  // the records of the rows; 0 ok, 1 a bad record index
  int tapeRecs(const lck::TapeRow *tr, int nt, int m, std::vector<lck::Rec>& rec) {
    for (int k = 0; k < nt; ++k) {
      if (!tapeRowOrdered(tr, k)) return 1;
      rec[k] = tr[k].rec;
      if (rec[k].ss == 0) rowDose(tr, k, m, rec[k]);  // a steady state keeps the dose of its own record
    }
    return 0;
  }
  // the tape row of every observation (-1: none at or before it, nothing depends on a slot there)
  bool obsRows(const int *obsRow, int nObs, const lck::TapeRow *tr, int nt, std::vector<int>& row) {
    int k = -1, last = -1;
    for (int o = 0; o < nObs; ++o) {
      if (obsRow[o] < last) return false;
      last = obsRow[o];
      while (k + 1 < nt && tr[k + 1].idx <= last) ++k;
      row[o] = k;
    }
    return true;
  }
  template <class A> bool modelOk(const A *a) {
    return a->ncmt >= 1 && a->ncmt <= 3 && (a->oral == 0 || a->oral == 1) && transOk(a->ncmt, a->trans) && a->th;
  }
  template <class A> bool lanesOk(const A *a) {
    if (a->nLane < 1 || a->nLane > lck::ADJ_MAXQ || !a->lane) return false;
    for (int e = 0; e < a->nLane; ++e)
      if (a->lane[e] < 0 || a->lane[e] >= 2 * a->ncmt + a->oral) return false;
    return true;
  }
  // the events rebuilt here have to give the amounts of the solve (end: NaN where it has none)
  // to tol: 1e-5 for a steady state that rxode2 iterated, as in linCmtFwdSame()
  bool sameAmounts(const std::vector<double>& y, const double *end, double tol) {
    double top = 0.0, off = 0.0;
    for (size_t i = 0; i < y.size(); ++i) {
      if (std::isnan(end[i])) continue;
      top = std::max(top, std::fabs(end[i]));
      off = std::isnan(y[i]) ? INFINITY : std::max(off, std::fabs(y[i] - end[i]));
    }
    return off <= tol * top;
  }
  bool allFinite(const double *v, size_t n) {
    for (size_t i = 0; i < n; ++i)
      if (!std::isfinite(v[i])) return false;
    return true;
  }
  // what the forward run alone tells: 6 the events do not give the solve's amounts, 4 a derivative that is not finite
  int forwardWhy(const std::vector<double>& y, const double *end, const std::vector<double>& g, bool iterated) {
    if (end && !sameAmounts(y, end, iterated ? 1e-5 : 1e-8)) return 6;
    return allFinite(g.data(), g.size()) ? 0 : 4;
  }
  // both runs over the events q; row: the step of every observation (-1: none); end (NULL: no check): the solve's
  // central amount after every step; got (NULL: not wanted): the one of the run
  template <int n, class Num>
  int obsRunF(const lck::AdjIn& in, const lck::EigSys<double>& eig, const lck::DoseSeq& q, const std::vector<int>& row,
              const double *end, linCmtAdjObsArgs *a, double *got) {
    static thread_local lck::ObsScratch<Num> w;
    static thread_local std::vector<typename lck::ObsSweep<n, Num>::St> start;
    lck::ObsSweep<n, Num> k(in, eig, w, start, q);
    const size_t nw = row.size() * q.m;
    w.g.assign(nw, 0.0); w.wA.assign(nw, 0.0); w.wH.assign(row.size(), 0.0);
    std::vector<double> y(end || got ? q.seg.size() : 0);
    k.run(row, w.g.data(), y.empty() ? nullptr : y.data());
    if (got) std::copy(y.begin(), y.end(), got);
    const int bad = forwardWhy(y, end, w.g, q.iterated);
    if (bad != 0) return bad;
    if (!a->seed(a->ctx, w.g.data(), w.wH.data(), w.wA.data())) return 5;
    k.sweep(row, w.wH.data(), w.wA.data(), a->H, a->p);
    // never a NaN with success
    return allFinite(a->H, (size_t)q.m * q.m) && allFinite(a->p, q.m) ? 0 : 4;
  }
  bool intervalsOk(const lck::DoseSeq& q) {
    return std::all_of(q.ss.begin(), q.ss.end(), [](const lck::DoseSs& k) { return k.ii > 0.0; });
  }
  // refused: a steady state with no interval, or beside a peripheral compartment that is fed and returns nothing
  // (k21 = 0 or k31 = 0)
  bool steadyOk(int ncmt, const lck::DoseSeq& q, const lck::Micro<double>& m) {
    const bool sink = (ncmt > 1 && m.k12 != 0.0 && m.k21 == 0.0) || (ncmt > 2 && m.k13 != 0.0 && m.k31 == 0.0);
    return intervalsOk(q) && (!sink || q.ss.empty());
  }
  // the same sweep in both cases: in double-double where the eigenbasis is close to singular
  template <int n> int obsRunN(const lck::AdjIn& in, const lck::DoseSeq& q, const std::vector<int>& row,
                               const double *end, linCmtAdjObsArgs *a, double *got) {
    lck::EigSys<double> eig;
    lck::makeEig(lck::adjMicroD(in.ncmt, in.oral, in.trans, in.th), eig);
    // complex rates (a negative micro constant) have no real eigenbasis
    if (!allFinite(eig.mu, n) && !lck::closeEig(eig)) return 4;
    if (!steadyOk(in.ncmt, q, eig.mc)) return 4;
    const bool dd = n > 1 && lck::closeEig(eig);
    // the double-double eigenbasis takes no rate above 0, which a negative k10 gives
    if (dd && eig.mc.k10 < 0.0) return 4;
    if (dd) return obsRunF<n, lck::D2>(in, eig, q, row, end, a, got);
    return obsRunF<n, double>(in, eig, q, row, end, a, got);
  }
  int obsRun(const lck::AdjIn& in, const lck::DoseSeq& q, const std::vector<int>& row,
             const double *end, linCmtAdjObsArgs *a, double *got) {
    if (in.ncmt == 1) return obsRunN<1>(in, q, row, end, a, got);
    return in.ncmt == 2 ? obsRunN<2>(in, q, row, end, a, got) : obsRunN<3>(in, q, row, end, a, got);
  }
}  // namespace

// ---- estimated f(), alag(), rate() and dur(): the dosing records apart, with their lanes (linCmtAdjDose.h) ---
namespace {
  // slots first, then dose lanes, each once
  template <class Args> bool doseLanesOk(const Args *a, int *mk) {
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
  // The rows of the tape with the dosing records ev (at: the record's sorted position; a reset acts before the row of
  // its position, everything else after it).  An observation behind an event with no row between them gets a step of
  // length 0.
  struct DoseMerge {
    const int *obsRow;
    const int nObs;
    const lck::DoseRec *ev;
    int nEv, e, o;
    const lck::SsDose *ss;    // the steady states (DoseRec::on of a STEADY one)
    lck::DoseSeq& q;
    lck::DoseBuild& b;
    std::vector<int> row;     // [obs]: its step
    std::vector<double> end;  // [step]: the solve's central amount, NaN without a row
    std::vector<int> num;     // [record of ev]: its number among those of b, which has the doses of steady states too
    // what a steady state has due now
    void due() { for (lck::DoseRec r; b.isDue(r);) b.event(r); }
    void one(lck::DoseRec r) {
      num.push_back((int)b.records());
      if (r.type != lck::DoseRec::PUSHED) b.tell(r.time);
      if (r.type == lck::DoseRec::STEADY) {
        b.steady(ss[r.on]);
      } else if (r.type != lck::DoseRec::PUSHED) {
        if (r.on >= 0) r.on = num[r.on];
        b.event(r);
      }
      due();
    }
    // the events before the step that ends at position idx (own: with those of idx); their number
    int events(int idx, bool own = false) {
      const int e0 = e;
      for (; e < nEv && ev[e].at + (own || ev[e].type == lck::DoseRec::RESET ? 0 : 1) <= idx; ++e) one(ev[e]);
      return e - e0;
    }
    void step(double dt, double amount) {
      b.step(dt);
      end.resize(q.seg.size(), NAN);
      end.back() = amount;
    }
    // the observations before position idx
    bool obs(int idx) {
      for (; o < nObs && obsRow[o] < idx; ++o) {
        if (o > 0 && obsRow[o] < obsRow[o - 1]) return false;
        if (events(obsRow[o]) > 0) step(0.0, NAN);
        row[o] = (int)q.seg.size() - 1;
      }
      return true;
    }
    // the rows of the tape up to the last observation; the reason when refused
    int rows(const lck::TapeRow *tr, int nt, int central) {
      for (int k = 0; k < nt; ++k) {
        if (!obs(tr[k].idx)) return 1;
        if (o == nObs) return 0;  // nothing behind the last observation is read, as in the list of dosing records
        events(tr[k].idx, tr[k].rec.ss != 0);
        q.iterated = q.iterated || !tr[k].rec.cyc.empty();
        if (tr[k].rec.dt > 0.0) due();
        step(tr[k].rec.dt, tr[k].after[central]);
      }
      return obs(INT_MAX) ? 0 : 1;
    }
    // what else is at the time of the last observation: no observation reads it
    void behind() {
      const size_t n = q.ev.size();
      due();
      while (e < nEv) one(ev[e++]);
      if (q.ev.size() > n) step(0.0, NAN);
    }
    // rows(), and with `ties` behind()
    int tape(const lck::TapeRow *tr, int nt, int central, bool ties) {
      const int bad = rows(tr, nt, central);
      if (bad == 0 && ties) behind();
      return bad;
    }
  };
  // the model of a call; its slots are the first mk lanes
  template <class Args> lck::AdjIn modelIn(const Args *a, int mk) {
    lck::AdjIn in;
    in.ncmt = a->ncmt; in.oral = a->oral; in.trans = a->trans; in.nLane = mk;
    std::copy(a->th, a->th + 2 * a->ncmt + a->oral, in.th);
    std::copy(a->lane, a->lane + mk, in.lane);
    return in;
  }
  // run(in, q, row, end) over the tape as events and steps; the reason when refused.  ev NULL: only slots among the
  // lanes, the doses of the rows are the amounts the solve added; else the dosing records apart, with their lanes
  // (ties: also those after the last observation)
  template <class Args, class Run>
  int overTape(const void *rows, int nt, const lck::DoseRec *ev, int nEv, const lck::SsDose *ss, const Args *a,
               Run run, bool ties = false) {
    const lck::TapeRow *tr = (const lck::TapeRow*)rows;
    if (nt < 1 || a->nObs < 1 || !a->obsRow || !a->lane || !modelOk(a)) return 1;
    if (ev != nullptr) {
      int mk = 0;
      if (a->nLane < 1 || !doseLanesOk(a, &mk)) return 1;
      lck::DoseSeq q;
      lck::DoseBuild b(q, a->oral, a->lane, a->laneVal, a->nLane);
      DoseMerge m{a->obsRow, a->nObs, ev, nEv, 0, 0, ss, q, b, std::vector<int>(a->nObs), {}, {}};
      const int bad = m.tape(tr, nt, a->oral, ties);
      return bad != 0 ? bad : run(modelIn(a, mk), q, m.row, m.end.data());
    }
    static thread_local std::vector<lck::Rec> rec;  // kept between subjects
    static thread_local std::vector<int> row, step;
    static thread_local lck::DoseSeq q;
    if (!lanesOk(a)) return 1;
    rec.resize(nt); row.resize(a->nObs);
    const int bad = tapeRecs(tr, nt, a->ncmt + a->oral, rec);
    if (bad != 0) return bad;
    if (!obsRows(a->obsRow, a->nObs, tr, nt, row)) return 1;
    lck::RecSeq(rec, a->nLane, q, step);
    std::transform(row.begin(), row.end(), row.begin(), [](int k) { return k < 0 ? k : step[k]; });
    return run(modelIn(a, a->nLane), q, row, nullptr);
  }
}  // namespace

extern "C" int linCmtAdjObsTape(const void *rows, int nt, const lck::DoseRec *ev, int nEv, const lck::SsDose *ss,
                                linCmtAdjObsArgs *a) {
  a->why = 1;
  if (!a->seed || !a->H || !a->p) return 0;
  const auto run = [a](const lck::AdjIn& in, const lck::DoseSeq& q, const std::vector<int>& row, const double *end) {
    return obsRun(in, q, row, end, a, nullptr);
  };
  a->why = overTape(rows, nt, ev, nEv, ss, a, run);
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
  std::vector<int> row;
  ObsHook o{REAL(wH), REAL(wA), std::vector<double>(), n, nL};
  linCmtAdjObsArgs a = linCmtAdjObsArgs();
  a.seed = obsHookSeed; a.ctx = &o; a.H = H.data(); a.p = p.data();
  lck::DoseSeq q;
  lck::RecSeq(h.rec, nL, q, row);
  const int why = obsRun(h.in, q, row, nullptr, &a, nullptr);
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

// ---- the weighted sums to the third order (linCmtThird.h) ----------------------------------------------------------
namespace {
  bool thirdArgsOk(const linCmtThirdArgs *a) {
    const bool order = a->order == 2 || a->order == 3;
    const bool sums = a->nW > 0 && a->w && a->out;
    if (a->trans != 1 || !order || !sums || a->nLane > lck::Ser3::MAXN || !a->lane) return false;
    for (int e = 1; e < a->nLane; ++e)       // each lane once: ThirdMap keeps one per slot
      if (std::count(a->lane, a->lane + e, a->lane[e]) > 0) return false;
    return true;
  }
  // q: the events and steps; its lanes, the slots (those of in) first
  // false: not smooth here, or the events do not give the solve's amounts (end, as in obsRunF())
  bool thirdMixed(lck::ThirdMix& mix, const lck::DoseSeq& q, const std::vector<int>& row, const double *end,
                  linCmtThirdArgs *a) {
    if (end == nullptr) return mix.run(q, row, a->w, a->nW, a->out);
    std::vector<double> y(end, end + q.seg.size());
    return mix.run(q, row, a->w, a->nW, a->out, &y) && sameAmounts(y, end, q.iterated ? 1e-5 : 1e-8);
  }
  // time [obs] (not read without dose lanes): when the solve has the observations
  int thirdRun(const lck::AdjIn& in, const lck::DoseSeq& q, const std::vector<int>& row, const double *end,
               const double *time, linCmtThirdArgs *a) {
    static thread_local std::vector<lck::ThirdRow> rows;  // kept between subjects
    static thread_local std::vector<double> M;
    double lam[3], ka;
    if (!intervalsOk(q)) return 4;
    if (!lck::thirdRates(in, lam, ka)) return 6;
    if (q.m > q.mk && lck::thirdTied(q, time, row.size(), a->w, a->nW)) return 7;
    const bool kaSlot = in.oral && std::count(in.lane, in.lane + in.nLane, 2 * in.ncmt) > 0;
    lck::ThirdRun run(in, lam, ka, kaSlot, rows);
    const lck::Ser3Alg alg(q.m, a->order);
    const lck::ThirdMap map(in, lam, alg);
    const size_t nOut = (size_t)a->nW * alg.len;
    if (lck::thirdMixes(q, in)) {
      // on the heap: 0.4 MB is much for the stack of a thread
      const std::unique_ptr<lck::ThirdMix> mix(new lck::ThirdMix(run, map, q.m > q.mk ? a->lane : nullptr));
      return thirdMixed(*mix, q, row, end, a) && allFinite(a->out, nOut) ? 0 : 6;
    }
    M.assign((size_t)a->nW * in.ncmt * 16, 0.0);
    run.run(q, row, a->w, a->nW, M.data());
    map.apply(M.data(), a->nW, a->out);
    return allFinite(a->out, nOut) ? 0 : 6;
  }
}  // namespace

extern "C" int linCmtThirdTape(const void *rows, int nt, const lck::DoseRec *ev, int nEv, const lck::SsDose *ss,
                               const double *time, linCmtThirdArgs *a) {
  a->why = 1;
  if (!thirdArgsOk(a)) return 0;
  const auto run = [&](const lck::AdjIn& in, const lck::DoseSeq& q, const std::vector<int>& row, const double *end) {
    return thirdRun(in, q, row, end, time, a);
  };
  a->why = overTape(rows, nt, ev, nEv, ss, a, run, true);
  return a->why == 0;
}

// one observation per record, weights w [obs][l]: the matrix [.][l] of the sums and their derivatives
extern "C" SEXP _rxode2lincmt_lcThird(SEXP ncmt, SEXP oral, SEXP th, SEXP lane, SEXP rec, SEXP w) {
  SEXP one = PROTECT(Rf_ScalarInteger(1));
  const int N = Rf_length(lane), n = Rf_nrows(rec);
  hookCheck(ncmt, oral, one, th, lane, rec);
  if (N < 1 || Rf_nrows(w) != n) (Rf_error)("lcThird: weights of the wrong length");
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, lck::Ser3Alg(N).len, Rf_ncols(w)));
  int why = 0;
  {
    HookIn h;
    hookIn(h, ncmt, oral, one, th, lane, rec);
    std::vector<int> row;
    linCmtThirdArgs a = linCmtThirdArgs();
    a.nObs = n; a.nW = Rf_ncols(w); a.w = REAL(w); a.out = REAL(r); a.order = 3;
    lck::DoseSeq q;
    lck::RecSeq(h.rec, N, q, row);
    why = thirdRun(h.in, q, row, nullptr, nullptr, &a);
  }
  if (why != 0) (Rf_error)("lcThird: refused (%d)", why);
  UNPROTECT(2);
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
  // the events ev (one row each, below) and the steps dt; row [observation]: its step
  void hookEvents(SEXP ev, SEXP dt, lck::DoseBuild& b, std::vector<int>& row) {
    const int n = Rf_length(dt), nE = Rf_nrows(ev);
    const double *m = REAL(ev);
    for (int k = 0, e = 0; k < n; ++k) {
      for (; e < nE && m[e] <= k; ++e)
        b.event(lck::DoseRec{k, (int)m[nE + e], (int)m[2 * nE + e], m[3 * nE + e], m[4 * nE + e], (int)m[5 * nE + e]});
      b.step(REAL(dt)[k]);
      row[k] = k;
    }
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
    std::vector<int> row(n);
    hookEvents(ev, dt, b, row);
    obsHookWhy(r, obsRun(modelIn(&a, q.mk), q, row, nullptr, &a, y.data()), o, H, p);
    SET_VECTOR_ELT(r, 0, vec(o.g, n, nL)); SET_VECTOR_ELT(r, 1, vec(H, nL, nL)); SET_VECTOR_ELT(r, 2, vec(p, 1, nL));
    SET_VECTOR_ELT(r, 3, vec(y, 1, n));
  }
  UNPROTECT(1);
  return r;
}

// The same for linCmtThird, weights w [step][l]: the matrix [.][l] of the sums and their derivatives, NULL when refused
extern "C" SEXP _rxode2lincmt_lcThirdDose(SEXP ncmt, SEXP oral, SEXP th, SEXP lane, SEXP val, SEXP ev, SEXP dt,
                                          SEXP w, SEXP order) {
  linCmtThirdArgs a = linCmtThirdArgs();
  a.ncmt = INTEGER(ncmt)[0]; a.oral = INTEGER(oral)[0]; a.trans = 1;
  a.th = REAL(th); a.nLane = Rf_length(lane); a.lane = INTEGER(lane); a.laneVal = REAL(val); a.nObs = Rf_length(dt);
  a.nW = Rf_ncols(w); a.w = REAL(w); a.order = Rf_asInteger(order);
  int mk = 0;
  const bool shape = modelOk(&a) && Rf_length(th) == 2 * a.ncmt + a.oral && a.nLane <= lck::Ser3::MAXN;
  if (!shape || Rf_length(val) != a.nLane || !doseLanesOk(&a, &mk) || Rf_nrows(w) != a.nObs || Rf_ncols(ev) != 6 ||
      !eventsOk(ev, a.ncmt + a.oral)) (Rf_error)("lcThirdDose: bad arguments");
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, lck::Ser3Alg(a.nLane, a.order).len, a.nW));
  a.out = REAL(r);
  {
    lck::DoseSeq q;
    lck::DoseBuild b(q, a.oral, a.lane, a.laneVal, a.nLane);
    std::vector<int> row(a.nObs);
    hookEvents(ev, dt, b, row);
    std::vector<double> time(REAL(dt), REAL(dt) + a.nObs);
    std::partial_sum(time.begin(), time.end(), time.begin());
    a.why = thirdRun(modelIn(&a, mk), q, row, nullptr, time.data(), &a);
  }
  UNPROTECT(1);
  return a.why == 0 ? r : R_NilValue;
}
