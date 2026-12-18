#ifndef __LINCMTADJ_H__
#define __LINCMTADJ_H__
// The eigenbasis adjoint (linCmtEig.h) on the PK slots of a linCmt() model.  Lanes are the slots that carry an eta
// (Q of them, at most 7), numbered in the theta layout of the kernel: p1 v1 [p2 p3 [p4 p5]] [ka] (ka at 2 ncmt).
// One call sweeps nSet seed sets over one record sequence and returns, per set, the derivative of
//   S = sum_k sum_a [ w_ka y_ka + sum_e w_kae d y_ka / d slot(lane e) ]
// with respect to every slot (pbar) and to the record inputs (rbar: dose per unit amount, lag, infusion start,
// infusion stop, rate rc, rate rd, ss stop time).  No static or global state; everything lives in the arguments.
#include "macros2micros.h"
#include "linCmtEig.h"

namespace lck {

  constexpr int ADJ_MAXQ = 7;
  constexpr int ADJ_CHUNK = 4;  // widest lane kernel; more lanes run in chunks of this many
  struct AdjIn {
    int ncmt = 1, oral = 0, trans = 1;
    double th[7] = {0, 0, 0, 0, 0, 0, 0};  // slots in the theta layout
    int nLane = 0, lane[ADJ_MAXQ] = {0, 0, 0, 0, 0, 0, 0};
    const std::vector<Rec> *rec = nullptr;
    int nSet = 1;
    bool again = false;  // a later chunk of lanes: the value costate was counted by the first one
    // seed[((set * nrec + k) * nA + a) * (1 + nLane) + 0 / 1 + e]; a: amounts depot (if oral), central, peripherals
    const double *seed = nullptr;
  };
  struct AdjOut {
    std::vector<double> pbar;  // [set][slot]
    std::vector<double> rbar;  // [set][rec][7]: dose lag start stop rc rd ssStop
  };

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

  // bar of a micro constant (costate C) onto the slots: d m / d slot and the second derivative along the lanes
  template <class C> struct AdjMap;
  template <> struct AdjMap<double> {
    template <class J> static void add(const double& bar, const J& m, const AdjIn&, int n, double *p) {
      for (int l = 0; l < n; ++l) p[l] += bar * m.g_[l];
    }
  };
  template <int Q> struct AdjMap<Co<Q> > {
    template <class J> static void add(const Co<Q>& bar, const J& m, const AdjIn& in, int n, double *p) {
      const double w0 = in.again ? 0.0 : bar.v0;
      for (int l = 0; l < n; ++l) {
        p[l] += w0 * m.g_[l];
        for (int e = 0; e < in.nLane; ++e) p[l] += bar.t[e] * m.g_[l] + bar.v[e] * m.h_[J::at(l, in.lane[e])];
      }
    }
  };
  inline double adjCombine(double b, bool) { return b; }
  template <int Q> inline double adjCombine(const Co<Q>& b, bool again) {
    double r = again ? 0.0 : b.v0;
    for (int e = 0; e < Q; ++e) r += b.t[e];
    return r;
  }

  using AdjJet2 = stan::math::jet<ADJ_MAXQ, 2>;
  // the one slot map for every slot count: jet<7, 2> seeded on the first n slots, the others stay constants
  inline Micro<AdjJet2> adjSlotMicro(const AdjIn& in) {
    const int n = 2 * in.ncmt + in.oral;
    AdjJet2 th[ADJ_MAXQ];
    for (int l = 0; l < ADJ_MAXQ; ++l) th[l] = l < n ? AdjJet2::seed(in.th[l], l) : AdjJet2(in.th[l]);
    return adjMicro<AdjJet2>(in.ncmt, in.oral, in.trans, th);
  }
  // a micro constant along the lanes (first order) from the slot map; plain double without lanes
  template <class T> T adjLane(const AdjJet2& m, const AdjIn& in) {
    if constexpr (std::is_same<T, double>::value) {
      return m.v_;
    } else {
      T r(m.v_);
      for (int e = 0; e < in.nLane; ++e) r.g_[e] = m.g_[in.lane[e]];
      return r;
    }
  }
  template <class T> Micro<T> adjLaneMicro(const Micro<AdjJet2>& m, const AdjIn& in) {
    Micro<T> r;
    r.ncmt = m.ncmt;
    r.oral = m.oral;
    r.ka = adjLane<T>(m.ka, in);
    r.k10 = adjLane<T>(m.k10, in);
    r.k12 = adjLane<T>(m.k12, in);
    r.k21 = adjLane<T>(m.k21, in);
    r.k13 = adjLane<T>(m.k13, in);
    r.k31 = adjLane<T>(m.k31, in);
    return r;
  }
  template <class C> void adjSlots(const AdjIn& in, const Micro<AdjJet2>& m, const EigBars<C>& b, int n, double *pbar) {
    AdjMap<C>::add(b.ka, m.ka, in, n, pbar);
    AdjMap<C>::add(b.k10, m.k10, in, n, pbar);
    if (in.ncmt > 1) {
      AdjMap<C>::add(b.k12, m.k12, in, n, pbar);
      AdjMap<C>::add(b.k21, m.k21, in, n, pbar);
    }
    if (in.ncmt > 2) {
      AdjMap<C>::add(b.k13, m.k13, in, n, pbar);
      AdjMap<C>::add(b.k31, m.k31, in, n, pbar);
    }
  }

  template <class C> void adjSetSeed(C& c, const double *x, int q) {
    c.v0 = x[0];
    for (int e = 0; e < q; ++e) { c.v[e] = x[1 + e]; c.t[e] = 0.0; }
  }
  inline void adjSetSeed(double& c, const double *x, int) { c = x[0]; }

  template <class T, class C> void adjOneSet(const AdjIn& in, const Micro<AdjJet2>& m2, const EigSys<T>& es,
                                             EigCache<T>& ch, const std::vector<T>& w, int set, int Qn,
                                             AdjOut& out) {
    const std::vector<Rec>& R = *in.rec;
    const int nA = in.ncmt + in.oral, nc = in.ncmt, S = nc + 1, nr = (int)R.size(), W = 1 + Qn;
    std::vector<C> sy((size_t)nr * S);
    for (int k = 0; k < nr; ++k) {
      for (int i = 0; i < S; ++i) czero(sy[(size_t)k * S + i]);
      for (int a = 0; a < nA; ++a) {  // external amount a -> sweep slot (depot 0, compartments 1..)
        const int slot = in.oral ? a : a + 1;
        adjSetSeed(sy[(size_t)k * S + slot], in.seed + (((size_t)set * nr + k) * nA + a) * W, Qn);
      }
    }
    EigBars<C> b;
    std::vector<EigRecBar<T, C> > rb;
    eigReverse(es, ch, R, w, sy, b, &rb);
    const int N = 2 * in.ncmt + in.oral;
    double *pb = &out.pbar[(size_t)set * N];
    adjSlots<C>(in, m2, b, N, pb);
    for (int k = 0; k < nr; ++k) {
      double *r = &out.rbar[((size_t)set * nr + k) * 7];
      const EigRecBar<T, C>& x = rb[k];
      const bool a = in.again;
      r[0] += adjCombine(x.dose, a); r[1] += adjCombine(x.lag, a); r[2] += adjCombine(x.start, a);
      r[3] += adjCombine(x.stop, a); r[4] += adjCombine(x.rc, a); r[5] += adjCombine(x.rd, a);
      r[6] += adjCombine(x.ssStop, a);
    }
  }

  // Q lanes (a width, the unused lanes stay zero): tangent micro constants as jet<Q, 1>, costate Co<Q> (Q = 0: plain
  // doubles, the first-order sweep; adjSweep uses Q = 0, 2 and 4)
  template <int Q> void adjSweepQ(const AdjIn& in, const Micro<AdjJet2>& m2, AdjOut& out) {
    using J = typename std::conditional<(Q > 0), stan::math::jet<(Q > 0 ? Q : 1), 1>, double>::type;
    using C = typename std::conditional<(Q > 0), Co<(Q > 0 ? Q : 1)>, double>::type;
    EigSys<J> es;
    makeEig(adjLaneMicro<J>(m2, in), es);
    EigCache<J> ch;
    std::vector<J> w;
    eigForward(es, ch, *in.rec, w);
    for (int s = 0; s < in.nSet; ++s) adjOneSet<J, C>(in, m2, es, ch, w, s, in.nLane, out);
  }
  __attribute__((noinline)) void adjSweep(const AdjIn& in, AdjOut& out) {
    const int N = 2 * in.ncmt + in.oral;
    out.pbar.assign((size_t)in.nSet * N, 0.0);
    out.rbar.assign((size_t)in.nSet * in.rec->size() * 7, 0.0);
    const Micro<AdjJet2> m2 = adjSlotMicro(in);
    // lanes are independent: sweeps of ADJ_CHUNK lanes, each with the seeds of its own lanes (no lanes: one sweep)
    const size_t ne = in.nSet * in.rec->size() * (in.ncmt + in.oral), W = 1 + in.nLane;
    std::vector<double> sd;
    if (in.nLane > ADJ_CHUNK) sd.resize(ne * (1 + ADJ_CHUNK));
    for (int c0 = 0; c0 < in.nLane || c0 == 0; c0 += ADJ_CHUNK) {
      AdjIn sub = in;
      sub.nLane = std::min(ADJ_CHUNK, in.nLane - c0);  // 0 for a model without lanes
      sub.again = c0 > 0;
      for (int e = 0; e < sub.nLane; ++e) sub.lane[e] = in.lane[c0 + e];
      if (in.nLane > ADJ_CHUNK) {
        for (size_t i = 0; i < ne; ++i) {
          sd[i * (1 + sub.nLane)] = in.seed[i * W];
          for (int e = 0; e < sub.nLane; ++e) sd[i * (1 + sub.nLane) + 1 + e] = in.seed[i * W + 1 + c0 + e];
        }
        sub.seed = sd.data();
      }
      if (sub.nLane == 0) adjSweepQ<0>(sub, m2, out);  // plain doubles: the first-order sweep
      else if (sub.nLane <= 2) adjSweepQ<2>(sub, m2, out);  // one lane kernel for 1-2 lanes, one for 3-4
      else adjSweepQ<ADJ_CHUNK>(sub, m2, out);
    }
  }

}  // namespace lck
#endif
