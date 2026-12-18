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
  struct AdjIn {
    int ncmt = 1, oral = 0, trans = 1;
    double th[7] = {0, 0, 0, 0, 0, 0, 0};  // slots in the theta layout
    int nLane = 0, lane[ADJ_MAXQ] = {0, 0, 0, 0, 0, 0, 0};
    const std::vector<Rec> *rec = nullptr;
    int nSet = 1;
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
    template <int N, class Q> static void add(const double& bar, const stan::math::jet<N, 2>& m, const Q&, double *p) {
      for (int l = 0; l < N; ++l) p[l] += bar * m.g_[l];
    }
  };
  template <int Q> struct AdjMap<Co<Q> > {
    template <int N> static void add(const Co<Q>& bar, const stan::math::jet<N, 2>& m, const int *lane, double *p) {
      using J = stan::math::jet<N, 2>;
      for (int l = 0; l < N; ++l) {
        p[l] += bar.v[0] * m.g_[l];
        for (int e = 0; e < Q; ++e) p[l] += bar.t[e] * m.g_[l] + bar.v[e + 1] * m.h_[J::at(l, lane[e])];
      }
    }
  };
  inline double adjCombine(double b) { return b; }
  template <int Q> inline double adjCombine(const Co<Q>& b) {
    double r = b.v[0];
    for (int e = 0; e < Q; ++e) r += b.t[e];
    return r;
  }

  template <int N, class T, class C> void adjSlots(const AdjIn& in, const EigBars<C>& b, double *pbar) {
    using J2 = stan::math::jet<N, 2>;
    J2 th[7];
    for (int l = 0; l < N; ++l) th[l] = J2::seed(in.th[l], l);
    const Micro<J2> m = adjMicro<J2>(in.ncmt, in.oral, in.trans, th);
    AdjMap<C>::add(b.ka, m.ka, in.lane, pbar);
    AdjMap<C>::add(b.k10, m.k10, in.lane, pbar);
    if (in.ncmt > 1) { AdjMap<C>::add(b.k12, m.k12, in.lane, pbar); AdjMap<C>::add(b.k21, m.k21, in.lane, pbar); }
    if (in.ncmt > 2) { AdjMap<C>::add(b.k13, m.k13, in.lane, pbar); AdjMap<C>::add(b.k31, m.k31, in.lane, pbar); }
  }

  template <class C> void adjSetSeed(C& c, const double *x, int q) {
    c.v[0] = x[0];
    for (int e = 0; e < q; ++e) { c.v[e + 1] = x[1 + e]; c.t[e] = 0.0; }
  }
  inline void adjSetSeed(double& c, const double *x, int) { c = x[0]; }

  template <class T, class C> void adjOneSet(const AdjIn& in, const EigSys<T>& es, EigCache<T>& ch,
                                             const std::vector<T>& w, int set, int Qn, AdjOut& out) {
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
    switch (N) {
      case 2: adjSlots<2, T, C>(in, b, pb); break;
      case 3: adjSlots<3, T, C>(in, b, pb); break;
      case 4: adjSlots<4, T, C>(in, b, pb); break;
      case 5: adjSlots<5, T, C>(in, b, pb); break;
      case 6: adjSlots<6, T, C>(in, b, pb); break;
      default: adjSlots<7, T, C>(in, b, pb); break;
    }
    for (int k = 0; k < nr; ++k) {
      double *r = &out.rbar[((size_t)set * nr + k) * 7];
      const EigRecBar<T, C>& x = rb[k];
      r[0] = adjCombine(x.dose); r[1] = adjCombine(x.lag); r[2] = adjCombine(x.start); r[3] = adjCombine(x.stop);
      r[4] = adjCombine(x.rc); r[5] = adjCombine(x.rd); r[6] = adjCombine(x.ssStop);
    }
  }

  // Q lanes: tangent micro constants as jet<Q, 1>, costate Co<Q> (Q = 0: plain doubles, the first-order sweep)
  template <int Q> void adjSweepQ(const AdjIn& in, AdjOut& out) {
    using J = typename std::conditional<(Q > 0), stan::math::jet<(Q > 0 ? Q : 1), 1>, double>::type;
    using C = typename std::conditional<(Q > 0), Co<(Q > 0 ? Q : 1)>, double>::type;
    J th[7];
    for (int l = 0; l < 7; ++l) th[l] = J(in.th[l]);
    if constexpr (Q > 0) for (int e = 0; e < Q; ++e) th[in.lane[e]].g_[e] = 1.0;
    EigSys<J> es;
    makeEig(adjMicro<J>(in.ncmt, in.oral, in.trans, th), es);
    EigCache<J> ch;
    std::vector<J> w;
    eigForward(es, ch, *in.rec, w);
    for (int s = 0; s < in.nSet; ++s) adjOneSet<J, C>(in, es, ch, w, s, Q, out);
  }
  inline void adjSweep(const AdjIn& in, AdjOut& out) {
    const int N = 2 * in.ncmt + in.oral;
    out.pbar.assign((size_t)in.nSet * N, 0.0);
    out.rbar.assign((size_t)in.nSet * in.rec->size() * 7, 0.0);
    switch (in.nLane) {
      case 0: adjSweepQ<0>(in, out); break;
      case 1: adjSweepQ<1>(in, out); break;
      case 2: adjSweepQ<2>(in, out); break;
      case 3: adjSweepQ<3>(in, out); break;
      case 4: adjSweepQ<4>(in, out); break;
      case 5: adjSweepQ<5>(in, out); break;
      case 6: adjSweepQ<6>(in, out); break;
      default: adjSweepQ<7>(in, out); break;
    }
  }

}  // namespace lck
#endif
