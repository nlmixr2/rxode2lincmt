#ifndef __LINCMTADJOBS_H__
#define __LINCMTADJOBS_H__
// The FOCEi contractions of the central amount A(o) of one subject with fixed doses, in the space of its slots s (the
// ones that carry an eta), from one forward and one backward run over the tape rows:
//   forward:  g[o][s] = dA(o)/ds,
//   backward: H[s][r] = sum_o wH[o] d2A(o)/ds dr,   p[r] = sum_o sum_s wA[o][s] d2A(o)/ds dr.
// H's weights are one number per observation, so its costate is one value and a tangent per lane; p sums over the lanes,
// so its costate is a value per lane and one tangent: 2 (Q + 1) numbers in one sweep instead of (Q + 1)(2 Q + 1) in
// the Q + 1 sweeps of general seed sets (linCmtAdj.h).
#include "linCmtAdj.h"
#include "linCmtAdjApi.h"

namespace lck {
  // costate of the joint sweep: (h, ht) of H, (a, at) of p
  template <int Q> struct CoF { double h, at, ht[Q], a[Q]; };
  template <int Q> inline void czero(CoF<Q>& r) {
    r.h = r.at = 0.0;
    for (int k = 0; k < Q; ++k) r.ht[k] = r.a[k] = 0.0;
  }
  // r = (keep ? r : 0) + sg c o; r may be c
  template <int Q> LCK_FORCE_INLINE void cofMul(CoF<Q>& r, const CoF<Q>& c, const stan::math::jet<Q, 1>& o, bool keep,
                                                double sg) {
    using namespace stan::math;
    const double v = sg * o.v_, h = c.h;
    const jv2 s = jsplat(v), hs = jsplat(sg * h);
    double at = c.at * v;
    for (int k = 0; k < Q; ++k) at += sg * c.a[k] * o.g_[k];
    _Pragma("GCC unroll 16") for (int k = 0; k < Q / 2; ++k) {
      const jv2 t = jvp(c.ht)[k] * s + hs * jvp(o.g_)[k], a = jvp(c.a)[k] * s;
      jvp(r.ht)[k] = keep ? jvp(r.ht)[k] + t : t;
      jvp(r.a)[k] = keep ? jvp(r.a)[k] + a : a;
    }
    r.h = keep ? r.h + h * v : h * v;
    r.at = keep ? r.at + at : at;
  }
  template <int Q> inline void cmul(CoF<Q>& r, const CoF<Q>& c, const stan::math::jet<Q, 1>& o) {
    cofMul(r, c, o, false, 1.0);
  }
  template <int Q> inline void cmadd(CoF<Q>& r, const CoF<Q>& c, const stan::math::jet<Q, 1>& o) {
    cofMul(r, c, o, true, 1.0);
  }
  template <int Q> inline void cmsub(CoF<Q>& r, const CoF<Q>& c, const stan::math::jet<Q, 1>& o) {
    cofMul(r, c, o, true, -1.0);
  }
  template <int Q> inline void csub(CoF<Q>& r, const CoF<Q>& a, const CoF<Q>& b) {
    r.h = a.h - b.h; r.at = a.at - b.at;
    for (int k = 0; k < Q; ++k) { r.ht[k] = a.ht[k] - b.ht[k]; r.a[k] = a.a[k] - b.a[k]; }
  }
  template <int Q> inline void cadd(CoF<Q>& r, const CoF<Q>& a) {
    r.h += a.h; r.at += a.at;
    for (int k = 0; k < Q; ++k) { r.ht[k] += a.ht[k]; r.a[k] += a.a[k]; }
  }

  // The lanes [c0, c0 + n) of one subject: the forward run is kept for the sweep.  Every lane count runs at width Q
  struct ObsLanes {
    virtual ~ObsLanes() {}
    virtual void forward(const std::vector<int>& row, int nLane, double *g) = 0;
    virtual void sweep(const std::vector<int>& row, int nLane, const double *wH, const double *wA, double *H,
                       double *p) = 0;
  };
  template <int Q> struct ObsLanesQ : ObsLanes {
    using J = stan::math::jet<Q, 1>;
    AdjIn in;  // its lanes are the chunk's
    int c0;
    const Micro<AdjJet2>& m2;
    EigSys<J> es;
    EigCache<J> ch;
    std::vector<J> w, ws;
    ObsLanesQ(const AdjIn& all, int c, int n, const Micro<AdjJet2>& m) : in(all), c0(c), m2(m) {
      in.nLane = n;
      for (int e = 0; e < n; ++e) in.lane[e] = all.lane[c + e];
      makeEig(adjLaneMicro<J>(m2, in), es);
    }
    void forward(const std::vector<int>& row, int nLane, double *g) override {
      std::vector<J> yc;
      eigForward(es, ch, *in.rec, w, ws, &yc);
      for (size_t o = 0; o < row.size(); ++o)
        for (int e = 0; e < in.nLane; ++e) g[o * nLane + c0 + e] = row[o] < 0 ? 0.0 : yc[row[o]].g_[e];
    }
    void sweep(const std::vector<int>& row, int nLane, const double *wH, const double *wA, double *H,
               double *p) override {
      using C = CoF<Q>;
      int o = (int)row.size() - 1;
      auto seedFn = [&](size_t k, C *sy) {
        for (int i = 0; i <= in.ncmt; ++i) czero(sy[i]);
        for (; o >= 0 && row[o] == (int)k; --o) {
          sy[1].h += wH[o];
          for (int e = 0; e < in.nLane; ++e) sy[1].a[e] += wA[(size_t)o * nLane + c0 + e];
        }
      };
      EigBars<C> b;
      eigReverse(es, ch, *in.rec, w, ws, seedFn, b, EigNoBar());
      add(b.ka, m2.ka, nLane, H, p);
      add(b.k10, m2.k10, nLane, H, p);
      if (in.ncmt > 1) { add(b.k12, m2.k12, nLane, H, p); add(b.k21, m2.k21, nLane, H, p); }
      if (in.ncmt > 2) { add(b.k13, m2.k13, nLane, H, p); add(b.k31, m2.k31, nLane, H, p); }
    }
    // the bar of the micro constant m onto the slots r (all lanes of the subject)
    void add(const CoF<Q>& bar, const AdjJet2& m, int nLane, double *H, double *p) const {
      for (int r = 0; r < nLane; ++r) {
        const int s = lanes[r];
        double q = bar.at * m.g_[s];
        for (int e = 0; e < in.nLane; ++e) {
          const double h = m.h_[AdjJet2::at(s, in.lane[e])];
          H[(size_t)(c0 + e) * nLane + r] += bar.ht[e] * m.g_[s] + bar.h * h;
          q += bar.a[e] * h;
        }
        p[r] += q;
      }
    }
    const int *lanes = nullptr;  // the slots of all lanes
  };
}  // namespace lck
#endif
