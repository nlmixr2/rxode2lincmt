#ifndef __LINCMTCO_H__
#define __LINCMTCO_H__
// Costate of the one-sweep FOCEi adjoint (value seed + one seed per eta lane), see linCmtEig.h
#include "linCmtJet.h"
namespace lck {
  // v[0]: value seed fbar; v[e + 1] (e < Q): value seed of eta e; t[e]: its derivative along v_e.
  // Every product is costate x operator (J = jet<Q, 1>): lane e of the operator pairs with t[e].
  template <int Q> struct Co { double v[Q + 1], t[Q]; };
  template <int Q> inline void coZero(Co<Q>& r) {
    for (int e = 0; e <= Q; ++e) r.v[e] = 0.0;
    for (int e = 0; e < Q; ++e) r.t[e] = 0.0;
  }
  template <int Q> inline void coMul(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) {
    for (int e = 0; e < Q; ++e) r.t[e] = c.v[e + 1] * o.g_[e] + c.t[e] * o.v_;
    for (int e = 0; e <= Q; ++e) r.v[e] = c.v[e] * o.v_;
  }
  template <int Q> inline void coMadd(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) {
    for (int e = 0; e < Q; ++e) r.t[e] += c.v[e + 1] * o.g_[e] + c.t[e] * o.v_;
    for (int e = 0; e <= Q; ++e) r.v[e] += c.v[e] * o.v_;
  }
  template <int Q> inline void coMsub(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) {
    for (int e = 0; e < Q; ++e) r.t[e] -= c.v[e + 1] * o.g_[e] + c.t[e] * o.v_;
    for (int e = 0; e <= Q; ++e) r.v[e] -= c.v[e] * o.v_;
  }
  template <int Q> inline void coAdd(Co<Q>& r, const Co<Q>& a) {
    for (int e = 0; e <= Q; ++e) r.v[e] += a.v[e];
    for (int e = 0; e < Q; ++e) r.t[e] += a.t[e];
  }
  template <int Q> inline void coSub(Co<Q>& r, const Co<Q>& a, const Co<Q>& b) {
    for (int e = 0; e <= Q; ++e) r.v[e] = a.v[e] - b.v[e];
    for (int e = 0; e < Q; ++e) r.t[e] = a.t[e] - b.t[e];
  }
  template <int Q> inline void coMaddD(Co<Q>& r, const Co<Q>& a, double s) {
    for (int e = 0; e <= Q; ++e) r.v[e] += s * a.v[e];
    for (int e = 0; e < Q; ++e) r.t[e] += s * a.t[e];
  }

}  // namespace lck
#endif
