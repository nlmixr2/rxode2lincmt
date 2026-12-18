#ifndef __LINCMTCO_H__
#define __LINCMTCO_H__
// Costate of the one-sweep FOCEi adjoint (value seed + one seed per eta lane), see linCmtEig.h
#include "linCmtJet.h"
namespace lck {
#define LCK_FORCE_INLINE inline __attribute__((always_inline))  // the lane helpers stay in the sweep at any TU size
  // v0: value seed fbar; v[e] (e < Q): value seed of eta e; t[e]: its derivative along v_e.
  // Every product is costate x operator (J = jet<Q, 1>): lane e of the operator pairs with t[e].
  template <int Q> struct Co { double v0, v[Q], t[Q]; };
  // The lane loops run in 2-wide vector pairs (jv2, as the jets; Q is even), fully unrolled at any -O level.
  template <int Q> struct CoPairs { static_assert(Q % 2 == 0, "even lane width"); static constexpr int H = Q / 2; };
#define RX_CO_LOOP _Pragma("GCC unroll 16") for (int k = 0; k < CoPairs<Q>::H; ++k)
  template <int Q> inline void coZero(Co<Q>& r) {
    using namespace stan::math;
    r.v0 = 0.0;
    RX_CO_LOOP { jvp(r.v)[k] = jsplat(0.0); jvp(r.t)[k] = jsplat(0.0); }
  }
  template <int Q> LCK_FORCE_INLINE void coMul(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) {
    using namespace stan::math;
    const jv2 s = jsplat(o.v_);
    RX_CO_LOOP jvp(r.t)[k] = jvp(c.v)[k] * jvp(o.g_)[k] + jvp(c.t)[k] * s;
    r.v0 = c.v0 * o.v_;
    RX_CO_LOOP jvp(r.v)[k] = jvp(c.v)[k] * s;
  }
  template <int Q> LCK_FORCE_INLINE void coMadd(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) {
    using namespace stan::math;
    const jv2 s = jsplat(o.v_);
    RX_CO_LOOP jvp(r.t)[k] += jvp(c.v)[k] * jvp(o.g_)[k] + jvp(c.t)[k] * s;
    r.v0 += c.v0 * o.v_;
    RX_CO_LOOP jvp(r.v)[k] += jvp(c.v)[k] * s;
  }
  template <int Q> inline void coMsub(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) {
    using namespace stan::math;
    const jv2 s = jsplat(o.v_);
    RX_CO_LOOP jvp(r.t)[k] -= jvp(c.v)[k] * jvp(o.g_)[k] + jvp(c.t)[k] * s;
    r.v0 -= c.v0 * o.v_;
    RX_CO_LOOP jvp(r.v)[k] -= jvp(c.v)[k] * s;
  }
  template <int Q> LCK_FORCE_INLINE void coAdd(Co<Q>& r, const Co<Q>& a) {
    using namespace stan::math;
    r.v0 += a.v0;
    RX_CO_LOOP { jvp(r.v)[k] += jvp(a.v)[k]; jvp(r.t)[k] += jvp(a.t)[k]; }
  }
  template <int Q> LCK_FORCE_INLINE void coSub(Co<Q>& r, const Co<Q>& a, const Co<Q>& b) {
    using namespace stan::math;
    r.v0 = a.v0 - b.v0;
    RX_CO_LOOP { jvp(r.v)[k] = jvp(a.v)[k] - jvp(b.v)[k]; jvp(r.t)[k] = jvp(a.t)[k] - jvp(b.t)[k]; }
  }
  template <int Q> inline void coMaddD(Co<Q>& r, const Co<Q>& a, double s) {
    using namespace stan::math;
    const jv2 d = jsplat(s);
    r.v0 += s * a.v0;
    RX_CO_LOOP { jvp(r.v)[k] += d * jvp(a.v)[k]; jvp(r.t)[k] += d * jvp(a.t)[k]; }
  }
#undef RX_CO_LOOP

}  // namespace lck
#endif
