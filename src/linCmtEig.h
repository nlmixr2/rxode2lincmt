#ifndef __LINCMTEIG_H__
#define __LINCMTEIG_H__
// The eigenbasis of the linCmt() kernel: central block K = V diag(mu) L, L = V^-1, with the eigenvectors in closed form
// from the rates.  The depot is no mode of it (it feeds the modes at the rate ka), so ka may meet a rate.
#include "linCmtRec.h"

namespace lck {
  template <class T> struct EigSys {
    int nc = 0, oral = 0;
    T mu[3], V[3][3], L[3][3], ka;  // V[i][j]: component i of mode j; L = V^-1 (row j)
    Micro<T> mc;
  };

  // elimination-phase rates (positive) of the mammillary part: ncmt values.
  // 3 cmt: the value roots, then two Newton steps on T that pin the value so
  // the derivatives come out exact to 2nd order.
  // The eigenvectors need the rates one by one: no use where two of them (nearly) coincide.
  template <class T> int disposition(const Micro<T>& m, T *lam) {
    if (m.ncmt == 1) {
      lam[0] = m.k10;
      return 1;
    }
    if (m.ncmt == 2) {
      using std::sqrt;
      T s = m.k10 + m.k12 + m.k21;
      T dk = m.k10 - m.k21;
      T disc = dk * dk + m.k12 * (m.k12 + 2.0 * (m.k10 + m.k21));
      T d = sqrt(disc);
      lam[1] = 0.5 * (s + d);
      // no elimination and no distribution (cl = q = 0): both rates are 0, not 0/0
      lam[0] = val(lam[1]) > 0.0 ? m.k10 * m.k21 / lam[1] : T(0.0);
      return 2;
    }
    T a2 = m.k10 + m.k12 + m.k13 + m.k21 + m.k31;
    T a1 = m.k21 * (m.k10 + m.k13) + m.k31 * (m.k10 + m.k12) + m.k21 * m.k31;
    T a0 = m.k10 * m.k21 * m.k31;
    double r[3];
    cubicRoots(cubicOf(val(m.k10), val(m.k12), val(m.k13), val(m.k21), val(m.k31)),
               val(m.k21), val(m.k31), r);
    for (int i = 0; i < 3; ++i) {
      T l = r[i];
      // Newton steps on T whose value part is dropped.  After the first the root is right
      // to first order, so p(l) is second order and the second step divides by p'(r) as a
      // plain double (p'(l) differs from it by first order: third order in the result);
      // the first step starts from the double r, so it needs no jet products at all.
      const double pv = (3.0 * r[i] - 2.0 * val(a2)) * r[i] + val(a1);
      if (Ord<T>::v >= 1) {
        const double x = r[i];
        T c = (((x - a2) * x + a1) * x - a0) / pv;
        l = x - (c - val(c));
      }
      if (Ord<T>::v >= 2) {
        T c = (((l - a2) * l + a1) * l - a0) / pv;
        l = l - (c - val(c));
      }
      lam[i] = l;
    }
    return 3;
  }

  // Right and left eigenvector of the three-compartment disposition for the rate lam (K v = lam v, l K = lam l), scale
  // free, as cross products of two rows (columns) of K - lam: the form (1, k12 / a, k13 / b) divides by a = k21 - lam
  // and b = k31 - lam, which both vanish for k21 == k31 (and lose all digits near it)
  template <class T> void eigVec3(const Micro<T>& mc, const T& lam, T *v, T *l) {
    const T a = mc.k21 - lam, b = mc.k31 - lam, c = mc.k10 + mc.k12 + mc.k13 - lam;
    const T v2[3] = {mc.k31 * a, mc.k31 * mc.k12, c * a - mc.k21 * mc.k12};  // r1 x r2
    const T v3[3] = {-mc.k21 * b, mc.k31 * mc.k13 - c * b, -mc.k21 * mc.k13};  // r1 x r3
    const T l2[3] = {mc.k13 * a, mc.k13 * mc.k21, c * a - mc.k12 * mc.k21};  // col1 x col2
    const T l3[3] = {mc.k12 * b, c * b - mc.k13 * mc.k31, mc.k12 * mc.k31};  // col1 x col3, sign flipped
    const auto n2 = [](const T *x) { return val(x[0]) * val(x[0]) + val(x[1]) * val(x[1]) + val(x[2]) * val(x[2]); };
    const T *pv = n2(v2) >= n2(v3) ? v2 : v3;
    const T *pl = n2(l2) >= n2(l3) ? l2 : l3;
    for (int i = 0; i < 3; ++i) { v[i] = pv[i]; l[i] = pl[i]; }
  }

  template <class T> void makeEig(const Micro<T>& mc, EigSys<T>& s) {
    T lam[3];
    s.nc = disposition(mc, lam);
    s.oral = mc.oral;
    s.ka = mc.ka;
    s.mc = mc;
    for (int j = 0; j < s.nc; ++j) {
      s.mu[j] = -lam[j];
      T v[3], l[3];
      T nrm = 1.0;
      if (s.nc > 2) {
        eigVec3(mc, lam[j], v, l);
        nrm = v[0] * l[0] + v[1] * l[1] + v[2] * l[2];
      } else {
        v[0] = 1.0;
        l[0] = 1.0;
        if (s.nc > 1) {
          const T a = mc.k21 - lam[j];
          v[1] = mc.k12 / a; l[1] = mc.k21 / a;
          nrm = nrm + v[1] * l[1];
        }
      }
      for (int i = 0; i < s.nc; ++i) { s.V[i][j] = v[i]; s.L[j][i] = l[i] / nrm; }
    }
  }

  inline bool hasDrop(const Rec& r) {
    return r.drop[0] != 0.0 || r.drop[1] != 0.0 || r.drop[2] != 0.0 || r.drop[3] != 0.0;
  }
}  // namespace lck
#endif
