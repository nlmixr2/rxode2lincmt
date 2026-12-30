#ifndef __LINCMTDD_H__
#define __LINCMTDD_H__
// Double-double arithmetic for the adjoint in the eigenbasis (linCmtAdjObs.h) where rates of K (nearly) coincide.
// The sweep is written on its number type Num.  Its terms grow like a power of 1 / gap (up to the third) and cancel in
// the result: in doubles that leaves about 1e-16 / gap^3, with Num = D2 (32 digits) nothing visible is lost.
#include "linCmtEig.h"

namespace lck {
  struct D2 {
    double h, l;
    D2() = default;
    D2(double x) : h(x), l(0.0) {}
    D2(double a, double b) : h(a), l(b) {}
    D2(const DD& a) : h(a.h), l(a.l) {}
    operator DD() const { return DD{h, l}; }
  };
  inline double val(const D2& a) { return a.h; }
  inline bool operator>(const D2& a, const D2& b) { return a.h > b.h || (a.h == b.h && a.l > b.l); }
  inline D2 operator+(const D2& a, const D2& b) { return ddSum(a, b); }
  inline D2 operator-(const D2& a) { return D2(-a.h, -a.l); }
  inline D2 operator-(const D2& a, const D2& b) { return a + (-b); }
  inline D2 operator*(const D2& a, const D2& b) { return ddMul(a, b); }
  inline D2 operator/(const D2& a, const D2& b) {
    const double q = a.h / b.h;
    const D2 r = a - b * D2(q);
    const double q1 = r.h / b.h;
    return D2(q) + D2(q1) + D2((r - b * D2(q1)).h / b.h);
  }
  inline D2& operator+=(D2& a, const D2& b) { return a = a + b; }
  inline D2& operator-=(D2& a, const D2& b) { return a = a - b; }
  inline D2& operator*=(D2& a, const D2& b) { return a = a * b; }
  inline D2& operator/=(D2& a, const D2& b) { return a = a / b; }
  inline D2 ddSqrt(const D2& a) {
    if (!(a.h > 0.0)) return D2(0.0);
    const double s = std::sqrt(a.h);
    return D2(s) + D2((a - D2(s) * D2(s)).h / (2.0 * s));
  }

  // what differs between the number types: exp, expm1, 1 / p!, and where a series may stop
  template <class F> struct Real {
    static constexpr double tiny = 1e-18;
    static double exp(double x) { return std::exp(x); }
    static double expm1(double x) { return std::expm1(x); }
    template <class S> static const double *fact(const S& s) { return s.fact; }
  };
  template <> struct Real<D2> {
    static constexpr double tiny = 1e-36;
    static D2 series(const D2& x, int n) {  // exp(x) - 1 for a small x
      D2 s = 1.0;
      for (int k = n; k > 1; --k) s = D2(1.0) + x * s / D2(k);
      return x * s;
    }
    static D2 exp(const D2& x) {
      if (x.h < -700.0) return D2(std::exp(x.h));
      const double k = std::nearbyint(x.h / 0.6931471805599453);
      D2 s = series((x - D2(k) * D2(0.6931471805599453, 2.319046813846299558e-17)) * D2(1.0 / 64.0), 13);
      for (int i = 0; i < 6; ++i) s = s + s + s * s;
      s += 1.0;
      return D2(std::ldexp(s.h, (int)k), std::ldexp(s.l, (int)k));
    }
    static D2 expm1(const D2& x) { return std::fabs(x.h) < 0.35 ? series(x, 27) : exp(x) - D2(1.0); }
    template <class S> static const D2 *fact(const S&) {
      struct Tab {
        D2 f[32];
        Tab() { f[0] = 1.0; for (int p = 1; p < 32; ++p) f[p] = f[p - 1] / D2(p); }
      };
      static const Tab t;
      return t.f;
    }
  };

  // an exchange of 0 in one direction or both
  inline bool noExchange(const EigSys<double>& s) {
    const bool two = s.mc.k12 == 0.0 || s.mc.k21 == 0.0;
    return two || (s.nc > 2 && (s.mc.k13 == 0.0 || s.mc.k31 == 0.0));
  }
  inline bool signedExchange(const EigSys<double>& s) {
    const bool two = !(s.mc.k12 >= 0.0 && s.mc.k21 >= 0.0);
    return two || (s.nc > 2 && !(s.mc.k13 >= 0.0 && s.mc.k31 >= 0.0));
  }
  // Do two rates lie so close (to each other, or both next to 0) that the eigenbasis in doubles loses digits?
  inline bool closeEig(const EigSys<double>& s) {
    if (s.nc < 2 || signedExchange(s)) return false;
    // K is triangular without an exchange: the closed-form eigenvectors coincide (by rounding or exactly)
    if (noExchange(s)) return true;
    double top = 0.0;
    for (int j = 0; j < s.nc; ++j) top = std::fmax(top, std::fabs(s.mu[j]));
    for (int i = 0; i < s.nc; ++i) for (int j = 0; j < s.nc; ++j)
      if (!std::isfinite(s.V[i][j]) || !std::isfinite(s.L[i][j])) return true;  // no exchange with a compartment
    for (int i = 0; i < s.nc; ++i) for (int j = 0; j < i; ++j) {
      const double hi = std::fmax(std::fabs(s.mu[i]), std::fabs(s.mu[j]));
      if (!(std::fabs(s.mu[i] - s.mu[j]) > std::fmax(0.05 * hi, 1e-3 * top))) return true;
    }
    return false;
  }

  // Jacobi rotations of the symmetric n x n matrix A (n <= 3) in double-double; Q collects them
  inline void jacobi2(D2 (&A)[3][3], D2 (&Q)[3][3], int n) {
    for (int it = 0; it < 12; ++it) for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) {
      if (!(std::fabs(A[p][q].h) > -1e-40 * A[0][0].h)) continue;
      const D2 th = (A[q][q] - A[p][p]) / (A[p][q] + A[p][q]);
      const D2 rt = ddSqrt(th * th + D2(1.0));
      const D2 t = th.h >= 0.0 ? D2(1.0) / (th + rt) : D2(-1.0) / (rt - th);
      const D2 c = D2(1.0) / ddSqrt(t * t + D2(1.0)), sn = t * c;
      const auto turn = [&](D2& x, D2& y) {
        const D2 z = c * x - sn * y;
        y = sn * x + c * y;
        x = z;
      };
      for (int k = 0; k < n; ++k) turn(A[k][p], A[k][q]);
      for (int k = 0; k < n; ++k) turn(A[p][k], A[q][k]);
      for (int k = 0; k < n; ++k) turn(Q[k][p], Q[k][q]);
      A[p][q] = A[q][p] = 0.0;
    }
  }

  // The eigenbasis in double-double.  With d = diag(1, sqrt(k12 / k21), sqrt(k13 / k31)) the matrix d^-1 K d is
  // symmetric: K = V diag(mu) L with V = d Q, L = Q' d^-1 and Q orthogonal, found by Jacobi rotations.  Rates meet
  // only where an exchange vanishes, so d is all there is to the condition of V; of k12 and k21 (k13 and k31) the
  // smaller is raised to 1e-14 of the larger (the solution is an entire function of them, so it moves by about that)
  RXLC_COLD inline void makeEig2(const EigSys<double>& a, EigSys<D2>& s) {
    const int n = a.nc;
    double out[3] = {0.0, a.mc.k12, n > 2 ? a.mc.k13 : 0.0}, in[3] = {0.0, a.mc.k21, n > 2 ? a.mc.k31 : 0.0};
    D2 A[3][3], Q[3][3], d[3];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { A[i][j] = 0.0; Q[i][j] = i == j ? 1.0 : 0.0; }
    A[0][0] = -a.mc.k10;
    d[0] = 1.0;
    for (int i = 1; i < n; ++i) {
      out[i] = std::fmax(out[i], 1e-14 * in[i]);
      in[i] = std::fmax(in[i], 1e-14 * out[i]);
      A[0][0] -= out[i];
      A[i][i] = -in[i];
      A[0][i] = A[i][0] = ddSqrt(D2(out[i]) * D2(in[i]));
      d[i] = out[i] > 0.0 ? ddSqrt(D2(out[i]) / D2(in[i])) : D2(1.0);
    }
    jacobi2(A, Q, n);
    s.nc = n;
    s.oral = a.oral;
    s.ka = a.ka;
    for (int j = 0; j < n; ++j) {
      s.mu[j] = A[j][j].h < 0.0 ? A[j][j] : D2(0.0);  // no rate below 0 by rounding
      for (int i = 0; i < n; ++i) { s.V[i][j] = d[i] * Q[i][j]; s.L[j][i] = Q[i][j] / d[i]; }
    }
  }
  inline void sweepEig(const EigSys<double>& a, EigSys<double>& s) { s = a; }
  inline void sweepEig(const EigSys<double>& a, EigSys<D2>& s) { makeEig2(a, s); }
}  // namespace lck
#endif
