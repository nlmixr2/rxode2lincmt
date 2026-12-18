#ifndef __LINCMTKERNEL_H__
#define __LINCMTKERNEL_H__
// ONE modal closed-form kernel for 1/2/3-compartment linCmt() steps, written
// once on the scalar type T (double, stan::math::fvar<>, stan::math::jet<>).
//
// The state y (depot?, central, peripherals) obeys y' = A y + b (b: constant
// infusion rates).  With the rates -x_j (the eigenvalues of A, plus 0 when an
// infusion runs) sorted, the Newton form of the matrix function is
//     y(t) = sum_k f[x_0..x_k](t) * prod_{j<k} (A - x_j) [y0; 1]
// with f(x) = exp(x t).  The divided differences f[x_i..x_j] are exact and
// smooth through coinciding rates (ka == k10, ka == alpha): below a rate gap
// of ZTH/t they come from a positive series, above it from the recursion, so
// there is no band, no special case and no second code path.  Derivatives
// are the same code evaluated on a dual type.
#include <cmath>

namespace stan { namespace math {
  template <int NM, int ORD> struct jet;
  template <typename T> struct fvar;
} }

namespace lck {

  constexpr int MS = 5;  // states (depot, central, 2 peripherals) + input slot

  inline double val(double x) { return x; }
  template <class U> inline double val(const U& x) { return val(x.val()); }

  // expm1 on any T: a series where exp(x) - 1 would cancel (stan's expm1 is
  // not defined for every scalar type here, and the series keeps the
  // derivatives exact)
  inline double expm1T(double x) { return std::expm1(x); }
  template <class T> T expm1T(const T& x) {
    using std::exp;
    if (val(x) > -0.5 && val(x) < 0.5) {
      T s = 1.0;
      for (int k = 17; k >= 2; --k) s = 1.0 + (x * s) / double(k);
      return x * s;
    }
    return exp(x) - 1.0;
  }

  // derivative order a scalar type carries: 0 value only, 1 first, 2 second
  // (the series below is lifted to that order, not evaluated on T)
  template <class T> struct Ord { enum { v = 2 }; };
  template <> struct Ord<double> { enum { v = 0 }; };
  template <int NM, int ORD> struct Ord<stan::math::jet<NM, ORD> > { enum { v = ORD }; };
  template <> struct Ord<stan::math::fvar<double> > { enum { v = 1 }; };

  // second-order jets divide by a reciprocal built once per theta (divInv in linCmtJet.h)
  template <class T> struct InvDiv { enum { v = 0 }; };
  template <int NM> struct InvDiv<stan::math::jet<NM, 2> > { enum { v = 1 }; };

  template <class T> struct Micro {
    int ncmt, oral;
    T ka, k10, k12, k21, k13, k31;
    T kout;  // k10 + k12 + k13, set by makeDisp
  };

  // double-double arithmetic for the cubic: near-confluent rates are roots of
  // a nearly double root, so the coefficients and p(x) must carry more than
  // 53 bits for the roots to hold the matrix's eigenvalues to double accuracy
  struct DD { double h, l; };
  inline DD ddSum(DD a, DD b) {
    const double s = a.h + b.h, v = s - a.h;
    const double e = (a.h - (s - v)) + (b.h - v) + a.l + b.l;
    const double h = s + e;
    return DD{h, e - (h - s)};
  }
  inline DD ddNeg(DD a) { return DD{-a.h, -a.l}; }
  inline DD ddMul(DD a, DD b) {
    const double h = a.h * b.h;
    const double e = std::fma(a.h, b.h, -h) + (a.h * b.l + a.l * b.h);
    const double s = h + e;
    return DD{s, e - (s - h)};
  }
  inline DD ddOf(double x) { return DD{x, 0.0}; }

  // p(x) = x^3 - a2 x^2 + a1 x - a0 in double-double (x a double)
  struct Cubic { DD a2, a1, a0; };
  inline double cubicAt(const Cubic& c, double x) {
    DD r = ddSum(ddOf(x), ddNeg(c.a2));
    r = ddSum(ddMul(r, ddOf(x)), c.a1);
    r = ddSum(ddMul(r, ddOf(x)), ddNeg(c.a0));
    return r.h;
  }

  // characteristic polynomial of the mammillary part from the micro constants
  inline Cubic cubicOf(double k10, double k12, double k13, double k21, double k31) {
    Cubic c;
    c.a2 = ddSum(ddSum(ddSum(ddOf(k10), ddOf(k12)), ddSum(ddOf(k13), ddOf(k21))), ddOf(k31));
    const DD t1 = ddMul(ddOf(k21), ddSum(ddOf(k10), ddOf(k13)));
    const DD t2 = ddMul(ddOf(k31), ddSum(ddOf(k10), ddOf(k12)));
    c.a1 = ddSum(ddSum(t1, t2), ddMul(ddOf(k21), ddOf(k31)));
    c.a0 = ddMul(ddMul(ddOf(k10), ddOf(k21)), ddOf(k31));
    return c;
  }

  // the Newton step after one of size step would be about |p''/(2 p')| step^2: below 1e-19 x
  // it cannot move the root
  inline bool newtonDone(double x, double step, double a2, double dp) {
    return std::fabs(3.0 * x - a2) * step * step <= 1e-19 * std::fabs(x) * std::fabs(dp);
  }

  // root of p in [lo, hi]: bisection safeguarded Newton, in plain doubles far from the
  // root and with one double-double value of p near it.  pos: p(hi) > 0 (the roots
  // interlace the rates, so the sign at the bracket end is known).  A double-double Newton
  // step whose successor would be below 1e-19 x ends the search without a second
  // evaluation to confirm it.
  inline double polish(const Cubic& c, double lo, double hi, bool pos) {
    const double a2 = c.a2.h, a1 = c.a1.h, a0 = c.a0.h;
    double x = 0.5 * (lo + hi);
    for (int it = 0; it < 200; ++it) {
      // far from the root p(x) in plain doubles (coefficients all positive: mag bounds
      // its rounding error by about 1e-15 mag); the double-double value only near it
      const double pd = ((x - a2) * x + a1) * x - a0;
      const double mag = ((x + a2) * x + a1) * x + a0;
      const bool near = std::fabs(pd) <= 1e-13 * mag;
      const double p = near ? cubicAt(c, x) : pd;
      if (p == 0.0) return x;
      if ((p > 0.0) == pos) hi = x; else lo = x;
      const double dp = (3.0 * x - 2.0 * a2) * x + a1;
      double xn = x - p / dp;
      if (!std::isfinite(xn)) xn = 0.5 * (lo + hi);  // p'(x) = 0 on the iterate
      if ((near && newtonDone(x, xn - x, a2, dp)) || std::fabs(xn - x) <= 1e-17 * std::fabs(xn)) return xn;
      if (!(xn > lo && xn < hi)) xn = 0.5 * (lo + hi);
      x = xn;
    }
    return x;
  }

  // the roots interlace the peripheral rates: l1 <= kmin <= l2 <= kmax <= l3
  inline void cubicRoots(const Cubic& c, double k21, double k31, double *r) {
    double lo = std::fmin(k21, k31), hi = std::fmax(k21, k31);
    r[0] = polish(c, 0.0, lo, true);
    r[1] = polish(c, lo, hi, false);
    r[2] = polish(c, hi, c.a2.h, true);
  }

  // elimination-phase rates (positive) of the mammillary part: ncmt values.
  // 3 cmt: the value roots, then two Newton steps on T that pin the value so
  // the derivatives come out exact to 2nd order.
  template <class T> int disposition(const Micro<T>& m, T *lam) {
    if (m.ncmt == 1) {
      lam[0] = m.k10;
      return 1;
    }
    if (m.ncmt == 2) {
      using std::sqrt;
      T s = m.k10 + m.k12 + m.k21;
      T dk = m.k10 - m.k21;
      T d = sqrt(dk * dk + m.k12 * (m.k12 + 2.0 * (m.k10 + m.k21)));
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

  // Divided differences of exp(x t) over x_i >= ... >= x_j.  Small spans
  // (span * t < ZTH): exp(x_j t) * t^k * sum_m g_m / (m+k)!, g_m = h_m(z_l),
  // z_l = (x_l - x_j) t >= 0 (all terms positive, derivatives exact through
  // z = 0); otherwise the recursion (k = 1: expm1 form), whose cancellation
  // is bounded by k / ZTH.
#ifndef ZTHV
#define ZTHV 0.1
#endif
  constexpr double ZTH = ZTHV;
  constexpr int MH = 30;

  // terms needed so that the 2nd derivative of the tail is below 1e-18
  inline int seriesTerms(double z, int k, double t) {
    const double t2 = t > 1.0 ? t * t : 1.0;  // d z = t d span
    double q = 1.0 / ((k + 1.0) * (k + 2.0));  // z^(m-2) k! / (m+k)!, m = 2
    double binom = (k + 1.0) * k / 2.0;        // C(m+k-1, m), m = 2
    for (int m = 3; m < MH; ++m) {
      q *= z / (m + k);
      binom *= (m + k - 1.0) / m;
      if (q * binom * m * m * t2 <= 1e-18) return m;
    }
    return MH;
  }

  constexpr int KS = 4;  // inputs z_l of one series: k <= 3 (3 cmt oral)

  // one more input z (index q) into the complete symmetric polynomials h_m
  // and their derivatives in the inputs, h_m <- h_m + z h_{m-1}
  struct SerJet {
    double v[MH + 1], g[KS][MH + 1], H[KS][KS][MH + 1];
  };
  inline void serAdd(SerJet& a, double z, int q, int k, int M, int ord) {
    for (int m = 1; m <= M; ++m) {
      a.v[m] += z * a.v[m - 1];
      if (ord < 1) continue;
      for (int l = 0; l < k; ++l) a.g[l][m] += z * a.g[l][m - 1] + (l == q ? a.v[m - 1] : 0.0);
      if (ord < 2) continue;
      for (int l = 0; l < k; ++l)
        for (int p = 0; p < k; ++p)
          a.H[l][p][m] += z * a.H[l][p][m - 1] + (l == q ? a.g[p][m - 1] : 0.0) +
                          (p == q ? a.g[l][m - 1] : 0.0);
    }
  }

  inline void serInit(SerJet& a, int k, int M, int ord) {
    for (int m = 0; m <= M; ++m) a.v[m] = m == 0 ? 1.0 : 0.0;
    for (int l = 0; l < k && ord > 0; ++l) {
      for (int m = 0; m <= M; ++m) a.g[l][m] = 0.0;
      for (int p = 0; p < k && ord > 1; ++p)
        for (int m = 0; m <= M; ++m) a.H[l][p][m] = 0.0;
    }
  }

  // s(z) = sum_m h_m(z) / (m+k)! with its gradient and Hessian in the inputs
  inline void serSum(const SerJet& a, int k, int M, int ord, double *s, double *g,
                     double H[KS][KS]) {
    double c = 1.0;  // 1 / (m+k)!
    for (int q = 2; q <= k; ++q) c /= q;
    *s = 0.0;
    for (int l = 0; l < k; ++l) {
      g[l] = 0.0;
      for (int p = 0; p < k; ++p) H[l][p] = 0.0;
    }
    for (int m = 0; m <= M; ++m) {
      if (m > 0) c /= (m + k);
      *s += c * a.v[m];
      if (ord < 1) continue;
      for (int l = 0; l < k; ++l) {
        g[l] += c * a.g[l][m];
        if (ord > 1) for (int p = 0; p < k; ++p) H[l][p] += c * a.H[l][p][m];
      }
    }
  }

  // exp(x_j t) t^k s(z) on T: s is built in doubles with its derivatives in
  // z and lifted to T by its Taylor expansion about val(z): a few T products
  // instead of a degree-M polynomial in T
  template <class T> T ddSeries(const T *x, int i, int j, double t) {
    using std::exp;
    const int k = j - i, ord = Ord<T>::v;
    T z[KS];
    double zv[KS], s, g[KS], H[KS][KS];
    for (int l = 0; l < k; ++l) {
      z[l] = (x[i + l] - x[j]) * t;
      zv[l] = val(z[l]);
    }
    double zmax = 0.0;
    for (int l = 0; l < k; ++l) zmax = std::fmax(zmax, zv[l]);
    const int M = seriesTerms(zmax, k, t);
    SerJet a;
    serInit(a, k, M, ord);
    for (int q = 0; q < k; ++q) serAdd(a, zv[q], q, k, M, ord);
    serSum(a, k, M, ord, &s, g, H);
    T r = s;
    T d[KS];
    for (int l = 0; l < k && ord > 0; ++l) {
      d[l] = z[l] - zv[l];
      r = r + g[l] * d[l];
    }
    for (int l = 0; l < k && ord > 1; ++l)
      for (int p = l; p < k; ++p) r = r + (l == p ? 0.5 : 1.0) * H[l][p] * (d[l] * d[p]);
    double tk = 1.0;
    for (int q = 0; q < k; ++q) tk *= t;
    return exp(x[j] * t) * r * tk;
  }

  // y += a * b; the jets overload this (found by argument-dependent lookup) to skip the
  // product temporary
  template <class T> inline void madd(T& y, const T& a, const T& b) { y += a * b; }

  template <class T> struct Prop {
    int m, n, c;  // nodes, states, central index
    const T *x;   // sorted nodes, descending (0 first when an infusion runs)
    const T *ix;  // ix[i * MS + j] = 1 / (x_i - x_j) of the same nodes (InvDiv types)
    const T *st;  // st[4 i + ..]: the sums stepA() adds node x_i to, see Disp
    T f[MS];      // f[k] = divided difference of x_0..x_k
    const Micro<T> *mc;
  };

  // f[k] = divided difference of x_0..x_k, level by level in one row: level
  // len overwrites cur[i] = f[x_i..x_(i+len)] from cur[i], cur[i+1]
  template <class T> void ddRow(Prop<T>& p, double t) {
    using std::exp;
    T cur[MS];
    for (int i = 0; i < p.m; ++i) cur[i] = exp(p.x[i] * t);
    p.f[0] = cur[0];
    for (int len = 1; len < p.m; ++len) {
      for (int i = 0; i + len < p.m; ++i) {
        const int j = i + len;
        const double sv = val(p.x[i]) - val(p.x[j]);
        if (sv * t < ZTH) cur[i] = ddSeries(p.x, i, j, t);
        else if constexpr (InvDiv<T>::v) cur[i] = divInv(cur[i] - cur[i + 1], p.ix[i * MS + j], sv);
        else cur[i] = (cur[i] - cur[i + 1]) / (p.x[i] - p.x[j]);
      }
      p.f[len] = cur[0];
    }
  }

  // Everything that depends on theta only (not on the record): the micro
  // constants and the sorted nodes -lambda_i, -ka, built once per subject and
  // theta.  xs[0] = 0 is the node an infusion adds in front.
  template <class T> struct Disp {
    Micro<T> mc;
    int m;  // nodes without the infusion node
    T xs[MS];
    T ixs[MS * MS];  // 1 / (xs_i - xs_j), i < j, for the InvDiv types only
    // per node: -(kout + x), -(ka + x), k21 + x, k31 + x: what stepA() combines with
    // every record's amounts, the same for all of them
    T sts[4 * MS];
  };

  // the sums of Disp::sts and the reciprocal spans of Disp::ixs, per node
  template <class T> void nodeSums(Disp<T>& d) {
    const Micro<T>& mc = d.mc;
    for (int i = 0; i <= d.m; ++i) {
      d.sts[4 * i] = -(mc.kout + d.xs[i]);
      if (mc.oral) d.sts[4 * i + 1] = -(mc.ka + d.xs[i]);
      if (mc.ncmt > 1) d.sts[4 * i + 2] = mc.k21 + d.xs[i];
      if (mc.ncmt > 2) d.sts[4 * i + 3] = mc.k31 + d.xs[i];
    }
    if constexpr (InvDiv<T>::v) {
      using stan::math::inv;
      for (int i = 0; i <= d.m; ++i)
        for (int j = i + 1; j <= d.m; ++j) d.ixs[i * MS + j] = inv(d.xs[i] - d.xs[j]);
    }
  }

  template <class T> void makeDisp(Disp<T>& d, const Micro<T>& mc) {
    T lam[3];
    const int nl = disposition(mc, lam);
    d.mc = mc;
    d.mc.kout = mc.k10;
    if (mc.ncmt > 1) d.mc.kout = d.mc.kout + mc.k12;
    if (mc.ncmt > 2) d.mc.kout = d.mc.kout + mc.k13;
    d.m = 0;
    d.xs[0] = 0.0;
    T *x = d.xs + 1;
    for (int i = 0; i < nl; ++i) x[d.m++] = -lam[i];
    if (mc.oral) x[d.m++] = -mc.ka;
    for (int i = 1; i < d.m; ++i)  // insertion sort, descending
      for (int j = i; j > 0 && val(x[j]) > val(x[j - 1]); --j) {
        T tmp = x[j]; x[j] = x[j - 1]; x[j - 1] = tmp;
      }
    nodeSums(d);
  }

  // the per-record part: the divided differences over the nodes (inf: with
  // the infusion node 0 in front)
  template <class T> void makeProp(Prop<T>& p, const Disp<T>& d, bool inf, double t,
                                   bool sub1 = false) {
    p.mc = &d.mc;
    p.c = d.mc.oral;
    p.n = d.mc.oral + d.mc.ncmt;
    p.x = d.xs + (inf ? 0 : 1);
    p.ix = d.ixs + (inf ? 0 : MS + 1);
    p.st = d.sts + (inf ? 0 : 4);
    p.m = d.m + (inf ? 1 : 0);
    ddRow(p, t);
    if (sub1) p.f[0] = expm1T(p.x[0] * t);
  }

  // w <- (A - xk) w; with an infusion the input slot a (starts at 1, w <-
  // (A - xk) w + b a, a <- -xk a) carries the constant rates
  template <class T> void stepA(const Prop<T>& p, const T& xk, const T *st, double rd,
                                double rc, bool inf, T *w, T& a) {
    const Micro<T>& m = *p.mc;
    const int c = p.c;
    const T wc = w[c];
    T cen = st[0] * wc;
    if (m.oral) {
      const T w0 = w[0];
      madd(cen, m.ka, w0);
      w[0] = st[1] * w0;
      if (inf) w[0] = w[0] + rd * a;
    }
    if (m.ncmt > 1) {
      madd(cen, m.k21, w[c + 1]);
      w[c + 1] = m.k12 * wc - st[2] * w[c + 1];
    }
    if (m.ncmt > 2) {
      madd(cen, m.k31, w[c + 2]);
      w[c + 2] = m.k13 * wc - st[3] * w[c + 2];
    }
    if (inf) {
      cen += rc * a;
      a = -xk * a;
    }
    w[c] = cen;
  }

  // y = f(A) [y0; 1] (input rates rd to the depot, rc to the central)
  template <class T> void applyProp(const Prop<T>& p, const T *y0, double rd, double rc,
                                T *y) {
    T w[MS], a = 1.0;
    const bool inf = rd != 0.0 || rc != 0.0;
    for (int i = 0; i < p.n; ++i) { w[i] = y0[i]; y[i] = p.f[0] * w[i]; }
    for (int k = 1; k < p.m; ++k) {
      stepA(p, p.x[k - 1], p.st + 4 * (k - 1), rd, rc, inf, w, a);
      for (int i = 0; i < p.n; ++i) madd(y[i], p.f[k], w[i]);
    }
  }

  template <class T> void propagate(const Disp<T>& dp, const T *y0, double rd, double rc,
                                    double t, T *y) {
    Prop<T> p;
    makeProp(p, dp, rd != 0.0 || rc != 0.0, t);
    applyProp(p, y0, rd, rc, y);
  }

  // The divided differences of the last few distinct (dt, infusion) of one theta
  // context: records of a subject repeat their time spacings, and so do the
  // passes at one theta; the entries depend on nothing else.
  template <class T> struct PropCache {
    static constexpr int NE = 8;
    struct Ent { double t; bool inf; T f[MS]; };
    int n = 0, next = 0;
    Ent e[NE];
    void clear() { n = 0; next = 0; }
  };

  template <class T> void propagate(const Disp<T>& dp, const T *y0, double rd, double rc,
                                    double t, T *y, PropCache<T>& pc) {
    Prop<T> p;
    const bool inf = rd != 0.0 || rc != 0.0;
    int hit = -1;
    for (int i = 0; i < pc.n; ++i)
      if (pc.e[i].t == t && pc.e[i].inf == inf) { hit = i; break; }
    if (hit >= 0) {
      p.mc = &dp.mc;
      p.c = dp.mc.oral;
      p.n = dp.mc.oral + dp.mc.ncmt;
      p.x = dp.xs + (inf ? 0 : 1);
      p.ix = dp.ixs + (inf ? 0 : MS + 1);
      p.st = dp.sts + (inf ? 0 : 4);
      p.m = dp.m + (inf ? 1 : 0);
      for (int k = 0; k < p.m; ++k) p.f[k] = pc.e[hit].f[k];
    } else {
      makeProp(p, dp, inf, t);
      const int slot = pc.n < PropCache<T>::NE ? pc.n++ : (pc.next++ % PropCache<T>::NE);
      pc.e[slot].t = t;
      pc.e[slot].inf = inf;
      for (int k = 0; k < p.m; ++k) pc.e[slot].f[k] = p.f[k];
    }
    applyProp(p, y0, rd, rc, y);
  }

  // x = M^-1 b, M n x n (Gaussian elimination without pivoting: M = I - Phi is
  // strictly diagonally dominant in the modal basis for these models)
  template <class T> void solveSmall(T M[MS][MS], T *b, int n) {
    for (int k = 0; k < n; ++k)
      for (int i = k + 1; i < n; ++i) {
        T r = M[i][k] / M[k][k];
        for (int j = k + 1; j < n; ++j) M[i][j] = M[i][j] - r * M[k][j];
        b[i] = b[i] - r * b[k];
      }
    for (int i = n - 1; i >= 0; --i) {
      T s = b[i];
      for (int j = i + 1; j < n; ++j) s = s - M[i][j] * b[j];
      b[i] = s / M[i][i];
    }
  }

  // (I - Phi(tau)) y = z, Phi - I from the same kernel with expm1 in f[0]
  template <class T> void ssSolve(const Disp<T>& dp, double tau, T *z) {
    Prop<T> p;
    makeProp(p, dp, false, tau, true);
    T M[MS][MS], e[MS], col[MS];
    for (int j = 0; j < p.n; ++j) {
      for (int i = 0; i < p.n; ++i) e[i] = (i == j) ? 1.0 : 0.0;
      applyProp(p, e, 0.0, 0.0, col);
      for (int i = 0; i < p.n; ++i) M[i][j] = -col[i];
    }
    solveSmall(M, z, p.n);
  }

  // state just after a bolus dose (vector d) at steady state with interval tau
  template <class T> void ssBolus(const Disp<T>& dp, const T *d, double tau, T *y) {
    int n = dp.mc.oral + dp.mc.ncmt;
    for (int i = 0; i < n; ++i) y[i] = d[i];
    ssSolve(dp, tau, y);
  }

  // infinite infusion: y = -A^-1 b, every compartment in closed form
  template <class T> void ssInfinite(const Micro<T>& mc, double rd, double rc, T *y) {
    int c = mc.oral;
    if (mc.oral) y[0] = rd / mc.ka;
    y[c] = (rc + rd) / mc.k10;
    if (mc.ncmt > 1) y[c + 1] = y[c] * mc.k12 / mc.k21;
    if (mc.ncmt > 2) y[c + 2] = y[c] * mc.k13 / mc.k31;
  }

  // state at the start of an infusion (rates rd, rc for dur) repeated every tau.
  // dur > tau: dur = n tau + r; the n overlapping infusions are a constant
  // rate n * rate (infinite infusion), the rest an infusion of length r.
  template <class T> void ssInfusion(const Disp<T>& dp, double rd, double rc, double dur,
                                     double tau, T *y) {
    int n = dp.mc.oral + dp.mc.ncmt;
    if (dur > tau) {
      const double nr = std::floor(dur / tau);
      T yc[MS];
      ssInfinite(dp.mc, nr * rd, nr * rc, yc);
      ssInfusion(dp, rd, rc, dur - nr * tau, tau, y);
      for (int i = 0; i < n; ++i) y[i] = y[i] + yc[i];
      return;
    }
    T zero[MS], z[MS];
    for (int i = 0; i < n; ++i) zero[i] = 0.0;
    propagate(dp, zero, rd, rc, dur, z);
    propagate(dp, z, 0.0, 0.0, tau - dur, y);
    ssSolve(dp, tau, y);
  }

}  // namespace lck
#endif
