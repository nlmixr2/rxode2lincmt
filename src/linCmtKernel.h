#ifndef __LINCMTKERNEL_H__
#define __LINCMTKERNEL_H__
// ONE modal closed-form kernel for 1/2/3-compartment linCmt() steps, written
// once on the scalar type T (double, stan::math::fvar<>, stan::math::jet<>).
//
// The state y (depot?, central, peripherals) obeys y' = A y + b (b: constant infusion rates).  The
// mammillary part has the rates -x_k (its eigenvalues, the fastest first), and the Newton form of the
// matrix function is
//     y(t) = sum_k f[x_0..x_k](t) * prod_{j<k} (A - x_j) y0,   f(x) = exp(x t),
// the depot and an infusion feeding it through the same differences with the nodes -ka and 0 added.
// In this order every difference and every entry of the products is >= 0: nothing cancels, however late
// or however wide apart the rates.  The differences are smooth through coinciding rates (ka == k10,
// ka == alpha): below a rate gap of ZTH/t they come from a positive series, above it from the recursion.
// Derivatives are the same code evaluated on a dual type.  Rates that (nearly) coincide with each other
// are not smooth functions of theta one by one; there the derivatives are carried by the coefficients
// of the characteristic polynomial (closeRates(), propClose()).
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <utility>

namespace stan { namespace math {
  template <int NM, int ORD> struct jet;
  template <typename T> struct fvar;
} }

namespace lck {

  // the branches only close rates or negative constants take: kept out of line and small
#define RXLC_COLD __attribute__((noinline, cold))

  constexpr int MS = 5;  // length of an array of amounts (depot, central, 2 peripherals)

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

  // f(0), .., f(n - 1) written out (R compiles with -O2, which keeps short loops); the index is a constant
  template <class F, int... I> inline void eachOf(const F& f, std::integer_sequence<int, I...>) {
    (f(std::integral_constant<int, I>()), ...);
  }
  template <int n, class F> inline void each(const F& f) { eachOf(f, std::make_integer_sequence<int, n>()); }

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
    if (r[2] - r[0] < 1e-6 * r[2]) {  // three nearly equal roots are only right in their sum: keep that exact
      const DD e = ddSum(c.a2, ddNeg(ddSum(ddSum(ddOf(r[0]), ddOf(r[1])), ddOf(r[2]))));
      for (int i = 0; i < 3; ++i) r[i] += e.h / 3.0;
    }
  }

  // The rates of a 3 cmt model, ascending.  Without exchange with one peripheral compartment its k is a rate
  // and the others are those of 2 cmt: exact also where all three coincide
  inline void rates3(double k10, double k12, double k13, double k21, double k31, double *r) {
    if (k12 != 0.0 && k13 != 0.0) {
      cubicRoots(cubicOf(k10, k12, k13, k21, k31), k21, k31, r);
      return;
    }
    const double own = k12 == 0.0 ? k21 : k31, k1 = k12 == 0.0 ? k13 : k12, k = k12 == 0.0 ? k31 : k21;
    const double u = k10 + k1 - k, l1 = 0.5 * (k10 + k1 + k + std::sqrt(u * u + 4.0 * k1 * k));
    r[2] = l1;
    r[1] = l1 > 0.0 ? k10 * (k / l1) : 0.0;
    r[0] = own;
    if (r[0] > r[1]) std::swap(r[0], r[1]);
    if (r[1] > r[2]) std::swap(r[1], r[2]);
  }

  // Two rates this close (relative to the larger one or to the fastest rate of all, so in any time unit) are
  // not differentiated one by one: their derivatives grow like 1 / gap, 1 / gap^3, ... and only
  // cancel in the solution.  They stay constants, and Disp::def carries what the constants miss in
  // the coefficients of their polynomial, which is smooth for every theta.  This costs 5 to 9 times the
  // instructions, so the first derivatives, which lose less, are served from a nearer distance only.
  template <class T> constexpr double closeBand() { return Ord<T>::v > 1 ? 0.2 : 0.01; }
  inline bool closeRates(double hi, double lo, double fastest, double band) {
    const double gap = hi - lo;
    return !(gap > band * std::fmax(std::fabs(hi), std::fabs(lo))) || gap < 1e-4 * fastest;
  }

  // Everything that depends on theta only (not on the record), built once per subject and theta.
  // The nodes are the disposition rates, x_0 <= x_1 <= x_2 < 0 (the fastest first), and N_0 = I,
  // N_1 = A - x_0, N_2 = (A - x_0)(A - x_1) are taken of the mammillary part of A alone.  In this
  // order no entry of them is negative and neither is a divided difference of exp: the solution is
  // a sum of positive terms, right to the last digits however small it gets.  Their entries are
  // differences of a rate and a micro constant, which disp3() and disp2() find without cancellation.
  template <class T> struct Disp {
    Micro<T> mc;
    T x[3], xa;       // the nodes; -ka
    T n1[3];          // N_1: diagonal (off the diagonal: the micro constants)
    T n2[3][3];       // N_2 (3 cmt)
    T ix[25];         // 1 / (node_i - node_j), i < j, nodes x_0 .. x_2, -ka, 0 (InvDiv types and sep only)
    bool sep;         // values: all nodes well apart, a step is propSeries() or propSep()
    double fast, fastD;  // sep: the fastest rate, the fastest of disposition
    double gapA;      // sep: the smallest distance of -ka to another node
    double gap, gap0;  // sep: the smallest distance between two nodes, without and with the node 0
    int close;        // 0, or 1 + the index c of the basis polynomial with x N_c = N_(c+1) + x_c N_c + def
    bool sgn;         // a negative micro constant: signedDisp()
    T def[3];         // the polynomial of the close nodes less that of A, in the basis N_0, N_1, N_2
  };

  // The set-up of a theta runs once per subject: its operators are calls, not inlined jets (a third of
  // the object code of these templates for no measurable time)
  template <class T> __attribute__((noinline)) T mul(const T& a, const T& b) { return a * b; }
  template <class T> __attribute__((noinline)) T dvd(const T& a, const T& b) { return a / b; }
  template <class T> __attribute__((noinline)) T add(const T& a, const T& b) { return a + b; }
  template <class T> __attribute__((noinline)) T sub(const T& a, const T& b) { return a - b; }
  inline double mul(double a, double b) { return a * b; }
  inline double dvd(double a, double b) { return a / b; }
  inline double add(double a, double b) { return a + b; }
  inline double sub(double a, double b) { return a - b; }

  // x with the value v
  template <class T> inline T pin(const T& x, double v) { return x - val(x) + v; }
  inline double pin(double, double v) { return v; }

  // w <- (x - y) w for a polynomial w in the basis of the m nodes x_k: x N_k = N_(k+1) + x_k N_k, plus
  // def for N_c, where N_m = 0 (Cayley-Hamilton)
  template <class T, class Y> void mulNode(const T *x, const T *def, int m, int c, T *w, const Y& y) {
    const T top = w[c];
    for (int k = m - 1; k >= 0; --k) {
      w[k] = (x[k] - y) * w[k];
      if (k > 0) w[k] += w[k - 1];
      if (def != nullptr) w[k] += top * def[k];
    }
  }

  // def for the ne close rates with the polynomial x^ne + e[0] x^(ne-1) + ..; own: the third rate is x_0
  template <class T> RXLC_COLD void closeDef(Disp<T>& d, const T *e, int ne, bool own) {
    const int n = d.mc.ncmt;
    d.close = own ? n : ne;
    for (int k = 0; k < n; ++k) d.def[k] = 0.0;
    for (int i = 0; i < ne; ++i) {
      if (i > 0) mulNode<T>(d.x, nullptr, n, 0, d.def, 0.0);
      d.def[0] -= e[i] - val(e[i]);
    }
    if (own) mulNode<T>(d.x, nullptr, n, 0, d.def, d.x[0]);
  }

  // disp2() for close rates
  template <class T> RXLC_COLD void close2(Disp<T>& d, const T& ko, double disc) {
    const Micro<T>& m = d.mc;
    const double v = std::sqrt(disc), k21 = val(m.k21), u = val(ko) - k21, l1 = 0.5 * (val(ko) + k21 + v);
    const double big = 0.5 * (std::fabs(u) + v), sm = big > 0.0 ? val(m.k12) * k21 / big : 0.0;
    d.x[0] = -l1;
    d.x[1] = l1 > 0.0 ? -(val(m.k10) * k21 / l1) : 0.0;
    d.n1[0] = pin(T(-ko), u >= 0.0 ? sm : big);
    d.n1[1] = pin(T(-m.k21), u >= 0.0 ? big : sm);
    const T e[2] = {ko + m.k21, m.k10 * m.k21};
    closeDef(d, e, 2, false);
  }

  // 2 cmt: with u = k10 + k12 - k21 and v = sqrt(u^2 + 4 k12 k21) the rates are (k10 + k12 + k21 +- v) / 2,
  // l_fast - k21 = (u + v) / 2 and k21 - l_slow = l_fast - k10 - k12 = (v - u) / 2; the smaller of the two
  // from their product k12 k21
  template <class T> void disp2(Disp<T>& d, bool fix) {
    using std::sqrt;
    const Micro<T>& m = d.mc;
    const T ko = add(m.k10, m.k12), u = sub(ko, m.k21), s = add(ko, m.k21), p = mul(m.k12, m.k21);
    const T disc = add(mul(u, u), T(4.0 * p));
    const double dv = val(disc), sv = val(s), band = closeBand<T>();  // (l_fast - l_slow)^2, about (2 l)^2
    if (Ord<T>::v > 0 && (fix || !(dv > 0.25 * band * band * sv * sv))) {
      close2(d, ko, dv);
      return;
    }
    const T v = sqrt(disc);
    const bool pos = val(u) >= 0.0;
    const T big = 0.5 * (pos ? add(v, u) : sub(v, u));
    const T sm = val(big) > 0.0 ? dvd(p, big) : T(0.0);
    d.n1[0] = pos ? sm : big;
    d.n1[1] = pos ? big : sm;
    const T l1 = 0.5 * add(s, v);
    d.x[0] = -l1;
    // no elimination and no distribution (cl = q = 0): both rates are 0, not 0/0
    d.x[1] = val(l1) > 0.0 ? T(-dvd(mul(m.k10, m.k21), l1)) : T(0.0);
  }

  // the root g of g^3 + c[0] g^2 + c[1] g + c[2] next to the double g: Newton steps on the doubles,
  // then one on T per derivative order with the slope of the first (the value stays).  bound: the fastest rate
  template <class T> __attribute__((noinline)) T gapRoot(const T *c, double g, double bound) {
    const double c0 = val(c[0]), c1 = val(c[1]), c2 = val(c[2]);
    double dp = 1.0;
    for (int it = 0; it < 3; ++it) {
      dp = (3.0 * g + 2.0 * c0) * g + c1;
      if (std::fabs(dp) < 1e-10 * bound * bound) break;  // nearly equal rates: g fits the others as it is
      const double st = (((g + c0) * g + c1) * g + c2) / dp;
      if (!(std::fabs(st) < 0.5 * std::fabs(g))) break;  // not a refinement: p' = 0
      g -= st;
      if (std::fabs(st) <= 1e-16 * std::fabs(g)) break;
    }
    if (c2 == 0.0 && std::fabs(g) <= 1e-15 * std::fabs(c0)) g = 0.0;
    T r = g;
    if (dp == 0.0) return r;  // a double root: its derivatives come from Disp::def
    if (Ord<T>::v >= 1) r = pin(T(add(add(T(c[0] * (g * g)), T(c[1] * g)), c[2]) * (-1.0 / dp)), g);
    for (int o = 2; o <= Ord<T>::v; ++o) {
      const T q = add(mul(add(mul(add(r, c[0]), r), c[1]), r), c[2]) * (1.0 / dp);
      r = pin(T(r - q), g);
    }
    return r;
  }

  // the entries of N_1 (B, Aa, Ab on the diagonal) and N_2 (k E off it) of a 3 cmt model, see disp3()
  template <class T> struct Pow3 { T B, Aa, Ab, Ea, Eb, cc, aa, bb; };

  // x^3 + e[0] x^2 + e[1] x + e[2], the characteristic polynomial of a 3 cmt model
  template <class T> void charPoly(const Micro<T>& m, T *e) {
    const T s = add(m.k21, m.k31), p = mul(m.k21, m.k31);
    e[0] = add(add(m.k10, add(m.k12, m.k13)), s);
    e[1] = add(add(mul(m.k10, s), p), add(mul(m.k12, m.k31), mul(m.k13, m.k21)));
    e[2] = mul(m.k10, p);
  }

  // N_1 with a constant fastest rate
  template <class T> void fastConst(Pow3<T>& p, const T *k) {
    p.B = pin(T(-k[0]), val(p.B));
    p.Aa = pin(T(-k[1]), val(p.Aa));
    p.Ab = pin(T(-k[2]), val(p.Ab));
  }

  // The two faster rates are close: constants in N_1, but N_2 = (A + lf)(A + lm) keeps the true rates and
  // with them its accuracy.  k: kout, ka, kb, k1a ka, k1b kb
  template <class T> RXLC_COLD void closeHigh(Disp<T>& d, Pow3<T>& p, const T *k, const double *r) {
    T e[3], q[2];
    charPoly(d.mc, e);
    q[0] = add(e[0], d.x[2]);
    q[1] = add(e[1], mul(d.x[2], q[0]));
    p.aa = pin(add(add(k[3], mul(k[1], sub(k[1], q[0]))), q[1]), val(p.aa));
    p.bb = dvd(mul(k[4], p.Eb), p.Ea);
    fastConst(p, k);
    d.x[0] = -r[2];
    d.x[1] = -r[1];
    closeDef(d, q, 2, false);
  }

  // The two slower rates (or all three) are close: constants in N_2 (and N_1)
  template <class T> RXLC_COLD void closeLow(Disp<T>& d, Pow3<T>& p, const T *k, const double *r, bool all) {
    T e[3];
    charPoly(d.mc, e);
    const Pow3<T> o = p;
    const double lm = r[1], lf = r[2];
    if (all) {
      fastConst(p, k);
      d.x[0] = -lf;
    }
    // lf - kout from the couplings: its derivatives do not cancel where lf is far from ka and kb
    const bool far = !all && val(o.Ab) > 0.1 * lf;
    T qa, qb;
    if (far) {
      qa = dvd(k[3], p.Aa);
      qb = dvd(k[4], p.Ab);
      p.B = pin(add(qa, qb), val(o.B));
    } else if (!all) {
      p.B = pin(sub(T(-d.x[0]), k[0]), val(o.B));
    }
    p.Ea = pin(sub(p.B, k[1]), val(o.Ea));
    p.Eb = pin(sub(p.B, k[2]), val(o.Eb));
    if (far) p.cc = pin(add(mul(qa, p.Ea), mul(qb, p.Eb)), val(o.cc));
    else p.cc = pin(add(mul(p.B, T(lm - k[0])), add(k[3], k[4])), val(o.cc));
    p.aa = pin(add(k[3], mul(p.Aa, T(lm - k[1]))), val(o.aa));
    p.bb = pin(add(k[4], mul(p.Ab, T(lm - k[2]))), val(o.bb));
    d.x[1] = -lm;
    d.x[2] = -r[0];
    if (all) {
      closeDef(d, e, 3, false);
      return;
    }
    T q[2];  // the fast rate divided out
    q[1] = dvd(T(-e[2]), d.x[0]);
    q[0] = dvd(sub(q[1], e[1]), d.x[0]);
    closeDef(d, q, 2, true);
  }

  // A negative micro constant (2 and 3 cmt): the rates may be negative, complex, or equal in any combination, and
  // nothing is positive.  No rate is computed then: the basis is 1, y, y^2 with y = A - m, m the mean of the
  // rates (x_0), and propSigned() finds the coefficients from the characteristic polynomial alone.
  template <class T> inline bool anyNegative(const Micro<T>& m) {
    return val(m.k10) < 0.0 || val(m.k12) < 0.0 || val(m.k21) < 0.0 || val(m.k13) < 0.0 || val(m.k31) < 0.0;
  }
  template <class T> RXLC_COLD void signedDisp(Disp<T>& d) {
    const Micro<T>& m = d.mc;
    const bool two = m.ncmt == 2;
    const T zero = 0.0, k13 = two ? zero : m.k13, k31 = two ? zero : m.k31;
    const T ko = add(add(m.k10, m.k12), k13), mean = add(add(ko, m.k21), k31) * (-1.0 / m.ncmt);
    d.sgn = true;
    for (int i = 0; i < m.ncmt; ++i) d.x[i] = mean;
    d.n1[0] = -add(ko, mean);
    d.n1[1] = -add(m.k21, mean);
    if (two) return;
    d.n1[2] = -add(k31, mean);
    const T pa = mul(m.k12, m.k21), pb = mul(k13, k31), s1 = add(d.n1[0], d.n1[1]), s2 = add(d.n1[0], d.n1[2]);
    d.n2[0][0] = add(mul(d.n1[0], d.n1[0]), add(pa, pb));
    d.n2[1][1] = add(mul(d.n1[1], d.n1[1]), pa);
    d.n2[2][2] = add(mul(d.n1[2], d.n1[2]), pb);
    d.n2[0][1] = mul(m.k21, s1); d.n2[1][0] = mul(m.k12, s1);
    d.n2[0][2] = mul(k31, s2); d.n2[2][0] = mul(k13, s2);
    d.n2[1][2] = mul(m.k12, k31); d.n2[2][1] = mul(k13, m.k21);
  }

  template <class T> inline void closeAny(Disp<T>& d, Pow3<T>& p, const T *const *q, const double *r, double top,
                                         bool fix) {
    const double band = closeBand<T>();
    const bool lo = fix || closeRates(r[1], r[0], top, band), hi = fix || closeRates(r[2], r[1], top, band);
    if (!lo && !hi) return;
    const T k[5] = {*q[0], *q[1], *q[2], *q[3], *q[4]};
    if (lo) closeLow(d, p, k, r, hi);
    else closeHigh(d, p, k, r);
  }

  // 3 cmt.  a, b: the peripheral compartments with the smaller and the larger k_j1 =: ka, kb.  The rates
  // interlace them, ls <= ka <= lm <= kb <= lf, and the gaps gs = ka - ls, nu = lm - ka, gm = kb - lm,
  // gf = lf - kb are found as roots themselves (of the characteristic polynomial about ka or kb).
  template <class T> void disp3(Disp<T>& d, bool fix) {
    const Micro<T>& m = d.mc;
    const bool sw = val(m.k21) > val(m.k31);
    const T &ka = sw ? m.k31 : m.k21, &kb = sw ? m.k21 : m.k31;
    const T &k1a = sw ? m.k13 : m.k12, &k1b = sw ? m.k12 : m.k13;
    const int a = sw ? 2 : 1, b = 3 - a;
    const T ko = add(m.k10, add(m.k12, m.k13)), D = sub(kb, ka), pa = mul(k1a, ka), pb = mul(k1b, kb);
    double r[3];
    rates3(val(m.k10), val(m.k12), val(m.k13), val(m.k21), val(m.k31), r);
    const double top = std::fmax(std::fabs(r[0]), std::fabs(r[2]));
    const T oa = sub(ka, ko), ob = sub(kb, ko), ps = add(pa, pb);
    const T ca[3] = {sub(oa, D), -add(mul(D, oa), ps), mul(pa, D)};  // about ka: p(ka + g)
    const T cb[3] = {add(ob, D), sub(mul(D, ob), ps), -mul(pb, D)};  // about kb: p(kb + g)
    const double av = val(ka), bv = val(kb);
    T gs = -gapRoot(ca, r[0] - av, top), gf = gapRoot(cb, r[2] - bv, top), nu, gm;
    if (r[1] - av < bv - r[1]) { nu = gapRoot(ca, r[1] - av, top); gm = sub(D, nu); }
    else { gm = -gapRoot(cb, r[1] - bv, top); nu = sub(D, gm); }
    d.x[0] = -pin(add(kb, gf), r[2]);
    d.x[1] = -pin(add(ka, nu), r[1]);
    d.x[2] = -pin(sub(ka, gs), r[0]);
    Pow3<T> p;
    p.Eb = gs;
    p.Ea = add(gs, D);
    p.Aa = add(gf, D);
    p.Ab = gf;
    p.B = add(gs, gm);
    p.cc = mul(gs, p.Ea);
    p.aa = add(pa, mul(p.Aa, nu));
    p.bb = pin(sub(pb, mul(gf, gm)), val(p.Ea) != 0.0 ? val(pb) * (val(gs) / val(p.Ea)) : 0.0);
    d.close = 0;
    if (Ord<T>::v > 0) {
      const T *k[5] = {&ko, &ka, &kb, &pa, &pb};
      closeAny(d, p, k, r, top, fix);
    }
    d.n1[0] = p.B; d.n1[a] = p.Aa; d.n1[b] = p.Ab;
    d.n2[0][0] = p.cc; d.n2[a][a] = p.aa; d.n2[b][b] = p.bb;
    d.n2[0][a] = mul(ka, p.Ea); d.n2[a][0] = mul(k1a, p.Ea);
    d.n2[0][b] = mul(kb, p.Eb); d.n2[b][0] = mul(k1b, p.Eb);
    d.n2[a][b] = mul(k1a, kb); d.n2[b][a] = mul(k1b, ka);
  }

  // values: every node differs from every other one by a tenth of the larger of the two, so
  // differences of exponentials keep their digits
  inline bool apart(const double *const *x, int n) {
    for (int i = 0; i < n; ++i)
      for (int j = i + 1; j < n; ++j)
        if (!(std::fabs(*x[i] - *x[j]) >
              std::fmax(DBL_MIN, 0.1 * std::fmax(std::fabs(*x[i]), std::fabs(*x[j]))))) return false;
    return true;
  }

  // the smallest distance between two of the n nodes (the rates, -ka, last 0), and the fastest rates
  inline void gaps(Disp<double>& d, const double *const *x, int n) {
    const int a = d.mc.oral ? d.mc.ncmt : -1;  // the index of -ka
    d.fast = d.fastD = 0.0;
    d.gap = d.gap0 = d.gapA = INFINITY;
    for (int i = 0; i < n; ++i) {
      d.fast = std::fmax(d.fast, std::fabs(*x[i]));
      if (i < d.mc.ncmt) d.fastD = d.fast;
      for (int j = i + 1; j < n; ++j) {
        const double g = std::fabs(*x[i] - *x[j]);
        d.gap0 = std::fmin(d.gap0, g);
        if (j < n - 1) d.gap = std::fmin(d.gap, g);
        if (i == a || j == a) d.gapA = std::fmin(d.gapA, g);
      }
    }
  }

  // Disp::ix, and Disp::sep for values
  template <class T> void gapTable(Disp<T>& d) {
    constexpr bool values = std::is_same<T, double>::value;
    if constexpr (InvDiv<T>::v || values) {
      if (d.sgn || (values && d.close)) return;
      using stan::math::inv;
      const T *x[5];
      const T zero = 0.0;
      int n = 0;
      for (int i = 0; i < d.mc.ncmt; ++i) x[n++] = &d.x[i];
      if (d.mc.oral) x[n++] = &d.xa;
      x[n++] = &zero;
      if constexpr (values) {
        if (!apart(x, n)) return;
        d.sep = true;
        gaps(d, x, n);
      }
      for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) d.ix[5 * i + j] = inv(*x[i] - *x[j]);
    }
  }

  // fix: treat all rates as close (shortStep())
  template <class T> void makeDisp(Disp<T>& d, const Micro<T>& mc, bool fix = false) {
    d.mc = mc;
    d.close = 0;
    d.sgn = false;
    d.sep = false;
    if (mc.ncmt == 1) d.x[0] = -mc.k10;
    else if (anyNegative(mc)) signedDisp(d);
    else if (mc.ncmt == 2) disp2(d, fix);
    else disp3(d, fix);
    d.xa = mc.oral ? T(-mc.ka) : T(0.0);
    gapTable(d);
  }

  // Divided differences of exp(x t).  Small spans (span * t < ZTH): exp(x_0 t) * t^k * sum_m g_m / (m+k)!,
  // g_m = h_m(z_l), z_l = (x_l - x_0) t >= 0 for the smallest node x_0 (all terms positive, derivatives
  // exact through z = 0); otherwise the recursion, whose cancellation is bounded by k / ZTH.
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

  constexpr int KS = 4;  // inputs z_l of one series: 3 rates, -ka and 0 without the lowest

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

  // exp(x_0 t) t^k s(z) on T for the k + 1 nodes x, the smallest first: s is built in doubles with its
  // derivatives in z and lifted to T by its Taylor expansion about val(z): a few T products
  // instead of a degree-M polynomial in T
  template <class T> T ddSeries(const T *x, int k, double t) {
    using std::exp;
    const int ord = Ord<T>::v;
    T z[KS];
    double zv[KS], s, g[KS], H[KS][KS];
    double zmax = 0.0, tk = 1.0;
    for (int l = 0; l < k; ++l) {
      z[l] = (x[1 + l] - x[0]) * t;
      zv[l] = val(z[l]);
      zmax = std::fmax(zmax, zv[l]);
      tk *= t;
    }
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
    return exp(x[0] * t) * r * tk;
  }

  // k = 1: s(z) = sum_m z^m / (m+1)! and its derivatives
  template <class T> T ddSeries1(const T& x0, const T& x1, double t) {
    using std::exp;
    const T z = (x1 - x0) * t;
    const double zv = val(z);
    double c = 1.0, s = 0.0, g = 0.0, h = 0.0;
    int n = 2;
    for (double q = zv * (t > 1.0 ? t * t : 1.0); q > 1e-18 && n < MH; ++n) q *= zv / n;
    for (int m = 2; m <= n + 1; ++m) c /= m;
    for (int m = n; m >= 0; --m) {  // Horner; c = 1 / (m+1)!
      h = h * zv + 2.0 * g;
      g = g * zv + s;
      s = s * zv + c;
      c *= m + 1;
    }
    if constexpr (Ord<T>::v == 0) return std::exp(x0 * t) * s * t;
    else {
      const T d = z - zv;
      T r = s + g * d;
      if (Ord<T>::v > 1) r = r + 0.5 * h * (d * d);
      return exp(x0 * t) * r * t;
    }
  }

  // the same for a long list of plain doubles
  inline double ddSeriesD(const double *x, int k, double t) {
    constexpr int M = 40;
    double v[M + 1] = {1.0}, c = std::exp(x[0] * t), s = 0.0, zmax = 0.0;
    for (int l = 1; l <= k; ++l) zmax = std::fmax(zmax, (x[l] - x[0]) * t);
    int n = 1;
    for (double q = zmax; q > 1e-18 && n < M; q *= zmax / n) ++n;
    for (int l = 1; l <= k; ++l) {
      const double z = (x[l] - x[0]) * t;
      if (z == 0.0) continue;
      for (int m = 1; m <= n; ++m) v[m] += z * v[m - 1];
    }
    for (int q = 1; q <= k; ++q) c *= t / q;
    for (int m = 0; m <= n; ++m) {
      s += c * v[m];
      c /= m + 1 + k;
    }
    return s;
  }

  // y += a * b; the jets overload this (found by argument-dependent lookup) to skip the
  // product temporary
  template <class T> inline void madd(T& y, const T& a, const T& b) { y += a * b; }

  // Divided differences of exp(x t) over x_i .. x_(i+len-1) with na times the node xa and nz times the
  // node 0 added: e[i][len].  A difference is that without its smallest node less that without
  // its largest one, over the span; those come from the same table (a node x) or from one with an added
  // node less (noA, noZ).  rows: how many i are needed.
  template <class T, int NX> struct DdTab { T e[NX + 1][NX + 1]; };
  template <class T, int NX> struct DdFill {
    enum { NL = NX + 5 };                 // nodes of one difference
    const T *x, *xa, *ix;                 // ix: reciprocal spans (Disp::ix) or NULL
    int nx, oral;
    double t, near;                       // the series below the span near / t

    // a node of a difference: the index of an x, nx for xa, -1 for 0
    T node(int k) const { return k < 0 ? T(0.0) : (k < nx ? T(x[k]) : T(*xa)); }
    double at(int k) const { return k < 0 ? 0.0 : (k < nx ? val(x[k]) : val(*xa)); }
    void ends(int i, int len, int na, int nz, int& lo, int& hi) const {
      const int none = -2, add[2] = {na > 0 ? nx : none, nz > 0 ? -1 : none};
      lo = len > 0 ? i : (na > 0 ? nx : -1);
      hi = len > 0 ? i + len - 1 : lo;
      for (int k : add) {
        if (k == none) continue;
        if (at(k) < at(lo)) lo = k;
        if (at(k) >= at(hi) && k != lo) hi = k;
      }
    }
    T series(int i, int len, int na, int nz, int low) const {
      T y[NL];
      int k = 1;
      y[0] = node(low);
      for (int j = i; j < i + len; ++j) if (j != low) y[k++] = x[j];
      for (int j = low == nx ? 1 : 0; j < na; ++j) y[k++] = *xa;
      for (int j = low < 0 ? 1 : 0; j < nz; ++j) y[k++] = 0.0;
      if constexpr (NX > 3) return ddSeriesD(y, k - 1, t);
      else return k == 2 ? ddSeries1(y[0], y[1], t) : ddSeries(y, k - 1, t);
    }
    // the difference over the nodes with the ends lo and hi, from that without lo (up) and without hi (dn)
    T step(const T& up, const T& dn, int lo, int hi, int i, int len, int na, int nz) const {
      const double sp = at(hi) - at(lo);
      // two nodes: the series is cheap, and a second derivative loses 1 / span^3
      const double lim = Ord<T>::v > 1 && len + na + nz == 2 ? 0.25 : near;
      if (!(sp * t >= lim)) return series(i, len, na, nz, lo);
      if constexpr (InvDiv<T>::v) {
        const int p = lo < 0 ? nx + oral : lo, q = hi < 0 ? nx + oral : hi;
        return p < q ? divInv(dn - up, ix[5 * p + q], -sp) : divInv(up - dn, ix[5 * q + p], sp);
      } else {
        return (up - dn) / (node(hi) - node(lo));
      }
    }
    void fill(DdTab<T, NX>& o, int na, int nz, const DdTab<T, NX> *noA, const DdTab<T, NX> *noZ, int rows) const {
      using std::exp;
      for (int len = na + nz > 0 ? 0 : 1; len <= nx; ++len)
        for (int i = 0; i < rows && i + len <= nx; ++i) {
          int lo, hi;
          ends(i, len, na, nz, lo, hi);
          T& e = o.e[i][len];
          if (len + na + nz == 1) { e = exp(node(lo) * t); continue; }
          const auto less = [&](int k, int r) -> const T& {  // without the node k
            return k == nx ? noA->e[i][len] : (k < 0 ? noZ->e[i][len] : o.e[r][len - 1]);
          };
          e = step(less(lo, i + 1), less(hi, i), lo, hi, i, len, na, nz);
        }
    }
  };

  // The coefficients of a record: the divided differences over x_0 .. x_k alone (e), with -ka (g),
  // with 0 (u) and with both (h)
  template <class T> struct Prop {
    T e[3], g[3], u[3], h[3];
    T ed, eu;  // the depot: exp(-ka t) and (1 - exp(-ka t)) / ka
  };
  enum { RATE_C = 1, RATE_D = 2 };  // what a record needs: rates into the central, the depot

  // Close rates.  With every node listed Ord + 1 times the Newton form of exp(A t) ends
  // exactly: a full set of nodes is Disp::def, which has no value.  Each term is brought back to the
  // basis N_0, N_1, N_2, so nothing is divided by a gap and no close rate is differentiated; -ka, repeated
  // in the same way, enters by its Taylor series.
  // the differences over the repeated nodes x: alone, with a + 1 times -ka, with 0, with both
  struct CloseTab {
    enum { NX = 12 };  // 3 rates, orders 0 to 3
    DdTab<double, NX> E, G[4], U, H[4];
    void fill(const DdFill<double, NX>& f, int na, int need) {
      f.fill(E, 0, 0, nullptr, nullptr, f.nx + 1);
      if (need) f.fill(U, 0, 1, nullptr, &E, f.nx + 1);
      for (int a = 0; a < na; ++a) {
        f.fill(G[a], a + 1, 0, a > 0 ? &G[a - 1] : &E, nullptr, f.nx + 1);
        if (need & RATE_D) f.fill(H[a], a + 1, 1, a > 0 ? &H[a - 1] : &U, &G[a], f.nx + 1);
      }
    }
  };
  // sum_a tab[a] da[a]: the Taylor series in -ka of the difference over x_0 .. x_j
  template <class T, class Tab> T kaTaylor(const Tab *tab, const T *da, int na, int j) {
    T s = 0.0;
    for (int a = 0; a < na; ++a) s += tab[a].e[0][j + 1] * da[a];
    return s;
  }
  // past the nodes of a close fast pair nothing is left of N_0 and N_1: exactly 0, not their rounding
  template <class T> inline void pairDone(const Disp<T>& d, int j, T *w) {
    if (d.close < d.mc.ncmt && j == d.close * (Ord<T>::v + 1)) w[0] = w[1] = 0.0;
  }
  template <class T> RXLC_COLD void propClose(Prop<T>& p, const Disp<T>& d, int need, double t) {
    using std::exp;
    const int n = d.mc.ncmt, na = d.mc.oral ? Ord<T>::v + 1 : 0;
    int nx = 0;
    double x[CloseTab::NX];
    for (int i = 0; i < n; ++i) for (int r = 0; r <= Ord<T>::v; ++r) x[nx++] = val(d.x[i]);
    const double xa = val(d.xa);
    CloseTab c;
    c.fill(DdFill<double, CloseTab::NX>{x, &xa, nullptr, nx, d.mc.oral, t, 4.0}, na, need);
    T w[3], da[4];
    da[0] = 1.0;
    for (int a = 1; a < na; ++a) da[a] = da[a - 1] * (d.xa - xa);
    for (int k = 0; k < n; ++k) {
      w[k] = k == 0 ? 1.0 : 0.0;
      p.e[k] = p.g[k] = p.u[k] = p.h[k] = 0.0;
    }
    for (int j = 0; j < nx; ++j) {
      pairDone(d, j, w);
      const T g = kaTaylor(c.G, da, na, j), h = kaTaylor(c.H, da, need & RATE_D ? na : 0, j);
      for (int k = 0; k < n; ++k) {
        p.e[k] += c.E.e[0][j + 1] * w[k];
        if (need) p.u[k] += c.U.e[0][j + 1] * w[k];
        madd(p.g[k], g, w[k]);
        madd(p.h[k], h, w[k]);
      }
      mulNode(d.x, d.def, n, d.close - 1, w, x[j]);
    }
    if (na > 0) p.ed = exp(d.xa * t);
    if (need & RATE_D) p.eu = expm1T(T(d.xa * t)) / d.xa;
  }

  // exp(X) for the block matrices of propSigned(): X maps the first n entries to themselves, the other rows
  // are upper triangular.  Taylor series and squaring
  template <class T> struct Mat6 { T a[6][6]; };
  template <class T> RXLC_COLD void mul6(Mat6<T>& o, const Mat6<T>& x, const Mat6<T>& y, int n) {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) {
        T s = 0.0;
        for (int k = i < n ? 0 : i; k < (j < n ? n : j + 1); ++k) madd(s, x.a[i][k], y.a[k][j]);
        o.a[i][j] = s;
      }
  }
  template <class T> RXLC_COLD void exp6(Mat6<T>& x, Mat6<T>& e, int n) {
    double nrm = 0.0;
    for (int i = 0; i < 6; ++i) {
      double s = 0.0;
      for (int j = 0; j < 6; ++j) s += std::fabs(val(x.a[i][j]));
      nrm = std::fmax(nrm, s);
    }
    const int sq = nrm > 0.5 ? std::min(1000, (int)std::ceil(std::log2(2.0 * nrm))) : 0;
    const double f = std::ldexp(1.0, -sq);
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) {
        x.a[i][j] = x.a[i][j] * f;
        e.a[i][j] = i == j ? 1.0 : 0.0;
      }
    Mat6<T> w;
    for (int k = 16; k >= 1; --k) {
      mul6(w, x, e, n);
      for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) e.a[i][j] = w.a[i][j] * (1.0 / k) + (i == j ? 1.0 : 0.0);
    }
    for (int k = 0; k < sq; ++k) { mul6(w, e, e, n); e = w; }
  }

  // The coefficients for a negative micro constant, in the basis y^k.  Multiplication by x = y + m modulo the
  // characteristic polynomial is a matrix C (its companion matrix), so those of exp(x t) are exp(C t) (1, 0, 0)';
  // a difference with the node -ka or 0 more is an integral of it, a further row of the same exponential.
  // No rate appears: equal, complex and growing rates are no special case.
  template <class T> RXLC_COLD void propSigned(Prop<T>& p, const Disp<T>& d, int need, double t) {
    const Micro<T>& mc = d.mc;
    const int n = mc.ncmt, A = n, ZA = n + 1, Z = n + 2;
    const T& m = d.x[0];
    T c[2];  // y^n + c[1] y (3 cmt only) + c[0]
    if (n == 2) {
      c[0] = mc.k10 * mc.k21 - m * m;
      c[1] = 0.0;
    } else {
      T e[3];
      charPoly(mc, e);
      c[1] = e[1] - 3.0 * (m * m);
      c[0] = ((m + e[0]) * m + e[1]) * m + e[2];
    }
    // y in units of rho, the added nodes in units of the largest rate: a well scaled matrix
    double rho = std::sqrt(std::fabs(val(c[n - 2])));
    if (n == 3) rho = std::fmax(rho, std::cbrt(std::fabs(val(c[0]))));
    if (!(rho > 0.0)) rho = std::fmax(std::fabs(val(m)), t > 0.0 ? 1.0 / t : 1.0);
    const double sg = std::fmax(std::fmax(rho, std::fabs(val(m))), std::fabs(val(d.xa)));
    Mat6<T> x, e;
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) x.a[i][j] = 0.0;
    for (int k = 0; k < n; ++k) {
      x.a[k][k] = m * t;
      if (k + 1 < n) x.a[k + 1][k] = rho * t;
    }
    for (int k = 0; k < n - 1; ++k) x.a[k][n - 1] -= c[k] * (std::pow(rho, k + 1 - n) * t);
    x.a[A][A] = d.xa * t;
    x.a[0][A] = x.a[A][ZA] = x.a[0][Z] = sg * t;
    exp6(x, e, n);
    double q = 1.0;
    for (int k = 0; k < n; ++k, q /= rho) {
      p.e[k] = e.a[k][0] * q;
      if (mc.oral) p.g[k] = e.a[k][A] * (q / sg);
      if (need) p.u[k] = e.a[k][Z] * (q / sg);
      if (need & RATE_D) p.h[k] = e.a[k][ZA] * (q / (sg * sg));
    }
    p.ed = e.a[A][A];
    p.eu = e.a[A][ZA] * (1.0 / sg);
  }

  // nodes in any order (-ka above the fastest rate, a rate below 0)
  template <class T> __attribute__((noinline)) void propAny(Prop<T>& p, const Disp<T>& d, int need, double t) {
    const int n = d.mc.ncmt, oral = d.mc.oral;
    DdTab<T, 3> E, G, U, H;
    const DdFill<T, 3> f = {d.x, &d.xa, d.ix, n, oral, t, ZTH};
    f.fill(E, 0, 0, nullptr, nullptr, n + 1);
    if (oral) f.fill(G, 1, 0, &E, nullptr, n + 1);
    if (need) f.fill(U, 0, 1, nullptr, &E, n + 1);
    if (need & RATE_D) f.fill(H, 1, 1, &U, &G, n + 1);
    for (int k = 0; k < n; ++k) {
      p.e[k] = E.e[0][k + 1];
      if (oral) p.g[k] = G.e[0][k + 1];
      if (need) p.u[k] = U.e[0][k + 1];
      if (need & RATE_D) p.h[k] = H.e[0][k + 1];
    }
    if (oral) p.ed = G.e[0][0];
    if (need & RATE_D) p.eu = H.e[0][0];
  }

  // The usual order -ka < x_0 <= x_1 <= x_2 <= 0: the lowest and the highest node of each difference are
  // known, and only the first rows of G and H are needed.  Bolus into 1 and 2 cmt first.
  template <class T> void propIv(Prop<T>& p, const DdFill<T, 3>& o) {
    using std::exp;
    p.e[0] = exp(o.x[0] * o.t);
    if (o.nx == 2) p.e[1] = o.step(exp(o.x[1] * o.t), p.e[0], 0, 1, 0, 2, 0, 0);
  }
  template <class T> void propOrd(Prop<T>& p, const DdFill<T, 3>& o, int need) {
    using std::exp;
    const int n = o.nx, oral = o.oral;
    const T one = 1.0;
    T c[3], u[3];  // the differences over x_i .. x_(i+k), without and with 0
    for (int i = 0; i < n; ++i) c[i] = exp(o.x[i] * o.t);
    if (oral) p.ed = exp(*o.xa * o.t);
    if (need & RATE_D) p.eu = o.step(one, p.ed, n, -1, 0, 0, 1, 1);
    for (int k = 0; k < n; ++k) {
      for (int i = 0; k > 0 && i + k < n; ++i) c[i] = o.step(c[i + 1], c[i], i, i + k, i, k + 1, 0, 0);
      for (int i = 0; need && i + k < n; ++i) u[i] = o.step(k > 0 ? u[i + 1] : one, c[i], i, -1, i, k + 1, 0, 1);
      p.e[k] = c[0];
      if (need) p.u[k] = u[0];
      if (oral) p.g[k] = o.step(c[0], k > 0 ? p.g[k - 1] : p.ed, n, k, 0, k + 1, 1, 0);
      if (need & RATE_D) p.h[k] = o.step(u[0], p.g[k], n, -1, 0, k + 1, 1, 1);
    }
  }
  template <class T> void propOpen(Prop<T>& p, const Disp<T>& d, int need, double t) {
    const int n = d.mc.ncmt, oral = d.mc.oral;
    const DdFill<T, 3> o = {d.x, &d.xa, d.ix, n, oral, t, ZTH};
    if (n < 3 && !oral && !need) propIv(p, o);
    else if ((oral && !(val(d.xa) < val(d.x[0]))) || (need && val(d.x[n - 1]) > 0.0)) propAny(p, d, need, t);
    else propOrd(p, o, need);
  }

  // Disp::sep, gaps too small for the step but fast * t <= 1: the Taylor series of all differences at once, without any
  // division by a gap.  With z = x / f (f: the fastest rate) and s = f t the difference over x_0 .. x_k is
  // t^k sum_m s^m h_m(z_0 .. z_k) / (m+k)!; the node -ka is one more input of h_m, the node 0 one more place
  // in the factorial.  The coefficients of s^m depend on theta only: SerTab keeps them for the next steps
  constexpr int NSER = 19;  // terms for s = 1
  struct SerConst {
    double f[NSER + 4];  // 1 / i!
    int terms[64];       // terms for s < 2^(1-i): the next one is at most 1e-16 of the first
    constexpr SerConst() : f(), terms() {
      f[0] = 1.0;
      for (int i = 1; i < NSER + 4; ++i) f[i] = f[i - 1] / i;
      double top = 1.0;
      for (int i = 0; i < 64; ++i) {
        double q = 1.0;
        int m = 0;
        while (q > 1e-16) q *= top / ++m;
        terms[i] = m;
        if (i > 0) top *= 0.5;
      }
    }
  };
  constexpr SerConst serConst{};
  static_assert(serConst.terms[0] == NSER, "NSER: the terms for s = 1");
  // for 0 <= s <= 1 (and -0), from the binary exponent of s
  inline int serTerms(double s) {
    uint64_t b;
    std::memcpy(&b, &s, sizeof(b));
    return serConst.terms[std::min(63, 1023 - (int)((b >> 52) & 0x7FF))];
  }

  // The coefficients for the inputs without (O = false) or with -ka, without or with rates (R): n columns each
  // for e, u (R), g (O) and h (O and R), and one for the depot (O and R).  Filled as far as a step needs them
  template <int n, bool O, bool R> struct SerCols {
    enum { U = n, G = R ? 2 * n : n, H = G + n, A = H + n, NC = O ? (R ? A + 1 : H) : G, NP = (NC + 1) / 2 };
  };
  // two columns at a time
  typedef double Two __attribute__((vector_size(16)));
  inline Two two(const double *x) {
    Two v;
    std::memcpy(&v, x, sizeof(v));
    return v;
  }
  struct SerPart {
    int m = 0;                  // the terms filled
    double z[3], za;            // the rates and -ka over the fastest
    double h[3], g[3], am;      // h_m over x_0 .. x_k, the same with -ka, za^m
    alignas(16) double c[NSER][14];  // an even number of columns; the last one may be unused
    template <int n, bool O, bool R> void fill(const Disp<double>& d, double f, int M) {
      typedef SerCols<n, O, R> C;
      if (m == 0) {
        za = d.xa / f;
        am = 1.0;
        for (int k = 0; k < n; ++k) {
          z[k] = d.x[k] / f;
          h[k] = g[k] = 1.0;
        }
      }
      for (; m < M; ++m) {
        const double *q = serConst.f + m;
        double *o = c[m];
        o[C::NP * 2 - 1] = 0.0;
        each<n>([&](auto k) {
          o[k] = h[k] * q[k];
          if constexpr (R) o[C::U + k] = h[k] * q[k + 1];
          if constexpr (O) o[C::G + k] = g[k] * q[k + 1];
          if constexpr (O && R) o[C::H + k] = g[k] * q[k + 2];
        });
        if constexpr (O && R) o[C::A] = am * q[1];
        each<n>([&](auto k) {
          h[k] *= z[k];
          if constexpr (k > 0) h[k] += h[k - 1];
          if constexpr (O) g[k] = h[k] + za * g[k];
        });
        if constexpr (O && R) am *= za;
      }
    }
  };
  // of one theta; clear() for another
  struct SerTab {
    SerPart part[4];
    void clear() { for (SerPart& p : part) p.m = 0; }
  };

  template <int n, bool O, bool R> void propSeriesN(Prop<double>& p, const Disp<double>& d, double t, SerPart& tab) {
    typedef SerCols<n, O, R> C;
    const double f = O ? d.fast : d.fastD, s = f * t;
    const int M = serTerms(s);
    if (tab.m < M) tab.template fill<n, O, R>(d, f, M);
    Two v[C::NP];
    const Two s2 = {s, s};
    each<C::NP>([&](auto i) { v[i] = two(tab.c[M - 1] + 2 * i); });
    for (int m = M - 2; m >= 0; --m) each<C::NP>([&](auto i) { v[i] = v[i] * s2 + two(tab.c[m] + 2 * i); });
    double a[2 * C::NP], tk = 1.0;
    std::memcpy(a, v, sizeof(a));
    each<n>([&](auto k) {
      p.e[k] = a[k] * tk;
      if constexpr (O) p.g[k] = a[C::G + k] * tk * t;
      if constexpr (R) p.u[k] = a[C::U + k] * tk * t;
      if constexpr (O && R) p.h[k] = a[C::H + k] * tk * t * t;
      tk *= t;
    });
    if constexpr (O) p.ed = std::exp(d.xa * t);
    if constexpr (O && R) p.eu = a[C::A] * t;
  }
  template <int n> void propSeries(Prop<double>& p, const Disp<double>& d, int need, double t, bool ka, SerTab& tab) {
    if (ka) {
      if (need) propSeriesN<n, true, true>(p, d, t, tab.part[3]);
      else propSeriesN<n, true, false>(p, d, t, tab.part[2]);
    } else if (need) {
      propSeriesN<n, false, true>(p, d, t, tab.part[1]);
    } else {
      propSeriesN<n, false, false>(p, d, t, tab.part[0]);
    }
  }

  // the differences with the node -ka from those without it (e, u), for -ka at least ZTH / t from every node
  template <int n> void kaNodes(Prop<double>& p, const Disp<double>& d, int need, double t) {
    const int a = n, z = n + 1;  // the indices of -ka and 0
    const double ca = std::exp(d.xa * t);
    p.ed = ca;
    for (int k = 0; k < n; ++k) p.g[k] = (p.e[k] - (k > 0 ? p.g[k - 1] : ca)) * d.ix[5 * k + a];
    if (need & RATE_D) {
      p.eu = (ca - 1.0) * d.ix[5 * a + z];
      for (int k = 0; k < n; ++k) p.h[k] = (p.g[k] - p.u[k]) * d.ix[5 * a + z];
    }
  }

  // Disp::sep, every gap times t at least ZTH: the modal formulas, differences of the exponentials of the
  // rates over the gaps of the rates
  template <int n, bool R> void propSepN(Prop<double>& p, const Disp<double>& d, int need, double t) {
    const int z = n + d.mc.oral;  // the index of 0
    double c[n], u[n];
    for (int i = 0; i < n; ++i) {
      c[i] = std::exp(d.x[i] * t);
      if constexpr (R) u[i] = (c[i] - 1.0) * d.ix[5 * i + z];
    }
    for (int k = 0; k < n; ++k) {
      for (int i = 0; k > 0 && i + k < n; ++i) {
        c[i] = (c[i] - c[i + 1]) * d.ix[5 * i + i + k];
        if constexpr (R) u[i] = (u[i] - u[i + 1]) * d.ix[5 * i + i + k];
      }
      p.e[k] = c[0];
      if constexpr (R) p.u[k] = u[0];
    }
    if (d.mc.oral) kaNodes<n>(p, d, need, t);
  }

  // the number of compartments fixed, so the loops unroll
  template <int n> bool propModalN(Prop<double>& p, const Disp<double>& d, int need, double t, SerTab& tab) {
    // a depot infusion is one difference more than the other inputs: wider gaps
    const double lim = need & RATE_D ? 5.0 * ZTH : ZTH;
    if (t > 0.0 && t * (need ? d.gap0 : d.gap) >= lim) {
      if (need) propSepN<n, true>(p, d, need, t);  // cheaper than the series
      else propSepN<n, false>(p, d, need, t);
      return true;
    }
    if (!(t >= 0.0 && d.fastD * t <= 1.0)) return false;
    // -ka far from the rates: the series over the rates only, so as short as they are slow
    const bool far = d.mc.oral && d.gapA * t >= lim;
    if (!far && d.mc.oral && !(d.fast * t <= 1.0)) return false;
    propSeries<n>(p, d, need, t, d.mc.oral && !far, tab);
    if (far) kaNodes<n>(p, d, need, t);
    return true;
  }
  // false: a long step with rates too close for it, left to the table
  inline bool propModal(Prop<double>& p, const Disp<double>& d, int need, double t, SerTab& tab) {
    if (d.mc.ncmt == 1) return propModalN<1>(p, d, need, t, tab);
    if (d.mc.ncmt == 2) return propModalN<2>(p, d, need, t, tab);
    return propModalN<3>(p, d, need, t, tab);
  }

  template <class T> void makeProp(Prop<T>& p, const Disp<T>& d, int need, double t) {
    if (d.sgn) propSigned(p, d, need, t);
    else if (d.close) propClose(p, d, need, t);
    else propOpen(p, d, need, t);
  }
  inline int needOf(const double rd, const double rc) { return (rc != 0.0 ? RATE_C : 0) | (rd != 0.0 ? RATE_D : 0); }

  // the coefficients of a step, cached or not (the same numbers); tab: the series of this theta so far
  inline void stepProp(Prop<double>& p, const Disp<double>& d, int need, double t, SerTab& tab) {
    if (!(d.sep && propModal(p, d, need, t, tab))) makeProp(p, d, need, t);
  }
  template <class T> void stepProp(Prop<T>& p, const Disp<T>& d, int need, double t) {
    if constexpr (std::is_same<T, double>::value) {
      SerTab tab;
      stepProp(p, d, need, t, tab);
    } else {
      makeProp(p, d, need, t);
    }
  }

  // o = v[0] + N_1 v[1] + N_2 v[2]
  template <class T> void applyPow(const Disp<T>& d, const T (*v)[3], T *o) {
    const Micro<T>& m = d.mc;
    const int n = m.ncmt;
    for (int i = 0; i < n; ++i) o[i] = v[0][i];
    if (n == 1) return;
    for (int i = 0; i < n; ++i) madd(o[i], d.n1[i], v[1][i]);
    madd(o[0], m.k21, v[1][1]);
    madd(o[1], m.k12, v[1][0]);
    if (n == 2) return;
    madd(o[0], m.k31, v[1][2]);
    madd(o[2], m.k13, v[1][0]);
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) madd(o[i], d.n2[i][j], v[2][j]);
  }

  // y = exp(A t) y0 with the input rates rd to the depot and rc to the central compartment:
  // sum_k N_k (e_k y0 + F_k e_central), F_k what the depot and the rates deliver
  template <int n, class T>
  void applyPropN(const Prop<T>& p, const Disp<T>& d, const T *y0, double rd, double rc, T *y) {
    const Micro<T>& m = d.mc;
    const int c = m.oral;
    const T *z = y0 + c;
    T v[3][3], kd;
    if (m.oral) kd = m.ka * y0[0];
    for (int k = 0; k < n; ++k) {
      v[k][0] = p.e[k] * z[0];
      if (m.oral) madd(v[k][0], kd, p.g[k]);
      if (rd != 0.0) madd(v[k][0], T(m.ka * rd), p.h[k]);
      if (rc != 0.0) v[k][0] += rc * p.u[k];
      for (int i = 1; i < n; ++i) v[k][i] = p.e[k] * z[i];
    }
    if (m.oral) {
      y[0] = p.ed * y0[0];
      if (rd != 0.0) y[0] += rd * p.eu;
    }
    applyPow(d, v, y + c);
  }
  // the same sums in the same order for values, written out
  template <int n> void applyPropN(const Prop<double>& p, const Disp<double>& d, const double *y0,
                                   double rd, double rc, double *y) {
    const Micro<double>& m = d.mc;
    const double *z = y0 + m.oral, kd = m.oral ? m.ka * y0[0] : 0.0, kr = m.ka * rd;
    double v[3], *o = y + m.oral;  // v: the central amount's part of N_k
    each<n>([&](auto k) { v[k] = p.e[k] * z[0]; });
    if (m.oral) {
      each<n>([&](auto k) { v[k] += kd * p.g[k]; });
      y[0] = p.ed * y0[0];
      if (rd != 0.0) {
        each<n>([&](auto k) { v[k] += kr * p.h[k]; });
        y[0] += rd * p.eu;
      }
    }
    if (rc != 0.0) each<n>([&](auto k) { v[k] += rc * p.u[k]; });
    if constexpr (n == 1) {
      o[0] = v[0];
    } else {
      const double a1 = p.e[1] * z[1];
      double o0 = v[0] + d.n1[0] * v[1] + m.k21 * a1, o1 = p.e[0] * z[1] + d.n1[1] * a1 + m.k12 * v[1];
      if constexpr (n == 3) {
        const double a2 = p.e[1] * z[2], b1 = p.e[2] * z[1], b2 = p.e[2] * z[2];
        const auto n2 = [&](double x, int i) {
          return x + d.n2[i][0] * v[2] + d.n2[i][1] * b1 + d.n2[i][2] * b2;
        };
        o[2] = n2(p.e[0] * z[2] + d.n1[2] * a2 + m.k13 * v[1], 2);
        o0 = n2(o0 + m.k31 * a2, 0);
        o1 = n2(o1, 1);
      }
      o[0] = o0;
      o[1] = o1;
    }
  }
  // the number of compartments fixed, so the loops unroll
  template <class T> void applyProp(const Prop<T>& p, const Disp<T>& d, const T *y0, double rd, double rc, T *y) {
    if (d.mc.ncmt == 1) applyPropN<1>(p, d, y0, rd, rc, y);
    else if (d.mc.ncmt == 2) applyPropN<2>(p, d, y0, rd, rc, y);
    else applyPropN<3>(p, d, y0, rd, rc, y);
  }

  // A step in which not even the fastest rate gets anywhere: second derivatives of single rates (1 / gap) are
  // large against 1 / t and cancel in y, while nothing is lost with all rates constant.  A product of a rate
  // and a time, so the same steps in any time unit.
  template <class T> inline bool shortStep(const Disp<T>& d, double t) {
    return Ord<T>::v > 1 && d.mc.ncmt > 1 && -val(d.x[0]) * t < 1e-3 && t > 0.0 && !d.sgn;
  }
  template <class T> RXLC_COLD void propShort(const Disp<T>& dp, const T *y0, double rd, double rc, double t, T *y) {
    Disp<T> d;
    Prop<T> p;
    makeDisp(d, dp.mc, true);
    makeProp(p, d, needOf(rd, rc), t);
    applyProp(p, d, y0, rd, rc, y);
  }

  template <class T> void propagate(const Disp<T>& dp, const T *y0, double rd, double rc, double t, T *y) {
    if (shortStep(dp, t)) {
      propShort(dp, y0, rd, rc, t, y);
      return;
    }
    Prop<T> p;
    stepProp(p, dp, needOf(rd, rc), t);
    applyProp(p, dp, y0, rd, rc, y);
  }

  // The coefficients of the last few distinct (dt, rates or not) of one theta context: records of a
  // subject repeat their time spacings, and so do the passes at one theta; the entries depend on
  // nothing else.
  template <class T> struct PropCache {
    static constexpr int NE = 8;
    struct Ent { double t; int need; Prop<T> p; };
    int n = 0, next = 0;
    Ent e[NE];
    void clear() { n = 0; next = 0; }
    const Prop<T>& get(const Disp<T>& dp, int need, double t) {
      for (int i = 0; i < n; ++i) if (e[i].t == t && e[i].need == need) return e[i].p;
      Ent& s = e[n < NE ? n++ : (next++ % NE)];
      s.t = t;
      s.need = need;
      makeProp(s.p, dp, need, t);
      return s.p;
    }
  };

  // Values: the entries are small, so many are kept, two at the place the time step hashes to.  A step not
  // seen before (irregular times) costs two comparisons, not a search of all entries
  template <> struct PropCache<double> {
    static constexpr int BITS = 5;  // 32 places
    struct Ent {
      double t = NAN;
      int need = 0;
      uint32_t age = 0;
      Prop<double> p;
      bool is(double t_, int need_, uint32_t age_) const { return t == t_ && need == need_ && age == age_; }
    };
    Ent e[2 << BITS];
    unsigned char old[1 << BITS] = {0};  // which of the two was filled first
    SerTab tab;
    uint32_t age = 0;  // the thetas so far: an entry of an earlier one is void
    void clear() {
      if (++age == 0) for (Ent& s : e) s.t = NAN;
      tab.clear();
    }
    const Prop<double>& get(const Disp<double>& dp, int need, double t) {
      uint64_t b;
      std::memcpy(&b, &t, sizeof(b));
      const size_t at = (b * 0x9E3779B97F4A7C15ULL) >> (64 - BITS);
      Ent *s = e + 2 * at;
      if (s[0].is(t, need, age)) return s[0].p;
      if (s[1].is(t, need, age)) return s[1].p;
      Ent& o = s[old[at]];
      old[at] ^= 1;
      o.t = t;
      o.need = need;
      o.age = age;
      stepProp(o.p, dp, need, t, tab);
      return o.p;
    }
  };

  template <class T> void propagate(const Disp<T>& dp, const T *y0, double rd, double rc,
                                    double t, T *y, PropCache<T>& pc) {
    if (shortStep(dp, t)) propShort(dp, y0, rd, rc, t, y);
    else applyProp(pc.get(dp, needOf(rd, rc), t), dp, y0, rd, rc, y);
  }

  inline const Disp<double>& valOf(const Disp<double>& d, Disp<double>&) { return d; }
  template <class T> const Disp<double>& valOf(const Disp<T>& d, Disp<double>& v) {
    const Micro<T>& m = d.mc;
    v.mc = Micro<double>{m.ncmt, m.oral, val(m.ka), val(m.k10), val(m.k12), val(m.k21), val(m.k13), val(m.k31)};
    v.xa = val(d.xa);
    v.close = 0;
    v.sgn = d.sgn;
    v.sep = false;
    for (int i = 0; i < m.ncmt; ++i) {
      v.x[i] = val(d.x[i]);
      if (m.ncmt > 1) v.n1[i] = val(d.n1[i]);
      for (int j = 0; m.ncmt > 2 && j < 3; ++j) v.n2[i][j] = val(d.n2[i][j]);
    }
    return v;
  }

  // Whether every rate of a model with a negative micro constant decays (Routh and Hurwitz): a growing one
  // has no steady state, and (I - Phi)^-1 would only be a number
  RXLC_COLD inline bool decays(const Micro<double>& m) {
    if (m.ncmt == 1) return m.k10 > 0.0;
    if (m.ncmt == 2) return m.k10 + m.k12 + m.k21 > 0.0 && m.k10 * m.k21 > 0.0;
    double e[3];
    charPoly(m, e);
    return e[0] > 0.0 && e[2] > 0.0 && e[0] * e[1] > e[2];
  }

  // (I - Phi(tau))^-1 of the values.  What a unit in compartment j leaves behind elsewhere (o[i][j], i != j)
  // and what of it is gone (loss[j] = k10 int Phi_cj) are positive and sum to 1 - Phi_jj: the elimination on
  // them adds positive numbers only and keeps every digit for tau rates near 0.  A pivot of 0 is a
  // compartment nothing leaves: it holds nothing at steady state (and its derivatives are 0) while nothing
  // enters it either; otherwise there is no steady state, and every amount is NaN
  struct SsInv {
    int n;
    double o[4][4], piv[4];
    bool full;  // o is the inverse itself (a negative micro constant: nothing is positive)
    SsInv(const Disp<double>& d, double tau) : n(d.mc.oral + d.mc.ncmt), full(anyNegative(d.mc)) {
      if (full) {
        invert(d, tau);
        return;
      }
      Prop<double> p, q;
      makeProp(p, d, RATE_C | RATE_D, tau);
      q = p;
      for (int k = 0; k < d.mc.ncmt; ++k) { q.e[k] = p.u[k]; q.g[k] = p.h[k]; }
      double loss[4];
      for (int j = 0; j < n; ++j) {
        double e[4] = {0.0, 0.0, 0.0, 0.0}, y[4];
        e[j] = 1.0;
        applyProp(q, d, e, 0.0, 0.0, y);
        loss[j] = d.mc.k10 * y[d.mc.oral];
        applyProp(p, d, e, 0.0, 0.0, y);
        for (int i = 0; i < n; ++i) o[i][j] = y[i];
      }
      for (int k = 0; k < n; ++k) {
        piv[k] = loss[k];
        for (int i = k + 1; i < n; ++i) piv[k] += o[i][k];
        for (int j = k + 1; j < n; ++j) {
          const double f = perPivot(o[k][j], k);
          loss[j] += loss[k] * f;
          for (int i = k + 1; i < n; ++i) if (i != j) o[i][j] += o[i][k] * f;
        }
      }
    }
    // Gauss-Jordan on I - Phi with row exchanges; NaN without a steady state (rxode2 then iterates)
    RXLC_COLD void invert(const Disp<double>& d, double tau) {
      Prop<double> p;
      makeProp(p, d, 0, tau);
      double m[4][8] = {{0.0}};
      if (!decays(d.mc)) p.e[0] = NAN;
      for (int j = 0; j < n; ++j) {
        double e[4] = {0.0, 0.0, 0.0, 0.0}, y[4];
        e[j] = 1.0;
        applyProp(p, d, e, 0.0, 0.0, y);
        for (int i = 0; i < n; ++i) m[i][j] = e[i] - y[i];
        m[j][n + j] = 1.0;
      }
      for (int k = 0; k < n; ++k) {
        int b = k;
        for (int i = k + 1; i < n; ++i) if (std::fabs(m[i][k]) > std::fabs(m[b][k])) b = i;
        for (int j = 0; j < 2 * n; ++j) std::swap(m[k][j], m[b][j]);
        const double f = 1.0 / m[k][k];
        for (int j = 0; j < 2 * n; ++j) m[k][j] *= f;
        for (int i = 0; i < n; ++i) {
          const double g = m[i][k];
          for (int j = 0; i != k && j < 2 * n; ++j) m[i][j] -= g * m[k][j];
        }
      }
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) o[i][j] = m[i][n + j];
    }
    template <class T> RXLC_COLD void solveFull(T *z) const {
      T y[4];
      for (int i = 0; i < n; ++i) {
        y[i] = 0.0;
        for (int j = 0; j < n; ++j) y[i] += z[j] * o[i][j];
      }
      for (int i = 0; i < n; ++i) z[i] = y[i];
    }
    double perPivot(double x, int k) const { return piv[k] == 0.0 ? 0.0 : x / piv[k]; }
    template <class T> __attribute__((noinline)) void solve(T *z) const {
      if (full) {
        solveFull(z);
        return;
      }
      bool none = false;
      for (int k = 0; k < n; ++k) for (int i = k + 1; i < n; ++i) z[i] += z[k] * perPivot(o[i][k], k);
      for (int k = n - 1; k >= 0; --k) {
        for (int j = k + 1; j < n; ++j) z[k] += z[j] * o[k][j];
        if (piv[k] == 0.0) {
          none = none || val(z[k]) != 0.0;
          z[k] = 0.0;
        } else {
          z[k] = z[k] * (1.0 / piv[k]);
        }
      }
      if (none) for (int k = 0; k < n; ++k) z[k] = NAN;
    }
  };

  // the derivatives of order o alone; where a type cannot tell them apart, all of them
  template <class T> inline T orderPart(const T& x, int) { return pin(x, 0.0); }
  template <int NM> stan::math::jet<NM, 2> orderPart(stan::math::jet<NM, 2> x, int o) {
    x.v_ = 0.0;
    if (o == 1) for (double& h : x.h_) h = 0.0;
    else for (double& g : x.g_) g = 0.0;
    return x;
  }

  // state just after a bolus dose (vector d) at steady state with interval tau: y = Phi y + d, solved
  // for the values, then once per derivative order.  Each order is solved once, from the lower ones as they
  // are: a rate near 0 divides their rounding by itself, which only cancels while they stay the same
  template <class T> void ssBolus(const Disp<T>& dp, const T *d, double tau, T *y) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    Disp<double> dv;
    const SsInv inv(valOf(dp, dv), tau);
    double yv[4];
    for (int i = 0; i < n; ++i) yv[i] = val(d[i]);
    inv.solve(yv);
    for (int i = 0; i < n; ++i) y[i] = yv[i];
    if (Ord<T>::v == 0) return;
    Prop<T> p;
    makeProp(p, dp, 0, tau);
    for (int o = 1; o <= Ord<T>::v; ++o) {
      T r[4];
      applyProp(p, dp, y, 0.0, 0.0, r);
      for (int i = 0; i < n; ++i) r[i] = orderPart(T(r[i] - y[i] + d[i]), o);
      inv.solve(r);
      for (int i = 0; i < n; ++i) y[i] += r[i];
    }
  }

  // infinite infusion: y = -A^-1 b, every compartment in closed form.  As SsInv: a peripheral compartment
  // without exchange is empty and stays so (what an exchange would take from the central one is lost), and
  // every amount is NaN where one of them only grows (nothing leaves a compartment that is fed)
  template <class T> void ssInfinite(const Micro<T>& mc, double rd, double rc, T *y) {
    const int c = mc.oral, n = mc.oral + mc.ncmt;
    const T *out[2] = {&mc.k12, &mc.k13}, *back[2] = {&mc.k21, &mc.k31};
    bool empty[2], none = mc.oral && rd != 0.0 && val(mc.ka) == 0.0;
    T k = mc.k10;
    for (int j = 0; j < mc.ncmt - 1; ++j) {
      empty[j] = val(*back[j]) == 0.0;
      none = none || (empty[j] && val(*out[j]) != 0.0);
      if (empty[j]) k = k + *out[j];
    }
    if (none || val(k) == 0.0) {
      for (int i = 0; i < n; ++i) y[i] = NAN;
      return;
    }
    if (mc.oral) y[0] = rd == 0.0 ? T(0.0) : T(rd / mc.ka);
    y[c] = (rc + rd) / k;
    for (int j = 0; j < mc.ncmt - 1; ++j) y[c + 1 + j] = empty[j] ? T(0.0) : T(y[c] * *out[j] / *back[j]);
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
    propagate(dp, z, 0.0, 0.0, tau - dur, zero);
    ssBolus(dp, zero, tau, y);
  }

}  // namespace lck
#endif
