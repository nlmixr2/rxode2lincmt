#ifndef __LINCMTEIG_H__
#define __LINCMTEIG_H__
// Eigenbasis adjoint of the linCmt kernel.  Central block A_c = V diag(mu) V^-1 with the eigenvectors in
// closed form from the rates; the depot and a running infusion are INPUT modes (rate x_s, coupling to
// the eigenmodes), so V^-1 never carries 1/(ka - lambda).  The costate sweep accumulates
// M_ij += u_i (w_j G_ij + sum_s c_js sigma_s H^s_ij) with G = dt exp[x_i, x_j] and H^s = dt^2 exp[x_i, x_j, x_s]
// (divided differences of exp, smooth at coinciding rates), and maps ONCE: Abar = V^-T M V^T.
#include "linCmtCo.h"
#include "linCmtRec.h"
#include <deque>
#include <limits>

namespace lck {

  template <class T> inline T eigPhi(const T& d) {  // (1 - exp(-d)) / d, d >= 0
    using std::exp;
    if (val(d) < 0.1) {
      T s = 1.0;
      for (int k = 11; k >= 1; --k) s = 1.0 - (d * s) / double(k + 1);
      return s;
    }
    return (1.0 - exp(-d)) / d;
  }
  template <class T> inline T eigPhiE(const T& d, const T& em) {  // eigPhi(d) with em = exp(-d) already known
    return val(d) < 0.1 ? eigPhi(d) : (1.0 - em) / d;
  }
  template <class T> struct Nd { T x, e; };  // node x and its exponential
  inline bool isZero(double d) { return d == 0.0; }
  template <int NM, int ORD> inline bool isZero(const stan::math::jet<NM, ORD>& d) {
    bool z = d.v_ == 0.0;
    for (int k = 0; k < NM; ++k) z = z && d.g_[k] == 0.0;
    return z;
  }
  // exp[a, b] from the nodes' exponentials: plain quotient for a gap >= 0.1, series below
  template <class T> inline T eddE(const Nd<T>& a, const Nd<T>& b) {
    const T d = a.x - b.x;
    if (isZero(d)) return a.e;
    if (std::fabs(val(d)) >= 0.1) return (a.e - b.e) / d;
    const bool f = val(a.x) >= val(b.x);
    return (f ? a.e : b.e) * eigPhi(f ? d : T(-d));
  }
  // exp[x, y, z] of the nodes n[ix], n[iy], n[iz]; the divided differences of their pairs come from pe (computed once
  // per table: pe[a][b] = exp[n_a, n_b], pe[a][a] = e_a)
  template <class T> inline T edd3E(const Nd<T> *n, const T (*pe)[5], int ia, int ib, int ic) {
    int t;
    if (val(n[ia].x) > val(n[ib].x)) { t = ia; ia = ib; ib = t; }
    if (val(n[ib].x) > val(n[ic].x)) { t = ib; ib = ic; ic = t; }
    if (val(n[ia].x) > val(n[ib].x)) { t = ia; ia = ib; ib = t; }
    const Nd<T>& a = n[ia];
    const T s = n[ic].x - a.x;
    if (val(s) >= 0.1) return (pe[ib][ic] - pe[ia][ib]) / s;
    const T be = n[ib].x - a.x;
    T h = 1.0, sum = 0.5, bp = 1.0;
    double fac = 0.5;
    for (int k = 1; k <= 11; ++k) {  // s < 0.1: the terms fall by more than 10 / (k + 2) each
      bp = bp * be;
      h = s * h + bp;
      fac /= double(k + 2);
      sum += fac * h;
    }
    return a.e * sum;
  }


  // costate arithmetic: a costate C times an operator T.  C = T (double, jet<1, 1>): plain products;
  // C = Co<Q>, T = jet<Q, 1>: the one-sweep costate of linCmtAdjLean.h
  template <class T> inline void czero(T& r) { r = 0.0; }
  template <int Q> inline void czero(Co<Q>& r) { coZero(r); }
  template <class T> inline void cadd(T& r, const T& a) { r += a; }
  template <int Q> inline void cadd(Co<Q>& r, const Co<Q>& a) { coAdd(r, a); }
  template <class T> inline void csub(T& r, const T& a, const T& b) { r = a - b; }
  template <int Q> inline void csub(Co<Q>& r, const Co<Q>& a, const Co<Q>& b) { coSub(r, a, b); }
  template <class T> inline void cmul(T& r, const T& c, const T& o) { r = c * o; }
  template <int Q> inline void cmul(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) { coMul(r, c, o); }
  template <class T> inline void cmadd(T& r, const T& c, const T& o) { r += c * o; }
  template <int Q> inline void cmadd(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) { coMadd(r, c, o); }
  // costate arithmetic with a minus: r -= c * o
  template <class T> inline void cmsub(T& r, const T& c, const T& o) { r -= c * o; }
  template <int Q> inline void cmsub(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) { coMsub(r, c, o); }

  template <class C> inline void cneg(C& r, const C& a) { C z; czero(z); csub(r, z, a); }

  // NC (1 to 3) is the number of central modes: the loops below have a compile-time length, and for NC < 3 the
  // central row of V is exactly 1 (only the k21 == k31 eigenvector of a three-compartment model has a 0)
  template <class T> struct EigSys {
    int nc = 0, oral = 0;
    T mu[3], V[3][3], L[3][3], r[3], kr[3], ka;  // V[i][j]: component i of mode j; L = V^-1 (row j); kr = ka r
    Micro<T> mc;
  };
  // per distinct dt: the operator tables with the constant factors already in (no per-record products of them)
  template <class T> struct EigTab {
    double dt = 0;
    bool inf = false;
    T E[3], G[3][3], Ed, dtEd, dtPhi, KG[3], RG0[3], RGd[3], KK[3], RHd[3][3], RH0[3][3];
    EigTab() {}  // no value-initialisation: a table is written before it is read (a zero fill costs 4 % of a sweep)
  };
  template <class C> struct EigBars { C ka, k10, k12, k21, k13, k31; };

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
    const Cubic cb = cubicOf(val(m.k10), val(m.k12), val(m.k13), val(m.k21), val(m.k31));
    if (std::fmin(std::fmin(val(m.k10), val(m.k12)), std::fmin(val(m.k13), std::fmin(val(m.k21), val(m.k31)))) >= 0.0)
      cubicRoots(cb, val(m.k21), val(m.k31), r);
    else if (!signedRates3(cb, r))  // complex rates have no real eigenbasis: not served
      r[0] = r[1] = r[2] = std::numeric_limits<double>::quiet_NaN();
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
      s.r[j] = s.L[j][0];
      s.kr[j] = s.ka * s.r[j];
    }
  }

  template <class T> void eigTab(const EigSys<T>& s, double dt, bool inf, EigTab<T>& t) {
    using std::exp;
    t.dt = dt;
    t.inf = inf;
    const int nc = s.nc;
    constexpr int ND = 3, NZ = 4;  // node slots: modes 0..2, depot, zero (an infusion)
    Nd<T> n[5];
    T pe[5][5];  // exp[n_a, n_b] for the used pairs, in index order (symmetric)
    for (int j = 0; j < nc; ++j) { n[j].x = s.mu[j] * dt; n[j].e = t.E[j] = exp(n[j].x); pe[j][j] = n[j].e; }
    if (s.oral) {
      n[ND].x = -s.ka * dt;
      n[ND].e = t.Ed = exp(n[ND].x);
      pe[ND][ND] = n[ND].e;
      t.dtEd = dt * t.Ed;
      t.dtPhi = dt * eigPhiE(T(s.ka * dt), t.Ed);
    }
    if (inf) { n[NZ].x = 0.0; n[NZ].e = 1.0; pe[NZ][NZ] = n[NZ].e; }
    for (int i = 0; i < nc; ++i) {
      for (int j = i + 1; j < nc; ++j) pe[i][j] = pe[j][i] = eddE(n[i], n[j]);
      if (s.oral) pe[i][ND] = pe[ND][i] = eddE(n[i], n[ND]);
      if (inf) pe[i][NZ] = pe[NZ][i] = eddE(n[i], n[NZ]);
    }
    const double dt2 = dt * dt;
    for (int i = 0; i < nc; ++i) {
      for (int j = i; j < nc; ++j) t.G[i][j] = t.G[j][i] = dt * pe[i][j];
      if (s.oral) {
        const T gd = dt * pe[i][ND];
        t.KG[i] = s.kr[i] * gd;
        t.RGd[i] = s.r[i] * gd;
        t.KK[i] = s.kr[i] * (dt2 * edd3E(n, pe, i, ND, ND));
        for (int j = i; j < nc; ++j) {
          const T h = dt2 * edd3E(n, pe, i, j, ND);
          t.RHd[i][j] = s.r[j] * h;
          t.RHd[j][i] = s.r[i] * h;
        }
      }
      if (inf) {
        t.RG0[i] = s.r[i] * (dt * pe[i][NZ]);
        for (int j = i; j < nc; ++j) {
          const T h = dt2 * edd3E(n, pe, i, j, NZ);
          t.RH0[i][j] = s.r[j] * h;
          t.RH0[j][i] = s.r[i] * h;
        }
      }
    }
  }

  template <class T> struct EigCache {
    std::vector<double> key;  // dt, negative for the table with the infusion part: the search reads only these
    std::deque<EigTab<T> > tab;  // references stay valid
    size_t last = 0;
    const EigTab<T>& get(const EigSys<T>& s, double dt, bool inf) {
      const double k = inf ? -dt : dt;
      if (last < key.size() && key[last] == k && tab[last].inf == inf) return tab[last];
      for (last = 0; last < key.size(); ++last)
        if (key[last] == k && tab[last].inf == inf) return tab[last];
      key.push_back(k);
      tab.emplace_back();
      eigTab(s, dt, inf, tab.back());
      return tab.back();
    }
  };

  // one interval: amounts (depot cur[0], modes cur[1..]) over dt with the input rate rr = rd + rc.  A depot infusion
  // rd is the shift d~ = d - rd/ka of the depot (d~' = -ka d~, constant input r_j rd into the modes)
  template <int NC, class T> inline void eigStep(const EigSys<T>& s, const EigTab<T>& t, double rr, T *cur) {
    T nz[NC];
    for (int j = 0; j < NC; ++j) {
      nz[j] = t.E[j] * cur[1 + j];
      if (s.oral) nz[j] += t.KG[j] * cur[0];
      if (t.inf) nz[j] += rr * t.RG0[j];
    }
    if (s.oral) cur[0] = t.Ed * cur[0];
    for (int j = 0; j < NC; ++j) cur[1 + j] = nz[j];
  }
  template <int NC, class T> inline void eigAdvance(const EigSys<T>& s, EigCache<T>& ch, T *cur, double dt, double rd,
                                                    double rc) {
    const EigTab<T>& t = ch.get(s, dt, rd != 0.0 || rc != 0.0);
    if (rd == 0.0) { eigStep<NC>(s, t, rc, cur); return; }
    const T sh = rd / s.ka;
    cur[0] -= sh;
    eigStep<NC>(s, t, rd + rc, cur);
    cur[0] += sh;
  }
  template <class T, class A> LCK_FORCE_INLINE void eigDose(const EigSys<T>& s, const A& amt, int cmt, T *cur) {
    if (isZero(amt)) return;
    if (s.oral && cmt == 0) cur[0] += amt;
    else for (int j = 0; j < s.nc; ++j) cur[1 + j] += s.L[j][cmt - s.oral] * amt;
  }
  inline bool hasDrop(const Rec& r) {
    return r.drop[0] != 0.0 || r.drop[1] != 0.0 || r.drop[2] != 0.0 || r.drop[3] != 0.0;
  }
  // remove the dropped share of each physical amount (depot cur[0], modes cur[1..])
  template <int NC, class T> void eigDrop(const EigSys<T>& s, const Rec& r, T *cur) {
    if (s.oral && r.drop[0] != 0.0) cur[0] = cur[0] * (1.0 - r.drop[0]);
    T d[NC];
    for (int c = 0; c < NC; ++c) {
      T y = 0.0;
      for (int j = 0; j < NC; ++j) y += s.V[c][j] * cur[1 + j];
      d[c] = y * r.drop[s.oral + c];
    }
    for (int c = 0; c < NC; ++c) if (r.drop[s.oral + c] != 0.0) eigDose(s, T(-d[c]), s.oral + c, cur);
  }
  // the transpose: the costate of the amounts before the drop
  template <int NC, class T, class C> void eigDropAdj(const EigSys<T>& s, const Rec& r, C *u, C& ud) {
    if (s.oral && r.drop[0] != 0.0) cmsub(ud, ud, T(r.drop[0]));
    C g[NC];  // costate of the physical central amounts
    for (int c = 0; c < NC; ++c) {
      czero(g[c]);
      for (int i = 0; i < NC; ++i) cmadd(g[c], u[i], s.L[i][c]);
    }
    for (int c = 0; c < NC; ++c)
      for (int j = 0; j < NC; ++j) cmsub(u[j], g[c], T(s.V[c][j] * r.drop[s.oral + c]));
  }
  // 1 - exp(x) (negated): em[j] = expm1(mu_j tau), edm = expm1(-ka tau)
  // steady state: y = (I - Phi(tau))^-1 z, diagonal in the modes (depot first: Phi is triangular)
  template <int NC, class T> void eigSsSolve(const EigSys<T>& s, EigCache<T>& ch, double tau, T *cur) {
    const EigTab<T>& t = ch.get(s, tau, false);
    if (s.oral) cur[0] = cur[0] / (-expm1T(T(-s.ka * tau)));
    for (int j = 0; j < NC; ++j) {
      T z = cur[1 + j];
      if (s.oral) z += t.KG[j] * cur[0];
      cur[1 + j] = z / (-expm1T(T(s.mu[j] * tau)));
    }
  }
  // the state at the start of a record: dose, or the steady state of its kind (1 bolus, 2 infusion, 3 infinite)
  template <int NC, class T> void eigStartSs(const EigSys<T>& s, EigCache<T>& ch, const Rec& rc, T *cur) {
    for (int i = 0; i <= NC; ++i) cur[i] = 0.0;
    if (rc.ss == 3) {
      if (s.oral) cur[0] = rc.rd / s.ka;
      for (int j = 0; j < NC; ++j) cur[1 + j] = -(s.r[j] * (rc.rd + rc.rc)) / s.mu[j];
      return;
    }
    if (rc.ss == 1) eigDose(s, rc.amt, rc.cmt, cur);
    else {
      eigAdvance<NC>(s, ch, cur, rc.tinf, rc.rd, rc.rc);
      if (rc.tau > rc.tinf) eigAdvance<NC>(s, ch, cur, rc.tau - rc.tinf, 0.0, 0.0);
    }
    eigSsSolve<NC>(s, ch, rc.tau, cur);
  }
  // ws (rows of S amounts): the steady state alone of a record that carries it (the virtual cycle starts from it)
  template <int NC, class T> void eigStart(const EigSys<T>& s, EigCache<T>& ch, const Rec& rc, T *cur, T *ws) {
    if (hasDrop(rc)) eigDrop<NC>(s, rc, cur);
    if (rc.ss == 0) {
      eigDose(s, rc.amt, rc.cmt, cur);
      for (int c = 0; c < s.oral + NC; ++c) eigDose(s, rc.more[c], c, cur);
      return;
    }
    if (!rc.carry) { eigStartSs<NC>(s, ch, rc, cur); return; }
    eigStartSs<NC>(s, ch, rc, ws);
    for (int i = 0; i <= NC; ++i) cur[i] += ws[i];
  }

  // forward: stage amounts (depot, modes) before each interval, after the dose; yc: central amounts after
  template <int NC, class T> void eigForwardN(const EigSys<T>& s, EigCache<T>& ch, const std::vector<Rec>& R,
                                              std::vector<T>& w, std::vector<T>& ws, std::vector<T> *yc) {
    constexpr int S = NC + 1;
    if (yc) yc->assign(R.size(), T(0.0));
    w.resize(R.size() * S);
    bool carry = false;  // ws is only filled (and read) when a record carries a steady state
    for (const Rec& r : R) carry = carry || (r.carry && r.ss != 0);
    ws.assign(carry ? R.size() * S : 0, T(0.0));
    T cur[S];
    for (int i = 0; i < S; ++i) cur[i] = 0.0;
    for (size_t k = 0; k < R.size(); ++k) {
      const Rec& rc = R[k];
      eigStart<NC>(s, ch, rc, cur, carry ? &ws[k * S] : nullptr);
      for (int i = 0; i < S; ++i) w[k * S + i] = cur[i];
      eigAdvance<NC>(s, ch, cur, rc.dt, rc.rd, rc.rc);
      if (!yc) continue;
      if constexpr (NC < 3) {
        T y = cur[1];
        if (NC > 1) y += cur[2];
        (*yc)[k] = y;
      } else {
        for (int j = 0; j < NC; ++j) (*yc)[k] += s.V[0][j] * cur[1 + j];
      }
    }
  }
  template <class T> void eigForward(const EigSys<T>& s, EigCache<T>& ch, const std::vector<Rec>& R, std::vector<T>& w,
                                    std::vector<T>& ws, std::vector<T> *yc = nullptr) {
    if (s.nc == 1) eigForwardN<1>(s, ch, R, w, ws, yc);
    else if (s.nc == 2) eigForwardN<2>(s, ch, R, w, ws, yc);
    else eigForwardN<3>(s, ch, R, w, ws, yc);
  }

  // the depot of one interval (amount d before it): bar of ka (bka), costate ud before it
  template <int NC, class T, class C> inline void eigDepot(const EigSys<T>& s, const EigTab<T>& t, const T& d,
                                                           const C *u, C& ud, C& bka) {
    C cs;
    cmsub(bka, ud, T(d * t.dtEd));
    for (int j = 0; j < NC; ++j) {
      cmsub(bka, u[j], T(d * t.KK[j]));
      if (j == 0) cmul(cs, u[0], t.RGd[0]);
      else cmadd(cs, u[j], t.RGd[j]);
    }
    cmadd(bka, cs, d);
    cmul(ud, ud, t.Ed);
    cmadd(ud, cs, s.ka);
  }

  // Abar = V^-T M V^T once, then the bars of the micro constants (A's structure)
  template <int NC, class T, class C> void eigMapBars(const EigSys<T>& s, const C (*M)[3], C (*Ab)[3]) {
    C mv[3][3];  // M V^T, once for every row a
    for (int i = 0; i < NC; ++i)
      for (int c = 0; c < NC; ++c) {
        cmul(mv[i][c], M[i][0], s.V[c][0]);
        for (int j = 1; j < NC; ++j) cmadd(mv[i][c], M[i][j], s.V[c][j]);
      }
    for (int a = 0; a < NC; ++a)
      for (int c = 0; c < NC; ++c) {
        cmul(Ab[a][c], mv[0][c], s.L[0][a]);
        for (int i = 1; i < NC; ++i) cmadd(Ab[a][c], mv[i][c], s.L[i][a]);
      }
  }

  template <class T, class C> struct EigRecBar { C dose, lag, start, stop, rc, rd, ssStop; };
  template <int NC, class T, class C> LCK_FORCE_INLINE void eigDot(C& r, const C *u, const T *coef) {
    for (int j = 0; j < NC; ++j) { if (j == 0) cmul(r, u[0], coef[0]); else cmadd(r, u[j], coef[j]); }
  }

  // bars of the rates of one interval and the stop term, from the costate at its end (u, ud); none on an interval
  // without a rate (its table has no infusion part)
  template <int NC, class T, class C> void eigEndBars(const EigSys<T>& s, const EigTab<T>& t, double rd, double rc,
                                                      const C *u, const C& ud, C& rcB, C& rdB, C& stop) {
    C x;
    czero(x);
    if (t.inf) { eigDot<NC>(x, u, t.RG0); cadd(rcB, x); cadd(rdB, x); }
    if (rd == 0.0 && rc == 0.0) return;
    C y;
    eigDot<NC>(y, u, s.r);
    cmadd(stop, y, T(rc));
    cmadd(stop, ud, T(rd));
    if (!s.oral) return;
    cmadd(rdB, ud, t.dtPhi);
    C kg;
    eigDot<NC>(kg, u, t.KG);
    cmadd(rdB, kg, T(-1.0 / s.ka));
  }

  // one interval of the sweep, w the physical amounts at its start: M += u_i (w_j G_ij + ...), the depot, u -> Phi' u
  template <int NC, class T, class C> inline void eigRecord(const EigSys<T>& s, const EigTab<T>& t, double rd,
                                                            double rc, const T *wk, C *u, C& ud, C (*M)[3], C& bka) {
    const bool inf = rd != 0.0 || rc != 0.0;
    const T d0 = rd != 0.0 ? T(wk[0] - rd / s.ka) : wk[0];
    const T kd = s.oral ? T(s.ka * d0) : T(0.0);
    for (int i = 0; i < NC; ++i)
      for (int j = 0; j < NC; ++j) {
        T e = wk[1 + j] * t.G[i][j];
        if (s.oral) e += kd * t.RHd[i][j];
        if (inf) e += (rd + rc) * t.RH0[i][j];
        cmadd(M[i][j], u[i], e);
      }
    const C ue = ud;
    if (s.oral) eigDepot<NC>(s, t, d0, u, ud, bka);
    for (int j = 0; j < NC; ++j) cmul(u[j], u[j], t.E[j]);
    if (rd != 0.0) {  // the shift rd/ka depends on ka: (rd/ka^2)(ud_start - ud_end)
      C df;
      csub(df, ud, ue);
      cmadd(bka, df, T(rd / (s.ka * s.ka)));
    }
  }
  template <int NC, class T, class C> struct EigSweep {
    const EigSys<T>& s;
    EigCache<T>& ch;
    C u[3], ud, M[3][3], bka;
    EigSweep(const EigSys<T>& s_, EigCache<T>& c_) : s(s_), ch(c_) {
      czero(ud); czero(bka);
      for (int i = 0; i < 3; ++i) { czero(u[i]); for (int j = 0; j < 3; ++j) czero(M[i][j]); }
    }
    void zeroU() { czero(ud); for (int i = 0; i < 3; ++i) czero(u[i]); }
    // an interval of length dt from the physical amounts w (virtual or real), with its bars
    void interval(double dt, double rd, double rc, const T *w, EigRecBar<T, C> *b, C *ssStop = nullptr) {
      const EigTab<T>& t = ch.get(s, dt, rd != 0.0 || rc != 0.0);
      if (b) eigEndBars<NC>(s, t, rd, rc, u, ud, b->rc, b->rd, ssStop ? *ssStop : b->stop);
      eigRecord<NC>(s, t, rd, rc, w, u, ud, M, bka);
    }
  };

  // lag of a record that starts in a state s (an ss record: the whole virtual cycle moves with its dose): the interval
  // that follows is shortened, d end / d lag = -Phi (A s + b), with b the input rate of the record
  template <int NC, class T, class C> void eigLagState(const EigSys<T>& s, const Rec& rc, const T *wk, const C *u,
                                                       const C& ud, C& lag) {
    const T d = s.oral ? wk[0] : T(0.0);
    T c[3];
    for (int j = 0; j < NC; ++j) c[j] = -(s.mu[j] * wk[1 + j] + s.kr[j] * d + s.r[j] * rc.rc);
    eigDot<NC>(lag, u, c);
    if (s.oral) cmadd(lag, ud, T(s.ka * d - rc.rd));
  }
  // dose and event-time bars from the costate (u, ud) at the start of a record, after its dose
  template <int NC, class T, class C> void eigStartBars(const EigSys<T>& s, const Rec& rc, const T *wk, const C *u,
                                                        const C& ud, EigRecBar<T, C>& b) {
    C y, yc;
    eigDot<NC>(y, u, s.r);
    const bool dep = s.oral && rc.cmt == 0;
    const int cc = dep ? 0 : rc.cmt - s.oral;  // the dosed central-block compartment
    T col[NC];
    for (int j = 0; j < NC; ++j) col[j] = s.L[j][cc];
    eigDot<NC>(yc, u, col);
    if (dep) b.dose = ud; else b.dose = yc;
    if (rc.ss != 0) eigLagState<NC>(s, rc, wk, u, ud, b.lag);
    else if (rc.amt != 0.0) {  // -u'(A d) for a bolus at a parameter-dependent time
      if (dep) { csub(b.lag, y, ud); cmul(b.lag, b.lag, T(-s.ka * rc.amt)); }
      else {
        T c[3];
        for (int j = 0; j < NC; ++j) c[j] = -(s.mu[j] * col[j]) * rc.amt;
        eigDot<NC>(b.lag, u, c);
      }
    }
    if (rc.rd != 0.0 || rc.rc != 0.0) {
      czero(b.start);
      cmadd(b.start, y, T(-rc.rc));
      cmadd(b.start, ud, T(-rc.rd));
    }
  }

  // the steady-state record: v = (I - Phi')^-1 u, then the virtual cycle with costate v (the carry is cut)
  template <int NC, class T, class C> void eigSsSolveAdj(const EigSys<T>& s, EigCache<T>& ch, double tau, C *u, C& ud) {
    const EigTab<T>& t = ch.get(s, tau, false);
    C acc;
    czero(acc);
    for (int j = 0; j < NC; ++j) {
      cmul(u[j], u[j], T(-1.0 / expm1T(T(s.mu[j] * tau))));
      if (s.oral) cmadd(acc, u[j], t.KG[j]);
    }
    if (s.oral) { cadd(ud, acc); cmul(ud, ud, T(-1.0 / expm1T(T(-s.ka * tau)))); }
  }
  template <int NC, class T, class C> void eigSsInfAdj(const EigSys<T>& s, const Rec& rc, const T *wk,
                                                       EigSweep<NC, T, C>& sw,
                                                       EigRecBar<T, C> *b) {
    for (int i = 0; i < NC; ++i)
      for (int j = 0; j < NC; ++j) cmadd(sw.M[i][j], sw.u[i], T(-wk[1 + j] / s.mu[i]));
    if (s.oral) cmadd(sw.bka, sw.ud, T(-rc.rd / (s.ka * s.ka)));
    if (!b) return;
    T c[3];
    for (int j = 0; j < NC; ++j) c[j] = -s.r[j] / s.mu[j];
    C x;
    eigDot<NC>(x, sw.u, c);
    cadd(b->rc, x);
    cadd(b->rd, x);
    if (s.oral) cmadd(b->rd, sw.ud, T(1.0 / s.ka));
  }
  template <int NC, class T, class C> void eigSsAdj(const Rec& rc, const T *wk, EigSweep<NC, T, C>& sw,
                                                    EigRecBar<T, C> *b) {
    const EigSys<T>& s = sw.s;
    if (rc.ss == 3) { eigSsInfAdj<NC>(s, rc, wk, sw, b); sw.zeroU(); return; }
    eigSsSolveAdj<NC>(s, sw.ch, rc.tau, sw.u, sw.ud);
    if (rc.ss == 1) {
      if (b) { C y; eigDot<NC>(y, sw.u, s.r); b->dose = (s.oral && rc.cmt == 0) ? sw.ud : y; }
      sw.interval(rc.tau, 0.0, 0.0, wk, nullptr);
    } else {
      T wB[NC + 1];
      for (int i = 0; i <= NC; ++i) wB[i] = wk[i];
      eigAdvance<NC>(s, sw.ch, wB, rc.tinf, rc.rd, rc.rc);
      if (rc.tau > rc.tinf) sw.interval(rc.tau - rc.tinf, 0.0, 0.0, wB, nullptr);
      sw.interval(rc.tinf, rc.rd, rc.rc, wk, b, b ? &b->ssStop : nullptr);
    }
    sw.zeroU();
  }

  // backward sweep: seeds sy[k * (NC + 1) + i] = weight on the amount i after record k (i = 0 the depot, 1.. the
  // compartments: central, peripherals); the mode costates are u_j += sum_c V[c][j] sy_c.  Micro bars b.
  // rb (optional): per record the bars of the dose (per unit amount; F bar = dose * amt), of a bolus time (lag),
  // of an infusion start / stop time (the caller picks the records), of the rates rc, rd, and of the ss stop time
  template <int NC, class T, class C> void eigSeed(const EigSys<T>& s, const C *sy, EigSweep<NC, T, C>& sw) {
    for (int j = 0; j < NC; ++j)
      for (int c = 0; c < NC; ++c) cmadd(sw.u[j], sy[1 + c], s.V[c][j]);
    cadd(sw.ud, sy[0]);
  }
  // the steady-state start of a record; a carried one leaves the costate of the amounts it was added to as it is
  template <int NC, class T, class C> void eigSsRecAdj(const Rec& rc, const T *wk, EigSweep<NC, T, C>& sw,
                                                       EigRecBar<T, C> *b) {
    C u0[3], ud0 = sw.ud;
    for (int j = 0; j < 3; ++j) u0[j] = sw.u[j];
    eigSsAdj<NC>(rc, wk, sw, b);
    if (!rc.carry) return;
    for (int j = 0; j < 3; ++j) sw.u[j] = u0[j];
    sw.ud = ud0;
  }
  // seedFn(k, sy): fills the S seeds of record k; barFn(k, bar, lagOn, startOn): takes the bars of record k as soon as
  // it is done (bar.lag only holds a value when lagOn, bar.start when startOn; every other bar is zero-based)
  template <int NC, class T, class C, class SeedFn, class BarFn>
  void eigReverseN(const EigSys<T>& s, EigCache<T>& ch, const std::vector<Rec>& R, const std::vector<T>& w,
                   const std::vector<T>& ws,
                   SeedFn&& seedFn, EigBars<C>& b, BarFn&& barFn) {
    constexpr int S = NC + 1;
    EigSweep<NC, T, C> sw(s, ch);
    C Ab[3][3], sy[S];
    EigRecBar<T, C> bar;
    for (size_t k = R.size(); k-- > 0;) {
      const Rec& rc = R[k];
      seedFn(k, sy);
      eigSeed<NC>(s, sy, sw);
      // a carried steady state: its lag moves only the steady state added, not the amounts it was added to
      const T *wk = rc.ss != 0 && rc.carry ? &ws[k * S] : &w[k * S];
      czero(bar.rc); czero(bar.rd); czero(bar.stop); czero(bar.ssStop);
      sw.interval(rc.dt, rc.rd, rc.rc, &w[k * S], &bar);
      eigStartBars<NC>(s, rc, wk, sw.u, sw.ud, bar);
      if (rc.ss != 0) eigSsRecAdj<NC>(rc, wk, sw, &bar);
      barFn(k, bar, rc.ss != 0 || rc.amt != 0.0, rc.rd != 0.0 || rc.rc != 0.0);
      if (hasDrop(rc)) eigDropAdj<NC>(s, rc, sw.u, sw.ud);
    }
    eigMapBars<NC>(s, sw.M, Ab);
    b.ka = sw.bka;
    cneg(b.k10, Ab[0][0]);
    czero(b.k12); czero(b.k21); czero(b.k13); czero(b.k31);
    if (NC > 1) { csub(b.k12, Ab[1][0], Ab[0][0]); csub(b.k21, Ab[0][1], Ab[1][1]); }
    if (NC > 2) { csub(b.k13, Ab[2][0], Ab[0][0]); csub(b.k31, Ab[0][2], Ab[2][2]); }
  }
  template <class T, class C, class SeedFn, class BarFn>
  void eigReverse(const EigSys<T>& s, EigCache<T>& ch, const std::vector<Rec>& R, const std::vector<T>& w,
                  const std::vector<T>& ws,
                  SeedFn&& seedFn, EigBars<C>& b, BarFn&& barFn) {
    if (s.nc == 1) eigReverseN<1>(s, ch, R, w, ws, seedFn, b, barFn);
    else if (s.nc == 2) eigReverseN<2>(s, ch, R, w, ws, seedFn, b, barFn);
    else eigReverseN<3>(s, ch, R, w, ws, seedFn, b, barFn);
  }

}  // namespace lck
#endif
