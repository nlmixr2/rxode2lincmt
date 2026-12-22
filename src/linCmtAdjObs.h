#ifndef __LINCMTADJOBS_H__
#define __LINCMTADJOBS_H__
// The FOCEi contractions of the central amount A(o) of one subject with fixed doses, in the space of its slots s (the m
// ones that carry an eta), from one forward and one backward run over the tape rows:
//   forward:  g[o][s] = dA(o)/ds,
//   backward: H[s][r] = sum_o wH[o] d2A(o)/ds dr,   p[r] = sum_o sum_s wA[o][s] d2A(o)/ds dr.
// The amounts follow x' = K(s) x + b, so T_s = dx/ds follows T_s' = K T_s + K_s x (forward: x and the T_s, 1 + m
// vectors), and with the plain costates h (seeds wH) and a_s (seeds wA[.][s]) and mu' = -K' mu - sum_s K_s' a_s:
//   H[s][r] = int h'(K_s T_r + K_r T_s + K_sr x),   p[r] = int mu' K_r x + sum_s a_s' (K_r T_s + K_sr x),
// m + 2 vectors backward and no tangent of a costate.  Everything is in the eigenbasis of K at the subject's values,
// which carries no derivative; the integrals over a row are divided differences of exp, smooth at coinciding rates.
// The depot is not a mode (ka may meet a rate): it feeds the modes, c = ka L e_central.
#include "linCmtAdj.h"
#include "linCmtAdjApi.h"

namespace lck {
  // divided differences of nu -> exp(nu dt) at up to 5 of the nodes 0 .. 2 (modes), DEP (-ka), ONE (0: a rate)
  struct ObsTab {
    enum { DEP = 3, ONE = 4, N = 5 };
    double dt = -1.0, nu[N], E[N], f2[N][N], f3[N][N][N];
    // 1 / p!
    static const double *invFact() {
      static const struct T { double f[32]; T() { f[0] = 1.0; for (int p = 1; p < 32; ++p) f[p] = f[p - 1] / p; } } t;
      return t.f;
    }
    // the difference at the nodes i[0 .. k): Taylor at a node when they are close (a repeated node leaves the fewest
    // terms), else from the two of one node less, split at the widest pair
    double dd(const int *i, int k) const {
      int lo = i[0], hi = i[0], c = i[0];
      for (int j = 1; j < k; ++j) {
        if (nu[i[j]] < nu[lo]) lo = i[j];
        if (nu[i[j]] > nu[hi]) hi = i[j];
        for (int l = 0; l < j; ++l) if (i[l] == i[j]) c = i[j];
      }
      if ((nu[hi] - nu[lo]) * dt < 1.0) return series(i, k, c);
      int a[N], b[N], na = 0, nb = 0;
      bool l = false, h = false;
      for (int j = 0; j < k; ++j) {
        if (i[j] == lo && !l) l = true; else a[na++] = i[j];
        if (i[j] == hi && !h) h = true; else b[nb++] = i[j];
      }
      return (low(a, k - 1) - low(b, k - 1)) / (nu[hi] - nu[lo]);
    }
    // sum_p h_p(x) dt^(k-1) / (p + k - 1)!, h_p the complete homogeneous polynomials of the nodes' distances to node c
    double series(const int *i, int k, int c) const {
      const double *f = invFact() + (k - 1);
      double x[N], h[N], v = f[0], big = 0.0, u = 1.0, scale = E[c];
      int r = 0;
      for (int j = 0; j < k; ++j) {
        if (j > 0) scale *= dt;
        if (i[j] == c) continue;
        x[r] = (nu[i[j]] - nu[c]) * dt;
        big = std::max(big, std::fabs(x[r]));
        h[r++] = 1.0;
      }
      for (int p = 1; r > 0 && p < 26; ++p) {
        h[0] *= x[0];
        for (int j = 1; j < r; ++j) h[j] = h[j - 1] + x[j] * h[j];
        v += f[p] * h[r - 1];
        u *= big;
        if (u * f[p] < 1e-18) break;
      }
      return v * scale;
    }
    double low(const int *i, int k) const {
      return k == 1 ? E[i[0]] : (k == 2 ? f2[i[0]][i[1]] : (k == 3 ? f3[i[0]][i[1]][i[2]] : dd(i, k)));
    }
    double f4(int i, int j, int k, int l) const { const int x[] = {i, j, k, l}; return dd(x, 4); }
    double f5(int i, int j, int k, int l, int m) const { const int x[] = {i, j, k, l, m}; return dd(x, 5); }
    // the tables over the nodes in use
    void fill(double dt0, const int *use, int n) {
      dt = dt0;
      for (int a = 0; a < n; ++a) E[use[a]] = std::exp(nu[use[a]] * dt);
      for (int a = 0; a < n; ++a)
        for (int b = 0; b <= a; ++b) {
          const int x[] = {use[a], use[b]};
          f2[x[0]][x[1]] = f2[x[1]][x[0]] = dd(x, 2);
        }
      for (int a = 0; a < n; ++a) for (int b = 0; b <= a; ++b) for (int c = 0; c <= b; ++c) {
        const int i = use[a], j = use[b], k = use[c], x[] = {i, j, k};
        f3[i][j][k] = f3[i][k][j] = f3[j][i][k] = f3[j][k][i] = f3[k][i][j] = f3[k][j][i] = dd(x, 3);
      }
    }
  };
  // convolutions of a row that do not depend on its amounts, for w_j(0) = 1 / d(0) = 1 / the rates of the row
  struct ObsRow {
    const ObsTab *t;
    double rd, rc;
    // [with a mode's amount, the depot's amount]: sources of mode j after one (F) and two (Z) more integrations
    double Fd[3][3], F1[3][3], Zw[3][3][3], Zd[3][3][3], Z1[3][3][3];
    double P1[3][3], Pd[3][3], G1[3], Gd[3], K1[3], Kd[3], Q1[3], Qd[3], D1, DD1, DDD1, DDDd;  // see ObsSweep::row
  };

  // elements that stay allocated between subjects; references stay valid
  template <class T> struct ObsPool {
    std::deque<T> v;
    size_t used = 0;
    T& next() {
      if (used == v.size()) v.emplace_back();
      return v[used++];
    }
  };
  struct ObsScratch {                                   // one per thread
    ObsPool<ObsTab> tab;
    ObsPool<ObsRow> rows;                               // per distinct (dt, rates)
    std::vector<double> g, wA, wH;
  };
  template <int n> struct ObsSweep {                    // n: modes
    enum { D = ObsTab::DEP, U = ObsTab::ONE, M = ADJ_MAXQ };
    struct X { double d, w[3]; };                       // depot and modes of one vector
    struct St { X x, T[M]; };                           // amounts and their slot derivatives
    struct Cs { X h, mu, a[M]; };                       // costates
    const AdjIn& in;
    const std::vector<Rec>& R;
    int m, dl = -1;                                     // slots, the ka lane
    EigSys<double> s;
    Micro<AdjJet2> m2;
    double B[M][3][3], c[3];                            // L K_s V; ka L e_central
    ObsPool<ObsTab>& tab;
    ObsPool<ObsRow>& rows;
    std::vector<St>& st;                                // start of every row
    // accumulators: h with T_r and with x (first and second order), a_s with x, mu and the sum over s
    double HT[M][3][3], HTd[M], Hx[3][3], Hz[3][3][3], Hp[3][3], Hk, Ax[M][3][3], P[3][3], Pk;

    ObsSweep(const AdjIn& i, ObsScratch& w, std::vector<St>& start)
      : in(i), R(*i.rec), m(i.nLane), m2(slotMicro(i)), tab(w.tab), rows(w.rows), st(start) {
      tab.used = rows.used = 0;
      makeEig(adjMicroD(in.ncmt, in.oral, in.trans, in.th), s);
      for (int j = 0; j < n; ++j) c[j] = in.oral ? s.ka * s.L[j][0] : 0.0;
      for (int e = 0; e < m; ++e) {
        const int l = in.lane[e];
        if (in.oral && l == 2 * n) dl = e;
        double K[3][3];
        dK(m2.k10.g_[l], n > 1 ? m2.k12.g_[l] : 0.0, n > 1 ? m2.k21.g_[l] : 0.0, n > 2 ? m2.k13.g_[l] : 0.0,
           n > 2 ? m2.k31.g_[l] : 0.0, K);
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
          B[e][i][j] = 0.0;
          for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) B[e][i][j] += s.L[i][a] * K[a][b] * s.V[b][j];
        }
      }
    }
    // the slot map of the micro constants; clearances and volumes (trans 1) in closed form
    static Micro<AdjJet2> slotMicro(const AdjIn& in) {
      if (in.trans != 1) return adjSlotMicro(in);
      Micro<AdjJet2> r;
      const double *th = in.th;
      auto ratio = [&](int a, int b) {  // th[a] / th[b]
        const double w = 1.0 / th[b];
        AdjJet2 q(th[a] * w);
        q.g_[a] = w; q.g_[b] = -q.v_ * w;
        q.h_[AdjJet2::at(a, b)] = -w * w; q.h_[AdjJet2::at(b, b)] = 2.0 * q.v_ * w * w;
        return q;
      };
      r.ncmt = in.ncmt; r.oral = in.oral;
      r.k10 = ratio(0, 1);
      if (n > 1) { r.k12 = ratio(2, 1); r.k21 = ratio(2, 3); }
      if (n > 2) { r.k13 = ratio(4, 1); r.k31 = ratio(4, 5); }
      return r;
    }
    static void dK(double k10, double k12, double k21, double k13, double k31, double (*K)[3]) {
      K[0][0] = -k10 - k12 - k13; K[0][1] = k21; K[0][2] = k31;
      K[1][0] = k12; K[1][1] = -k21; K[1][2] = 0.0;
      K[2][0] = k13; K[2][1] = 0.0; K[2][2] = -k31;
    }
    const ObsTab& table(double dt, bool one) {
      for (size_t i = 0; i < tab.used; ++i)
        if (tab.v[i].dt == dt && (tab.v[i].E[U] == 1.0) == one) return tab.v[i];
      int use[5], k = 0;
      ObsTab& t = tab.next();
      for (int j = 0; j < n; ++j) { t.nu[j] = s.mu[j]; use[k++] = j; }
      t.E[U] = 0.0; t.nu[D] = -s.ka; t.nu[U] = 0.0;
      if (in.oral) use[k++] = D;
      if (one) use[k++] = U;
      t.fill(dt, use, k);
      return t;
    }
    const ObsRow& row(double dt, double rd, double rc) {
      for (size_t i = 0; i < rows.used; ++i) {
        const ObsRow& r = rows.v[i];
        if (r.t->dt == dt && r.rd == rd && r.rc == rc) return r;
      }
      const ObsTab& t = table(dt, rd != 0.0 || rc != 0.0);
      ObsRow& r = rows.next();
      r = ObsRow();
      r.t = &t; r.rd = rd; r.rc = rc;
      rowModes(t, r);
      if (in.oral) rowDepot(t, r);
      return r;
    }
    // F_ij(dt) = int e^{mu_i (dt - u)} w_j(u) du = f2_ij w_j(0) + Fd_ij d(0) + F1_ij, and Z_ikj: F_kj integrated again
    void rowModes(const ObsTab& t, ObsRow& r) const {
      const bool q = r.rc != 0.0, z = r.rd != 0.0;
      double dD[3][3][3], dU[3][3][3], dDU[3][3][3];  // differences at modes i, k, j and DEP, ONE, both
      for (int i = 0; i < n; ++i) for (int k = 0; k <= i; ++k) for (int j = 0; j <= k; ++j) {
        if (in.oral) sym(dD, i, k, j, t.f4(i, k, j, D));
        if (q) sym(dU, i, k, j, t.f4(i, k, j, U));
        if (z) sym(dDU, i, k, j, t.f5(i, k, j, D, U));
      }
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        const double b = s.L[j][0] * r.rc, e = c[j] * r.rd;
        if (in.oral) r.Fd[i][j] = c[j] * t.f3[i][j][D];
        r.F1[i][j] = (q ? b * t.f3[i][j][U] : 0.0) + (z ? e * t.f4(i, j, D, U) : 0.0);
        for (int k = 0; k < n; ++k) {
          r.Zw[i][k][j] = t.f3[i][k][j];
          if (in.oral) r.Zd[i][k][j] = c[j] * dD[i][k][j];
          r.Z1[i][k][j] = (q ? b * dU[i][k][j] : 0.0) + (z ? e * dDU[i][k][j] : 0.0);
        }
      }
    }
    static void sym(double (*f)[3][3], int i, int j, int k, double v) {
      f[i][j][k] = f[i][k][j] = f[j][i][k] = f[j][k][i] = f[k][i][j] = f[k][j][i] = v;
    }
    // the ka direction: x(0) coefficient [d] and the depot rate's part [1] of
    //   G: mode i (first order), K: depot -> mode i twice, Q: thrice, P_ij: B then ka, D / DD / DDD: the depot itself
    void rowDepot(const ObsTab& t, ObsRow& r) const {
      const double ka = s.ka, rd = r.rd;
      const bool z = rd != 0.0;
      for (int i = 0; i < n; ++i) {
        const double l = s.L[i][0], g2 = t.f3[i][D][D], g2z = z ? rd * t.f4(i, D, D, U) : 0.0;
        r.Gd[i] = l * (t.f2[i][D] - ka * g2);
        r.G1[i] = z ? l * (rd * t.f3[i][D][U] - ka * g2z) : 0.0;
        r.Kd[i] = 2.0 * l * (ka * t.f4(i, D, D, D) - g2);
        r.K1[i] = z ? 2.0 * l * (ka * rd * t.f5(i, D, D, D, U) - g2z) : 0.0;
        for (int j = 0; j < n; ++j) {
          r.Pd[i][j] = s.L[j][0] * (t.f3[i][j][D] - ka * t.f4(i, j, D, D));
          r.P1[i][j] = z ? s.L[j][0] * rd * (t.f4(i, j, D, U) - ka * t.f5(i, j, D, D, U)) : 0.0;
        }
      }
      r.D1 = z ? rd * t.f2[D][U] : 0.0;
      r.DD1 = z ? rd * t.f3[D][D][U] : 0.0;
      r.DDDd = 2.0 * t.f3[D][D][D];
      r.DDD1 = z ? 2.0 * rd * t.f4(D, D, D, U) : 0.0;
    }
    // x over the row (the rates only drive the amounts, not their derivatives)
    void advance(const ObsRow& r, X& x, bool rate) const {
      const ObsTab& t = *r.t;
      for (int i = 0; i < n; ++i) {
        x.w[i] = t.E[i] * x.w[i] + (in.oral ? c[i] * t.f2[i][D] * x.d : 0.0);
        if (!rate) continue;
        if (r.rc != 0.0) x.w[i] += s.L[i][0] * r.rc * t.f2[i][U];
        if (r.rd != 0.0) x.w[i] += c[i] * r.rd * t.f3[i][D][U];
      }
      if (in.oral) x.d = t.E[D] * x.d + (rate ? r.D1 : 0.0);
    }
    void forward(const ObsRow& r, St& y) const {
      const X x = y.x;
      double F[3][3];
      source(r, x, true, F);
      for (int e = 0; e < m; ++e) {
        X& T = y.T[e];
        advance(r, T, false);
        if (e == dl) {
          for (int i = 0; i < n; ++i) T.w[i] += r.Gd[i] * x.d + r.G1[i];
          T.d -= r.t->f2[D][D] * x.d + r.DD1;
        } else {
          for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) T.w[i] += B[e][i][j] * F[i][j];
        }
      }
      advance(r, y.x, true);
    }
    void source(const ObsRow& r, const X& x, bool rate, double (*F)[3]) const {
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
        F[i][j] = r.t->f2[i][j] * x.w[j] + r.Fd[i][j] * x.d + (rate ? r.F1[i][j] : 0.0);
    }
    // u' (d Phi / d ka) x of a row (the rates' part only with the amounts)
    double kaTerm(const ObsRow& r, const X& u, const X& x, bool rate) const {
      double v = -u.d * (r.t->f2[D][D] * x.d + (rate ? r.DD1 : 0.0));
      for (int i = 0; i < n; ++i) v += u.w[i] * (r.Gd[i] * x.d + (rate ? r.G1[i] : 0.0));
      return v;
    }
    double kaTerm2(const ObsRow& r, const X& u, const X& x) const {
      double v = u.d * (r.DDDd * x.d + r.DDD1);
      for (int i = 0; i < n; ++i) v += u.w[i] * (r.Kd[i] * x.d + r.K1[i]);
      return v;
    }
    void back(const ObsRow& r, X& u) const {
      if (in.oral) {
        u.d *= r.t->E[D];
        for (int i = 0; i < n; ++i) u.d += c[i] * r.t->f2[i][D] * u.w[i];
      }
      for (int i = 0; i < n; ++i) u.w[i] *= r.t->E[i];
    }
    // the integrals of one row, from its start y and the costates at its end
    void hTerms(const ObsRow& r, const St& y, const X& h, const double (*F)[3], const double (*PP)[3]) {
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        Hx[i][j] += h.w[i] * F[i][j];
        if (dl >= 0) Hp[i][j] += h.w[i] * PP[i][j];
        for (int k = 0; k < n; ++k)
          Hz[i][k][j] += h.w[i] * (r.Zw[i][k][j] * y.x.w[j] + r.Zd[i][k][j] * y.x.d + r.Z1[i][k][j]);
      }
      for (int e = 0; e < m; ++e) {
        double G[3][3];
        source(r, y.T[e], false, G);
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) HT[e][i][j] += h.w[i] * G[i][j];
        if (dl >= 0) HTd[e] += kaTerm(r, h, y.T[e], false);
      }
      if (dl >= 0) Hk += kaTerm2(r, h, y.x);
    }
    void pTerms(const ObsRow& r, const St& y, const Cs& u, const double (*F)[3], const double (*PP)[3]) {
      double al[3][3] = {{0.0}}, be[3][3][3] = {{{0.0}}}, aT[3][3] = {{0.0}}, aTd[3] = {0.0, 0.0, 0.0};
      for (int e = 0; e < m; ++e) for (int i = 0; i < n; ++i) {
        const double a = u.a[e].w[i];
        aTd[i] += a * y.T[e].d;
        for (int j = 0; j < n; ++j) { Ax[e][i][j] += a * F[i][j]; aT[i][j] += a * y.T[e].w[j]; }
        if (e == dl) continue;
        for (int k = 0; k < n; ++k) {
          al[i][k] += a * B[e][i][k];
          for (int j = 0; j < n; ++j) be[i][k][j] += a * B[e][k][j];
        }
      }
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        P[i][j] += u.mu.w[i] * F[i][j] + aT[i][j] * r.t->f2[i][j] + aTd[i] * r.Fd[i][j];
        if (dl >= 0) { P[i][j] += u.a[dl].w[i] * PP[i][j]; Pk += al[i][j] * PP[i][j]; }
        for (int k = 0; k < n; ++k) {
          const double z = r.Zw[i][k][j] * y.x.w[j] + r.Zd[i][k][j] * y.x.d + r.Z1[i][k][j];
          P[k][j] += al[i][k] * z;
          P[i][k] += be[i][k][j] * z;
        }
      }
      if (dl < 0) return;
      Pk += kaTerm(r, u.mu, y.x, true) + kaTerm2(r, u.a[dl], y.x);
      for (int e = 0; e < m; ++e) Pk += kaTerm(r, u.a[e], y.T[e], false);
    }
    // the costates to the row's start (mu takes K_s' a_s on the way)
    void backAll(const ObsRow& r, Cs& u) const {
      X q = X();
      for (int e = 0; e < m; ++e) {
        const X& a = u.a[e];
        if (e == dl) {
          q.d -= a.d * r.t->f2[D][D];
          for (int i = 0; i < n; ++i) q.d += a.w[i] * r.Gd[i];
        } else {
          for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
            q.w[j] += a.w[i] * B[e][i][j] * r.t->f2[i][j];
            q.d += a.w[i] * B[e][i][j] * r.Fd[i][j];
          }
        }
      }
      back(r, u.h); back(r, u.mu);
      for (int e = 0; e < m; ++e) back(r, u.a[e]);
      u.mu.d += q.d;
      for (int j = 0; j < n; ++j) u.mu.w[j] += q.w[j];
    }
    void reverse(const ObsRow& r, const St& y, Cs& u) {
      double F[3][3], PP[3][3];
      source(r, y.x, true, F);
      for (int i = 0; i < n && dl >= 0; ++i) for (int j = 0; j < n; ++j) PP[i][j] = r.Pd[i][j] * y.x.d + r.P1[i][j];
      hTerms(r, y, u.h, F, PP);
      pTerms(r, y, u, F, PP);
      backAll(r, u);
    }
    void dose(const Rec& k, X& x) const {
      if (in.oral && k.cmt == 0) x.d += k.amt;
      else for (int j = 0; j < n; ++j) x.w[j] += s.L[j][k.cmt - in.oral] * k.amt;
    }

    // ---- steady state: the fixed point of a cycle (1: a bolus every tau; 2: an infusion of tinf every tau) ------------
    // x = Phi x + z:  T = (I - Phi)^-1 (Phi_s x + z_s) forward, u = (I - Phi)^-T u backward, then the cycle's own rows
    int cycle(const Rec& k, const ObsRow **r) {
      if (k.ss == 1) { r[0] = &row(k.tau, 0.0, 0.0); return 1; }
      r[0] = &row(k.tinf, k.rd, k.rc);
      if (!(k.tau > k.tinf)) return 1;
      r[1] = &row(k.tau - k.tinf, 0.0, 0.0);
      return 2;
    }
    void close(double tau, X& x) {
      const ObsTab& t = table(tau, false);
      if (in.oral) x.d /= -std::expm1(-s.ka * tau);
      for (int i = 0; i < n; ++i)
        x.w[i] = (x.w[i] + (in.oral ? c[i] * t.f2[i][D] * x.d : 0.0)) / -std::expm1(s.mu[i] * tau);
    }
    void closeAdj(double tau, X& u) {
      const ObsTab& t = table(tau, false);
      for (int i = 0; i < n; ++i) {
        u.w[i] /= -std::expm1(s.mu[i] * tau);
        if (in.oral) u.d += c[i] * t.f2[i][D] * u.w[i];
      }
      if (in.oral) u.d /= -std::expm1(-s.ka * tau);
    }
    // the steady state y of record k; at[]: the state at the start of the cycle's rows
    void ssForward(const Rec& k, St& y, St *at) {
      if (k.ss == 3) { ssInfinite(k, y); return; }
      const ObsRow *r[2];
      const int nr = cycle(k, r);
      y = St();
      for (int pass = 0; pass < 3; ++pass) {  // the amounts, their derivatives, the states on the way
        St z = y;
        if (k.ss == 1 && pass == 0) dose(k, z.x);
        for (int i = 0; i < nr && !(k.ss == 1 && pass == 0); ++i) { at[i] = z; forward(*r[i], z); }
        if (pass == 0) { y.x = z.x; close(k.tau, y.x); }
        if (pass == 1) for (int e = 0; e < m; ++e) { y.T[e] = z.T[e]; close(k.tau, y.T[e]); }
      }
    }
    void ssReverse(const Rec& k, const St *at, const St& y, Cs& u) {
      if (k.ss == 3) { ssInfiniteAdj(k, y, u); return; }
      const ObsRow *r[2];
      const int nr = cycle(k, r);
      closeAdj(k.tau, u.h);
      for (int e = 0; e < m; ++e) closeAdj(k.tau, u.a[e]);
      Cs v = u;  // what the a_s give mu over the cycle
      v.mu = X();
      for (int i = nr; i-- > 0;) backAll(*r[i], v);
      u.mu.d += v.mu.d;
      for (int j = 0; j < n; ++j) u.mu.w[j] += v.mu.w[j];
      closeAdj(k.tau, u.mu);
      for (int i = nr; i-- > 0;) reverse(*r[i], at[i], u);
      u = Cs();  // nothing before the record reaches it
    }
    // an infinite infusion: 0 = K x + b
    void ssInfinite(const Rec& k, St& y) const {
      const double ka = s.ka;
      y = St();
      if (in.oral) y.x.d = k.rd / ka;
      for (int j = 0; j < n; ++j) y.x.w[j] = -s.L[j][0] * (k.rd + k.rc) / s.mu[j];
      for (int e = 0; e < m; ++e) {
        if (e == dl) { y.T[e].d = -y.x.d / ka; continue; }  // the flow out of the depot stays rd
        for (int i = 0; i < n; ++i) {
          double v = 0.0;
          for (int j = 0; j < n; ++j) v += B[e][i][j] * y.x.w[j];
          y.T[e].w[i] = -v / s.mu[i];
        }
      }
    }
    void ssInfiniteAdj(const Rec&, const St& y, Cs& u) {
      auto inv = [&](X& v) {  // -K^-T v
        for (int i = 0; i < n; ++i) v.w[i] /= -s.mu[i];
        if (!in.oral) return;
        for (int i = 0; i < n; ++i) v.d += c[i] * v.w[i];
        v.d /= s.ka;
      };
      auto ka1 = [&](const X& v, const X& x) {
        double q = -v.d;
        for (int i = 0; i < n; ++i) q += s.L[i][0] * v.w[i];
        return q * x.d;
      };
      inv(u.h);
      for (int e = 0; e < m; ++e) inv(u.a[e]);
      for (int e = 0; e < m; ++e) {
        if (e == dl) u.mu.d += ka1(u.a[e], X{1.0, {0.0, 0.0, 0.0}});
        else for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) u.mu.w[j] += u.a[e].w[i] * B[e][i][j];
      }
      inv(u.mu);
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        Hx[i][j] += u.h.w[i] * y.x.w[j];
        P[i][j] += u.mu.w[i] * y.x.w[j];
        for (int e = 0; e < m; ++e) {
          HT[e][i][j] += u.h.w[i] * y.T[e].w[j];
          Ax[e][i][j] += u.a[e].w[i] * y.x.w[j];
          P[i][j] += u.a[e].w[i] * y.T[e].w[j];
        }
      }
      if (dl >= 0) {
        Pk += ka1(u.mu, y.x);
        for (int e = 0; e < m; ++e) { HTd[e] += ka1(u.h, y.T[e]); Pk += ka1(u.a[e], y.T[e]); }
      }
      u = Cs();
    }

    // ---- the two runs ---------------------------------------------------------------------------------------------
    std::vector<St> cyc;                                // [record of kind 1 or 2][2]
    void run(const std::vector<int>& at, double *g) {
      St y = St();
      size_t o = 0;
      st.resize(R.size());
      for (size_t k = 0; k < R.size(); ++k) {
        if (R[k].ss == 0) { if (R[k].amt != 0.0) dose(R[k], y.x); }
        else { St a[2]; ssForward(R[k], y, a); cyc.push_back(a[0]); cyc.push_back(a[1]); }
        st[k] = y;
        forward(row(R[k].dt, R[k].rd, R[k].rc), y);
        for (; o < at.size() && at[o] <= (int)k; ++o)
          for (int e = 0; e < m; ++e) {
            double v = 0.0;
            for (int j = 0; j < n; ++j) v += s.V[0][j] * y.T[e].w[j];
            g[o * m + e] = at[o] < 0 ? 0.0 : v;
          }
      }
    }
    void sweep(const std::vector<int>& at, const double *wH, const double *wA, double *H, double *p) {
      Cs u = Cs();
      size_t o = at.size(), q = cyc.size();
      zero();
      for (size_t k = R.size(); k-- > 0;) {
        for (; o > 0 && at[o - 1] == (int)k; --o)
          for (int j = 0; j < n; ++j) {
            u.h.w[j] += s.V[0][j] * wH[o - 1];
            for (int e = 0; e < m; ++e) u.a[e].w[j] += s.V[0][j] * wA[(o - 1) * m + e];
          }
        reverse(row(R[k].dt, R[k].rd, R[k].rc), st[k], u);
        if (R[k].ss != 0) { q -= 2; ssReverse(R[k], &cyc[q], st[k], u); }
      }
      collect(H, p);
    }
    void zero() {
      std::fill(&HT[0][0][0], &HT[0][0][0] + M * 9, 0.0); std::fill(HTd, HTd + M, 0.0);
      std::fill(&Hx[0][0], &Hx[0][0] + 9, 0.0); std::fill(&Hz[0][0][0], &Hz[0][0][0] + 27, 0.0);
      std::fill(&Hp[0][0], &Hp[0][0] + 9, 0.0); std::fill(&Ax[0][0][0], &Ax[0][0][0] + M * 9, 0.0);
      std::fill(&P[0][0], &P[0][0] + 9, 0.0);
      Hk = Pk = 0.0;
    }
    // sum_ij (L K_sr V)_ij Y_ij for all slots r: Y onto the micro constants, then their second derivatives
    void second(const double (*Y)[3], int e, double *out) const {
      double T[3][3] = {{0.0}}, A[3][3] = {{0.0}};
      for (int i = 0; i < n; ++i) for (int b = 0; b < n; ++b)
        for (int j = 0; j < n; ++j) T[i][b] += Y[i][j] * s.V[b][j];
      for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b)
        for (int i = 0; i < n; ++i) A[a][b] += s.L[i][a] * T[i][b];
      for (int r = 0; r < m; ++r) {
        const int q = AdjJet2::at(in.lane[e], in.lane[r]);
        double v = -A[0][0] * m2.k10.h_[q];
        if (n > 1) v += (A[1][0] - A[0][0]) * m2.k12.h_[q] + (A[0][1] - A[1][1]) * m2.k21.h_[q];
        if (n > 2) v += (A[2][0] - A[0][0]) * m2.k13.h_[q] + (A[0][2] - A[2][2]) * m2.k31.h_[q];
        out[r] += v;
      }
    }
    static double dot(const double (*a)[3], const double (*b)[3]) {
      double v = 0.0;
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) v += a[i][j] * b[i][j];
      return v;
    }
    // K_s applied inside a row and K_r before it (the other order is the transpose)
    double inRow(int e, int r) const {
      if (e == dl) return r == dl ? 0.5 * Hk : 0.0;
      if (r == dl) return dot(B[e], Hp);
      double v = 0.0;
      for (int i = 0; i < n; ++i) for (int k = 0; k < n; ++k)
        for (int j = 0; j < n; ++j) v += B[e][i][k] * B[r][k][j] * Hz[i][k][j];
      return v;
    }
    void collect(double *H, double *p) const {
      std::fill(H, H + m * m, 0.0); std::fill(p, p + m, 0.0);
      for (int e = 0; e < m; ++e) {
        second(Hx, e, H + e * m);
        second(Ax[e], e, p);
        for (int r = 0; r < m; ++r) {
          const double v = (e == dl ? HTd[r] : dot(B[e], HT[r])) + inRow(e, r);
          H[e * m + r] += v; H[r * m + e] += v;
        }
        p[e] += e == dl ? Pk : dot(B[e], P);
      }
    }
  };
}  // namespace lck
#endif
