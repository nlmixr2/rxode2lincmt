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
// The number type Num is double, and double-double for a subject whose rates nearly coincide (linCmtDd.h).
// The depot is not a mode (ka may meet a rate): it feeds the modes, c = ka L e_central.
#include "linCmtAdj.h"
#include "linCmtAdjApi.h"
#include "linCmtDd.h"
#include <algorithm>
#include <deque>

namespace lck {
  // Divided differences of nu -> exp(nu dt) at up to 5 of the nodes 0 .. 2 (modes), DEP (-ka), ONE (0: a rate).
  // With the nodes in ascending order (ONE is the highest unless a mode grows) a difference is a multiset of
  // positions.  Its two parts are
  // the multiset without its first and without its last one: the same for every subject and row, so DdSets has them.
  struct DdSets {
    enum { N = 5 };
    struct Set { unsigned char at[N], lo, hi, head, tail, mid, bits; };  // head, tail: ids of one node less
    Set set[N + 1][126];                                  // [size][id]; those of the first p nodes come first
    unsigned char id2[N][N], id3[N][N][N], id4[N][N][N][N], id5[N][N][N][N][N];
    int count[N + 1][N + 1];                              // [size][nodes]
    double fact[32];                                      // 1 / p!
    unsigned char& id(int k, const unsigned char *x) {
      if (k == 2) return id2[x[0]][x[1]];
      if (k == 3) return id3[x[0]][x[1]][x[2]];
      return k == 4 ? id4[x[0]][x[1]][x[2]][x[3]] : id5[x[0]][x[1]][x[2]][x[3]][x[4]];
    }
    void number(int k, int i) {  // set i of size k: its parts, its most frequent node, and its id under every order
      Set& s = set[k][i];
      unsigned char x[N];
      std::copy(s.at, s.at + k, x);
      s.lo = x[0]; s.hi = x[k - 1]; s.bits = 0;
      for (int j = 0, most = 0; j < k; ++j) {
        const int c = (int)std::count(x, x + k, x[j]);
        if (c > most) { most = c; s.mid = x[j]; }
        s.bits |= 1 << x[j];
      }
      s.head = k == 2 ? x[0] : id(k - 1, x);
      s.tail = k == 2 ? x[1] : id(k - 1, x + 1);
      do id(k, x) = (unsigned char)i; while (std::next_permutation(x, x + k));
    }
    DdSets() {
      fact[0] = 1.0;
      for (int p = 1; p < 32; ++p) fact[p] = fact[p - 1] / p;
      for (int j = 0; j < N; ++j) set[1][j].at[0] = (unsigned char)j;
      for (int k = 2; k <= N; ++k) {
        int i = 0;
        for (int h = 0; h < N; ++h) {
          count[k][h] = i;                                // the sets of the nodes below h
          for (int l = 0; l < (k == 2 ? N : count[k - 1][N]) && set[k - 1][l].at[k - 2] <= h; ++l, ++i) {
            std::copy(set[k - 1][l].at, set[k - 1][l].at + k - 1, set[k][i].at);
            set[k][i].at[k - 1] = (unsigned char)h;
          }
        }
        count[k][N] = i;
        for (int j = 0; j < i; ++j) number(k, j);
      }
    }
    static const DdSets& get() { static const DdSets t; return t; }
  };
  template <class Num> struct ObsNodes {                                       // of one subject
    enum { DEP = 3, ONE = 4, N = DdSets::N };
    int n = 0, use[N], pos[N];                            // nodes in use (ONE is the last), the position of each
    Num x[N], inv[N][N];                               // ascending; 1 / (x_i - x_j) for i > j
    void add(int node, Num nu) {
      int j = n++;
      for (; j > 0 && x[j - 1] > nu; --j) { x[j] = x[j - 1]; use[j] = use[j - 1]; }
      x[j] = nu; use[j] = node;
      for (int i = 0; i < n; ++i) pos[use[i]] = i;
    }
    void fill(int modes, const Num *mu, bool oral, Num ka) {
      for (int j = 0; j < modes; ++j) add(j, mu[j]);
      if (oral) add(DEP, -ka);
      add(ONE, 0.0);
      for (int i = 1; i < n; ++i) for (int j = 0; j < i; ++j) inv[i][j] = 1.0 / (x[i] - x[j]);
    }
    int bit(int node) const {
      for (int i = 0; i < n; ++i) if (use[i] == node) return 1 << i;
      return 0;
    }
  };
  template <class Num> struct ObsTab {
    enum { DEP = ObsNodes<Num>::DEP, ONE = ObsNodes<Num>::ONE, N = DdSets::N };
    const DdSets *T;
    const int *pos;
    Num E[N], f2[N][N];                                // by node
    Num v[N + 1][126];                                 // [size][set]
    // the differences at up to `size` nodes, ONE among them only when asked; a set of four or five that no row reads
    // (four: neither DEP nor ONE in it, five: not both) is left out
    void fill(const ObsNodes<Num>& nodes, double dt, bool one, int size) {
      const Num *x = nodes.x;
      const int nn = nodes.n - (one || nodes.use[nodes.n - 1] != ONE ? 0 : 1);  // ONE is below a growing mode
      const int both = nodes.bit(DEP) | nodes.bit(ONE);
      T = &DdSets::get(); pos = nodes.pos;
      for (int i = 0; i < nn; ++i) E[nodes.use[i]] = v[1][i] = Real<Num>::exp(x[i] * dt);
      Num pw = 1.0;                                    // dt^(k-1) / (k-1)!
      for (int k = 2; k <= size; ++k) {
        pw *= dt / (k - 1);
        for (int i = 0; i < T->count[k][nn]; ++i) {
          const DdSets::Set& s = T->set[k][i];
          if ((k == 4 && !(s.bits & both)) || (k == 5 && (s.bits & both) != both)) continue;
          v[k][i] = s.lo == s.hi ? v[1][s.lo] * pw : apart(nodes, s, k, dt);
        }
      }
      for (int i = 0; i < nn; ++i) for (int j = 0; j < nn; ++j) f2[nodes.use[i]][nodes.use[j]] = v[2][T->id2[i][j]];
    }
    Num apart(const ObsNodes<Num>& nodes, const DdSets::Set& s, int k, double dt) const {
      if (val(nodes.x[s.hi] - nodes.x[s.lo]) * dt < 0.3) return series(s, k, nodes.x, dt);
      return (v[k - 1][s.tail] - v[k - 1][s.head]) * nodes.inv[s.hi][s.lo];
    }
    // close nodes: sum_p h_p(y) dt^(k-1) / (p + k - 1)!, h_p the complete homogeneous polynomials of the distances y to
    // the most frequent node
    Num series(const DdSets::Set& s, int k, const Num *x, double dt) const {
      const Num *f = Real<Num>::fact(*T) + (k - 1);
      double big = 0.0, u = 1.0;
      Num y[N], h[N], r = f[0], scale = v[1][s.mid];
      int m = 0;
      for (int j = 0; j < k; ++j) {
        if (j > 0) scale *= dt;
        if (s.at[j] == s.mid) continue;
        y[m] = (x[s.at[j]] - x[s.mid]) * dt;
        big = std::max(big, std::fabs(val(y[m])));
        h[m++] = 1.0;
      }
      for (int p = 1; m > 0 && p < 26; ++p) {
        h[0] *= y[0];
        for (int j = 1; j < m; ++j) h[j] = h[j - 1] + y[j] * h[j];
        r += f[p] * h[m - 1];
        u *= big;
        if (u * val(f[p]) < Real<Num>::tiny) break;
      }
      return r * scale;
    }
    Num f3(int i, int j, int k) const { return v[3][T->id3[pos[i]][pos[j]][pos[k]]]; }
    Num f4(int i, int j, int k, int l) const {
      return v[4][T->id4[pos[i]][pos[j]][pos[k]][pos[l]]];
    }
    Num f5(int i, int j, int k, int l, int m) const {
      return v[5][T->id5[pos[i]][pos[j]][pos[k]][pos[l]][pos[m]]];
    }
  };
  // convolutions of a row that do not depend on its amounts, for w_j(0) = 1 / d(0) = 1 / the rates of the row
  template <class Num> struct ObsRow {
    const ObsTab<Num> *t;
    double dt, rd, rc;
    // [the depot's amount, the rates]: the source of mode j after one more integration
    Num Fd[3][3], F1[3][3];
    Num P1[3][3], Pd[3][3], G1[3], Gd[3], K1[3], Kd[3], Q1[3], Qd[3], D1, DD1, DDD1, DDDd;  // see ObsSweep::row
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
  template <class Num> struct ObsScratch {                                   // one per thread
    ObsPool<ObsTab<Num> > tab;
    ObsPool<ObsRow<Num> > rows;                               // per distinct (dt, rates)
    std::vector<double> g, wA, wH;
  };
  template <int n, class Num = double> struct ObsSweep {                    // n: modes
    using Tab = ObsTab<Num>;
    using Row = ObsRow<Num>;
    enum { D = Tab::DEP, U = Tab::ONE, M = ADJ_MAXQ };
    struct X { Num d, w[3]; };                       // depot and modes of one vector
    struct St { X x, T[M]; };                           // amounts and their slot derivatives
    struct Cs { X h, mu, a[M]; };                       // costates
    const AdjIn& in;
    const std::vector<Rec>& R;
    int m, dl = -1;                                     // slots, the ka lane
    EigSys<Num> s;
    ObsNodes<Num> nodes;
    Micro<AdjJet2> m2;
    Num B[M][3][3], c[3];                            // L K_s V; ka L e_central
    ObsPool<Tab>& tab;
    ObsPool<Row>& rows;
    std::vector<St>& st;                                // start of every row
    // accumulators: h with T_r and with x (first and second order), a_s with x, mu and the sum over s
    Num HT[M][3][3], HTd[M], Hx[3][3], Hz[3][3][3], Hp[3][3], Hk, Ax[M][3][3], P[3][3], Pk;

    ObsSweep(const AdjIn& i, const EigSys<double>& eig, ObsScratch<Num>& w, std::vector<St>& start)
      : in(i), R(*i.rec), m(i.nLane), m2(slotMicro(i)), tab(w.tab), rows(w.rows), st(start) {
      tab.used = rows.used = 0;
      sweepEig(eig, s);
      for (int j = 0; j < n; ++j) c[j] = in.oral ? s.ka * s.L[j][0] : 0.0;
      nodes.fill(n, s.mu, in.oral, s.ka);
      for (int e = 0; e < m; ++e) {
        const int l = in.lane[e];
        if (in.oral && l == 2 * n) dl = e;
        Num K[3][3];
        dK(m2.k10.g_[l], n > 1 ? m2.k12.g_[l] : 0.0, n > 1 ? m2.k21.g_[l] : 0.0, n > 2 ? m2.k13.g_[l] : 0.0,
           n > 2 ? m2.k31.g_[l] : 0.0, K);
        toModes(K, B[e]);
      }
    }
    void toModes(const Num (*K)[3], Num (*Y)[3]) const {  // L K V
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        Y[i][j] = 0.0;
        for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) Y[i][j] += s.L[i][a] * K[a][b] * s.V[b][j];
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
    static void dK(double k10, double k12, double k21, double k13, double k31, Num (*K)[3]) {
      K[0][0] = -k10 - k12 - k13; K[0][1] = k21; K[0][2] = k31;
      K[1][0] = k12; K[1][1] = -k21; K[1][2] = 0.0;
      K[2][0] = k13; K[2][1] = 0.0; K[2][2] = -k31;
    }
    const Row& row(double dt, double rd, double rc) {
      for (size_t i = 0; i < rows.used; ++i) {
        const Row& r = rows.v[i];
        if (r.dt == dt && r.rd == rd && r.rc == rc) return r;
      }
      Tab& t = tab.next();
      Row& r = rows.next();
      t.fill(nodes, dt, rd != 0.0 || rc != 0.0, 3 + (in.oral || rc != 0.0) + (rd != 0.0));
      r = Row();
      r.t = &t; r.dt = dt; r.rd = rd; r.rc = rc;
      rowModes(t, r);
      if (in.oral) rowDepot(t, r);
      return r;
    }
    // F_ij(dt) = int e^{mu_i (dt - u)} w_j(u) du = f2_ij w_j(0) + Fd_ij d(0) + F1_ij
    void rowModes(const Tab& t, Row& r) const {
      const bool q = r.rc != 0.0, z = r.rd != 0.0;
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        if (in.oral) r.Fd[i][j] = c[j] * t.f3(i, j, D);
        r.F1[i][j] = (q ? s.L[j][0] * r.rc * t.f3(i, j, U) : 0.0) + (z ? c[j] * r.rd * t.f4(i, j, D, U) : 0.0);
      }
    }
    // Z_ikj: F_kj integrated again, for the amounts x at the row's start
    void source2(const Row& r, const X& x, Num (*Z)[3][3]) const {
      const Tab& t = *r.t;
      const bool q = r.rc != 0.0, z = r.rd != 0.0;
      auto put = [&](int i, int k, int j, Num w, Num e) { Z[i][k][j] = Z[k][i][j] = w * x.w[j] + e * c[j]; };
      for (int i = 0; i < n; ++i) for (int k = 0; k <= i; ++k) for (int j = 0; j <= k; ++j) {
        const Num w = t.f3(i, k, j), u = q ? r.rc * t.f4(i, k, j, U) : 0.0;
        const Num e = (in.oral ? x.d * t.f4(i, k, j, D) : 0.0) + (z ? r.rd * t.f5(i, k, j, D, U) : 0.0);
        put(i, k, j, w, e); put(i, j, k, w, e); put(k, j, i, w, e);
        if (!q) continue;
        Z[i][k][j] = Z[k][i][j] = Z[i][k][j] + u * s.L[j][0];
        if (j != k) Z[i][j][k] = Z[j][i][k] = Z[i][j][k] + u * s.L[k][0];
        if (i != k) Z[k][j][i] = Z[j][k][i] = Z[k][j][i] + u * s.L[i][0];
      }
    }
    // the ka direction: x(0) coefficient [d] and the depot rate's part [1] of
    //   G: mode i (first order), K: depot -> mode i twice, Q: thrice, P_ij: B then ka, D / DD / DDD: the depot itself
    void rowDepot(const Tab& t, Row& r) const {
      const Num ka = s.ka;
      const double rd = r.rd;
      const bool z = rd != 0.0;
      for (int i = 0; i < n; ++i) {
        const Num l = s.L[i][0], g2 = t.f3(i, D, D), g2z = z ? rd * t.f4(i, D, D, U) : 0.0;
        r.Gd[i] = l * (t.f2[i][D] - ka * g2);
        r.G1[i] = z ? l * (rd * t.f3(i, D, U) - ka * g2z) : 0.0;
        r.Kd[i] = 2.0 * l * (ka * t.f4(i, D, D, D) - g2);
        r.K1[i] = z ? 2.0 * l * (ka * rd * t.f5(i, D, D, D, U) - g2z) : 0.0;
        for (int j = 0; j < n; ++j) {
          r.Pd[i][j] = s.L[j][0] * (t.f3(i, j, D) - ka * t.f4(i, j, D, D));
          r.P1[i][j] = z ? s.L[j][0] * rd * (t.f4(i, j, D, U) - ka * t.f5(i, j, D, D, U)) : 0.0;
        }
      }
      r.D1 = z ? rd * t.f2[D][U] : 0.0;
      r.DD1 = z ? rd * t.f3(D, D, U) : 0.0;
      r.DDDd = 2.0 * t.f3(D, D, D);
      r.DDD1 = z ? 2.0 * rd * t.f4(D, D, D, U) : 0.0;
    }
    // x over the row (the rates only drive the amounts, not their derivatives)
    void advance(const Row& r, X& x, bool rate) const {
      const Tab& t = *r.t;
      for (int i = 0; i < n; ++i) {
        x.w[i] = t.E[i] * x.w[i] + (in.oral ? c[i] * t.f2[i][D] * x.d : 0.0);
        if (!rate) continue;
        if (r.rc != 0.0) x.w[i] += s.L[i][0] * r.rc * t.f2[i][U];
        if (r.rd != 0.0) x.w[i] += c[i] * r.rd * t.f3(i, D, U);
      }
      if (in.oral) x.d = t.E[D] * x.d + (rate ? r.D1 : 0.0);
    }
    void forward(const Row& r, St& y) const {
      const X x = y.x;
      Num F[3][3];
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
    void source(const Row& r, const X& x, bool rate, Num (*F)[3]) const {
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
        F[i][j] = r.t->f2[i][j] * x.w[j] + r.Fd[i][j] * x.d + (rate ? r.F1[i][j] : 0.0);
    }
    // u' (d Phi / d ka) x of a row (the rates' part only with the amounts)
    Num kaTerm(const Row& r, const X& u, const X& x, bool rate) const {
      Num v = -u.d * (r.t->f2[D][D] * x.d + (rate ? r.DD1 : 0.0));
      for (int i = 0; i < n; ++i) v += u.w[i] * (r.Gd[i] * x.d + (rate ? r.G1[i] : 0.0));
      return v;
    }
    Num kaTerm2(const Row& r, const X& u, const X& x) const {
      Num v = u.d * (r.DDDd * x.d + r.DDD1);
      for (int i = 0; i < n; ++i) v += u.w[i] * (r.Kd[i] * x.d + r.K1[i]);
      return v;
    }
    void back(const Row& r, X& u) const {
      if (in.oral) {
        u.d *= r.t->E[D];
        for (int i = 0; i < n; ++i) u.d += c[i] * r.t->f2[i][D] * u.w[i];
      }
      for (int i = 0; i < n; ++i) u.w[i] *= r.t->E[i];
    }
    // the integrals of one row, from its start y and the costates at its end
    void hTerms(const Row& r, const St& y, const X& h, const Num (*F)[3], const Num (*Z)[3][3],
                const Num (*PP)[3]) {
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        Hx[i][j] += h.w[i] * F[i][j];
        if (dl >= 0) Hp[i][j] += h.w[i] * PP[i][j];
        for (int k = 0; k < n; ++k) Hz[i][k][j] += h.w[i] * Z[i][k][j];
      }
      for (int e = 0; e < m; ++e) {
        Num G[3][3];
        source(r, y.T[e], false, G);
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) HT[e][i][j] += h.w[i] * G[i][j];
        if (dl >= 0) HTd[e] += kaTerm(r, h, y.T[e], false);
      }
      if (dl >= 0) Hk += kaTerm2(r, h, y.x);
    }
    void pTerms(const Row& r, const St& y, const Cs& u, const Num (*F)[3], const Num (*Z)[3][3],
                const Num (*PP)[3]) {
      Num al[3][3] = {{0.0}}, be[3][3][3] = {{{0.0}}}, aT[3][3] = {{0.0}}, aTd[3] = {0.0, 0.0, 0.0};
      for (int e = 0; e < m; ++e) for (int i = 0; i < n; ++i) {
        const Num a = u.a[e].w[i];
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
          P[k][j] += al[i][k] * Z[i][k][j];
          P[i][k] += be[i][k][j] * Z[i][k][j];
        }
      }
      if (dl < 0) return;
      Pk += kaTerm(r, u.mu, y.x, true) + kaTerm2(r, u.a[dl], y.x);
      for (int e = 0; e < m; ++e) Pk += kaTerm(r, u.a[e], y.T[e], false);
    }
    // the costates to the row's start (mu takes K_s' a_s on the way)
    void backAll(const Row& r, Cs& u) const {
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
    void reverse(const Row& r, const St& y, Cs& u) {
      Num F[3][3], Z[3][3][3], PP[3][3];
      source(r, y.x, true, F);
      source2(r, y.x, Z);
      for (int i = 0; i < n && dl >= 0; ++i) for (int j = 0; j < n; ++j) PP[i][j] = r.Pd[i][j] * y.x.d + r.P1[i][j];
      hTerms(r, y, u.h, F, Z, PP);
      pTerms(r, y, u, F, Z, PP);
      backAll(r, u);
    }
    void dose(const Rec& k, X& x) const {
      add1(k.amt, k.cmt, x);
      for (int i = 0; i < in.oral + n; ++i) if (k.more[i] != 0.0) add1(k.more[i], i, x);
    }
    void add1(double amt, int cmt, X& x) const {
      if (in.oral && cmt == 0) x.d += amt;
      else for (int j = 0; j < n; ++j) x.w[j] += s.L[j][cmt - in.oral] * amt;
    }

    // ---- records that remove a share of an amount (reset, replace, multiply, compartment off) ----------------------
    // x+ = D x- with D = L diag(1 - drop) V in the eigenbasis, which carries no derivative: the same map of every
    // T_s, and its transpose of every costate
    void drop(const Rec& k, X& x) const {
      if (in.oral) x.d *= 1.0 - k.drop[0];
      Num y[3];
      for (int c = 0; c < n; ++c) {
        y[c] = 0.0;
        for (int j = 0; j < n; ++j) y[c] += s.V[c][j] * x.w[j];
        y[c] *= k.drop[in.oral + c];
      }
      for (int j = 0; j < n; ++j) for (int c = 0; c < n; ++c) x.w[j] -= s.L[j][c] * y[c];
    }
    void dropAdj(const Rec& k, X& u) const {
      if (in.oral) u.d *= 1.0 - k.drop[0];
      Num g[3];
      for (int c = 0; c < n; ++c) {
        g[c] = 0.0;
        for (int i = 0; i < n; ++i) g[c] += s.L[i][c] * u.w[i];
        g[c] *= k.drop[in.oral + c];
      }
      for (int j = 0; j < n; ++j) for (int c = 0; c < n; ++c) u.w[j] -= s.V[c][j] * g[c];
    }

    // ---- steady state: the fixed point of a cycle (1: a bolus every tau; 2: an infusion of tinf every tau) ----------
    // x = Phi x + z:  T = (I - Phi)^-1 (Phi_s x + z_s) forward, u = (I - Phi)^-T u backward, then the cycle's own rows
    int cycle(const Rec& k, const Row **r) {
      if (k.ss == 1) { r[0] = &row(k.tau, 0.0, 0.0); return 1; }
      r[0] = &row(k.tinf, k.rd, k.rc);
      if (!(k.tau > k.tinf)) return 1;
      r[1] = &row(k.tau - k.tinf, 0.0, 0.0);
      return 2;
    }
    // a / b for the mode of a rate b.  A rate of 0 is a compartment without exchange: it is empty at steady state, and
    // so are its derivatives and costates (lane), as in the forward solve.  Amounts that feed it have no steady state
    static Num over(const Num& a, const Num& b, bool lane = true) {
      return val(b) == 0.0 && (lane ? std::isfinite(val(a)) : val(a) == 0.0) ? Num(0.0) : a / b;
    }
    void close(double tau, X& x, bool lane) {
      const Tab& t = *row(tau, 0.0, 0.0).t;
      if (in.oral) x.d /= -Real<Num>::expm1(-s.ka * tau);
      for (int i = 0; i < n; ++i)
        x.w[i] = over(x.w[i] + (in.oral ? c[i] * t.f2[i][D] * x.d : 0.0), -Real<Num>::expm1(s.mu[i] * tau), lane);
    }
    void closeAdj(double tau, X& u) {
      const Tab& t = *row(tau, 0.0, 0.0).t;
      for (int i = 0; i < n; ++i) {
        u.w[i] = over(u.w[i], -Real<Num>::expm1(s.mu[i] * tau));
        if (in.oral) u.d += c[i] * t.f2[i][D] * u.w[i];
      }
      if (in.oral) u.d /= -Real<Num>::expm1(-s.ka * tau);
    }
    // the steady state y of record k; at[]: the state at the start of the cycle's rows
    void ssForward(const Rec& k, St& y, St *at) {
      if (k.ss == 3) { ssInfinite(k, y); return; }
      const Row *r[2];
      const int nr = cycle(k, r);
      y = St();
      for (int pass = 0; pass < 3; ++pass) {  // the amounts, their derivatives, the states on the way
        St z = y;
        if (k.ss == 1 && pass == 0) dose(k, z.x);
        for (int i = 0; i < nr && !(k.ss == 1 && pass == 0); ++i) { at[i] = z; forward(*r[i], z); }
        if (pass == 0) { y.x = z.x; close(k.tau, y.x, false); }
        if (pass == 1) for (int e = 0; e < m; ++e) { y.T[e] = z.T[e]; close(k.tau, y.T[e], true); }
      }
    }
    void ssReverse(const Rec& k, const St *at, const St& y, Cs& u) {
      if (k.ss == 3) { ssInfiniteAdj(k, y, u); return; }
      const Row *r[2];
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
    }
    // an infinite infusion: 0 = K x + b
    void ssInfinite(const Rec& k, St& y) const {
      const Num ka = s.ka;
      y = St();
      if (in.oral) y.x.d = k.rd / ka;
      for (int j = 0; j < n; ++j) y.x.w[j] = over(-s.L[j][0] * (k.rd + k.rc), s.mu[j], false);
      for (int e = 0; e < m; ++e) {
        if (e == dl) { y.T[e].d = -y.x.d / ka; continue; }  // the flow out of the depot stays rd
        for (int i = 0; i < n; ++i) {
          Num v = 0.0;
          for (int j = 0; j < n; ++j) v += B[e][i][j] * y.x.w[j];
          y.T[e].w[i] = over(-v, s.mu[i]);
        }
      }
    }
    void ssInfiniteAdj(const Rec&, const St& y, Cs& u) {
      auto inv = [&](X& v) {  // -K^-T v
        for (int i = 0; i < n; ++i) v.w[i] = over(v.w[i], -s.mu[i]);
        if (!in.oral) return;
        for (int i = 0; i < n; ++i) v.d += c[i] * v.w[i];
        v.d /= s.ka;
      };
      auto ka1 = [&](const X& v, const X& x) {
        Num q = -v.d;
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
    }

    // ---- the two runs ---------------------------------------------------------------------------------------------
    std::vector<St> ss, cyc;                            // [steady state]: itself, and the starts of its cycle [2]
    void add(X& a, const X& b) const {
      a.d += b.d;
      for (int j = 0; j < n; ++j) a.w[j] += b.w[j];
    }
    void run(const std::vector<int>& at, double *g) {
      St y = St();
      size_t o = 0;
      st.resize(R.size());
      for (size_t k = 0; k < R.size(); ++k) {
        if (hasDrop(R[k])) {
          drop(R[k], y.x);
          for (int e = 0; e < m; ++e) drop(R[k], y.T[e]);
        }
        if (R[k].ss == 0) { if (R[k].amt != 0.0) dose(R[k], y.x); }
        else {
          St a[2] = {St(), St()}, z = St();
          if (R[k].carry) z = y;  // ss = 2: the steady state is added to what the record starts from
          ssForward(R[k], y, a);
          ss.push_back(y); cyc.push_back(a[0]); cyc.push_back(a[1]);
          add(y.x, z.x);
          for (int e = 0; e < m; ++e) add(y.T[e], z.T[e]);
        }
        st[k] = y;
        forward(row(R[k].dt, R[k].rd, R[k].rc), y);
        for (; o < at.size() && at[o] <= (int)k; ++o)
          for (int e = 0; e < m; ++e) {
            Num v = 0.0;
            for (int j = 0; j < n; ++j) v += s.V[0][j] * y.T[e].w[j];
            g[o * m + e] = at[o] < 0 ? 0.0 : val(v);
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
        if (R[k].ss != 0) {
          const Cs before = R[k].carry ? u : Cs();
          q -= 2;
          ssReverse(R[k], &cyc[q], ss[q / 2], u);
          u = before;
        }
        if (hasDrop(R[k])) {
          dropAdj(R[k], u.h); dropAdj(R[k], u.mu);
          for (int e = 0; e < m; ++e) dropAdj(R[k], u.a[e]);
        }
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
    void second(const Num (*Y)[3], int e, double *out) const {
      Num T[3][3] = {{0.0}}, A[3][3] = {{0.0}};
      for (int i = 0; i < n; ++i) for (int b = 0; b < n; ++b)
        for (int j = 0; j < n; ++j) T[i][b] += Y[i][j] * s.V[b][j];
      for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b)
        for (int i = 0; i < n; ++i) A[a][b] += s.L[i][a] * T[i][b];
      for (int r = 0; r < m; ++r) {
        const int q = AdjJet2::at(in.lane[e], in.lane[r]);
        Num v = -A[0][0] * m2.k10.h_[q];
        if (n > 1) v += (A[1][0] - A[0][0]) * m2.k12.h_[q] + (A[0][1] - A[1][1]) * m2.k21.h_[q];
        if (n > 2) v += (A[2][0] - A[0][0]) * m2.k13.h_[q] + (A[0][2] - A[2][2]) * m2.k31.h_[q];
        out[r] += val(v);
      }
    }
    static Num dot(const Num (*a)[3], const Num (*b)[3]) {
      Num v = 0.0;
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) v += a[i][j] * b[i][j];
      return v;
    }
    // K_s applied inside a row and K_r before it (the other order is the transpose)
    Num inRow(int e, int r) const {
      if (e == dl) return r == dl ? 0.5 * Hk : 0.0;
      if (r == dl) return dot(B[e], Hp);
      Num v = 0.0;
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
          const double v = val((e == dl ? HTd[r] : dot(B[e], HT[r])) + inRow(e, r));
          H[e * m + r] += v; H[r * m + e] += v;
        }
        p[e] += val(e == dl ? Pk : dot(B[e], P));
      }
    }
  };
}  // namespace lck
#endif
