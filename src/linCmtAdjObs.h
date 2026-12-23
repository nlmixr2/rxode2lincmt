#ifndef __LINCMTADJOBS_H__
#define __LINCMTADJOBS_H__
// The FOCEi contractions of the central amount A(o) of one subject, in the space of its slots s (the m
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
// Estimated f(), alag(), rate() and dur() (linCmtAdjDose.h) are more slots r with K_r = 0: they enter through the rates
// b_r and through the jump of x and of every T_s at a dosing record (`DoseSeq`, see jump()).
#include "linCmtAdj.h"
#include "linCmtAdjApi.h"
#include "linCmtAdjDose.h"
#include "linCmtDd.h"
#include <algorithm>
#include <deque>
#include <memory>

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
    void trim() {  // a long profile's elements are not kept for the life of the thread
      if (v.size() <= 256) return;
      v.resize(256);
      v.shrink_to_fit();
      used = 0;
    }
  };
  template <class Num> struct ObsScratch {                                   // one per thread
    ObsPool<ObsTab<Num> > tab;
    ObsPool<ObsRow<Num> > rows;                               // per distinct (dt, rates)
    std::vector<double> g, wA, wH;
    std::unique_ptr<ObsScratch> held[3];                      // of the systems with compartments turned off
  };

  // The eigenbasis while compartments are turned off (off: bit 0 depot, bit 1 central).  Their rows of the system are
  // zero.  A held depot leaves the central block as it is; a held central compartment makes it triangular: a zero root
  // with the peripherals at k1i / ki1, and each peripheral alone at ki1
  template <class Num> void heldEig(const EigSys<double>& full, int off, EigSys<Num>& s) {
    sweepEig(full, s);
    if (!(off & 2)) return;
    const Micro<double>& m = full.mc;
    const double k1[2] = {m.k12, m.k13}, k2[2] = {m.k21, m.k31};
    for (int i = 0; i < s.nc; ++i) for (int j = 0; j < s.nc; ++j) s.V[i][j] = s.L[i][j] = i == j ? 1.0 : 0.0;
    s.mu[0] = 0.0;
    for (int i = 1; i < s.nc; ++i) {
      const Num r = k1[i - 1] == 0.0 ? Num(0.0) : Num(k1[i - 1]) / Num(k2[i - 1]);
      s.mu[i] = -k2[i - 1];
      s.V[i][0] = r;
      s.L[i][0] = -r;
    }
  }
  template <int n, class Num = double> struct ObsSweep {                    // n: modes
    using Tab = ObsTab<Num>;
    using Row = ObsRow<Num>;
    enum { D = Tab::DEP, U = Tab::ONE, M = OBS_MAXQ };
    struct X { Num d, w[3]; };                       // depot and modes of one vector
    struct St { X x, T[M]; };                           // amounts and their slot derivatives
    struct Cs { X h, mu, a[M]; };                       // costates
    const AdjIn& in;
    const DoseSeq& q;                                   // the events and the steps between them
    int mk, m, dl = -1;                                 // slots of the kernel, all lanes, the ka lane
    const int off;                                      // turned-off compartments of this system
    Num dSelf, dIn;                                     // does the depot decay, does central receive (1, 0)
    Num toMain[3][3], fromMain[3][3];                   // a held system: its modes <-> those of the whole one
    std::unique_ptr<ObsSweep> held[3];
    ObsScratch<Num>& scratch;
    const EigSys<double>& eig0;
    std::vector<double> hb;                             // the rates that reach a held system
    EigSys<Num> s;
    ObsNodes<Num> nodes;
    Micro<AdjJet2> m2;
    Num B[M][3][3], c[3];                            // L K_s V; ka L e_central
    ObsPool<Tab>& tab;
    ObsPool<Row>& rows;
    std::vector<St>& st;                                // start of every row
    // accumulators: h with T_r and with x (first and second order), a_s with x, mu and the sum over s
    Num HT[M][3][3], HTd[M], Hx[3][3], Hz[3][3][3], Hp[3][3], Hk, Ax[M][3][3], P[3][3], Pk;

    ObsSweep(const AdjIn& i, const EigSys<double>& eig, ObsScratch<Num>& w, std::vector<St>& start, const DoseSeq& dose,
             int off_ = 0)
      : in(i), q(dose), mk(i.nLane), m(dose.m), off(off_), scratch(w), eig0(eig), m2(slotMicro(i)), tab(w.tab),
        rows(w.rows), st(start) {
      tab.used = rows.used = 0;
      heldEig(eig, off, s);
      dSelf = off & 1 ? 0.0 : 1.0;
      dIn = off & 2 ? 0.0 : 1.0;
      for (int j = 0; j < n; ++j) c[j] = in.oral ? dIn * s.ka * s.L[j][0] : 0.0;
      nodes.fill(n, s.mu, in.oral, dSelf * s.ka);
      for (int e = 0; e < mk; ++e) {
        const int l = in.lane[e];
        if (in.oral && l == 2 * n) dl = e;
        Num K[3][3];
        dK(m2.k10.g_[l], n > 1 ? m2.k12.g_[l] : 0.0, n > 1 ? m2.k21.g_[l] : 0.0, n > 2 ? m2.k13.g_[l] : 0.0,
           n > 2 ? m2.k31.g_[l] : 0.0, K);
        toModes(K, B[e]);
      }
    }
    void toModes(Num (*K)[3], Num (*Y)[3]) const {       // L K V, a turned-off central compartment without a row
      for (int j = 0; j < 3 && (off & 2); ++j) K[0][j] = 0.0;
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
      const Num ka = s.ka, ks = dSelf * s.ka;            // ks: the depot's own rate
      const double rd = r.rd;
      const bool z = rd != 0.0;
      for (int i = 0; i < n; ++i) {
        const Num l = dIn * s.L[i][0], g2 = dSelf * t.f3(i, D, D), g2z = z ? rd * t.f4(i, D, D, U) : 0.0;
        r.Gd[i] = l * (t.f2[i][D] - ka * g2);
        r.G1[i] = z ? l * (rd * t.f3(i, D, U) - ka * g2z) : 0.0;
        r.Kd[i] = 2.0 * l * (ks * t.f4(i, D, D, D) - g2);
        r.K1[i] = z ? 2.0 * l * (ka * rd * t.f5(i, D, D, D, U) - g2z) : 0.0;
        for (int j = 0; j < n; ++j) {
          r.Pd[i][j] = dIn * s.L[j][0] * (t.f3(i, j, D) - ks * t.f4(i, j, D, D));
          r.P1[i][j] = z ? dIn * s.L[j][0] * rd * (t.f4(i, j, D, U) - ka * t.f5(i, j, D, D, U)) : 0.0;
        }
      }
      r.D1 = z ? rd * t.f2[D][U] : 0.0;
      r.DD1 = z ? rd * t.f3(D, D, U) : 0.0;
      r.DDDd = 2.0 * dSelf * t.f3(D, D, D);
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
          T.d -= dSelf * r.t->f2[D][D] * x.d + r.DD1;
        } else if (e < mk) {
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
      Num v = -u.d * (dSelf * r.t->f2[D][D] * x.d + (rate ? r.DD1 : 0.0));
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
        if (e == dl || e >= mk) continue;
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
      for (int e = 0; e < mk; ++e) {
        const X& a = u.a[e];
        if (e == dl) {
          q.d -= dSelf * a.d * r.t->f2[D][D];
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
    void add1(const Num& amt, int cmt, X& x) const {
      if (in.oral && cmt == 0) x.d += amt;
      else for (int j = 0; j < n; ++j) x.w[j] += s.L[j][cmt - in.oral] * amt;
    }

    // ---- records that remove a share of an amount (reset, replace, multiply, compartment off) ----------------------
    // x+ = D x- with D = L diag(1 - drop) V in the eigenbasis, which carries no derivative: the same map of every
    // T_s, and its transpose of every costate
    void drop(const DoseEv& k, X& x) const {
      if (in.oral) x.d *= 1.0 - k.drop[0];
      Num y[3];
      for (int c = 0; c < n; ++c) {
        y[c] = 0.0;
        for (int j = 0; j < n; ++j) y[c] += s.V[c][j] * x.w[j];
        y[c] *= k.drop[in.oral + c];
      }
      for (int j = 0; j < n; ++j) for (int c = 0; c < n; ++c) x.w[j] -= s.L[j][c] * y[c];
    }
    void dropAdj(const DoseEv& k, X& u) const {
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
      if (in.oral) x.d = over(x.d, -Real<Num>::expm1(-s.ka * tau), lane);  // ka = 0: as a mode of rate 0
      for (int i = 0; i < n; ++i)
        x.w[i] = over(x.w[i] + (in.oral ? c[i] * t.f2[i][D] * x.d : 0.0), -Real<Num>::expm1(s.mu[i] * tau), lane);
    }
    void closeAdj(double tau, X& u) {
      const Tab& t = *row(tau, 0.0, 0.0).t;
      for (int i = 0; i < n; ++i) {
        u.w[i] = over(u.w[i], -Real<Num>::expm1(s.mu[i] * tau));
        if (in.oral) u.d += c[i] * t.f2[i][D] * u.w[i];
      }
      if (in.oral) u.d = over(u.d, -Real<Num>::expm1(-s.ka * tau));
    }
    // an infusion longer than its interval (tinf = n tau + r), as the kernel's ssInfusion() takes it: the n that always
    // overlap are an infinite infusion at n times the rate (all), the rest one of length r.  The sweep is linear
    static bool overlaps(const Rec& k, Rec& all, Rec& rest) {
      if (!(k.ss == 2 && k.tau > 0.0 && k.tinf > k.tau)) return false;
      const double nr = std::floor(k.tinf / k.tau);
      all = rest = k;
      all.ss = 3; all.rd *= nr; all.rc *= nr;
      rest.tinf -= nr * k.tau;
      return true;
    }
    // the steady state y of record k; at[]: the state at the start of the cycle's rows
    void ssForward(const Rec& k, St& y, St *at) {
      if (k.ss == 3) { ssInfinite(k, y); return; }
      Rec all, rest;
      if (overlaps(k, all, rest)) {
        St yc;
        ssForward(rest, y, at);
        ssInfinite(all, yc);
        axpy(1.0, yc.x, y.x);
        for (int e = 0; e < m; ++e) axpy(1.0, yc.T[e], y.T[e]);
        return;
      }
      const Row *r[2];
      const int nr = cycle(k, r);
      y = St();
      for (int pass = 0; pass < 3; ++pass) {  // the amounts, their derivatives, the states on the way
        St z = y;
        if (k.ss == 1 && pass == 0) add1(k.amt, k.cmt, z.x);
        for (int i = 0; i < nr && !(k.ss == 1 && pass == 0); ++i) { at[i] = z; forward(*r[i], z); }
        if (pass == 0) { y.x = z.x; close(k.tau, y.x, false); }
        if (pass == 1) for (int e = 0; e < m; ++e) { y.T[e] = z.T[e]; close(k.tau, y.T[e], true); }
      }
    }
    void ssReverse(const Rec& k, const St *at, const St& y, Cs& u) {
      if (k.ss == 3) { ssInfiniteAdj(k, y, u); return; }
      Rec all, rest;
      if (overlaps(k, all, rest)) {  // both parts from the same costates at the record
        St yc;
        ssInfinite(all, yc);
        Cs v = u;
        ssInfiniteAdj(all, yc, v);
        ssReverse(rest, at, y, u);
        return;
      }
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
      if (in.oral) y.x.d = over(Num(k.rd), ka, false);  // ka = 0 and nothing into the depot: empty
      for (int j = 0; j < n; ++j) y.x.w[j] = over(-s.L[j][0] * (k.rd + k.rc), s.mu[j], false);
      for (int e = 0; e < m; ++e) {
        if (e == dl) { y.T[e].d = over(-y.x.d, ka); continue; }  // the flow out of the depot stays rd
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
        v.d = over(v.d, s.ka);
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

    // ---- the dosing events: one jump rule for all of them; lanes e >= mk (dose parameters) have K_e = 0 -------------
    std::vector<St> at;                                 // before and after every event with lanes
    std::vector<Num> Hd, pd;                         // what the events and the rates add to H [m][m] and p [m]
    Num dotX(const X& a, const X& b) const {
      Num v = a.d * b.d;
      for (int j = 0; j < n; ++j) v += a.w[j] * b.w[j];
      return v;
    }
    void axpy(const Num& f, const X& x, X& y) const {
      y.d += f * x.d;
      for (int j = 0; j < n; ++j) y.w[j] += f * x.w[j];
    }
    // K x + b, and K_s x of slot s
    X flow(const X& x, const double *b) const {
      X f;
      f.d = b[0] - (in.oral ? s.ka * x.d : 0.0);
      for (int i = 0; i < n; ++i) f.w[i] = s.mu[i] * x.w[i] + c[i] * x.d + s.L[i][0] * b[1];
      return f;
    }
    void addSlot(int e, const X& x, X& f) const {
      if (e >= mk) return;
      if (e == dl) f.d -= x.d;
      for (int i = 0; i < n; ++i) {
        if (e == dl) f.w[i] += s.L[i][0] * x.d;
        else for (int j = 0; j < n; ++j) f.w[i] += B[e][i][j] * x.w[j];
      }
    }
    // the time derivative of T_e next to an event
    X flowT(int e, const St& y, const double *b) const {
      static const double none[2] = {0.0, 0.0};
      X f = flow(y.T[e], e < mk ? none : DoseSeq::r1(b, e - mk));
      addSlot(e, y.x, f);
      return f;
    }
    Num amount(int cmt, const X& x) const {
      if (in.oral && cmt == 0) return x.d;
      Num v = 0.0;
      for (int j = 0; j < n; ++j) v += s.V[cmt - in.oral][j] * x.w[j];
      return v;
    }
    void hold(int off, X& f) const {                    // a turned-off compartment does not flow
      if (off & 1) f.d = 0.0;
      if (!(off & 2)) return;
      const Num v = amount(in.oral, f);
      for (int i = 0; i < n; ++i) f.w[i] -= s.L[i][0] * v;
    }
    void jump(const DoseEv& e, St& y) const { doseJump(e, q.rate(e.b0), q.rate(e.b1), m, y.x, y.T, *this); }
    // the event's part of H and p, W = x+_sr - D x-_sr for the pairs with a lane s of it, then the costates before it:
    //   W = D_r (T_s- + t_s f-) + D_s (T_r- + t_r f-) + t_r (D T_s'- - T_s'+) + t_s (D T_r'- - T_r'+)
    //       + t_s t_r K (D-part of f- minus f+) + t_sr (D f- - f+)
    void jumpAdj(const DoseEv& e, const St& y0, const St& y1, Cs& u) {  // e.n > 0
      const double *b0 = q.rate(e.b0), *b1 = q.rate(e.b1), none[2] = {0.0, 0.0};
      auto kept = [&](X f, int o) { hold(o, f); return f; };  // a flow with the compartments off before or after
      const X f0 = kept(flow(y0.x, b0), e.off0), f1 = kept(flow(y1.x, b1), e.off1);
      X df = f0, ddf = kept(flow(f0, none), e.off0);    // D f- - f+ and D K f- - K f+
      drop(e, df); axpy(-1.0, f1, df);
      drop(e, ddf); axpy(-1.0, kept(flow(f1, none), e.off1), ddf);
      int loc[M];
      std::fill(loc, loc + m, -1);
      for (int i = 0; i < e.n; ++i) loc[e.lane[i]] = i;
      for (int r = 0; r < m; ++r) {
        const int k = loc[r];
        X dr = kept(flowT(r, y0, b0), e.off0);
        drop(e, dr); axpy(-1.0, kept(flowT(r, y1, b1), e.off1), dr);
        X before = y0.T[r];                             // T_r- + t_r f-
        if (k >= 0) axpy(e.t1[k], f0, before);
        const Num yr = amount(e.cmt, before);
        for (int i = 0; i < e.n; ++i) {
          const int z = e.lane[i];
          X W = X();
          axpy(e.t1[i], dr, W);
          Num m2nd = e.m1[i] * yr;
          if (k >= 0) {
            X dz = kept(flowT(z, y0, b0), e.off0), bz = y0.T[z];
            drop(e, dz); axpy(-1.0, kept(flowT(z, y1, b1), e.off1), dz);
            axpy(e.t1[i], f0, bz);
            axpy(e.t1[k], dz, W);
            axpy(e.t1[i] * e.t1[k], ddf, W);
            axpy(e.t2[i][k], df, W);
            m2nd += e.m1[k] * amount(e.cmt, bz);
          }
          add1(m2nd, e.cmt, W);
          pair(z, r, W, u, k < 0);
        }
      }
      for (int i = 0; i < e.n; ++i) {
        X J = y1.T[e.lane[i]], T = y0.T[e.lane[i]];
        drop(e, T); axpy(-1.0, T, J);
        pd[e.lane[i]] += dotX(u.mu, J);
      }
      dropAll(e, u);
    }
    // W enters x_zr (and x_rz, a pair visited once: both)
    void pair(int z, int r, const X& W, const Cs& u, bool both) {
      const Num h = dotX(u.h, W);
      Hd[z * m + r] += h;
      pd[r] += dotX(u.a[z], W);
      if (!both) return;
      Hd[r * m + z] += h;
      pd[z] += dotX(u.a[r], W);
    }
    void dropAll(const DoseEv& k, Cs& u) const {
      dropAdj(k, u.h); dropAdj(k, u.mu);
      for (int e = 0; e < m; ++e) dropAdj(k, u.a[e]);
    }
    // the response over a row to the rates b (depot, central) alone; r: a row of the same step with rates
    X forced(const Row& r, const double *b) const {
      const Tab& t = *r.t;
      X x = X();
      if (b[0] != 0.0) x.d = b[0] * t.f2[D][U];
      for (int i = 0; i < n; ++i)
        x.w[i] = s.L[i][0] * b[1] * t.f2[i][U] + (b[0] != 0.0 ? c[i] * b[0] * t.f3(i, D, U) : 0.0);
      return x;
    }
    Num kaRate(const Row& r, const X& u) const {
      Num v = -u.d * r.DD1;
      for (int i = 0; i < n; ++i) v += u.w[i] * r.G1[i];
      return v;
    }
    void rateForward(double dt, const double *b, St& y) {
      for (int z = 0; z < m - mk; ++z) {
        const double *bz = DoseSeq::r1(b, z);
        if (DoseSeq::any(bz)) axpy(1.0, forced(row(dt, bz[0], bz[1]), bz), y.T[mk + z]);
      }
    }
    // the rates' lanes over a row, from the costates at its end: b_z in T_z, b_z alone and b_zy
    void rateReverse(double dt, const double *b, const Cs& u) {
      Num al[3][3];
      bool have = false;
      for (int z = 0; z < m - mk; ++z) {
        const double *bz = DoseSeq::r1(b, z);
        const int e = mk + z;
        // b_zy, also where b_z is 0 (f() = 0)
        for (int y = 0; y < m - mk; ++y) {
          const double *bzy = q.r2(b, z, y);
          if (DoseSeq::any(bzy)) pair(e, mk + y, forced(row(dt, bzy[0], bzy[1]), bzy), u, false);
        }
        if (!DoseSeq::any(bz)) continue;
        const Row& r = row(dt, bz[0], bz[1]);
        if (!have) slotSum(u, al);
        have = true;
        Num v = dotX(u.mu, forced(r, bz));
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
          HT[e][i][j] += u.h.w[i] * r.F1[i][j];
          P[i][j] += u.a[e].w[i] * r.F1[i][j];
          v += al[i][j] * r.F1[i][j];
        }
        if (dl >= 0) { HTd[e] += kaRate(r, u.h); Pk += kaRate(r, u.a[e]); v += kaRate(r, u.a[dl]); }
        pd[e] += v;
      }
    }
    void slotSum(const Cs& u, Num (*al)[3]) const {
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        al[i][j] = 0.0;
        for (int e = 0; e < mk; ++e) if (e != dl) al[i][j] += u.a[e].w[i] * B[e][i][j];
      }
    }
    Num central(const X& x) const { return amount(in.oral, x); }
    // the steady state of record k; one that is added (ss = 2, carry) keeps what the record starts from
    std::vector<St> ss, cyc;                            // [steady state]: itself, and the starts of its cycle [2]
    std::vector<St> tailAt;                             // the starts of the tails' steps, as they were run
    int tail(const Rec& k, const Row **r) {             // the rows of the tail (a lagged dose)
      double dt[2], mult[2];
      const int nt = tailSteps(k, dt, mult);
      for (int i = 0; i < nt; ++i) r[i] = &row(dt[i], mult[i] * k.rd, mult[i] * k.rc);
      return nt;
    }
    void steady(const Rec& k, St& y) {
      const St z = k.carry ? y : St();
      St a[2] = {St(), St()};
      ssForward(k, y, a);
      ss.push_back(y); cyc.push_back(a[0]); cyc.push_back(a[1]);
      const Row *r[2];
      const int nt = tail(k, r);
      for (int i = 0; i < nt; ++i) { tailAt.push_back(y); forward(*r[i], y); }
      axpy(1.0, z.x, y.x);
      for (int e = 0; e < m; ++e) axpy(1.0, z.T[e], y.T[e]);
    }
    void steadyAdj(const Rec& k, size_t i, Cs& u) {
      const Cs before = k.carry ? u : Cs();
      const Row *r[2];
      for (int j = tail(k, r); j-- > 0; tailAt.pop_back()) reverse(*r[j], tailAt.back(), u);
      ssReverse(k, &cyc[2 * i], ss[i], u);
      u = before;
    }
    // ---- turned-off compartments: their steps are the steps of another system, with its own modes and integrals ----
    ObsSweep& system(int o) {
      if (o == 0) return *this;
      std::unique_ptr<ObsSweep>& h = held[o - 1];
      if (h) return *h;
      std::unique_ptr<ObsScratch<Num> >& w = scratch.held[o - 1];
      if (!w) w.reset(new ObsScratch<Num>());
      h.reset(new ObsSweep(in, eig0, *w, st, q, o));
      h->zero();
      for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        h->toMain[i][j] = h->fromMain[i][j] = 0.0;
        for (int a = 0; a < n; ++a) {
          h->toMain[i][j] += s.L[i][a] * h->s.V[a][j];
          h->fromMain[i][j] += h->s.L[i][a] * s.V[a][j];
        }
      }
      return *h;
    }
    void modes(const Num (*A)[3], bool t, X& x) const {  // w <- A w, or A' w
      Num w[3];
      for (int i = 0; i < n; ++i) {
        w[i] = 0.0;
        for (int j = 0; j < n; ++j) w[i] += (t ? A[j][i] : A[i][j]) * x.w[j];
      }
      std::copy(w, w + n, x.w);
    }
    St states(const Num (*A)[3], const St& y) const {
      St z = y;
      modes(A, false, z.x);
      for (int e = 0; e < m; ++e) modes(A, false, z.T[e]);
      return z;
    }
    void costates(const Num (*A)[3], Cs& u) const {
      modes(A, true, u.h); modes(A, true, u.mu);
      for (int e = 0; e < m; ++e) modes(A, true, u.a[e]);
    }
    // nothing enters a held compartment
    const double *rates(const double *b) {
      if (off == 0) return b;
      hb.assign(b, b + q.width());
      for (size_t i = 0; i < hb.size(); ++i)
        if (off & (i % 2 ? 2 : 1)) hb[i] = 0.0;
      return hb.data();
    }
    void stepForward(double dt, const double *b0, St& y) {
      const double *b = rates(b0);
      forward(row(dt, b[0], b[1]), y);
      rateForward(dt, b, y);
    }
    void stepReverse(double dt, const double *b0, const St& y, Cs& u) {
      const double *b = rates(b0);
      rateReverse(dt, b, u);
      reverse(row(dt, b[0], b[1]), y, u);
    }
    void forwardSeg(const DoseSeg& a, St& y) {
      if (a.off == 0) { stepForward(a.dt, q.rate(a.b), y); return; }
      ObsSweep& h = system(a.off);
      St z = states(h.fromMain, y);
      h.stepForward(a.dt, q.rate(a.b), z);
      y = states(h.toMain, z);
    }
    void reverseSeg(const DoseSeg& a, const St& y, Cs& u) {
      if (a.off == 0) { stepReverse(a.dt, q.rate(a.b), y, u); return; }
      ObsSweep& h = system(a.off);
      costates(h.toMain, u);
      h.stepReverse(a.dt, q.rate(a.b), states(h.fromMain, y), u);
      costates(h.fromMain, u);
    }

    // the two runs over the events and steps of q; end (NULL: not wanted): the central amount after every step
    void run(const std::vector<int>& obs, double *g, double *end) {
      St y = St();
      size_t o = 0;
      st.resize(q.seg.size());
      for (; o < obs.size() && obs[o] < 0; ++o) std::fill(g + o * m, g + (o + 1) * m, 0.0);
      for (size_t k = 0; k < q.seg.size(); ++k) {
        const DoseSeg& a = q.seg[k];
        for (int e = a.e0; e < a.e1; ++e) {
          if (q.ev[e].n > 0) at.push_back(y);
          jump(q.ev[e], y);
          if (q.ev[e].n > 0) at.push_back(y);
        }
        if (a.ss >= 0) steady((*in.rec)[a.ss], y);
        st[k] = y;
        forwardSeg(a, y);
        if (end) end[k] = val(central(y.x));
        for (; o < obs.size() && obs[o] <= (int)k; ++o)
          for (int e = 0; e < m; ++e) g[o * m + e] = val(central(y.T[e]));
      }
    }
    void sweep(const std::vector<int>& obs, const double *wH, const double *wA, double *H, double *p) {
      Cs u = Cs();
      zero();
      size_t o = obs.size(), i = at.size(), is = ss.size();
      for (size_t k = q.seg.size(); k-- > 0;) {
        const DoseSeg& a = q.seg[k];
        for (; o > 0 && obs[o - 1] == (int)k; --o) seedObs(o - 1, wH, wA, u);
        reverseSeg(a, st[k], u);
        if (a.ss >= 0) steadyAdj((*in.rec)[a.ss], --is, u);
        for (int e = a.e1; e-- > a.e0;) {
          if (q.ev[e].n > 0) { i -= 2; jumpAdj(q.ev[e], at[i], at[i + 1], u); }
          else if (q.ev[e].drops) dropAll(q.ev[e], u);
        }
      }
      std::fill(H, H + m * m, 0.0); std::fill(p, p + m, 0.0);
      collect(H, p);
      tab.trim(); rows.trim();
      for (auto& h : held) if (h) { h->collect(H, p); h->tab.trim(); h->rows.trim(); }
    }
    void seedObs(size_t o, const double *wH, const double *wA, Cs& u) const {
      for (int j = 0; j < n; ++j) {
        u.h.w[j] += s.V[0][j] * wH[o];
        for (int e = 0; e < m; ++e) u.a[e].w[j] += s.V[0][j] * wA[o * m + e];
      }
    }

    void zero() {
      std::fill(&HT[0][0][0], &HT[0][0][0] + m * 9, 0.0); std::fill(HTd, HTd + m, 0.0);
      std::fill(&Hx[0][0], &Hx[0][0] + 9, 0.0); std::fill(&Hz[0][0][0], &Hz[0][0][0] + 27, 0.0);
      std::fill(&Hp[0][0], &Hp[0][0] + 9, 0.0); std::fill(&Ax[0][0][0], &Ax[0][0][0] + m * 9, 0.0);
      std::fill(&P[0][0], &P[0][0] + 9, 0.0);
      Hk = Pk = 0.0;
      if (m > mk) { Hd.assign((size_t)m * m, 0.0); pd.assign(m, 0.0); }
    }
    // sum_ij (L K_sr V)_ij Y_ij for all slots r: Y onto the micro constants, then their second derivatives
    void second(const Num (*Y)[3], int e, double *out) const {
      Num T[3][3] = {{0.0}}, A[3][3] = {{0.0}};
      for (int i = 0; i < n; ++i) for (int b = 0; b < n; ++b)
        for (int j = 0; j < n; ++j) T[i][b] += Y[i][j] * s.V[b][j];
      for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b)
        for (int i = 0; i < n; ++i) A[a][b] += s.L[i][a] * T[i][b];
      for (int b = 0; b < 3 && (off & 2); ++b) A[0][b] = 0.0;
      for (int r = 0; r < mk; ++r) {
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
    void collect(double *H, double *p) const {           // adds this system's share
      for (int e = 0; e < mk; ++e) {
        second(Hx, e, H + e * m);
        second(Ax[e], e, p);
        for (int r = 0; r < m; ++r) {
          const double v = val((e == dl ? HTd[r] : dot(B[e], HT[r])) + (r < mk ? inRow(e, r) : Num(0.0)));
          H[e * m + r] += v; H[r * m + e] += v;
        }
        p[e] += val(e == dl ? Pk : dot(B[e], P));
      }
      if (m == mk) return;
      for (int i = 0; i < m * m; ++i) H[i] += val(Hd[i]);
      for (int e = 0; e < m; ++e) p[e] += val(pd[e]);
    }
  };
}  // namespace lck
#endif
