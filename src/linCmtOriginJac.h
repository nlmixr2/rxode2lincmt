#ifndef __LINCMTORIGINJAC_H__
#define __LINCMTORIGINJAC_H__
// The parameter Jacobian of the per-origin decomposition of the linCmt()
// amounts (rxode2lincmt#96), part of linCmt.cpp.
//
// Row q of the decomposition, A^(q), is what arrived through doses into linCmt
// block compartment q.  Only it moves with the lag L_q of those doses, and it
// moves as a whole, A^(q)(t; L_q) = A^(q)(t - L_q), so with S = M A^(q) + r^(q)
//
//   d A^(q) / dL_q             = -S                         (which1 = -9)
//   d2 A^(q) / dL_q dtheta_k   = -(M_k A^(q) + M A^(q)_k)   (which1 = -17)
//   d2 A^(q) / dL_q dL_q       = M S                        (which1 = -18)
//
// and every d2 / dL_q dL_r with q != r is 0.  A^(q)_k is what is carried here.
// Doses, rates and durations are data (a modeled one's own derivative is not in
// here, as it is not in the gradient reads), so only the propagation and a steady state add to it.

typedef stan::math::dualN<RX_LINCMT_DUAL_MAX> linCmtOjT;
typedef Eigen::Matrix<linCmtOjT, Eigen::Dynamic, 1> linCmtOjVec;

// theta seeded as the identity jets, with its micro constants
struct linCmtOjTheta {
  linCmtOjVec th;
  Eigen::Matrix<linCmtOjT, Eigen::Dynamic, 2> g;
  linCmtOjT ka;
  linCmtOjTheta(const Eigen::Matrix<double, Eigen::Dynamic, 1> &theta,
                int ncmt, int oral0, int trans) : th(theta.size()), ka(0.0) {
    for (int k = 0; k < (int)theta.size(); ++k) th(k) = linCmtOjT::seed(theta(k), k);
    g = stan::math::macros2micros(th, ncmt, trans);
    if (oral0) ka = th(2*ncmt);
  }
};

struct linCmtOriginJac {
  static constexpr int NP = RX_LINCMT_DUAL_MAX;
  // NONE: nothing advanced yet; OK: J holds; BAD: a step it does not follow
  enum State { NONE = 0, OK = 1, BAD = 2 };
  struct Row {
    // d A^(q)_j / d theta_k at (q*ORIGIN_MAX + j)*NP + k
    double J[RX_LINCMT_ORIGIN_MAX*RX_LINCMT_ORIGIN_MAX*NP] = {0};
    double th[NP] = {0};
    int state = NONE;
    int raw = -1;           // the event ind->ix named at this record
    bool ss = false;        // stored by a steady state
  };
  Row in, out;              // row entry and output state, as ind->linCmtOrigin / linCmtOriginOut
  std::vector<Row> hist;    // per record; NONE where the solve advanced nothing
  int ssIdx = -1;           // record last seeded by a closed-form steady state

  void roll() { in = out; }

  // the step to a record starts from its entry state, however often it is taken
  void enter() { out = in; }

  void store(int idx, int raw, bool ss) {
    if (idx < 0) return;
    if ((int)hist.size() <= idx) hist.resize(idx + 1);
    out.raw = raw;
    out.ss = ss;
    hist[idx] = out;
  }

  // The rows are kept from one solve of the subject to the next, and a record
  // that is no longer advanced (a lag moved it to the time of the one before)
  // keeps its old one.  Is record idx's row of the present solve?  tied: the
  // record is at the time of the one before it, or the first.
  bool current(int idx, int raw, bool tied) const {
    const Row &r = hist[idx];
    return r.raw == raw && (r.ss || !tied);
  }

  // the parameters the row was carried with, but for the rounding of the
  // scaled finite-difference ones
  static bool sameTheta(const Row &r, const Eigen::Matrix<double, Eigen::Dynamic, 1> &th) {
    for (int k = 0; k < (int)th.size(); ++k) {
      if (!(std::fabs(th(k) - r.th[k]) <= 1e-9*std::fabs(th(k)))) return false;
    }
    return true;
  }

  void setTheta(const Eigen::Matrix<double, Eigen::Dynamic, 1> &th) {
    std::copy(th.data(), th.data() + th.size(), out.th);
  }

  // A closed-form steady state replaced the amounts: all of them came through q0
  void steady(stan::math::linCmtStan &lc, const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
              int ncmt, int oral0, int trans, int q0, int idx) {
    const int m = ncmt + oral0;
    std::fill(std::begin(out.J), std::end(out.J), 0.0);
    out.state = BAD;
    ssIdx = idx;
    if (q0 < 0 || q0 >= m || (int)th.size() != 2*ncmt + oral0) return;
    const linCmtOjTheta t(th, ncmt, oral0, trans);
    lck::Disp<linCmtOjT> dp;
    lc.linCmtDisp<linCmtOjT>(t.g, t.ka, dp);
    linCmtOjVec y(m);
    lc.linCmtSteady<linCmtOjT>(dp, y);
    for (int j = 0; j < m; ++j) {
      if (std::isnan(y(j).v_)) return;   // no steady state
    }
    save(q0, y);
    setTheta(th);
    out.state = OK;
  }

  // Carry the Jacobian over the interval.  O: the decomposition at its start,
  // the doses given since the last step attributed.  first: nothing was
  // advanced before (a new subject, or a reset).  iterated: a steady state
  // rxode2 iterates, whose cycles the decomposition does not tell apart.
  void step(stan::math::linCmtStan &lc, const double *O, const double *rate,
            const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
            int ncmt, int oral0, int trans, bool first, bool iterated) {
    if (first) {
      std::fill(std::begin(out.J), std::end(out.J), 0.0);
      out.state = OK;
      setTheta(th);
      ssIdx = -1;
    }
    // the lag moves a dose under the parameters of its own interval, so the
    // identities above hold for one parameter vector only
    if (out.state != OK || iterated || !std::equal(th.data(), th.data() + th.size(), out.th)) {
      out.state = BAD;
      return;
    }
    const linCmtOjTheta t(th, ncmt, oral0, trans);
    lck::Disp<linCmtOjT> dp;
    lc.linCmtDisp<linCmtOjT>(t.g, t.ka, dp);
    linCmtOjVec x, y(ncmt + oral0);
    for (int q = 0; q < ncmt + oral0; ++q) {
      load(out, O + q*RX_LINCMT_ORIGIN_MAX, q, ncmt + oral0, x);
      double rq[2] = {0.0, 0.0};
      if (q < 1 + oral0 && rate != NULL) rq[q] = rate[q];
      lc.advanceWithRate<linCmtOjT>(dp, x, rq, y);
      save(q, y);
    }
  }

  // which1 = -17 (k >= 0) or -18 (k < 0) for origin q with amounts Aq; row:
  // the amount wanted, or -1 for the concentration
  static double read(const stan::math::linCmtStan &lc, const Row &r, const double *Aq,
                     const double *rate, const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                     int ncmt, int oral0, int trans, int q, int row, int k) {
    const linCmtOjTheta t(th, ncmt, oral0, trans);
    const int at = row < 0 ? oral0 : row;
    double rq[2] = {0.0, 0.0};
    if (q < 1 + oral0) rq[q] = rate[q];
    linCmtOjVec x, dot(ncmt + oral0);
    load(r, Aq, q, ncmt + oral0, x);
    lc.dAdt<linCmtOjT>(x, t.g, t.ka, rq, dot);
    if (k < 0) {
      const double none[2] = {0.0, 0.0};
      linCmtOjVec dot2(ncmt + oral0);
      lc.dAdt<linCmtOjT>(dot, t.g, t.ka, none, dot2);
      return row < 0 ? dot2(at).v_ / lc.getVcT<linCmtOjT>(t.th).v_ : dot2(at).v_;
    }
    if (row < 0) return -(dot(at) / lc.getVcT<linCmtOjT>(t.th)).g_[k];
    return -dot(at).g_[k];
  }

private:
  static int at(int q, int j) { return (q*RX_LINCMT_ORIGIN_MAX + j)*NP; }
  static void load(const Row &r, const double *Aq, int q, int m, linCmtOjVec &x) {
    x.resize(m);
    for (int j = 0; j < m; ++j) {
      x(j) = linCmtOjT(Aq[j]);
      std::copy(r.J + at(q, j), r.J + at(q, j) + NP, x(j).g_);
    }
  }
  void save(int q, const linCmtOjVec &y) {
    for (int j = 0; j < (int)y.size(); ++j) std::copy(y(j).g_, y(j).g_ + NP, out.J + at(q, j));
  }
};

#endif
