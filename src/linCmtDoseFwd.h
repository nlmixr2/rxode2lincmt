#ifndef __LINCMTDOSEFWD_H__
#define __LINCMTDOSEFWD_H__
// Part of linCmt.cpp (the state, LinCmtDoseFwd, is with linCmtBind there).
// ---- the carry of LinCmtDoseFwd ----

// the amounts as the coordinates of lck::doseJump()
struct LinCmtAmtOps {
  typedef LinCmtDoseFwd::Vec Vec;
  const stan::math::linCmtStan &lc;
  const Eigen::Matrix<double, Eigen::Dynamic, 2> &g;
  double ka;
  int oral;
  Vec flow(const Vec &x, const double *b) const {  // b: (depot, central)
    Vec f(x.size());
    lc.dAdt(x, g, ka, oral ? b : b + 1, f);
    return f;
  }
  void hold(int off, Vec &f) const {
    if (oral && (off & 1)) f(0) = 0.0;
    if (off & 2) f(oral) = 0.0;
  }
  void drop(const lck::DoseEv &e, Vec &x) const { for (int c = 0; c < x.size(); ++c) x(c) *= 1.0 - e.drop[c]; }
  void add1(double amt, int cmt, Vec &x) const { x(cmt) += amt; }
  double amount(int cmt, const Vec &x) const { return x(cmt); }
  void axpy(double f, const Vec &x, Vec &y) const { y += f * x; }
};

static double linCmtFwdF(rx_solving_options_ind *ind, int j);

// which1 = -37 with which2 < 0: d parameter / d direction at the record the model is on, which2 = -1 - ((4*c + kind)
// * DOSE_DIRS + direction), kinds and compartments as in the reads of -16.  Kept per record of the event table: the
// record's events act after the model has run on it.
static void linCmtFwdWeight(LinCmtDoseFwd &d, rx_solving_options_ind *ind, int idx, int slot, double v) {
  const int stride = 16 * lck::DOSE_DIRS, n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : 0;
  const int raw = idx < 0 ? -1 : IND(ind, ix)[idx];
  if (slot >= stride || raw < 0 || raw >= n) return;
  if (d.wHave.size() < (size_t)n) { d.wHave.resize(n, 0); d.w.resize((size_t)n * stride, 0.0); }
  if (!d.wHave[raw]) std::fill(d.w.begin() + (size_t)raw * stride, d.w.begin() + (size_t)(raw + 1) * stride, 0.0);
  d.wHave[raw] = 1;
  d.w[(size_t)raw * stride + slot] = v;
  d.wN = std::max(d.wN, slot % lck::DOSE_DIRS + 1);
}

// With directions: is the stop r of an infusion of a fixed rate or duration moved by the same alag() derivative as its
// start?  rxode2 reads alag() at the stop's own record, whose covariates can be others; the list moves both alike.
// As for a start, the weights of its row count only if that row reads the record's own covariates.
static bool linCmtFwdStopLag(const LinCmtDoseFwd &d, const LinCmtDoseFwd::Seq &s, const lck::DoseRec &r) {
  if (d.dirs == 0 || r.on < 0 || r.on >= (int)s.list.rec.size()) return true;
  const lck::DoseRec &on = s.list.rec[r.on];
  if (on.type != lck::DoseRec::FIXED_RATE && on.type != lck::DoseRec::FIXED_DUR) return true;
  const int stop = IND(d.ind, ix)[r.at], start = IND(d.ind, ix)[on.at], n = (int)d.wHave.size();
  if (stop < 0 || start < 0 || stop >= n || start >= n || !d.wHave[stop] || !d.wHave[start]) return true;
  if (_lcDoseCovMoves == NULL || _lcDoseCovMoves(d.ind, r.at)) return false;
  const double *w = d.w.data() + (r.cmt * 4 + lck::DOSE_LAG) * lck::DOSE_DIRS;
  const size_t stride = 16 * lck::DOSE_DIRS;
  return std::equal(w + stop * stride, w + stop * stride + d.dirs, w + start * stride);
}

// The f() of a dosing record and, with directions, its weights.  false: the model gave none, or the row they were taken
// on does not read the record's own covariates (a lag, doses at one time), so they would be wrong: the reads are NA
static bool linCmtFwdRec(const LinCmtDoseFwd &d, LinCmtDoseFwd::Seq &s, const lck::DoseRec &r) {
  if (r.type == lck::DoseRec::STOP) return linCmtFwdStopLag(d, s, r);
  if (r.type == lck::DoseRec::OFF || r.type == lck::DoseRec::RESET ||
      r.type == lck::DoseRec::ON) return true;
  s.b.applied(r, linCmtFwdF(d.ind, r.at));
  if (d.dirs == 0) return true;
  const int raw = IND(d.ind, ix)[r.at];
  if (raw < 0 || raw >= (int)d.wHave.size() || !d.wHave[raw]) return false;
  if (_lcDoseCovMoves == NULL || _lcDoseCovMoves(d.ind, r.at)) return false;
  s.b.weights(r.cmt, &d.w[(size_t)(raw * 16 + r.cmt * 4) * lck::DOSE_DIRS]);
  return true;
}

// does sorted record j re-read a running infusion's rate() or dur() with other derivatives (DoseBuild::rereads())?
static bool linCmtFwdRereads(const LinCmtDoseFwd &d, int j) {
  if (d.dirs == 0 || j < 0) return false;
  const int raw = IND(d.ind, ix)[j];
  if (raw < 0 || raw >= (int)d.wHave.size() || !d.wHave[raw]) return false;
  return d.s->b.rereads(&d.w[(size_t)raw * 16 * lck::DOSE_DIRS]);
}

// Lanes or directions, settled at the first dosing record that acts: by then the model has run on it
static void linCmtFwdMode(LinCmtDoseFwd &d) {
  if (d.moded) return;
  d.moded = true;
  if (d.wN == 0) return;
  d.dirs = d.n = d.wN;
  for (int z = 0; z < d.n; ++z) d.lane[z] = lck::LANE_DOSE + 16 + z;
  const double val[16] = {0.0};
  d.s.reset(new LinCmtDoseFwd::Seq(d.ind, d.oral, d.lane, val, d.n, d.dirs));
  d.T.assign(d.n, LinCmtDoseFwd::Vec::Zero(d.m));
  d.tEnd = d.T;
  d.hist.assign(d.have.size() * d.n * d.m, 0.0);   // nothing has moved yet
}

// A new solve of the subject (linCmtBsolveStart()): what the one before left is of other parameters
static void linCmtFwdForget(LinCmtDoseFwd &d) {
  d.s.reset();
  d.search = d.solved = -1;
  d.found.clear();
  d.wN = 0;
  d.wHave.clear();
}

static void linCmtFwdStart(LinCmtDoseFwd &d, rx_solving_options_ind *ind, rx_solving_options *op, int m, int oral) {
  double val[16];
  d.m = m; d.n = 0;
  d.ind = ind; d.oral = oral; d.dirs = 0; d.moded = false;
  const int mask = OPT(op, linCmtOriginMask) >> 8;
  for (int l = 0; l < 4 * m; ++l) {
    if ((mask & (1 << l)) == 0) continue;
    val[d.n] = l % 4 == lck::DOSE_F ? 1.0 : 0.0;
    d.lane[d.n++] = lck::LANE_DOSE + l;
  }
  d.s.reset(new LinCmtDoseFwd::Seq(ind, oral, d.lane, val, d.n));
  d.at = d.solved = d.done = -1;
  d.bad = d.ss = d.ssNew = false;
  d.from = d.end = NAN;
  d.due.clear(); d.skip.clear();
  d.x.resize(m);
  for (int c = 0; c < m; ++c) d.x(c) = linCmtOriginIni0(ind, op, c);
  d.T.assign(d.n, LinCmtDoseFwd::Vec::Zero(m));
  d.xEnd = d.x; d.tEnd = d.T;
  d.hist.clear(); d.have.clear();
}

static inline void linCmtFwdStore(LinCmtDoseFwd &d, int idx, const std::vector<LinCmtDoseFwd::Vec> &T) {
  const size_t w = (size_t)d.n * d.m;
  if (d.have.size() <= (size_t)idx) { d.have.resize(idx + 1, 0); d.hist.resize((size_t)(idx + 1) * w, 0.0); }
  double *h = &d.hist[(size_t)idx * w];
  for (int l = 0; l < d.n; ++l) for (int c = 0; c < d.m; ++c) *h++ = T[l](c);
  d.have[idx] = 1;
}

// one event on (x, T)
static inline void linCmtFwdJump(LinCmtDoseFwd &d, LinCmtDoseFwd::Seq &s, const lck::DoseRec &r, LinCmtDoseFwd::Vec &x,
                                 std::vector<LinCmtDoseFwd::Vec> &T, const LinCmtAmtOps &o) {
  if (!linCmtFwdRec(d, s, r)) d.bad = true;
  s.b.event(r);
  const lck::DoseEv &e = s.q.ev.back();
  lck::doseJump(e, s.q.rate(e.b0), s.q.rate(e.b1), d.n, x, T.data(), o);
}

// (x, T) over dt at the running rates
static void linCmtFwdStep(LinCmtDoseFwd &d, LinCmtDoseFwd::Seq &s, const lck::Disp<double> &dp, double dt,
                          LinCmtDoseFwd::Vec &x, std::vector<LinCmtDoseFwd::Vec> &T) {
  if (dt <= 0.0) return;
  s.b.step(dt);
  const double *b = s.q.rate(s.q.seg.back().b);
  double y[4];
  lck::propagate(dp, x.data(), b[0], b[1], dt, y);
  std::copy(y, y + d.m, x.data());
  for (int l = 0; l < d.n; ++l) {
    const double *bl = lck::DoseSeq::r1(b, l);
    lck::propagate(dp, T[l].data(), bl[0], bl[1], dt, y);
    std::copy(y, y + d.m, T[l].data());
  }
}

// The regimen of a steady-state record: equal doses at (its time) + lag - k ii, k = 0, 1, ...
struct LinCmtSsDose {
  lck::DoseRec r;
  double f, ii, lag, len;                 // len: of an infusion; 0: a bolus
  bool lagged, constant;                  // lagged: the record's own dose is a later record of the table
};

// Where in [0, ii) the regimen's doses fall after the record, to tol: just before ii counts as just before 0
static double linCmtFwdPhase(const LinCmtSsDose &p, double tol) {
  const double t = std::fmod(p.lag, p.ii);
  return t >= p.ii - tol ? t - p.ii : t;
}

// The starts and stops of one interval [0, ii), those of the infusions running at 0 included, on an own list;
// (x, T) goes through them.
static void linCmtFwdCycle(LinCmtDoseFwd &d, const LinCmtSsDose &p, const lck::Disp<double> &dp, const LinCmtAmtOps &o,
                           double tol, LinCmtDoseFwd::Vec &x, std::vector<LinCmtDoseFwd::Vec> &T) {
  double val[16];
  for (int l = 0; l < d.n; ++l) val[l] = d.lane[l] % 4 == (lck::LANE_DOSE + lck::DOSE_F) % 4 ? 1.0 : 0.0;
  LinCmtDoseFwd::Seq s(NULL, o.oral, d.lane, val, d.n, d.dirs);
  if (!linCmtFwdRec(d, s, p.r)) d.bad = true;
  std::vector<LinCmtDoseFwd::Due> ev;
  const double first = linCmtFwdPhase(p, tol);
  int n = 0;
  lck::DoseRec stop = p.r;
  stop.type = lck::DoseRec::STOP;
  // of the doses still running at 0 (ages ii - first + j ii <= len) at most one stops within the interval, `end`
  // after 0; the others run through it
  if (p.len > 0.0) {
    const double young = p.ii - first;
    double end = std::fmod(p.len - young, p.ii);
    if (end < -tol) end += p.ii;
    if (end >= p.ii - tol) end -= p.ii;
    if (p.len - end >= young - tol) {   // none at all otherwise
      const double through = std::floor((p.len - end - young) / p.ii + 0.5);
      if (through > 0.0) {
        s.b.running(p.r, young, through);
        ++n;
      }
      s.b.running(p.r, p.len - end);
      stop.on = n++;
      ev.push_back(LinCmtDoseFwd::Due{std::max(end, 0.0), 0.0, stop});
    }
  }
  ev.push_back(LinCmtDoseFwd::Due{std::max(first, 0.0), 0.0, p.r});
  stop.on = -2;                           // the start above, whose place in the list follows from the order
  if (p.len > 0.0 && first + p.len < p.ii - tol) ev.push_back(LinCmtDoseFwd::Due{first + p.len, 0.0, stop});
  typedef LinCmtDoseFwd::Due Due;
  std::stable_sort(ev.begin(), ev.end(), [](const Due &a, const Due &b) { return a.at < b.at; });
  int own = -1;
  for (LinCmtDoseFwd::Due &e : ev) {
    linCmtFwdStep(d, s, dp, e.at - s.b.now(), x, T);
    if (e.r.type != lck::DoseRec::STOP) own = n;
    else if (e.r.on == -2) e.r.on = own;
    linCmtFwdJump(d, s, e.r, x, T, o);
    ++n;
  }
  linCmtFwdStep(d, s, dp, p.ii - s.b.now(), x, T);
}

// The steady state just before the record: the amounts and tangents one interval gives back.  An interval is affine
// with the propagator E of the amounts for all of them, so y = E y + (the interval from 0); a constant infusion:
// K y + b = 0.
static void linCmtFwdPeriodic(LinCmtDoseFwd &d, const LinCmtSsDose &p, const lck::Disp<double> &dp,
                              const LinCmtAmtOps &o, double tol, LinCmtDoseFwd::Vec &x,
                              std::vector<LinCmtDoseFwd::Vec> &T) {
  typedef LinCmtDoseFwd::Vec Vec;
  const int m = d.m;
  const double none[2] = {0.0, 0.0};
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> A(m, m);
  x = Vec::Zero(m);
  T.assign(d.n, Vec::Zero(m));
  for (int c = 0; c < m; ++c) {
    const Vec e = Vec::Unit(m, c);
    double y[4];
    if (p.constant) { const Vec k = o.flow(e, none); std::copy(k.data(), k.data() + m, y); }
    else lck::propagate(dp, e.data(), 0.0, 0.0, p.ii, y);
    for (int i = 0; i < m; ++i) A(i, c) = p.constant ? -y[i] : (i == c ? 1.0 : 0.0) - y[i];
  }
  const Eigen::PartialPivLU<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> > lu(A);
  if (p.constant) {
    double val[16] = {0.0};
    LinCmtDoseFwd::Seq s(NULL, o.oral, d.lane, val, d.n, d.dirs);
    if (!linCmtFwdRec(d, s, p.r)) d.bad = true;
    s.b.running(p.r, 0.0);
    s.b.step(0.0);
    const double *b = s.q.rate(s.q.seg.back().b);
    const Vec zero = Vec::Zero(m);
    x = lu.solve(o.flow(zero, b));
    for (int l = 0; l < d.n; ++l) T[l] = lu.solve(o.flow(zero, lck::DoseSeq::r1(b, l)));
    return;
  }
  linCmtFwdCycle(d, p, dp, o, tol, x, T);
  x = lu.solve(x).eval();
  Vec x0 = x;
  T.assign(d.n, Vec::Zero(m));
  linCmtFwdCycle(d, p, dp, o, tol, x0, T);
  for (Vec &t : T) t = lu.solve(t).eval();
}

// The same as the record finds it: with central off a dose into the depot fills only that
static void linCmtFwdFound(LinCmtDoseFwd &d, const LinCmtSsDose &p, const lck::Disp<double> &dp,
                           const LinCmtAmtOps &o, double tol, LinCmtDoseFwd::Vec &x,
                           std::vector<LinCmtDoseFwd::Vec> &T) {
  linCmtFwdPeriodic(d, p, dp, o, tol, x, T);
  if (p.r.cmt >= d.oral || (d.s->b.heldNow() & 2) == 0) return;
  x.tail(d.m - d.oral).setZero();
  for (LinCmtDoseFwd::Vec &t : T) t.tail(d.m - d.oral).setZero();
}

// what the evid flag whI starts
static int linCmtFwdStarts(int whI) {
  switch (whI) {
  case EVIDF_NORMAL: return lck::DoseRec::BOLUS;
  case EVIDF_INF_RATE: return lck::DoseRec::FIXED_RATE;
  case EVIDF_INF_DUR: return lck::DoseRec::FIXED_DUR;
  case EVIDF_MODEL_RATE_ON: return lck::DoseRec::MODEL_RATE;
  case EVIDF_MODEL_DUR_ON: return lck::DoseRec::MODEL_DUR;
  default: return -1;
  }
}

// the evid flag of the stop of an infusion that whI starts
static int linCmtFwdStopFlag(int whI) {
  if (whI == EVIDF_MODEL_RATE_ON) return EVIDF_MODEL_RATE_OFF;
  return whI == EVIDF_MODEL_DUR_ON ? EVIDF_MODEL_DUR_OFF : whI;
}

// the first raw record after `after` into cmt with evid flag whI and the amount amt (any, with NA); -1 without
static int linCmtFwdFind(rx_solving_options_ind *ind, int after, int cmt, int whI, double amt) {
  const int n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : 0;
  for (int k = after + 1; k < n; ++k) {
    const int ev = getEvid(ind, k);
    if (ev < 100) continue;
    int wh, c, wh100, wI, w0;
    getWh(ev, &wh, &c, &wh100, &wI, &w0);
    if (c == cmt && wI == whI && w0 != EVID0_INFRM && (ISNAN(amt) || getDose(ind, k) == amt)) return k;
  }
  return -1;
}

// the stop of the infusion that raw record `start` started, by the solve's own pairing (start itself: the sorted
// position to search from); -1 without
static int linCmtFwdStopOf(rx_solving_options_ind *ind, int at, int start, int whI) {
  const int n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : 0, stopFlag = linCmtFwdStopFlag(whI);
  if (stopFlag != whI) return start + 1 < n ? start + 1 : -1;  // modeled: the next record
  double f;
  for (int j = at; j < n; ++j) {
    const int k = IND(ind, ix)[j];
    if (k <= start || getEvid(ind, k) != getEvid(ind, start) || getDose(ind, k) != -getDose(ind, start)) continue;
    if (_lcDoseRec != NULL && _lcDoseRec(ind, j, &f) == start) return k;
  }
  int wh, cmt, wh100, wI, w0;
  getWh(getEvid(ind, start), &wh, &cmt, &wh100, &wI, &w0);
  return linCmtFwdFind(ind, start, cmt, stopFlag, -getDose(ind, start));
}

// the infusion of a steady state: its stop and with it its length and a modeled rate
static bool linCmtFwdSsInf(LinCmtDoseFwd &d, rx_solving_options_ind *ind, int at, int start, int whI,
                           LinCmtSsDose &p) {
  const bool model = p.r.type == lck::DoseRec::MODEL_RATE || p.r.type == lck::DoseRec::MODEL_DUR;
  const int stop = linCmtFwdStopOf(ind, at, start, whI);
  if (stop < 0) return false;
  p.len = getTime(stop, ind) - getTime(start, ind);
  if (model) p.r.rate = -getDose(ind, stop);
  d.skip.push_back(stop);
  if (p.lagged) d.skip.push_back(start);
  return p.len > 0.0 && R_FINITE(p.len);
}

// a constant infusion; at a modeled rate no record keeps the rate: the solve's at its steady state
static bool linCmtFwdSsConstant(const LinCmtDoseFwd &d, LinCmtSsDose &p) {
  if (p.r.type != lck::DoseRec::MODEL_RATE) {
    return p.r.type == lck::DoseRec::FIXED_RATE || p.r.type == lck::DoseRec::FIXED_DUR;
  }
  const LinCmtDoseFwd::Found *f = d.foundAt(p.r.at);
  if (f == NULL) return false;
  p.r.rate = f->rate[p.r.cmt == 0 && d.oral ? 0 : 1];
  return p.r.rate > 0.0;
}

// The regimen of the steady-state record raw, from the table: a lagged dose follows as an ordinary record, an infusion
// has its stop.  Both are left to linCmtFwdDue() for an infusion (skip).
static bool linCmtFwdSsRead(LinCmtDoseFwd &d, rx_solving_options_ind *ind, int raw, int whI, const lcSsFlag &ss,
                            int cmt, LinCmtSsDose &p) {
  p.lagged = ss.lagged;
  p.constant = ss.constant;
  p.ii = _lcIndIi != NULL ? _lcIndIi(ind, raw) : 0.0;
  p.lag = p.len = 0.0;
  p.r.rate = 0.0; p.r.on = -1; p.r.amt = getDose(ind, raw);
  p.r.type = linCmtFwdStarts(whI);
  if (p.constant) return linCmtFwdSsConstant(d, p);
  const int start = p.lagged ? linCmtFwdFind(ind, raw, cmt, whI, p.r.amt) : raw;
  if (p.r.type < 0 || start < 0 || !(p.ii > 0.0) || !R_FINITE(p.ii)) return false;
  p.lag = p.lagged ? getTime(start, ind) - getTime(raw, ind) : 0.0;
  if (!(p.lag >= 0.0) || !R_FINITE(p.lag)) return false;
  return p.r.type == lck::DoseRec::BOLUS || linCmtFwdSsInf(d, ind, p.r.at, start, whI, p);
}

// the starts and stops due at the present time
static void linCmtFwdDue(LinCmtDoseFwd &d, const LinCmtAmtOps &o) {
  LinCmtDoseFwd::Seq &s = *d.s;
  for (size_t i = 0; i < d.due.size();) {
    const LinCmtDoseFwd::Due e = d.due[i];
    if (e.at > s.b.now() + 1e-10 * (1.0 + std::fabs(e.at))) { ++i; continue; }
    if (e.n > 1.0) {
      d.due[i].at += e.ii;
      d.due[i].n -= 1.0;
    } else {
      d.due.erase(d.due.begin() + i);
    }
    if (e.len > 0.0) {
      lck::DoseRec stop = e.r;
      stop.type = lck::DoseRec::STOP; stop.on = (int)s.list.rec.size();
      d.due.push_back(LinCmtDoseFwd::Due{e.at + e.len, 0.0, stop});
    }
    s.list.rec.push_back(e.r);
    linCmtFwdJump(d, s, e.r, d.x, d.T, o);
    i = 0;
  }
}

// The dispositions with the compartments `off` turned off: those at the time of the state, not of the call
static inline void linCmtFwdDisp(const LinCmtAmtOps &o, int off, lck::Disp<double> &dp) {
  lck::makeDisp(dp, o.lc.linCmtMicro<double>(o.g, o.ka, off));
}

// the state carried on by itself over dt, through what is due in between
static void linCmtFwdGap(LinCmtDoseFwd &d, double dt, const LinCmtAmtOps &o) {
  if (!(dt > 0.0)) return;
  lck::Disp<double> dp;
  int off = d.s->b.heldNow();
  linCmtFwdDisp(o, off, dp);
  const double end = d.s->b.now() + dt;
  for (;;) {
    double next = end;
    for (const LinCmtDoseFwd::Due &e : d.due) next = std::min(next, e.at);
    linCmtFwdStep(d, *d.s, dp, next - d.s->b.now(), d.x, d.T);
    if (next >= end) break;
    linCmtFwdDue(d, o);
    if (off == d.s->b.heldNow()) continue;
    off = d.s->b.heldNow();   // a dose turned one on
    linCmtFwdDisp(o, off, dp);
  }
}

// The doses of a steady state that are still to come, and the stops of those running at its record: one entry for the
// starts and one for the stops, whatever the lag and length
static void linCmtFwdSchedule(LinCmtDoseFwd &d, const LinCmtSsDose &p, double tol) {
  LinCmtDoseFwd::Seq &s = *d.s;
  const double now = s.b.now(), first = linCmtFwdPhase(p, tol);
  // the doses at first + k ii up to the lag; the last of a lagged bolus is its own record
  const double starts = std::floor((p.lag - first) / p.ii + 0.5) + (p.lagged && !(p.len > 0.0) ? 0.0 : 1.0);
  if (starts > 0.0) d.due.push_back(LinCmtDoseFwd::Due{now + std::max(first, 0.0), p.len, p.r, p.ii, starts});
  // those before the record, the youngest at first - ii, that still run: the oldest stops first, after `end`
  const double last = p.len + first - p.ii;
  if (!(p.len > 0.0) || last < -tol) return;
  double end = std::fmod(last, p.ii);
  if (end < -tol) end += p.ii;
  if (end >= p.ii - tol) end -= p.ii;
  const double n = std::floor((last - end) / p.ii + 0.5) + 1.0;
  lck::DoseRec stop = p.r;
  stop.type = lck::DoseRec::STOP; stop.on = (int)s.list.rec.size();
  s.list.rec.push_back(p.r);
  s.b.running(p.r, p.len - end, n, p.ii);
  d.due.push_back(LinCmtDoseFwd::Due{now + end, 0.0, stop, p.ii, n});
}

// a steady-state record: ss = 2 adds the regimen to what is there, every other kind replaces it
static void linCmtFwdSs(LinCmtDoseFwd &d, const LinCmtSsDose &p, bool adds, const LinCmtAmtOps &o) {
  LinCmtDoseFwd::Seq &s = *d.s;
  const double tol = 1e-10 * (1.0 + p.ii);
  lck::Disp<double> dp;
  linCmtFwdDisp(o, 0, dp);
  LinCmtDoseFwd::Vec x;
  std::vector<LinCmtDoseFwd::Vec> T;
  linCmtFwdFound(d, p, dp, o, tol, x, T);
  // a constant infusion's steady state arrives at the lagged time of its record, so it moves with the lag as a dose
  // does: T+ = D f(x-) - f(x+), D = 1 when it adds and 0 when it replaces
  std::vector<double> lag(d.n, 0.0);
  for (int l = 0; p.constant && l < d.n; ++l)
    lag[l] = d.dirs ? s.b.weight(p.r.cmt, lck::DOSE_LAG, l) : d.lane[l] == lck::laneDose(p.r.cmt, lck::DOSE_LAG);
  const auto flow = [&]() {
    LinCmtDoseFwd::Vec f = o.flow(d.x, s.b.rateNow());
    o.hold(s.b.heldNow(), f);
    return f;
  };
  for (int l = 0; adds && l < d.n; ++l) if (lag[l] != 0.0) d.T[l] += lag[l] * flow();
  if (adds) {
    d.x += x;
    for (int l = 0; l < d.n; ++l) d.T[l] += T[l];
    // the solve ends the infusions that run at an ss = 2 record, and their stops with them; doses still to start stay
    d.due.erase(std::remove_if(d.due.begin(), d.due.end(),
                               [](const LinCmtDoseFwd::Due &e) { return e.r.type == lck::DoseRec::STOP; }),
                d.due.end());
  } else {
    d.x = x; d.T = T;
    d.due.clear();
  }
  s.b.steady(p.r.cmt);
  d.ss = d.ssNew = true;
  for (int l = 0; l < d.n; ++l) if (lag[l] != 0.0) d.T[l] -= lag[l] * flow();
  if (p.constant) return;
  linCmtFwdSchedule(d, p, tol);
  linCmtFwdDue(d, o);
}

// the f() the solve applied to the dosing record at sorted position j
static double linCmtFwdF(rx_solving_options_ind *ind, int j) {
  double f = 1.0;
  if (_lcDoseRec != NULL) _lcDoseRec(ind, j, &f);
  return f;
}

// a steady-state record (true, also when it cannot be followed), or what rxode2 left beside one
static bool linCmtFwdSsRecord(LinCmtDoseFwd &d, rx_solving_options_ind *ind, int j, int raw, int off,
                              const LinCmtAmtOps &o) {
  const int ev = getEvid(ind, raw);
  if (ev < 100) return false;
  int wh, cmt, wh100, whI, wh0;
  getWh(ev, &wh, &cmt, &wh100, &whI, &wh0);
  if (wh0 == EVID0_INFRM) return true;  // the unlagged infusion taken out for a lagged one: part of the steady state
  const int c = cmt - off;
  const lcSsFlag ss = linCmtSsFlag(wh0);
  if (!ss.any || c < 0 || c >= d.m) return false;
  LinCmtSsDose p;
  p.r.at = j; p.r.cmt = c;
  p.f = linCmtFwdF(ind, j);
  linCmtFwdMode(d);
  if (!linCmtFwdSsRead(d, ind, raw, whI, ss, cmt, p)) { d.bad = true; return true; }
  if (!linCmtFwdRec(d, *d.s, p.r)) d.bad = true;
  const LinCmtDoseFwd::Found *f = d.foundAt(j);
  if (f != NULL && f->th.size() == 2 * (d.m - d.oral) + d.oral) {
    const int ncmt = d.m - d.oral;
    const Eigen::Matrix<double, Eigen::Dynamic, 2> g = stan::math::macros2micros(f->th, ncmt, d.trans);
    linCmtFwdSs(d, p, ss.adds, LinCmtAmtOps{o.lc, g, d.oral ? f->th(2 * ncmt) : 0.0, d.oral});
  } else {
    linCmtFwdSs(d, p, ss.adds, o);
  }
  return true;
}

// record j's events: a reset acts before the interval that ends at j (own), everything else after it
static void linCmtFwdEvents(LinCmtDoseFwd &d, rx_solving_options_ind *ind, rx_solving_options *op, int j, bool own,
                            const LinCmtAmtOps &o) {
  if (j < 0) return;
  const int raw = IND(ind, ix)[j], off = OPT(op, linOffset);
  if ((getEvid(ind, raw) == 3) != own) return;
  // the records rxode2 pushed for a steady state, and those of the table they replace: linCmtFwdDue() has them
  if ((raw < 0 && d.ss) || std::find(d.skip.begin(), d.skip.end(), raw) != d.skip.end()) return;
  if (linCmtFwdSsRecord(d, ind, j, raw, off, o)) return;
  if (getEvid(ind, raw) >= 100) linCmtFwdMode(d);
  LinCmtDoseFwd::Seq &s = *d.s;
  const size_t n0 = s.list.rec.size();
  if (!s.list.add(j, d.m, off)) { d.bad = true; return; }
  if (s.list.rec.size() == n0) return;
  const lck::DoseRec r = s.list.rec.back();
  linCmtFwdJump(d, s, r, d.x, d.T, o);
  if (r.type == lck::DoseRec::OFF) d.x(r.cmt) = OPT(op, inits)[off + r.cmt];  // where rxode2 holds it (not cmt(0))
  if (!own) return;
  d.due.clear();
  for (int c = 0; c < d.m; ++c) d.x(c) = linCmtOriginIni0(ind, op, c);
}

// record d.at's events that follow its interval: what its row is read with (a dose is part of its row's value)
static inline void linCmtFwdAfter(LinCmtDoseFwd &d, rx_solving_options_ind *ind, rx_solving_options *op,
                                  const LinCmtAmtOps &o) {
  if (d.done >= d.at) return;
  d.done = d.at;
  linCmtFwdEvents(d, ind, op, d.at, false, o);
  linCmtFwdDue(d, o);
  if (!d.bad) linCmtFwdStore(d, d.at, d.T);
}

// the state at the end of the last solved interval, if its record's events have not acted yet
static inline void linCmtFwdEnd(LinCmtDoseFwd &d) {
  if (d.at >= 0 && d.at == d.solved && d.done < d.at) { d.x = d.xEnd; d.T = d.tEnd; }
}

// from the record before sorted record idx to idx, by the event table; 0 for the first record and at one time
static inline double linCmtFwdSpan(rx_solving_options_ind *ind, int idx) {
  if (idx <= 0) return 0.0;
  const double t = getTime(IND(ind, ix)[idx], ind), from = getTime(IND(ind, ix)[idx - 1], ind);
  return isSameTime(t, from) ? 0.0 : t - from;  // as the solve
}

// left: the time in between at most (the event table's times can move after the solve has used them)
// the state before the interval that ends at record idx; the records in between are at the time of the one before them
static inline void linCmtFwdTo(LinCmtDoseFwd &d, rx_solving_options_ind *ind, rx_solving_options *op, int idx,
                               const LinCmtAmtOps &o, double left = R_PosInf) {
  while (d.at < idx) {
    linCmtFwdAfter(d, ind, op, o);
    ++d.at;
    // a record the solve reached in its search for a steady state: its interval was not handed over
    if (d.at < idx && left > 0.0) {
      const double dt = std::min(left, linCmtFwdSpan(ind, d.at));
      linCmtFwdGap(d, dt, o);
      left -= dt;
    }
    linCmtFwdEvents(d, ind, op, d.at, true, o);
  }
}

// each amount to its own size (and the rounding of the largest); ss: a steady state since the last interval, which
// rxode2 may have iterated: to 1e-6, its default ssRtol (one stopped by a looser one, 1e-2, reads NA); in: an amount
// the doses bring in, beside which one that is washed out is rounding
static inline bool linCmtFwdSame(const LinCmtDoseFwd::Vec &x, const double *a, bool ss, double in) {
  double big = std::fabs(in);
  for (int c = 0; c < x.size(); ++c) big = std::max(big, std::fabs(a[c]));
  const double own = ss ? 1e-6 : 1e-8, all = ss ? 1e-9 : 1e-12;
  for (int c = 0; c < x.size(); ++c) {
    if (!(std::fabs(x(c) - a[c]) <= own * std::fabs(a[c]) + all * big + 1e-300)) return false;
  }
  return true;
}

// do the infusions followed here give the solve's rates r (depot, central; central alone without a depot)?
static bool linCmtFwdSameRate(const double *b, const double *r, int oral) {
  double off = std::fabs(b[1] - r[oral]), big = std::fabs(r[oral]);
  if (oral) { off = std::max(off, std::fabs(b[0] - r[0])); big = std::max(big, std::fabs(r[0])); }
  return off <= 1e-8 * big + 1e-10;
}

// a solved interval of a record: from `from` over dt at the rates r (r, a: as the solve has them), a, fx the amounts at
// its start and end
struct LinCmtFwdIv {
  int idx;
  double from, dt;
  const double *a, *r;
  const LinCmtDoseFwd::Vec &fx;
};

// Is there a reset after the last solved interval, before record idx?  The solve's clock can go back there, so it is
// compared only without one
static inline bool linCmtFwdReset(const LinCmtDoseFwd &d, rx_solving_options_ind *ind, int idx) {
  for (int j = std::max(d.solved, 0); j < idx; ++j) if (getEvid(ind, IND(ind, ix)[j]) == 3) return true;
  return false;
}

// the time between the last solved interval and a new one
static inline double linCmtFwdLeft(const LinCmtDoseFwd &d, rx_solving_options_ind *ind, const LinCmtFwdIv &v) {
  if (d.solved < 0 || linCmtFwdReset(d, ind, v.idx)) return R_PosInf;
  return v.from - d.end > 1e-10 * (1.0 + std::fabs(v.from)) ? v.from - d.end : 0.0;
}

// the state brought to the start of a new interval; false: the amounts or the rates are not those of the solve
static bool linCmtFwdBegin(LinCmtDoseFwd &d, rx_solving_options_ind *ind, rx_solving_options *op, const LinCmtFwdIv &v,
                           const LinCmtAmtOps &o) {
  linCmtFwdEnd(d);
  if (v.idx == d.at) linCmtFwdDue(d, o);
  linCmtFwdTo(d, ind, op, v.idx, o, linCmtFwdLeft(d, ind, v));
  const double in = std::max(std::fabs(v.r[0]), std::fabs(v.r[o.oral])) * v.dt;
  if (d.bad || !linCmtFwdSame(d.x, v.a, d.ssNew, in)) return false;
  d.ssNew = false;                        // from here on the amounts are the solve's
  // the interval's rates are those of the record before it (LOCF) or of the one that ends it
  if (linCmtFwdRereads(d, v.idx - 1) || linCmtFwdRereads(d, v.idx)) return false;
  d.solved = v.idx;
  d.from = v.from;
  d.s->b.step(v.dt);
  return linCmtFwdSameRate(d.s->b.rateNow(), v.r, o.oral);
}

// is this call of the solve no interval: its search for a steady state, or the look at the rates after one?
static bool linCmtFwdNoRow(LinCmtDoseFwd &d, rx_solving_options_ind *ind, int idx, const double *r, int oral,
                           const Eigen::Matrix<double, Eigen::Dynamic, 1> &th) {
  if (IND(ind, linSS) != 0 || IND(ind, doSS)) {
    d.search = idx;
    if (d.foundAt(idx) == NULL) {
      d.found.push_back(LinCmtDoseFwd::Found());
      d.found.back().at = idx;
    }
    LinCmtDoseFwd::Found &f = *d.foundAt(idx);
    f.th = th;      // the record's own parameters: a later interval can have others (nocb)
    f.rate[0] = r[0]; f.rate[1] = r[oral];
    return true;
  }
  return d.search == idx && linCmtSsFlagAt(ind, idx).any;
}

// Has the interval been taken, or leaves it nothing?  A record at the time of the one before it has no interval of its
// own: a call repeated for it (a second read of the value) gives the interval before it again.  An interval up to a
// reset leaves nothing
static inline bool linCmtFwdTaken(const LinCmtDoseFwd &d, rx_solving_options_ind *ind, const LinCmtFwdIv &v) {
  if (v.dt < 0.0 || v.idx <= d.done || getEvid(ind, IND(ind, ix)[v.idx]) == 3) return true;
  if (v.idx == d.solved) return false;
  if (linCmtFwdReset(d, ind, v.idx)) return !(linCmtFwdSpan(ind, v.idx) > 0.0);
  return v.from < d.end - 1e-8 * std::max(1.0, std::fabs(d.end));
}

// rxode2 takes several intervals for one record when a dose it pushed falls inside; one with the same start is the last
// one done again (a model that mixes linCmt() with ODEs)
static void linCmtFwdRow(LinCmtDoseFwd &d, stan::math::linCmtStan &lc, rx_solving_options_ind *ind,
                         rx_solving_options *op, const LinCmtFwdIv &v,
                         const Eigen::Matrix<double, Eigen::Dynamic, 1> &th, int ncmt, int oral, int trans) {
  if (linCmtFwdNoRow(d, ind, v.idx, v.r, oral, th)) return;
  if (!d.s) linCmtFwdStart(d, ind, op, ncmt + oral, oral);
  d.trans = trans;
  if ((int)th.size() != 2 * ncmt + oral) d.bad = true;
  if (d.bad) { d.solved = std::max(d.solved, v.idx); return; }
  const Eigen::Matrix<double, Eigen::Dynamic, 2> g = stan::math::macros2micros(th, ncmt, trans);
  const LinCmtAmtOps o{lc, g, oral ? th(2 * ncmt) : 0.0, oral};
  if (linCmtFwdTaken(d, ind, v)) return;
  if (v.idx != d.solved || v.from != d.from) {
    if (!linCmtFwdBegin(d, ind, op, v, o)) { d.bad = true; d.solved = v.idx; return; }
  } else {
    d.s->b.restep(v.dt);
  }
  d.end = v.from + v.dt;
  const double *b = d.s->b.rateNow();
  for (int l = 0; l < d.n; ++l) {
    const double *bl = lck::DoseSeq::r1(b, l);
    const bool moves = lck::DoseSeq::any(bl) || !d.T[l].isZero(0.0);
    if (moves) lc.advanceWithRate(d.T[l], g, o.ka, oral ? bl : bl + 1, d.tEnd[l]);
    else d.tEnd[l].setZero(d.m);
  }
  d.xEnd = v.fx;
  linCmtFwdStore(d, v.idx, d.tEnd);
}

// a record the solve did not step to (at the time of the one before it): its state, stored; false without
static bool linCmtFwdTie(LinCmtDoseFwd &d, rx_solving_options_ind *ind, rx_solving_options *op, int idx,
                         const LinCmtAmtOps &o) {
  if (idx <= d.at) return false;
  const int *ix = IND(ind, ix);
  const double t = getTime(ix[idx], ind);
  if (t != getTime(ix[std::max(d.at, 0)], ind)) {
    // the solve steps no interval up to a reset: its rows are read from the reset, which leaves nothing of before
    int j = idx;
    while (j > d.at && getTime(ix[j], ind) == t && getEvid(ind, ix[j]) != 3) --j;
    if (j <= d.at || getTime(ix[j], ind) != t) return false;
  }
  linCmtFwdEnd(d);
  linCmtFwdTo(d, ind, op, idx, o);
  if (d.bad) return false;
  linCmtFwdStore(d, idx, d.T);
  return true;
}

// a direction read before the first dosing record acts: nothing has moved
static bool linCmtFwdStill(const LinCmtDoseFwd &d, int which2) {
  const int z = which2 / RX_LINCMT_ORIGIN_W2 - 16;
  return !d.moded && z >= 0 && z < lck::DOSE_DIRS;
}

// Is record idx's row there?  Rows kept before a record that could not be followed stay; a record the solve did not
// step to is stored here, and the row of the record the state stands at takes its own dose, as the value does.
static bool linCmtFwdReady(LinCmtDoseFwd &d, stan::math::linCmtStan &lc, rx_solving_options_ind *ind,
                           rx_solving_options *op, int idx, const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                           int ncmt, int oral, int trans) {
  bool here = idx < (int)d.have.size() && d.have[idx];
  const bool own = idx == d.at && d.done < idx && IND(ind, _rxFlag) == 11;
  if (d.bad || (here && !own)) return here;
  const Eigen::Matrix<double, Eigen::Dynamic, 2> g = stan::math::macros2micros(th, ncmt, trans);
  const LinCmtAmtOps o{lc, g, oral ? th(2 * ncmt) : 0.0, oral};
  if (!here) here = linCmtFwdTie(d, ind, op, idx, o);
  if (here && idx == d.at && d.done < idx && IND(ind, _rxFlag) == 11) {
    linCmtFwdEnd(d);
    linCmtFwdAfter(d, ind, op, o);
  }
  return here;
}

// which1 = -16: d (output) / d (dose parameter), of f(), rate() and dur() in the logarithm (each dose with its own
// value).  which2 = (4*c + kind) * RX_LINCMT_ORIGIN_W2 + out, kind 0 f(), 1 alag(), 2 rate(), 3 dur() of compartment c,
// out as for -9.  NA: not modeled, or a record the carry does not follow.
static double linCmtFwdRead(LinCmtDoseFwd &d, stan::math::linCmtStan &lc, rx_solving_options_ind *ind,
                            rx_solving_options *op, int idx, const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                            int ncmt, int oral, int trans, int which2) {
  const int m = ncmt + oral, code = lck::LANE_DOSE + which2 / RX_LINCMT_ORIGIN_W2, out = which2 % RX_LINCMT_ORIGIN_W2;
  // before the first interval (a subject whose records have one time has none) everything follows from the records
  if (!d.s || d.solved < 0) linCmtFwdStart(d, ind, op, m, oral);
  if (d.m != m) return NA_REAL;
  const bool here = linCmtFwdReady(d, lc, ind, op, idx, th, ncmt, oral, trans);
  // the lanes hold no direction before the first dosing record acted (linCmtFwdMode())
  const int l = (int)(std::find(d.lane, d.lane + d.n, code) - d.lane);
  if (l == d.n) return !d.bad && linCmtFwdStill(d, which2) ? 0.0 : NA_REAL;
  if (!here) return NA_REAL;
  const double *t = &d.hist[((size_t)idx * d.n + l) * m];
  if (out == RX_LINCMT_ORIGIN_CONC) return t[oral] / lc.getVc(th);
  return (unsigned)out < (unsigned)m ? t[out] : NA_REAL;
}
#endif
