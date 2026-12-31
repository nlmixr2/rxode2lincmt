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
  void hold(int off, Vec &f) const {  // a flow or the amounts
    if (off & lck::STILL) f.setZero();
    if (oral && (off & 1)) f(0) = 0.0;
    if (off & 2) f(oral) = 0.0;
  }
  void drop(const lck::DoseEv &e, Vec &x) const { for (int c = 0; c < x.size(); ++c) x(c) *= 1.0 - e.drop[c]; }
  void add1(double amt, int cmt, Vec &x) const { x(cmt) += amt; }
  double amount(int cmt, const Vec &x) const { return x(cmt); }
  void axpy(double f, const Vec &x, Vec &y) const { y += f * x; }
};

static int linCmtBssReps(linCmtBind &wsp, rx_solving_options_ind *ind, rx_solving_options *op, int idx, int ncmt,
                         int oral0, int trans);

// The kind of dose parameter whose model function calls linCmtB() (ind->_rxFlag); -1: none of them
static inline int linCmtFwdKind(int flag) {
  switch (flag) {
  case 4: return lck::DOSE_F;
  case 5: return lck::DOSE_LAG;
  case 6: return lck::DOSE_RATE;
  case 7: return lck::DOSE_DUR;
  default: return -1;
  }
}

// which1 = -37 with which2 < 0: d parameter / d direction at the record the model is on, which2 = -1 - ((4*c + kind)
// * DOSE_DIRS + direction), kinds and compartments as in the reads of -16.  Kept per record of the event table, twice:
// w has those of the model's run on the record, whose covariates are those of the row (a lagged dose's row lies
// elsewhere), pw those of the call that gave the solve the parameter `read` itself, with the covariates it is read with.
static void linCmtFwdWeight(LinCmtDoseFwd &d, rx_solving_options_ind *ind, int idx, int slot, int read, double v) {
  const int stride = 16 * lck::DOSE_DIRS, n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(ind) : 0;
  const int raw = idx < 0 ? -1 : IND(ind, ix)[idx];
  if (slot >= stride || raw < 0 || raw >= n) return;
  if (read >= 0 && slot / lck::DOSE_DIRS % 4 != read) return;
  std::vector<unsigned char> &have = read < 0 ? d.wHave : d.pHave;
  std::vector<double> &w = read < 0 ? d.w : d.pw;
  const unsigned char bit = read < 0 ? 1 : 1 << read;
  if (have.size() < (size_t)n) { have.resize(n, 0); w.resize((size_t)n * stride, 0.0); }
  if (!have[raw]) std::fill(w.begin() + (size_t)raw * stride, w.begin() + (size_t)(raw + 1) * stride, 0.0);
  have[raw] |= bit;
  if (read >= 0) d.pSeen |= bit;
  w[(size_t)raw * stride + slot] = v;
  d.wN = std::max(d.wN, slot % lck::DOSE_DIRS + 1);
}

// the weights of a parameter (its kind and compartment) as the solve read it at raw record raw; NULL: it did not
static const double *linCmtFwdAsRead(const LinCmtDoseFwd &d, int raw, int cmt, int kind) {
  if (raw < 0 || raw >= (int)d.pHave.size() || (d.pHave[raw] & (1 << kind)) == 0) return NULL;
  return &d.pw[(size_t)(raw * 16 + cmt * 4 + kind) * lck::DOSE_DIRS];
}

// The weights of the parameters that dosing record r (raw record raw) is given with, p[kind * DOSE_DIRS + direction]:
// as the solve read them, else those of its row if that reads the record's own covariates.  A kind that rxode2 reads
// nowhere is not modeled.  false: not known, so the reads are NA
static bool linCmtFwdTake(const LinCmtDoseFwd &d, const lck::DoseRec &r, int raw, double *p) {
  const bool row = raw >= 0 && raw < (int)d.wHave.size() && d.wHave[raw];
  int moves = -1;
  std::fill(p, p + 4 * lck::DOSE_DIRS, 0.0);
  for (int k = 0; k < 4; ++k) {
    if (!lck::doseUses(r.type, k)) continue;
    const double *w = linCmtFwdAsRead(d, raw, r.cmt, k);
    if (w == NULL) {
      if (!row) return false;
      w = &d.w[(size_t)(raw * 16 + r.cmt * 4 + k) * lck::DOSE_DIRS];
      if (d.pSeen != 0 && (d.pSeen & (1 << k)) == 0 && std::count(w, w + lck::DOSE_DIRS, 0.0) == lck::DOSE_DIRS) continue;
      if (moves < 0) moves = _lcDoseCovMoves == NULL || _lcDoseCovMoves(d.ind, r.at);
      if (moves) return false;
    }
    std::copy(w, w + lck::DOSE_DIRS, p + k * lck::DOSE_DIRS);
  }
  return true;
}

// With directions: the stop r of an infusion of a fixed rate or duration is moved by alag() as the solve read it for
// the stop: at the stop's own record, but at the start's for a fixed rate beside a modeled f(), where rxode2 times the
// stop by its start.  Without that read, the start's weights if they are the stop's too.  false: not known
static bool linCmtFwdStopLag(const LinCmtDoseFwd &d, LinCmtDoseFwd::Seq &s, const lck::DoseRec &r) {
  if (r.on < 0 || r.on >= (int)s.list.rec.size()) return true;
  const lck::DoseRec &on = s.list.rec[r.on];
  if (on.type != lck::DoseRec::FIXED_RATE && on.type != lck::DoseRec::FIXED_DUR) return true;
  const int stop = IND(d.ind, ix)[r.at], start = IND(d.ind, ix)[on.at], n = (int)d.wHave.size();
  if (stop == start) return true;  // of a steady state: all by its record
  // (rxode2 tells of an f() without weights, a constant one, too)
  if (on.type == lck::DoseRec::FIXED_RATE &&
      ((d.pSeen & (1 << lck::DOSE_F)) != 0 || (_lcReread != NULL && _lcReread(d.ind, on.at, start) >= 0))) return true;
  // a fixed duration: the rate it takes off has the f() of its own row, which is to move as the one the start added
  const double *f = linCmtFwdAsRead(d, stop, r.cmt, lck::DOSE_F), *f0 = linCmtFwdAsRead(d, start, r.cmt, lck::DOSE_F);
  if (f != NULL && f0 != NULL && !std::equal(f, f + d.dirs, f0)) return false;
  const double *lag = linCmtFwdAsRead(d, stop, r.cmt, lck::DOSE_LAG);
  if (lag != NULL) { s.b.stopLag(r.on, lag); return true; }
  if ((d.pSeen & (1 << lck::DOSE_LAG)) != 0) return true;  // read at the start only (doseAtRecord)
  if (stop < 0 || start < 0 || stop >= n || start >= n || !d.wHave[stop] || !d.wHave[start]) return true;
  if (_lcDoseCovMoves == NULL || _lcDoseCovMoves(d.ind, r.at)) return false;
  const double *w = d.w.data() + (r.cmt * 4 + lck::DOSE_LAG) * lck::DOSE_DIRS;
  const size_t stride = 16 * lck::DOSE_DIRS;
  return std::equal(w + stop * stride, w + stop * stride + d.dirs, w + start * stride);
}

// The weights of a dosing record, with directions.  false: not known (linCmtFwdTake(), linCmtFwdStopLag())
static bool linCmtFwdRec(const LinCmtDoseFwd &d, LinCmtDoseFwd::Seq &s, const lck::DoseRec &r) {
  if (d.dirs == 0) return true;
  if (r.type == lck::DoseRec::STOP) return linCmtFwdStopLag(d, s, r);
  if (r.type == lck::DoseRec::OFF || r.type == lck::DoseRec::RESET || r.type == lck::DoseRec::ON) return true;
  double p[4 * lck::DOSE_DIRS];
  if (!linCmtFwdTake(d, r, IND(d.ind, ix)[r.at], p)) return false;
  s.b.weights(r.cmt, p);
  return true;
}

// The record that gives the modeled infusion started at sorted record start (raw on) its rate() or dur() after the last
// record j of a time: a data record of that time can stand before a dose, at which rxode2 reads nothing again.  -1: none
static int linCmtFwdReadAt(const LinCmtDoseFwd &d, int j, int start, int on) {
  const int *ix = IND(d.ind, ix);
  const double t = linCmtTime(d.ind, ix[j]);
  int from = -1;
  for (int i = j; i >= start && from < 0 && linCmtTime(d.ind, ix[i]) == t; --i) from = _lcReread(d.ind, i, on);
  return from;
}

// The modeled infusion of record k of the list, as rxode2 left it after sorted record j.  false: not known
static bool linCmtFwdMove(LinCmtDoseFwd &d, int j, int k) {
  static const double still[lck::DOSE_DIRS] = {0.0};
  LinCmtDoseFwd::Seq &s = *d.s;
  const lck::DoseRec &r = s.list.rec[k];
  const int on = IND(d.ind, ix)[r.at], kind = s.b.kindOf(k);
  const double r0 = s.b.rateOf(k), r1 = -getDose(d.ind, on + 1);
  // a steady state's stop record need not be the stop the solve has: another rate shows in the amounts (linCmtFwdSame())
  const bool ss = linCmtDoseOf(d.ind, on).ss.any, same = ss || std::fabs(r1 - r0) <= 1e-12 * r0;
  // an rxode2 that does not tell where it reads again gives f() of the row where the infusion starts, too
  if (_lcReread == NULL && !same) return false;
  const double t = linCmtTime(d.ind, IND(d.ind, ix)[j]), end = linCmtTime(d.ind, on + 1);
  if (same && (end <= t || isSameTime(end, t))) return true;  // it stops here: nothing is read again
  // nonmem = TRUE: a start reads the next record's.  It moves with its lag, no change at a fixed time; the steady state
  // of its row is the one of that rate, too
  const int ahead = _lcReread != NULL && linCmtTime(d.ind, on) == t ? linCmtFwdReadAt(d, j, r.at, on) : -1;
  const bool next = ahead > j;
  if (ss && next) {
    const bool seen = d.dirs > 0 && (d.pSeen & (1 << kind)) != 0;
    const double *w = seen ? linCmtFwdAsRead(d, IND(d.ind, ix)[ahead], r.cmt, kind) : still;
    if (w == NULL || (seen && s.b.rereads(k, w))) {
      std::fill(d.have.begin() + r.at, d.have.begin() + j + 1, 0);
      return false;
    }
  }
  const double *p = still;                               // no weight is given: it moves with no direction
  if (d.dirs > 0 && (d.pSeen & (1 << kind)) != 0) {
    if (_lcReread == NULL) return false;
    const int from = linCmtFwdReadAt(d, j, r.at, on);
    if (from >= 0) p = linCmtFwdAsRead(d, IND(d.ind, ix)[from], r.cmt, kind);
    if (from < 0) return same;
    if (p == NULL) return false;                         // read again, its weight is not given
    if (same && !s.b.rereads(k, p)) return true;
  } else if (same) {
    return true;
  } else if (d.dirs > 0 && (s.b.rereads(k, still) || (_lcReread != NULL && linCmtFwdReadAt(d, j, r.at, on) > j))) {
    return false;                                        // weights of the rows alone: not those of this read
  }
  if (ss || (next && !same && s.b.lagged(k))) return false;  // the list has the stops of a steady state already
  s.b.moveInf(k, r1, end - t, p);
  return true;
}

// the running modeled infusions after record j, which rxode2 may have read again there
static void linCmtFwdMoves(LinCmtDoseFwd &d, int j) {
  if (!d.s->b.anyModeled()) return;
  // no time passes between the records of one time: the last of them has the rate that goes on
  if (_lcIndNAllTimes != NULL && j + 1 < _lcIndNAllTimes(d.ind) &&
      linCmtTime(d.ind, IND(d.ind, ix)[j + 1]) == linCmtTime(d.ind, IND(d.ind, ix)[j])) return;
  for (int k = 0; k < (int)d.s->list.rec.size() && !d.bad && !d.stuck; ++k) {
    if (d.s->b.runs(k) && d.s->list.rec[k].at >= 0 && !linCmtFwdMove(d, j, k)) d.stuck = true;
  }
}

// Weights of the rows alone (an rxode2 whose rate() and dur() do not give them): does sorted record j have others than
// a running modeled infusion, which rxode2 may read again there?
static bool linCmtFwdRereads(const LinCmtDoseFwd &d, int j) {
  if (d.dirs == 0 || j < 0 || !d.s->b.anyModeled()) return false;
  const int raw = IND(d.ind, ix)[j];
  if (raw < 0 || raw >= (int)d.wHave.size() || !d.wHave[raw]) return false;
  for (int k = 0; k < (int)d.s->list.rec.size(); ++k) {
    if (!d.s->b.runs(k) || (d.pSeen & (1 << d.s->b.kindOf(k))) != 0) continue;
    const int slot = d.s->list.rec[k].cmt * 4 + d.s->b.kindOf(k);
    if (d.s->b.rereads(k, &d.w[(size_t)(raw * 16 + slot) * lck::DOSE_DIRS])) return true;
  }
  return false;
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
  d.solved = -1;
  d.wN = d.pSeen = 0;
  d.wHave.clear();
  d.pHave.clear();
}

// The model times of the subject.  One that the states move is sorted again: the solve then steps twice to one position,
// and what is read at that time moves with the parameters
static void linCmtFwdMt(LinCmtDoseFwd &d) {
  d.mt.clear();
  const int n = _lcIndNAllTimes != NULL ? _lcIndNAllTimes(d.ind) : 0;
  for (int i = 0; i < n; ++i) {
    const int raw = IND(d.ind, ix)[i], evid = getEvid(d.ind, raw);
    if (evid > 9 && evid < 100) d.mt.push_back(std::make_pair(raw, linCmtTime(d.ind, raw)));
  }
}

// has one moved?  Then nothing is followed, and what is kept from the record the state stands at on is of other records
static void linCmtFwdMtMoved(LinCmtDoseFwd &d) {
  if (d.bad || std::none_of(d.mt.begin(), d.mt.end(), [&](const std::pair<int, double> &m) {
        return linCmtTime(d.ind, m.first) != m.second;
      })) return;
  d.bad = true;
  const size_t at = std::max(d.at, 0);
  if (at < d.have.size()) std::fill(d.have.begin() + at, d.have.end(), 0);
}

static void linCmtFwdStart(LinCmtDoseFwd &d, rx_solving_options_ind *ind, rx_solving_options *op, int m, int oral) {
  double val[16];
  d.m = m; d.n = 0;
  d.ind = ind; d.oral = oral; d.dirs = 0; d.moded = false;
  const int mask = linCmtFwdLanes(ind, op, m);
  for (int l = 0; l < 4 * m; ++l) {
    if ((mask & (1 << l)) == 0) continue;
    val[d.n] = l % 4 == lck::DOSE_F ? 1.0 : 0.0;
    d.lane[d.n++] = lck::LANE_DOSE + l;
  }
  d.s.reset(new LinCmtDoseFwd::Seq(ind, oral, d.lane, val, d.n));
  d.at = d.solved = d.done = -1;
  d.bad = d.ssNew = d.moved = d.met = d.split = d.stuck = false;
  d.gEnd.resize(0, 2);
  d.from = d.end = NAN;
  d.x.resize(m);
  for (int c = 0; c < m; ++c) d.x(c) = linCmtOriginIni0(ind, op, c);
  d.T.assign(d.n, LinCmtDoseFwd::Vec::Zero(m));
  d.xEnd = d.x; d.tEnd = d.T;
  d.hist.clear(); d.have.clear();
  linCmtFwdMt(d);
}

static inline void linCmtFwdStore(LinCmtDoseFwd &d, int idx, const std::vector<LinCmtDoseFwd::Vec> &T) {
  const size_t w = (size_t)d.n * d.m;
  if (d.have.size() <= (size_t)idx) { d.have.resize(idx + 1, 0); d.hist.resize((size_t)(idx + 1) * w, 0.0); }
  double *h = &d.hist[(size_t)idx * w];
  for (int l = 0; l < d.n; ++l) for (int c = 0; c < d.m; ++c) *h++ = T[l](c);
  d.have[idx] = 1;
}

// something moves in time here, with the parameters of o; met: it finds amounts or rates (linCmtFwdTurned())
static void linCmtFwdMark(LinCmtDoseFwd &d, const LinCmtAmtOps &o, bool met) {
  d.split = d.split || (d.moved && (d.gJump != o.g || d.kaJump != o.ka));
  d.moved = true;
  d.met = d.met || met;
  d.gJump = o.g;
  d.kaJump = o.ka;
}

// does the event move in time with a lane?
static inline bool linCmtFwdInTime(const lck::DoseEv &e) {
  return std::any_of(e.t1, e.t1 + e.n, [](double t) { return t != 0.0; });
}

// one event on (x, T)
static inline void linCmtFwdJump(LinCmtDoseFwd &d, LinCmtDoseFwd::Seq &s, const lck::DoseRec &r, LinCmtDoseFwd::Vec &x,
                                 std::vector<LinCmtDoseFwd::Vec> &T, const LinCmtAmtOps &o) {
  if (!linCmtFwdRec(d, s, r)) d.bad = true;
  s.b.event(r);
  const lck::DoseEv &e = s.q.ev.back();
  const double *b0 = s.q.rate(e.b0);
  if (linCmtFwdInTime(e)) {
    linCmtFwdMark(d, o, !x.isZero(0.0) || b0[0] != 0.0 || b0[1] != 0.0);
  }
  lck::doseJump(e, b0, s.q.rate(e.b1), d.n, x, T.data(), o);
}

// Did an event that moves in time meet a change of the parameters to those of o?  doseJump() has one set for both sides:
// a covariate changes at a time of the data, but with nonmem = TRUE at the lagged dose, and moves with it
static bool linCmtFwdTurned(const LinCmtDoseFwd &d, const LinCmtAmtOps &o) {
  if (!d.moved) return false;
  if (d.split || d.gJump != o.g || d.kaJump != o.ka) return true;
  return d.met && d.gEnd.size() > 0 && (d.gEnd != o.g || d.kaEnd != o.ka);
}

// (x, T) over the step a
static void linCmtFwdFlow(const LinCmtDoseFwd &d, const lck::Disp<double> &dp, const lck::DoseSeg &a,
                          LinCmtDoseFwd::Vec &x, std::vector<LinCmtDoseFwd::Vec> &T) {
  const double *b = d.s->q.rate(a.b);
  double y[4];
  if (a.dt <= 0.0) return;
  lck::propagate(dp, x.data(), b[0], b[1], a.dt, y);
  std::copy(y, y + d.m, x.data());
  for (int l = 0; l < d.n; ++l) {
    const double *bl = lck::DoseSeq::r1(b, l);
    lck::propagate(dp, T[l].data(), bl[0], bl[1], a.dt, y);
    std::copy(y, y + d.m, T[l].data());
  }
}

// the events [e0, e1) of the list on (x, T)
static void linCmtFwdJumps(const LinCmtDoseFwd &d, int e0, int e1, const LinCmtAmtOps &o, LinCmtDoseFwd::Vec &x,
                           std::vector<LinCmtDoseFwd::Vec> &T) {
  const lck::DoseSeq &q = d.s->q;
  for (int i = e0; i < e1; ++i) {
    const lck::DoseEv &e = q.ev[i];
    lck::doseJump(e, q.rate(e.b0), q.rate(e.b1), d.n, x, T.data(), o);
  }
}

// (x, T) through one interval of the steady state k
static void linCmtFwdCycle(const LinCmtDoseFwd &d, const lck::DoseSs &k, const lck::Disp<double> &dp,
                           const LinCmtAmtOps &o, LinCmtDoseFwd::Vec &x, std::vector<LinCmtDoseFwd::Vec> &T) {
  for (int i = k.c0; i < k.c1; ++i) {
    const lck::DoseSeg &a = d.s->q.cyc[i];
    linCmtFwdJumps(d, a.e0, a.e1, o, x, T);
    linCmtFwdFlow(d, dp, a, x, T);
  }
}

// The steady state just before the record: the amounts and tangents one interval gives back.  An interval is affine
// with the propagator E of the amounts for all of them, so y = E y + (the interval from 0); a constant infusion:
// K y + b = 0.
static void linCmtFwdPeriodic(const LinCmtDoseFwd &d, const lck::DoseSs &k, const lck::Disp<double> &dp,
                              const LinCmtAmtOps &o, LinCmtDoseFwd::Vec &x, std::vector<LinCmtDoseFwd::Vec> &T) {
  typedef LinCmtDoseFwd::Vec Vec;
  const int m = d.m;
  const double none[2] = {0.0, 0.0};
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> A(m, m);
  x = Vec::Zero(m);
  T.assign(d.n, Vec::Zero(m));
  for (int c = 0; c < m; ++c) {
    const Vec e = Vec::Unit(m, c);
    double y[4];
    if (k.constant) { const Vec f = o.flow(e, none); std::copy(f.data(), f.data() + m, y); }
    else lck::propagate(dp, e.data(), 0.0, 0.0, k.ii, y);
    for (int i = 0; i < m; ++i) A(i, c) = k.constant ? -y[i] : (i == c ? 1.0 : 0.0) - y[i];
  }
  const Eigen::PartialPivLU<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> > lu(A);
  if (k.constant) {
    const double *b = d.s->q.rate(d.s->q.cyc[k.c0].b);
    const Vec zero = Vec::Zero(m);
    x = lu.solve(o.flow(zero, b));
    for (int l = 0; l < d.n; ++l) T[l] = lu.solve(o.flow(zero, lck::DoseSeq::r1(b, l)));
    return;
  }
  linCmtFwdCycle(d, k, dp, o, x, T);
  x = lu.solve(x).eval();
  Vec x0 = x;
  T.assign(d.n, Vec::Zero(m));
  linCmtFwdCycle(d, k, dp, o, x0, T);
  for (Vec &t : T) t = lu.solve(t).eval();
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
    const linCmtDose d = linCmtDoseOf(ind, k);
    if (d.evid < 100 || d.cmt != cmt || d.whI != whI || d.wh0 == EVID0_INFRM) continue;
    if (ISNAN(amt) || getDose(ind, k) == amt) return k;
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
    if (linCmtTold(ind, j, &f) == start) return k;
  }
  return linCmtFwdFind(ind, start, linCmtDoseOf(ind, start).cmt, stopFlag, -getDose(ind, start));
}

// The time of raw record raw of a steady state, alag() read with the covariates of raw record from, or (not known as the
// solve read it) with those of the present record: the same for all, so a length does not depend on them
static double linCmtFwdSsTime(const LinCmtDoseList &l, int raw, int from) {
  if (l.asRead) return linCmtTimeFrom(l.ind, raw, from);
  const linCmtAsk ask(l.ind);
  return getTime(raw, l.ind);
}

// the infusion of a steady state: its stop and with it its length and a modeled rate
static bool linCmtFwdSsInf(LinCmtDoseList &l, int at, int start, int whI, lck::SsDose &p) {
  rx_solving_options_ind *ind = l.ind;
  const bool model = p.r.type == lck::DoseRec::MODEL_RATE || p.r.type == lck::DoseRec::MODEL_DUR;
  const int stop = linCmtFwdStopOf(ind, at, start, whI);
  if (stop < 0) return false;
  // the whole regimen has the alag() of its record, not the one of the stop's covariates
  p.len = linCmtFwdSsTime(l, stop, start) - linCmtFwdSsTime(l, start, start);
  if (model) p.r.rate = -getDose(ind, stop);
  l.skip.push_back(stop);
  if (p.lagged) l.skip.push_back(start);
  return p.len > 0.0 && R_FINITE(p.len);
}

// a constant infusion; at a modeled rate no record keeps the rate: the solve's (linCmtBind::ssRec)
static bool linCmtFwdSsConstant(const lcSsStage *solved, int oral, lck::SsDose &p) {
  if (p.r.type != lck::DoseRec::MODEL_RATE) {
    return p.r.type == lck::DoseRec::FIXED_RATE || p.r.type == lck::DoseRec::FIXED_DUR;
  }
  if (solved == NULL) return false;
  p.r.rate = solved->rate[p.r.cmt == 0 ? 0 : oral];
  return p.r.rate > 0.0;
}

// how the solve found the steady state of the record at sorted position j; NULL: not known
static const lcSsStage *linCmtFwdSolved(const linCmtBind &b, int j) {
  if (j >= (int)b.ssRec.size() || b.ssRec[j].state == 0) return NULL;
  const stan::math::linCmtStan::etaSs &ss = b.ssRec[j].ss;
  return &(ss.cycle.empty() ? ss.seq : ss.cycle)[0];
}

// can the list follow an iteration that stopped after p.reps intervals?  Not yet with a lag, or a constant infusion
static bool linCmtFwdSsReps(const lck::SsDose &p) { return p.reps == 0 || (p.reps > 0 && !p.lagged && !p.constant); }

// Has the arrival of a lagged steady state (raw record start) the weights of its record raw?  A dose tied with it can
// give the arrival another covariate; the steady state is of the record's alag(), but of the arrival's rate() or dur()
static bool linCmtFwdSsOne(const LinCmtDoseFwd &d, int raw, int start, int cmt) {
  if (d.dirs == 0) return true;
  for (int k = lck::DOSE_LAG; k <= lck::DOSE_DUR; ++k) {
    const double *a = linCmtFwdAsRead(d, raw, cmt, k), *b = linCmtFwdAsRead(d, start, cmt, k);
    if (a != NULL && b != NULL && !std::equal(a, a + d.dirs, b)) return false;
  }
  return true;
}

// The regimen of the steady-state record j (rec), from the table: a lagged dose follows as an ordinary record, an
// infusion has its stop.  Both are left to DoseBuild::isDue() for an infusion (skip).
static bool linCmtFwdSsRead(LinCmtDoseList &l, linCmtBind &b, rx_solving_options *op, int j, const linCmtDose &rec,
                            int oral, int m, int trans, lck::SsDose &p) {
  rx_solving_options_ind *ind = l.ind;
  const int raw = IND(ind, ix)[j];
  p.r = lck::DoseRec{j, linCmtStarts(rec.whI), rec.cmt, getDose(ind, raw), 0.0, -1};
  linCmtApplied(ind, j, &p.r.f);
  p.reps = linCmtBssReps(b, ind, op, j, m - oral, oral, trans);
  p.adds = rec.ss.adds;
  p.lagged = rec.ss.lagged;
  p.constant = rec.ss.constant;
  p.ii = _lcIndIi != NULL ? _lcIndIi(ind, raw) : 0.0;
  p.lag = p.len = 0.0;
  if (!linCmtFwdSsReps(p)) return false;
  if (p.constant) return linCmtFwdSsConstant(linCmtFwdSolved(b, j), oral, p);
  const int start = p.lagged ? linCmtFwdFind(ind, raw, linCmtDoseOf(ind, raw).cmt, rec.whI, p.r.amt) : raw;
  if (p.r.type == lck::DoseRec::STOP || start < 0 || !(p.ii > 0.0) || !R_FINITE(p.ii)) return false;
  if (p.lagged && !linCmtFwdSsOne(b.fwd, raw, start, p.r.cmt)) return false;
  p.lag = p.lagged ? linCmtFwdSsTime(l, start, raw) - linCmtFwdSsTime(l, raw, raw) : 0.0;
  if (!(p.lag >= 0.0) || !R_FINITE(p.lag)) return false;
  return p.r.type == lck::DoseRec::BOLUS || linCmtFwdSsInf(l, p.r.at, start, rec.whI, p);
}

// the starts and stops of a steady state due at the present time
static void linCmtFwdDue(LinCmtDoseFwd &d, const LinCmtAmtOps &o) {
  LinCmtDoseFwd::Seq &s = *d.s;
  for (lck::DoseRec r; s.b.isDue(r);) {
    s.list.rec.push_back(r);
    linCmtFwdJump(d, s, r, d.x, d.T, o);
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
    const double next = std::min(end, d.s->b.nextDue()), step = next - d.s->b.now();
    if (step > 0.0) {
      d.s->b.step(step);
      linCmtFwdFlow(d, dp, d.s->q.seg.back(), d.x, d.T);
    }
    if (next >= end) break;
    linCmtFwdDue(d, o);
    if (off == d.s->b.heldNow()) continue;
    off = d.s->b.heldNow();   // a dose turned one on
    linCmtFwdDisp(o, off, dp);
  }
}

// A steady-state record: the event of the list (DoseBuild::steady()), then what is due with it
static void linCmtFwdSs(LinCmtDoseFwd &d, const lck::SsDose &p, const LinCmtAmtOps &o) {
  LinCmtDoseFwd::Seq &s = *d.s;
  s.b.steady(p);
  s.list.rec.resize(s.b.records(), p.r);
  const lck::DoseSs &k = s.q.ss.back();
  lck::Disp<double> dp;
  linCmtFwdDisp(o, 0, dp);
  // its own event alone: those before it in the segment, doses at the same time, have acted
  linCmtFwdJumps(d, s.q.seg.back().e1 - 1, s.q.seg.back().e1, o, d.x, d.T);
  LinCmtDoseFwd::Vec x;
  std::vector<LinCmtDoseFwd::Vec> T;
  if (k.reps > 0) {
    x = d.x;
    T = d.T;
    for (int i = 0; i < k.reps; ++i) linCmtFwdCycle(d, k, dp, o, x, T);
  } else {
    linCmtFwdPeriodic(d, k, dp, o, x, T);
  }
  if (k.depot) {
    x.tail(d.m - d.oral).setZero();
    for (LinCmtDoseFwd::Vec &t : T) t.tail(d.m - d.oral).setZero();
  }
  if (k.arrive >= 0) {  // of a constant infusion
    linCmtFwdJumps(d, k.arrive, k.arrive + 1, o, x, T);
    if (linCmtFwdInTime(s.q.ev[k.arrive])) linCmtFwdMark(d, o, true);
  }
  d.x = k.replaces ? x : LinCmtDoseFwd::Vec(d.x + x);
  for (int l = 0; l < d.n; ++l) d.T[l] = k.replaces ? T[l] : LinCmtDoseFwd::Vec(d.T[l] + T[l]);
  d.ssNew = true;
  linCmtFwdDue(d, o);
}

// Does a steady state on top of what is there (ss = 2) end a running infusion at a time that moves with its alag()
// (ssAtDoseTime = FALSE)?  DoseBuild::steady() has no derivative for that
static bool linCmtFwdSsCuts(const LinCmtDoseFwd &d, const lck::SsDose &p) {
  if (!p.adds || p.lagged || p.constant) return false;
  const lck::DoseBuild &b = d.s->b;
  if (b.rateNow()[0] == 0.0 && b.rateNow()[1] == 0.0) return false;
  for (int l = 0; l < d.n; ++l) if (b.weight(p.r.cmt, lck::DOSE_LAG, l) != 0.0) return true;
  return false;
}

// The steady state of record j (rec), solved with the parameters the solve had there
static void linCmtFwdSsRecord(linCmtBind &b, rx_solving_options_ind *ind, rx_solving_options *op, int j,
                              const linCmtDose &rec, const LinCmtAmtOps &o) {
  LinCmtDoseFwd &d = b.fwd;
  lck::SsDose p;
  d.s->list.asRead = d.dirs > 0 ? (d.pSeen & (1 << lck::DOSE_LAG)) != 0 : _lcReread != NULL;
  if (!linCmtFwdSsRead(d.s->list, b, op, j, rec, o.oral, d.m, d.trans, p)) { d.bad = true; return; }
  if (!linCmtFwdRec(d, *d.s, p.r)) d.bad = true;
  if (linCmtFwdSsCuts(d, p)) { d.bad = true; return; }
  const lcSsStage *solved = linCmtFwdSolved(b, j);
  if (solved == NULL) { linCmtFwdSs(d, p, o); return; }
  const int ncmt = d.m - d.oral;
  const LinCmtDoseFwd::Vec th = Eigen::Map<const LinCmtDoseFwd::Vec>(solved->th, 2 * ncmt + d.oral);
  const Eigen::Matrix<double, Eigen::Dynamic, 2> g = stan::math::macros2micros(th, ncmt, d.trans);
  linCmtFwdSs(d, p, LinCmtAmtOps{o.lc, g, d.oral ? th(2 * ncmt) : 0.0, d.oral});
}

// Does the time of a dosing record that the solve did not apply move with a dose parameter?  Its row stays there, and
// the parameters can change at it.  A stop also moves with f() (at a given or modeled rate), rate() or dur()
static bool linCmtFwdShifts(const LinCmtDoseFwd &d, int raw, int cmt, int whI) {
  const bool rate = whI == EVIDF_MODEL_RATE_OFF, dur = whI == EVIDF_MODEL_DUR_OFF;
  const bool f = rate || (whI == EVIDF_INF_RATE && getDose(d.ind, raw) < 0.0);
  const bool by[4] = {f, true, rate, dur};               // DOSE_F, DOSE_LAG, DOSE_RATE, DOSE_DUR
  for (int k = 0; k < 4; ++k) {
    if (!by[k]) continue;
    const double *w = d.dirs > 0 ? linCmtFwdAsRead(d, raw, cmt, k) : NULL;
    for (int l = 0; l < d.n; ++l) if ((w != NULL ? w[l] : d.s->b.weight(cmt, k, l)) != 0.0) return true;
  }
  return false;
}

// record j's events: a reset acts before the interval that ends at j (own), everything else after it
static void linCmtFwdEvents(linCmtBind &b, rx_solving_options_ind *ind, rx_solving_options *op, int j, bool own,
                            const LinCmtAmtOps &o) {
  if (j < 0) return;
  LinCmtDoseFwd &d = b.fwd;
  const linCmtDose rec = linCmtDoseOf(ind, IND(ind, ix)[j], OPT(op, linOffset));
  if ((rec.evid == 3) != own) return;
  if (rec.evid >= 100) linCmtFwdMode(d);
  LinCmtDoseFwd::Seq &s = *d.s;
  const int kind = s.list.add(j, rec, op, d.m);
  if (kind == -2) d.bad = true;
  if (kind < 0 || kind == lck::DoseRec::PUSHED) {         // linCmtFwdDue() has those of a steady state
    const int raw = IND(ind, ix)[j];
    if (rec.evid >= 100 && raw >= 0 && rec.cmt >= 0 && rec.cmt < d.m && linCmtFwdShifts(d, raw, rec.cmt, rec.whI)) {
      linCmtFwdMark(d, o, true);
    }
    return;
  }
  if (kind == lck::DoseRec::STEADY) { linCmtFwdSsRecord(b, ind, op, j, rec, o); return; }
  const lck::DoseRec r = s.list.rec.back();
  linCmtFwdJump(d, s, r, d.x, d.T, o);
  if (!own) return;
  d.moved = d.met = d.split = d.stuck = false;           // nothing of before a reset is left
  d.gEnd.resize(0, 2);
  for (int c = 0; c < d.m; ++c) d.x(c) = linCmtOriginIni0(ind, op, c);
}

// each amount to its own size (and the rounding of the largest); ss: a steady state since the last interval, which
// rxode2 may have iterated: to 1e-5, what its default ssRtol leaves (one stopped by 1e-2 reads NA); in: an amount
// the doses bring in, beside which one that is washed out is rounding
static inline bool linCmtFwdSame(const LinCmtDoseFwd::Vec &x, const double *a, bool ss, double in) {
  double big = std::fabs(in);
  for (int c = 0; c < x.size(); ++c) big = std::max(big, std::fabs(a[c]));
  const double own = ss ? 1e-5 : 1e-8, all = ss ? 1e-9 : 1e-12;
  for (int c = 0; c < x.size(); ++c) {
    if (!(std::fabs(x(c) - a[c]) <= own * std::fabs(a[c]) + all * big + 1e-300)) return false;
  }
  return true;
}

// Are the amounts at observation idx (evid 0, 2 or a model time) other than the solve's?  No interval compared them
// where the solve took none since the events of the same time
static bool linCmtFwdStrays(const LinCmtDoseFwd &d, rx_solving_options_ind *ind, rx_solving_options *op, int idx) {
  const int evid = getEvid(ind, IND(ind, ix)[idx]);
  if (idx == d.solved || !(evid == 0 || evid == 2 || (evid > 9 && evid < 100))) return false;
  return !linCmtFwdSame(d.x, getAdvan(idx), d.ssNew, 0.0);
}

// Has the steady state of the modeled infusion at record idx another rate in the solve?  With nonmem = TRUE rxode2 reads
// it again at the next record, so nothing from here on is the solve's
static bool linCmtFwdAhead(const LinCmtDoseFwd &d, rx_solving_options_ind *ind, rx_solving_options *op, int idx) {
  const int raw = IND(ind, ix)[idx];
  return _lcReread != NULL && linCmtDoseOf(ind, raw).ss.any && _lcReread(ind, idx, raw) > idx &&
    !linCmtFwdSame(d.x, getAdvan(idx), d.ssNew, 0.0);
}

// record d.at's events that follow its interval: what its row is read with (a dose is part of its row's value)
static inline void linCmtFwdAfter(linCmtBind &b, rx_solving_options_ind *ind, rx_solving_options *op,
                                  const LinCmtAmtOps &o) {
  LinCmtDoseFwd &d = b.fwd;
  if (d.done >= d.at) return;
  d.done = d.at;
  linCmtFwdEvents(b, ind, op, d.at, false, o);
  linCmtFwdDue(d, o);
  d.bad = d.bad || linCmtFwdAhead(d, ind, op, d.at);
  if (!d.bad && !d.stuck && !linCmtFwdTurned(d, o) && !linCmtFwdStrays(d, ind, op, d.at)) linCmtFwdStore(d, d.at, d.T);
  else if (d.at < (int)d.have.size()) d.have[d.at] = 0;  // the row of before its dose is not the record's
  linCmtFwdMoves(d, d.at);                               // from here on: not of the row above
}

// the state at the end of the last solved interval, if its record's events have not acted yet
static inline void linCmtFwdEnd(LinCmtDoseFwd &d) {
  if (d.at >= 0 && d.at == d.solved && d.done < d.at) { d.x = d.xEnd; d.T = d.tEnd; }
}

// from the record before sorted record idx to idx, by the event table; 0 for the first record and at one time
static inline double linCmtFwdSpan(rx_solving_options_ind *ind, int idx) {
  if (idx <= 0) return 0.0;
  const double t = linCmtTime(ind, IND(ind, ix)[idx]), from = linCmtTime(ind, IND(ind, ix)[idx - 1]);
  return isSameTime(t, from) ? 0.0 : t - from;  // as the solve
}

// left: the time in between at most (the event table's times can move after the solve has used them)
// the state before the interval that ends at record idx; the records in between are at the time of the one before them
static inline void linCmtFwdTo(linCmtBind &b, rx_solving_options_ind *ind, rx_solving_options *op, int idx,
                               const LinCmtAmtOps &o, double left = R_PosInf) {
  LinCmtDoseFwd &d = b.fwd;
  linCmtWalk(d.at, idx - 1, idx, [&](int j, bool own) {
    if (!own) { linCmtFwdAfter(b, ind, op, o); return true; }
    d.at = j;
    // a record the solve reached in its search for a steady state: its interval was not handed over
    if (j < idx && left > 0.0) {
      const double dt = std::min(left, linCmtFwdSpan(ind, j));
      linCmtFwdGap(d, dt, o);
      left -= dt;
    }
    linCmtFwdEvents(b, ind, op, j, true, o);
    return true;
  });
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
static bool linCmtFwdBegin(linCmtBind &b, rx_solving_options_ind *ind, rx_solving_options *op, const LinCmtFwdIv &v,
                           const LinCmtAmtOps &o) {
  LinCmtDoseFwd &d = b.fwd;
  linCmtFwdEnd(d);
  if (v.idx == d.at) linCmtFwdDue(d, o);
  linCmtFwdTo(b, ind, op, v.idx, o, linCmtFwdLeft(d, ind, v));
  const double in = std::max(std::fabs(v.r[0]), std::fabs(v.r[o.oral])) * v.dt;
  if (d.bad || d.stuck || !linCmtFwdSame(d.x, v.a, d.ssNew, in)) return false;
  d.ssNew = false;                        // from here on the amounts are the solve's
  if (linCmtFwdTurned(d, o)) return false;
  d.moved = d.met = false;
  // the interval's rates are those of the record before it (LOCF) or of the one that ends it
  if (linCmtFwdRereads(d, v.idx - 1) || linCmtFwdRereads(d, v.idx)) return false;
  d.solved = v.idx;
  d.from = v.from;
  d.s->b.step(v.dt);
  return linCmtFwdSameRate(d.s->b.rateNow(), v.r, o.oral);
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

// the tangents over the interval the kernel is set for
static inline void linCmtFwdTangents(LinCmtDoseFwd &d, stan::math::linCmtStan &lc,
                                     const Eigen::Matrix<double, Eigen::Dynamic, 2> &g, double ka) {
  const double *b = d.s->b.rateNow();
  for (int l = 0; l < d.n; ++l) {
    const double *bl = lck::DoseSeq::r1(b, l);
    const bool moves = lck::DoseSeq::any(bl) || !d.T[l].isZero(0.0);
    if (moves) lc.advanceWithRate(d.T[l], g, ka, d.oral ? bl : bl + 1, d.tEnd[l]);
    else d.tEnd[l].setZero(d.m);
  }
}

// rxode2 takes several intervals for one record when a dose it pushed falls inside; one with the same start is the last
// one done again (a model that mixes linCmt() with ODEs)
static void linCmtFwdRow(linCmtBind &wsp, stan::math::linCmtStan &lc, rx_solving_options_ind *ind,
                         rx_solving_options *op, const LinCmtFwdIv &v,
                         const Eigen::Matrix<double, Eigen::Dynamic, 1> &th, int ncmt, int oral, int trans) {
  if (IND(ind, linSS) != 0 || IND(ind, doSS)) return;  // the search for a steady state is no interval
  if (IND(ind, _rxFlag) == 8) return;                  // nor is a model time read at the time it was solved to
  LinCmtDoseFwd &d = wsp.fwd;
  if (!d.s) linCmtFwdStart(d, ind, op, ncmt + oral, oral);
  d.trans = trans;
  linCmtFwdMtMoved(d);
  if ((int)th.size() != 2 * ncmt + oral) d.bad = true;
  if (d.bad) { d.solved = std::max(d.solved, v.idx); return; }
  const Eigen::Matrix<double, Eigen::Dynamic, 2> g = stan::math::macros2micros(th, ncmt, trans);
  const LinCmtAmtOps o{lc, g, oral ? th(2 * ncmt) : 0.0, oral};
  if (linCmtFwdTaken(d, ind, v)) return;
  if (v.idx != d.solved || v.from != d.from) {
    if (!linCmtFwdBegin(wsp, ind, op, v, o)) { d.bad = true; d.solved = v.idx; return; }
  } else {
    d.s->b.restep(v.dt);
  }
  d.end = v.from + v.dt;
  linCmtFwdTangents(d, lc, g, o.ka);
  d.gEnd = g;
  d.kaEnd = o.ka;
  d.xEnd = v.fx;
  linCmtFwdStore(d, v.idx, d.tEnd);
}

// a record the solve did not step to (at the time of the one before it): its state, stored; false without
static bool linCmtFwdTie(linCmtBind &b, rx_solving_options_ind *ind, rx_solving_options *op, int idx,
                         const LinCmtAmtOps &o) {
  LinCmtDoseFwd &d = b.fwd;
  if (idx <= d.at) return false;
  const int *ix = IND(ind, ix);
  const double t = linCmtTime(ind, ix[idx]);
  if (t != linCmtTime(ind, ix[std::max(d.at, 0)])) {
    // the solve steps no interval up to a reset: its rows are read from the reset, which leaves nothing of before
    int j = idx;
    while (j > d.at && linCmtTime(ind, ix[j]) == t && getEvid(ind, ix[j]) != 3) --j;
    if (j <= d.at || linCmtTime(ind, ix[j]) != t) return false;
  }
  linCmtFwdEnd(d);
  linCmtFwdTo(b, ind, op, idx, o);
  d.bad = d.bad || linCmtFwdAhead(d, ind, op, idx);
  if (d.bad || d.stuck || linCmtFwdTurned(d, o) || linCmtFwdStrays(d, ind, op, idx)) return false;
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
static bool linCmtFwdReady(linCmtBind &b, stan::math::linCmtStan &lc, rx_solving_options_ind *ind,
                           rx_solving_options *op, int idx, const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                           int ncmt, int oral, int trans) {
  LinCmtDoseFwd &d = b.fwd;
  linCmtFwdMtMoved(d);
  bool here = idx < (int)d.have.size() && d.have[idx];
  const bool own = idx == d.at && d.done < idx && IND(ind, _rxFlag) == 11;
  if (d.bad || (here && !own)) return here;
  const Eigen::Matrix<double, Eigen::Dynamic, 2> g = stan::math::macros2micros(th, ncmt, trans);
  const LinCmtAmtOps o{lc, g, oral ? th(2 * ncmt) : 0.0, oral};
  if (!here) here = linCmtFwdTie(b, ind, op, idx, o);
  if (here && idx == d.at && d.done < idx && IND(ind, _rxFlag) == 11) {
    linCmtFwdEnd(d);
    linCmtFwdAfter(b, ind, op, o);
    here = d.have[idx];
  }
  return here;
}

// which1 = -16: d (output) / d (dose parameter), of f(), rate() and dur() in the logarithm (each dose with its own
// value).  which2 = (4*c + kind) * RX_LINCMT_ORIGIN_W2 + out, kind 0 f(), 1 alag(), 2 rate(), 3 dur() of compartment c,
// out as for -9.  NA: not modeled, or a record the carry does not follow.
static double linCmtFwdRead(linCmtBind &b, stan::math::linCmtStan &lc, rx_solving_options_ind *ind,
                            rx_solving_options *op, int idx, const Eigen::Matrix<double, Eigen::Dynamic, 1> &th,
                            int ncmt, int oral, int trans, int which2) {
  const int m = ncmt + oral, code = lck::LANE_DOSE + which2 / RX_LINCMT_ORIGIN_W2, out = which2 % RX_LINCMT_ORIGIN_W2;
  LinCmtDoseFwd &d = b.fwd;
  // before the first interval (a subject whose records have one time has none) everything follows from the records
  if (!d.s || d.solved < 0) linCmtFwdStart(d, ind, op, m, oral);
  if (d.m != m) return NA_REAL;
  const bool here = linCmtFwdReady(b, lc, ind, op, idx, th, ncmt, oral, trans);
  // the lanes hold no direction before the first dosing record acted (linCmtFwdMode())
  const int l = (int)(std::find(d.lane, d.lane + d.n, code) - d.lane);
  if (l == d.n) return !d.bad && linCmtFwdStill(d, which2) ? 0.0 : NA_REAL;
  if (!here) return NA_REAL;
  const double *t = &d.hist[((size_t)idx * d.n + l) * m];
  if (out == RX_LINCMT_ORIGIN_CONC) return t[oral] / lc.getVc(th);
  return (unsigned)out < (unsigned)m ? t[out] : NA_REAL;
}
#endif
