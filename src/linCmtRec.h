#ifndef __LINCMTREC_H__
#define __LINCMTREC_H__
// A record sequence of the kernel (dose or steady state, then one step) and its forward run: the reference lanes
// of the adjoint (linCmtEig.h) and the replay of the per-subject tape (linCmtAdjTape.h)
#include "linCmtKernel.h"
#include "linCmtTape.h"
#include <algorithm>
#include <array>
#include <vector>
namespace lck {
  template <class T> using Amts = std::vector<std::array<T, MS> >;

  // a steady state found while central is off: nothing but the depot
  template <class T> void emptyHeldSs(const Rec& r, int oral, int n, T *x) {
    if (r.ss != 0 && r.off == OFF_SS) for (int i = oral; i < n; ++i) x[i] = T(0.0);
  }

  // the stages of a steady state from the amounts w: d into cmt, then each step
  template <class T> void recStages(const Disp<T>& dp, const std::vector<Stage>& stages, int cmt, T *w) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    T v[MS];
    for (const Stage& s : stages) {
      w[cmt] = w[cmt] + s.d;
      propagate(dp, w, s.b[0], s.b[1], s.dt, v);
      for (int i = 0; i < n; ++i) w[i] = v[i];
    }
  }

  // the periodic state x of record r: its cycle, or a closed form (d: the bolus into r.cmt); of one that stopped early
  // the cycles made from x
  template <class T> void recPeriodic(const Disp<T>& dp, const Rec& r, const T *d, T *x) {
    if (r.reps > 0) {
      recStages(dp, r.lead, r.cmt, x);
      for (int k = 0; k < r.reps; ++k) recStages(dp, r.cyc, r.cmt, x);
    } else if (!r.cyc.empty()) {  // the fixed point of the cycle: its amounts from zero, repeated every tau
      T w[MS];
      for (int i = 0; i < dp.mc.oral + dp.mc.ncmt; ++i) w[i] = 0.0;
      recStages(dp, r.cyc, r.cmt, w);
      ssBolus(dp, w, r.tau, x);
    } else if (r.ss == 1) ssBolus(dp, d, r.tau, x);
    else if (r.ss == 2) ssInfusion(dp, r.rd, r.rc, r.tinf, r.tau, x);
    else ssInfinite(dp.mc, r.rd, r.rc, x);
  }

  template <class T> void recStart(const Disp<T>& dp, const Rec& r, T *y) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    for (int i = 0; i < n; ++i) if (r.drop[i] != 0.0) y[i] = y[i] * (1.0 - r.drop[i]);
    T d[MS];
    for (int i = 0; i < n; ++i) d[i] = (i == r.cmt ? r.amt : 0.0) + r.more[i < TAPE_N ? i : 0];
    T z[MS];
    T *x = r.carry ? z : y;  // a carried steady state is added to the amounts the record starts from
    std::copy(y, y + n, z);
    if (r.ss == 0) {
      for (int i = 0; i < n; ++i) y[i] += d[i];
    } else {
      recPeriodic(dp, r, d, x);
    }
    emptyHeldSs(r, dp.mc.oral, n, x);
    recStages(dp, r.tail, r.cmt, x);
    if (r.carry && r.ss != 0) for (int i = 0; i < n; ++i) y[i] += z[i];
  }

  // yp[k] = amounts before the step of record k (dose added), yk[k] = amounts after it
  template <class T> void recForward(const Disp<T>& dp, const std::vector<Rec>& R, Amts<T>& yp, Amts<T>& yk) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    T y[MS], z[MS];
    for (int i = 0; i < n; ++i) y[i] = 0.0;
    yp.resize(R.size());
    yk.resize(R.size());
    for (size_t k = 0; k < R.size(); ++k) {
      recStart(dp, R[k], y);
      for (int i = 0; i < n; ++i) yp[k][i] = y[i];
      propagate(dp, y, R[k].rd, R[k].rc, R[k].dt, z);
      for (int i = 0; i < n; ++i) y[i] = yk[k][i] = z[i];
    }
  }

}  // namespace lck
#endif
