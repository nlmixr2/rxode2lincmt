#ifndef __LINCMTREC_H__
#define __LINCMTREC_H__
// A record sequence of the kernel (dose or steady state, then one step) and its forward run: the reference lanes
// of the adjoint (linCmtEig.h) and the replay of the per-subject tape (linCmtAdjTape.h)
#include "linCmtKernel.h"
#include "linCmtTape.h"
#include <array>
#include <vector>
namespace lck {
  template <class T> using Amts = std::vector<std::array<T, MS> >;

  template <class T> void recStart(const Disp<T>& dp, const Rec& r, T *y) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    for (int i = 0; i < n; ++i) if (r.drop[i] != 0.0) y[i] = y[i] * (1.0 - r.drop[i]);
    T d[MS];
    for (int i = 0; i < n; ++i) d[i] = (i == r.cmt ? r.amt : 0.0) + r.more[i < TAPE_N ? i : 0];
    T z[MS];
    T *x = r.carry ? z : y;  // a carried steady state is added to the amounts the record starts from
    if (r.ss == 1) ssBolus(dp, d, r.tau, x);
    else if (r.ss == 2) ssInfusion(dp, r.rd, r.rc, r.tinf, r.tau, x);
    else if (r.ss == 3) ssInfinite(dp.mc, r.rd, r.rc, x);
    else for (int i = 0; i < n; ++i) y[i] += d[i];
    double dt[2], mult[2];
    const int nt = r.ss != 0 ? tailSteps(r, dt, mult) : 0;
    for (int k = 0; k < nt; ++k) {
      T w[MS];
      propagate(dp, x, mult[k] * r.rd, mult[k] * r.rc, dt[k], w);
      for (int i = 0; i < n; ++i) x[i] = w[i];
    }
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
