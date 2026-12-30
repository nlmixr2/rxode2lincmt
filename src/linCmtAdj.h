#ifndef __LINCMTADJ_H__
#define __LINCMTADJ_H__
// What the adjoint (linCmtAdjObs.h) reads of a linCmt() model, and the map from its PK slots to the micro constants.
// Lanes are the slots that carry an eta (at most 7), numbered in the theta layout of the kernel: p1 v1 [p2 p3 [p4 p5]]
// [ka] (ka at 2 ncmt).
#include <Eigen/Core>
#include "linCmtJet.h"
#include "linCmtEig.h"

namespace lck {

  constexpr int ADJ_MAXQ = 7;
  struct AdjIn {
    int ncmt = 1, oral = 0, trans = 1;
    double th[7] = {0, 0, 0, 0, 0, 0, 0};  // slots in the theta layout
    int nLane = 0, lane[ADJ_MAXQ] = {0, 0, 0, 0, 0, 0, 0};
    const std::vector<Rec> *rec = nullptr;
  };

  using AdjJet2 = stan::math::jet<ADJ_MAXQ, 2>;
  // micro constants from the theta layout (the Eigen macro map is compiled once, in linCmt.cpp)
  Micro<double> adjMicroD(int ncmt, int oral, int trans, const double *th);
  Micro<AdjJet2> adjMicroJ(int ncmt, int oral, int trans, const AdjJet2 *th);

  // the one slot map for every slot count: jet<7, 2> seeded on the first n slots, the others stay constants
  inline Micro<AdjJet2> adjSlotMicro(const AdjIn& in) {
    const int n = 2 * in.ncmt + in.oral;
    AdjJet2 th[ADJ_MAXQ];
    for (int l = 0; l < ADJ_MAXQ; ++l) th[l] = l < n ? AdjJet2::seed(in.th[l], l) : AdjJet2(in.th[l]);
    return adjMicroJ(in.ncmt, in.oral, in.trans, th);
  }
}  // namespace lck
#endif
