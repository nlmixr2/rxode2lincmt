// The jet<7, 2> kernels that the forward lanes in linCmt.cpp and the adjoint hook (linCmtAdjHook.cpp) both use:
// linCmt.cpp instantiates them once, the hook only declares them (extern template), so the code and its debug
// info exist once.
#ifndef __LINCMTEXT_H__
#define __LINCMTEXT_H__
#include "linCmtKernel.h"

#define LCK_SHARED_J72(KW)                                                                           \
  KW int lck::disposition<stan::math::jet<7, 2>>(const lck::Micro<stan::math::jet<7, 2>>&,           \
                                                 stan::math::jet<7, 2>*);                            \
  KW void lck::applyProp<stan::math::jet<7, 2>>(const lck::Prop<stan::math::jet<7, 2>>&,             \
                                                const stan::math::jet<7, 2>*, double, double,        \
                                                stan::math::jet<7, 2>*);                             \
  KW void lck::solveSmall<stan::math::jet<7, 2>>(stan::math::jet<7, 2> (*)[lck::MS],                 \
                                                 stan::math::jet<7, 2>*, int);                       \
  KW void lck::ssInfinite<stan::math::jet<7, 2>>(const lck::Micro<stan::math::jet<7, 2>>&, double,   \
                                                 double, stan::math::jet<7, 2>*);                    \
  KW stan::math::jet<7, 2> lck::ddSeries<stan::math::jet<7, 2>>(const stan::math::jet<7, 2>*, int,   \
                                                                int, double);                        \
  KW stan::math::jet<7, 2> lck::expm1T<stan::math::jet<7, 2>>(const stan::math::jet<7, 2>&);         \
  KW void lck::nodeSums<stan::math::jet<7, 2>>(lck::Disp<stan::math::jet<7, 2>>&);                   \
  KW void lck::ddRow<stan::math::jet<7, 2>>(lck::Prop<stan::math::jet<7, 2>>&, double);              \
  KW void lck::makeDisp<stan::math::jet<7, 2>>(lck::Disp<stan::math::jet<7, 2>>&,                    \
                                               const lck::Micro<stan::math::jet<7, 2>>&);            \
  KW void lck::ssSolve<stan::math::jet<7, 2>>(const lck::Disp<stan::math::jet<7, 2>>&, double,       \
                                              stan::math::jet<7, 2>*);                               \
  KW void lck::makeProp<stan::math::jet<7, 2>>(lck::Prop<stan::math::jet<7, 2>>&,                    \
                                               const lck::Disp<stan::math::jet<7, 2>>&, bool, double, \
                                               bool)
#endif
