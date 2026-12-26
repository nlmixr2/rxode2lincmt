// The jet<7, 2> kernels that the forward lanes in linCmt.cpp and the adjoint hook (linCmtAdjHook.cpp) both use:
// linCmt.cpp instantiates them once, the hook only declares them (extern template), so the code and its debug
// info exist once.
#ifndef __LINCMTEXT_H__
#define __LINCMTEXT_H__
#include "linCmtKernel.h"

#define LCK_J72 stan::math::jet<7, 2>
#define LCK_SHARED_J72(KW)                                                                                \
  KW LCK_J72 lck::expm1T<LCK_J72>(const LCK_J72&);                                                        \
  KW void lck::disp2<LCK_J72>(lck::Disp<LCK_J72>&, bool);                                                 \
  KW void lck::disp3<LCK_J72>(lck::Disp<LCK_J72>&, bool);                                                 \
  KW void lck::makeDisp<LCK_J72>(lck::Disp<LCK_J72>&, const lck::Micro<LCK_J72>&, bool);                  \
  KW LCK_J72 lck::ddSeries<LCK_J72>(const LCK_J72*, int, double);                                         \
  KW LCK_J72 lck::ddSeries1<LCK_J72>(const LCK_J72&, const LCK_J72&, double);                             \
  KW void lck::propClose<LCK_J72>(lck::Prop<LCK_J72>&, const lck::Disp<LCK_J72>&, int, double);           \
  KW void lck::propAny<LCK_J72>(lck::Prop<LCK_J72>&, const lck::Disp<LCK_J72>&, int, double);             \
  KW void lck::makeProp<LCK_J72>(lck::Prop<LCK_J72>&, const lck::Disp<LCK_J72>&, int, double);            \
  KW void lck::applyProp<LCK_J72>(const lck::Prop<LCK_J72>&, const lck::Disp<LCK_J72>&, const LCK_J72*,   \
                                  double, double, LCK_J72*);                                              \
  KW void lck::ssBolus<LCK_J72>(const lck::Disp<LCK_J72>&, const LCK_J72*, double, LCK_J72*);             \
  KW void lck::ssInfinite<LCK_J72>(const lck::Micro<LCK_J72>&, double, double, LCK_J72*)
#endif
