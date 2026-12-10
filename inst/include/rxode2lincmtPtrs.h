#ifndef RXODE2LINCMT_PTRS_H
#define RXODE2LINCMT_PTRS_H
/*
  External-pointer access to rxode2lincmt's linear compartment entry points,
  for rxode2.

  rxode2lincmt hands out a list of external pointers from
  `rxode2lincmt::.rxode2lincmtPtr()`; the consumer copies them into its own
  pointer variables from `.onLoad()` (the rxode2ll / lotri / n1qn1 pattern),
  so an updated rxode2lincmt is picked up on the next load instead of being
  baked into the consumer's object code.

  Consumer usage (exactly one translation unit):

      #include <rxode2lincmtPtrs.h>
      rxLcLinCmtA_t _p_linCmtA = &myStubA;   // define every _p_* variable,
      ...                                    // ideally at a harmless stub
      SEXP _mypkg_iniRxode2lincmtPtrs(SEXP p) {
        iniRxode2lincmtPtrs0(p);
        return R_NilValue;
      }

  and from R: `.Call(_mypkg_iniRxode2lincmtPtrs, rxode2lincmt::.rxode2lincmtPtr())`

  The list is APPEND-ONLY and its order is fixed, so a consumer built against
  an older rxode2lincmt keeps working with a newer one.  The reader only
  assigns slots the list provides; nothing is validated at load.

  Capability level.  The pointer table cannot say what the kernels behind it
  do, so a consumer that relies on a behavior an older build lacks reads
  `rxode2lincmt::.rxode2lincmtCapability()` (RXLC_CAPABILITY below) and
  refuses a lower number than it needs.  Do the refusing where the behavior is
  used (rxode2 does it when a linCmt() model is solved), never on a load path.
  A build that predates the number has no such function, and a consumer
  treats that as level 0.  Raise it, never lower it, in the commit that adds
  something a consumer starts to rely on, and add a row here:

    level  what a consumer may rely on from this level
      1    per-origin initial amounts: linCmtB(which1 = -11) and the
           initial amounts read from the subject (rxode2's .rxode2ptrs()
           slot 121)

  RXLC_CAPABILITY is the level of the build a consumer compiled against, not
  the one it loads: compare the loaded level, from the function, never this
  define.
*/
#define RXLC_CAPABILITY 1
#include <Rinternals.h>

#if defined(__cplusplus)
extern "C" {
#endif

struct rx_solve_s;
struct rx_solving_options_ind_s;

typedef double (*rxLcLinCmtA_t)(struct rx_solve_s *rx, int id,
                                double _t,
                                int linCmt, int ncmt,
                                int oral0, int which,
                                int trans,
                                double p1, double v1,
                                double p2, double p3,
                                double p4, double p5,
                                double ka);
typedef double (*rxLcLinCmtB_t)(struct rx_solve_s *rx, int id,
                                double _t, int linCmt,
                                int ncmt, int oral0,
                                int which1, int which2,
                                int trans,
                                double p1, double v1,
                                double p2, double p3,
                                double p4, double p5,
                                double ka);
typedef void (*rxLcEnsure_t)(int nCores);
typedef void (*rxLcIndFree_t)(struct rx_solving_options_ind_s *ind);
typedef double (*rxLcScaleInitPar_t)(int which);
typedef double (*rxLcScaleInitN_t)(void);
typedef int (*rxLcZeroJac_t)(int i);

extern rxLcLinCmtA_t _p_linCmtA;                 /* 0 */
extern rxLcLinCmtB_t _p_linCmtB;                 /* 1 */
extern rxLcEnsure_t _p_ensureLinCmtA;            /* 2 */
extern rxLcEnsure_t _p_ensureLinCmtB;            /* 3 */
extern rxLcIndFree_t _p_linCmtBindFree;          /* 4 */
extern rxLcScaleInitPar_t _p_linCmtScaleInitPar; /* 5 */
extern rxLcScaleInitN_t _p_linCmtScaleInitN;     /* 6 */
extern rxLcZeroJac_t _p_linCmtZeroJac;           /* 7 */
extern rxLcIndFree_t _p_linCmtFreeInd;           /* 8 */

#define _RXLC_NEXT(var, type)                                           \
  do {                                                                  \
    if (_i < _n) var = (type) R_ExternalPtrAddrFn(VECTOR_ELT(p, _i));   \
    _i++;                                                               \
  } while (0)

static inline void iniRxode2lincmtPtrs0(SEXP p) {
  int _n = (int)Rf_length(p);
  int _i = 0;
  _RXLC_NEXT(_p_linCmtA, rxLcLinCmtA_t);
  _RXLC_NEXT(_p_linCmtB, rxLcLinCmtB_t);
  _RXLC_NEXT(_p_ensureLinCmtA, rxLcEnsure_t);
  _RXLC_NEXT(_p_ensureLinCmtB, rxLcEnsure_t);
  _RXLC_NEXT(_p_linCmtBindFree, rxLcIndFree_t);
  _RXLC_NEXT(_p_linCmtScaleInitPar, rxLcScaleInitPar_t);
  _RXLC_NEXT(_p_linCmtScaleInitN, rxLcScaleInitN_t);
  _RXLC_NEXT(_p_linCmtZeroJac, rxLcZeroJac_t);
  _RXLC_NEXT(_p_linCmtFreeInd, rxLcIndFree_t);
}

#if defined(__cplusplus)
}
#endif

#endif
