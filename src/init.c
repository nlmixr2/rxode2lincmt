/*
 * Manual .Call registration.  Arities are hardcoded: when an Rcpp export
 * changes its argument count, run Rcpp::compileAttributes() AND update the
 * matching entry here, or R reports "Incorrect number of arguments" at run
 * time.
 */
#define STRICT_R_HEADERS
#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

// src/ptr.c
SEXP _rxode2lincmt_ptr(void);
SEXP _rxode2lincmt_ptrNonNull(void);
// src/host.c
SEXP _rxode2lincmt_iniHost(SEXP);
SEXP _rxode2lincmt_hostInfo(void);
SEXP _rxode2lincmt_iniRxode2Ptrs(SEXP);
SEXP _rxode2lincmt_hasIndSolveThread(void);
SEXP _rxode2lincmt_hasCarryAccessors(void);
SEXP _rxode2lincmt_hasDoseRec(void);
SEXP _rxode2lincmt_hasLinCmtIni(void);
SEXP _rxode2lincmt_hasIndOn(void);
SEXP _rxode2lincmt_hostFieldNames(void);
// src/solComp.cpp, src/macros2micros.cpp, src/rxDerived.cpp
SEXP _rxode2lincmt_solComp2(SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_solComp3(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_macros2micros(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_lcAdjObs(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_lcThird(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_lcThirdDose(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_lcAdjObsDose(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_calcDerived(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// src/RcppExports.cpp (linCmt.cpp)
SEXP _rxode2lincmt_linCmtSeqStats(SEXP);
SEXP _rxode2lincmt_linCmtModelDouble(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                     SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                     SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                     SEXP);
SEXP _rxode2lincmt_linCmtModelHess(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                   SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                   SEXP);
SEXP _rxode2lincmt_linCmtCarrySetFast(SEXP);
SEXP _rxode2lincmt_linCmtCarrySentinelMax(void);
SEXP _rxode2lincmt_linCmtEtaDirMax(void);
SEXP _rxode2lincmt_linCmtCarryMaxPairs(void);
SEXP _rxode2lincmt_linCmtCarrySsPart(void);
SEXP _rxode2lincmt_linCmtCarryFastStats(SEXP);
SEXP _rxode2lincmt_carryEventProbe(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                   SEXP, SEXP);
SEXP _rxode2lincmt_linCmtCarryLiveTest(SEXP, SEXP, SEXP, SEXP, SEXP,
                                       SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_linCmtBSensTypesSeen(SEXP);
SEXP _rxode2lincmt_linCmtBThreadsSeen(SEXP);
SEXP _rxode2lincmt_linCmtValueCacheCheck(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_linCmtHostSim(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                  SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                  SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_linCmtHostResolve(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_linCmtEtaCarrySim(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                      SEXP);

static const R_CallMethodDef callMethods[] = {
  {"_rxode2lincmt_ptr", (DL_FUNC) &_rxode2lincmt_ptr, 0},
  {"_rxode2lincmt_ptrNonNull", (DL_FUNC) &_rxode2lincmt_ptrNonNull, 0},
  {"_rxode2lincmt_iniHost", (DL_FUNC) &_rxode2lincmt_iniHost, 1},
  {"_rxode2lincmt_hostInfo", (DL_FUNC) &_rxode2lincmt_hostInfo, 0},
  {"_rxode2lincmt_iniRxode2Ptrs", (DL_FUNC) &_rxode2lincmt_iniRxode2Ptrs, 1},
  {"_rxode2lincmt_hasIndSolveThread", (DL_FUNC) &_rxode2lincmt_hasIndSolveThread, 0},
  {"_rxode2lincmt_hasCarryAccessors", (DL_FUNC) &_rxode2lincmt_hasCarryAccessors, 0},
  {"_rxode2lincmt_hasDoseRec", (DL_FUNC) &_rxode2lincmt_hasDoseRec, 0},
  {"_rxode2lincmt_hasLinCmtIni", (DL_FUNC) &_rxode2lincmt_hasLinCmtIni, 0},
  {"_rxode2lincmt_hasIndOn", (DL_FUNC) &_rxode2lincmt_hasIndOn, 0},
  {"_rxode2lincmt_hostFieldNames", (DL_FUNC) &_rxode2lincmt_hostFieldNames, 0},
  {"_rxode2lincmt_solComp2", (DL_FUNC) &_rxode2lincmt_solComp2, 3},
  {"_rxode2lincmt_solComp3", (DL_FUNC) &_rxode2lincmt_solComp3, 5},
  {"_rxode2lincmt_macros2micros", (DL_FUNC) &_rxode2lincmt_macros2micros, 8},
  {"_rxode2lincmt_lcAdjObs", (DL_FUNC) &_rxode2lincmt_lcAdjObs, 8},
  {"_rxode2lincmt_lcThird", (DL_FUNC) &_rxode2lincmt_lcThird, 6},
  {"_rxode2lincmt_lcThirdDose", (DL_FUNC) &_rxode2lincmt_lcThirdDose, 9},
  {"_rxode2lincmt_lcAdjObsDose", (DL_FUNC) &_rxode2lincmt_lcAdjObsDose, 10},
  {"_rxode2lincmt_calcDerived", (DL_FUNC) &_rxode2lincmt_calcDerived, 6},
  {"_rxode2lincmt_linCmtSeqStats", (DL_FUNC) &_rxode2lincmt_linCmtSeqStats, 1},
  {"_rxode2lincmt_linCmtModelDouble", (DL_FUNC) &_rxode2lincmt_linCmtModelDouble, 22},
  {"_rxode2lincmt_linCmtModelHess", (DL_FUNC) &_rxode2lincmt_linCmtModelHess, 21},
  {"_rxode2lincmt_linCmtCarrySetFast", (DL_FUNC) &_rxode2lincmt_linCmtCarrySetFast, 1},
  {"_rxode2lincmt_linCmtCarrySentinelMax", (DL_FUNC) &_rxode2lincmt_linCmtCarrySentinelMax, 0},
  {"_rxode2lincmt_linCmtEtaDirMax", (DL_FUNC) &_rxode2lincmt_linCmtEtaDirMax, 0},
  {"_rxode2lincmt_linCmtCarryMaxPairs", (DL_FUNC) &_rxode2lincmt_linCmtCarryMaxPairs, 0},
  {"_rxode2lincmt_linCmtCarrySsPart", (DL_FUNC) &_rxode2lincmt_linCmtCarrySsPart, 0},
  {"_rxode2lincmt_linCmtCarryFastStats", (DL_FUNC) &_rxode2lincmt_linCmtCarryFastStats, 1},
  {"_rxode2lincmt_carryEventProbe", (DL_FUNC) &_rxode2lincmt_carryEventProbe, 13},
  {"_rxode2lincmt_linCmtCarryLiveTest", (DL_FUNC) &_rxode2lincmt_linCmtCarryLiveTest, 10},
  {"_rxode2lincmt_linCmtBSensTypesSeen", (DL_FUNC) &_rxode2lincmt_linCmtBSensTypesSeen, 1},
  {"_rxode2lincmt_linCmtBThreadsSeen", (DL_FUNC) &_rxode2lincmt_linCmtBThreadsSeen, 1},
  {"_rxode2lincmt_linCmtValueCacheCheck", (DL_FUNC) &_rxode2lincmt_linCmtValueCacheCheck, 7},
  {"_rxode2lincmt_linCmtHostSim", (DL_FUNC) &_rxode2lincmt_linCmtHostSim, 32},
  {"_rxode2lincmt_linCmtHostResolve", (DL_FUNC) &_rxode2lincmt_linCmtHostResolve, 9},
  {"_rxode2lincmt_linCmtEtaCarrySim", (DL_FUNC) &_rxode2lincmt_linCmtEtaCarrySim, 14},
  {NULL, NULL, 0}
};

extern void linCmtSetHessThread(int on);
extern void linCmtAdjTape(void *ind, int on);
extern const void *linCmtAdjTapeRows(void *ind, int *n);
extern int linCmtAdjObs(void *ind, void *args);
extern int linCmtThird(void *ind, void *args);
extern int linCmtAdjObsLayout(void);
extern int linCmtThirdLayout(void);
extern void linCmtAdjValueOnly(int on);

void R_init_rxode2lincmt(DllInfo *info) {
  R_registerRoutines(info, NULL, callMethods, NULL, NULL);
  R_RegisterCCallable("rxode2lincmt", "linCmtSetHessThread", (DL_FUNC) &linCmtSetHessThread);
  R_RegisterCCallable("rxode2lincmt", "linCmtAdjTape", (DL_FUNC) &linCmtAdjTape);
  R_RegisterCCallable("rxode2lincmt", "linCmtAdjTapeRows", (DL_FUNC) &linCmtAdjTapeRows);
  R_RegisterCCallable("rxode2lincmt", "linCmtAdjObs", (DL_FUNC) &linCmtAdjObs);
  R_RegisterCCallable("rxode2lincmt", "linCmtThird", (DL_FUNC) &linCmtThird);
  R_RegisterCCallable("rxode2lincmt", "linCmtThirdLayout", (DL_FUNC) &linCmtThirdLayout);
  R_RegisterCCallable("rxode2lincmt", "linCmtAdjObsLayout", (DL_FUNC) &linCmtAdjObsLayout);
  R_RegisterCCallable("rxode2lincmt", "linCmtAdjValueOnly", (DL_FUNC) &linCmtAdjValueOnly);
  R_useDynamicSymbols(info, FALSE);
}
