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
SEXP _rxode2lincmt_hasLinCmtIni(void);
SEXP _rxode2lincmt_hasSolveErr(void);
SEXP _rxode2lincmt_solveErrHook(SEXP);
SEXP _rxode2lincmt_solveErrRun(SEXP, SEXP);
SEXP _rxode2lincmt_allocFailTest(SEXP);
SEXP _rxode2lincmt_hostFieldNames(void);
// src/solComp.cpp, src/macros2micros.cpp, src/rxDerived.cpp
SEXP _rxode2lincmt_solComp2(SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_solComp3(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_macros2micros(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_calcDerived(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// src/RcppExports.cpp (linCmt.cpp)
SEXP _rxode2lincmt_linCmtDeltaMemo(SEXP);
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
                                  SEXP, SEXP, SEXP, SEXP);
SEXP _rxode2lincmt_linCmtEtaCarrySim(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef callMethods[] = {
  {"_rxode2lincmt_ptr", (DL_FUNC) &_rxode2lincmt_ptr, 0},
  {"_rxode2lincmt_ptrNonNull", (DL_FUNC) &_rxode2lincmt_ptrNonNull, 0},
  {"_rxode2lincmt_iniHost", (DL_FUNC) &_rxode2lincmt_iniHost, 1},
  {"_rxode2lincmt_hostInfo", (DL_FUNC) &_rxode2lincmt_hostInfo, 0},
  {"_rxode2lincmt_iniRxode2Ptrs", (DL_FUNC) &_rxode2lincmt_iniRxode2Ptrs, 1},
  {"_rxode2lincmt_hasIndSolveThread", (DL_FUNC) &_rxode2lincmt_hasIndSolveThread, 0},
  {"_rxode2lincmt_hasCarryAccessors", (DL_FUNC) &_rxode2lincmt_hasCarryAccessors, 0},
  {"_rxode2lincmt_hasLinCmtIni", (DL_FUNC) &_rxode2lincmt_hasLinCmtIni, 0},
  {"_rxode2lincmt_hasSolveErr", (DL_FUNC) &_rxode2lincmt_hasSolveErr, 0},
  {"_rxode2lincmt_solveErrHook", (DL_FUNC) &_rxode2lincmt_solveErrHook, 1},
  {"_rxode2lincmt_solveErrRun", (DL_FUNC) &_rxode2lincmt_solveErrRun, 2},
  {"_rxode2lincmt_allocFailTest", (DL_FUNC) &_rxode2lincmt_allocFailTest, 1},
  {"_rxode2lincmt_hostFieldNames", (DL_FUNC) &_rxode2lincmt_hostFieldNames, 0},
  {"_rxode2lincmt_solComp2", (DL_FUNC) &_rxode2lincmt_solComp2, 3},
  {"_rxode2lincmt_solComp3", (DL_FUNC) &_rxode2lincmt_solComp3, 5},
  {"_rxode2lincmt_macros2micros", (DL_FUNC) &_rxode2lincmt_macros2micros, 8},
  {"_rxode2lincmt_calcDerived", (DL_FUNC) &_rxode2lincmt_calcDerived, 6},
  {"_rxode2lincmt_linCmtDeltaMemo", (DL_FUNC) &_rxode2lincmt_linCmtDeltaMemo, 1},
  {"_rxode2lincmt_linCmtSeqStats", (DL_FUNC) &_rxode2lincmt_linCmtSeqStats, 1},
  {"_rxode2lincmt_linCmtModelDouble", (DL_FUNC) &_rxode2lincmt_linCmtModelDouble, 22},
  {"_rxode2lincmt_linCmtModelHess", (DL_FUNC) &_rxode2lincmt_linCmtModelHess, 21},
  {"_rxode2lincmt_linCmtCarrySetFast", (DL_FUNC) &_rxode2lincmt_linCmtCarrySetFast, 1},
  {"_rxode2lincmt_linCmtCarrySentinelMax", (DL_FUNC) &_rxode2lincmt_linCmtCarrySentinelMax, 0},
  {"_rxode2lincmt_linCmtEtaDirMax", (DL_FUNC) &_rxode2lincmt_linCmtEtaDirMax, 0},
  {"_rxode2lincmt_linCmtCarryMaxPairs", (DL_FUNC) &_rxode2lincmt_linCmtCarryMaxPairs, 0},
  {"_rxode2lincmt_linCmtCarryFastStats", (DL_FUNC) &_rxode2lincmt_linCmtCarryFastStats, 1},
  {"_rxode2lincmt_carryEventProbe", (DL_FUNC) &_rxode2lincmt_carryEventProbe, 13},
  {"_rxode2lincmt_linCmtCarryLiveTest", (DL_FUNC) &_rxode2lincmt_linCmtCarryLiveTest, 10},
  {"_rxode2lincmt_linCmtBSensTypesSeen", (DL_FUNC) &_rxode2lincmt_linCmtBSensTypesSeen, 1},
  {"_rxode2lincmt_linCmtBThreadsSeen", (DL_FUNC) &_rxode2lincmt_linCmtBThreadsSeen, 1},
  {"_rxode2lincmt_linCmtValueCacheCheck", (DL_FUNC) &_rxode2lincmt_linCmtValueCacheCheck, 7},
  {"_rxode2lincmt_linCmtHostSim", (DL_FUNC) &_rxode2lincmt_linCmtHostSim, 27},
  {"_rxode2lincmt_linCmtEtaCarrySim", (DL_FUNC) &_rxode2lincmt_linCmtEtaCarrySim, 9},
  {NULL, NULL, 0}
};

extern void linCmtSetHessThread(int on);
extern void lcMainThreadInit(void);

void R_init_rxode2lincmt(DllInfo *info) {
  lcMainThreadInit();
  R_registerRoutines(info, NULL, callMethods, NULL, NULL);
  R_RegisterCCallable("rxode2lincmt", "linCmtSetHessThread", (DL_FUNC) &linCmtSetHessThread);
  R_useDynamicSymbols(info, FALSE);
}
