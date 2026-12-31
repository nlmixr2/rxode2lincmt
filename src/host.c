/*
 * Receiver for rxode2's host table (inst/include/rxode2lincmtHost.h).
 *
 * Copies with bounds limits only -- no type, name, length or version checks.
 * Before rxode2 registers, every offset is -1 and every host function is a
 * local fallback, so standalone use never dereferences NULL.
 */
#define STRICT_R_HEADERS
#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <string.h>
#include "lcHost.h"

#define LC_MINUS1_(s, f, t, d) -1,
ptrdiff_t _lcOff[lcOffN] = {-1, -1, -1, RXLC_HOST_FIELDS(LC_MINUS1_)};

static double lcNoGetTime(int idx, rx_solving_options_ind *ind) {
  (void)idx;
  (void)ind;
  return NA_REAL;
}

static int lcNoRxThreadSlot(int mx) {
  (void)mx;
  return 0;
}

static rx_solve *lcNoGetRxSolve(void) {
  return NULL;
}

#define LC_FDEF_(n, r, a) lcHostFn_##n _lcHost_##n = &lcNo##n;
#define lcNogetTime lcNoGetTime
#define lcNorxThreadSlot lcNoRxThreadSlot
#define lcNogetRxSolve lcNoGetRxSolve
RXLC_HOST_FNS(LC_FDEF_)

#define _RXLCH_NEXT(var, type)                                          \
  do {                                                                  \
    if (_i < _n) var = (type) R_ExternalPtrAddrFn(VECTOR_ELT(p, _i));   \
    _i++;                                                               \
  } while (0)

SEXP _rxode2lincmt_iniHost(SEXP p) {
  int _n = (int)Rf_length(p);
  int _i = 0;
  if (_n > 0) {
    SEXP o = VECTOR_ELT(p, 0);
    int no = (int)Rf_length(o);
    int *po = INTEGER(o);
    for (int k = 0; k < no && k < lcOffN; ++k) {
      _lcOff[k] = (ptrdiff_t) po[k];
    }
  }
  _i = 1;
#define LC_NEXT_(n, r, a) _RXLCH_NEXT(_lcHost_##n, lcHostFn_##n);
  RXLC_HOST_FNS(LC_NEXT_)
  return R_NilValue;
}

// Accessors rxode2 appended to its own append-only pointer table
// (.rxode2ptrs()) after the host table was fixed; each is NULL with an rxode2
// that predates it, and linCmt then uses its fallback (rx_get_thread(), the
// carry in the fixed per-subject array, op->inits).
#define LC_RXODE2_PTR_IND_SOLVE_THREAD 117
#define LC_RXODE2_PTR_IND_N_ALL_TIMES 118
#define LC_RXODE2_PTR_OP_NUM_LIN_CARRY 119
#define LC_RXODE2_PTR_IND_LIN_CMT_CARRY_ROW 120
#define LC_RXODE2_PTR_IND_LIN_CMT_INI 121
lcIndSolveThread_t _lcIndSolveThread = NULL;
lcIndInt_t _lcIndNAllTimes = NULL;
lcOpInt_t _lcOpNumLinCarry = NULL;
lcIndIntP_t _lcIndLinCmtCarryRow = NULL;
lcIndDblP_t _lcIndLinCmtIni = NULL;
lcDoseRec_t _lcDoseRec = NULL;
lcDoseCov_t _lcDoseCovMoves = NULL;
lcReread_t _lcReread = NULL;
lcIndIi_t _lcIndIi = NULL;
lcOpInt_t _lcOpLocf = NULL;
lcIndCount_t _lcIndSolveNo = NULL;

static DL_FUNC lcRxode2Ptr(SEXP p, int i) {
  if (TYPEOF(p) != VECSXP || Rf_length(p) <= i) return NULL;
  SEXP e = VECTOR_ELT(p, i);
  return TYPEOF(e) == EXTPTRSXP ? R_ExternalPtrAddrFn(e) : NULL;
}

static DL_FUNC lcRxode2PtrNamed(SEXP p, const char *name) {
  SEXP nm = Rf_getAttrib(p, R_NamesSymbol);
  for (int i = 0; TYPEOF(nm) == STRSXP && i < Rf_length(nm); ++i) {
    if (strcmp(CHAR(STRING_ELT(nm, i)), name) == 0) return lcRxode2Ptr(p, i);
  }
  return NULL;
}

SEXP _rxode2lincmt_iniRxode2Ptrs(SEXP p) {
  _lcIndSolveThread = (lcIndSolveThread_t) lcRxode2Ptr(p, LC_RXODE2_PTR_IND_SOLVE_THREAD);
  // the carry moves to ind->solve only with all three
  lcIndInt_t nAll = (lcIndInt_t) lcRxode2Ptr(p, LC_RXODE2_PTR_IND_N_ALL_TIMES);
  lcOpInt_t nCarry = (lcOpInt_t) lcRxode2Ptr(p, LC_RXODE2_PTR_OP_NUM_LIN_CARRY);
  lcIndIntP_t row = (lcIndIntP_t) lcRxode2Ptr(p, LC_RXODE2_PTR_IND_LIN_CMT_CARRY_ROW);
  int all = nAll != NULL && nCarry != NULL && row != NULL;
  _lcIndNAllTimes = all ? nAll : NULL;
  _lcOpNumLinCarry = all ? nCarry : NULL;
  _lcIndLinCmtCarryRow = all ? row : NULL;
  _lcIndLinCmtIni = (lcIndDblP_t) lcRxode2Ptr(p, LC_RXODE2_PTR_IND_LIN_CMT_INI);
  _lcDoseRec = (lcDoseRec_t) lcRxode2PtrNamed(p, "rxode2LinCmtDoseRec");
  _lcIndIi = (lcIndIi_t) lcRxode2PtrNamed(p, "rxode2IndIi");
  _lcOpLocf = (lcOpInt_t) lcRxode2PtrNamed(p, "rxode2LinCmtLocf");
  _lcDoseCovMoves = (lcDoseCov_t) lcRxode2PtrNamed(p, "rxode2LinCmtDoseCovMoves");
  _lcIndSolveNo = (lcIndCount_t) lcRxode2PtrNamed(p, "rxode2IndSolveNo");
  _lcReread = (lcReread_t) lcRxode2PtrNamed(p, "rxode2LinCmtReread");
  return R_NilValue;
}

// Test hook: whether rxode2's thread-slot accessor is bound
SEXP _rxode2lincmt_hasIndSolveThread(void) {
  return Rf_ScalarLogical(_lcIndSolveThread != NULL);
}

// Test hook: whether rxode2's carry accessors are bound (all three or none)
SEXP _rxode2lincmt_hasCarryAccessors(void) {
  return Rf_ScalarLogical(_lcIndNAllTimes != NULL && _lcOpNumLinCarry != NULL &&
                          _lcIndLinCmtCarryRow != NULL);
}

// Test hook: whether rxode2's initial-amounts accessor is bound
SEXP _rxode2lincmt_hasLinCmtIni(void) {
  return Rf_ScalarLogical(_lcIndLinCmtIni != NULL);
}

// Whether rxode2 tells the f() and the interval of a dosing record and numbers the solves (.linCmtCapabilities())
SEXP _rxode2lincmt_hasDoseRec(void) {
  const int rec = _lcDoseRec != NULL && _lcIndIi != NULL && _lcIndSolveNo != NULL;
  // 2: with weighted directions too; 3: whose weights f(), alag(), rate() and dur() give as well (the same rxode2 has
  // _lcReread)
  const int dirs = _lcDoseCovMoves != NULL;
  return Rf_ScalarInteger(rec ? 1 + dirs + (dirs && _lcReread != NULL) : 0);
}

// Whether rxode2's table says which compartments are turned off: one built against an older header of ours does not
SEXP _rxode2lincmt_hasIndOn(void) {
  return Rf_ScalarLogical(LC_HAS(ind, on));
}

// Test hook: the offsets currently held and which host functions are bound
SEXP _rxode2lincmt_hostInfo(void) {
  SEXP off = PROTECT(Rf_allocVector(INTSXP, lcOffN));
  int *po = INTEGER(off);
  for (int k = 0; k < lcOffN; ++k) {
    po[k] = (int)_lcOff[k];
  }
  SEXP fns = PROTECT(Rf_allocVector(LGLSXP, RXLC_HOST_NFNS));
  SEXP fnNames = PROTECT(Rf_allocVector(STRSXP, RXLC_HOST_NFNS));
  int k = 0;
#define LC_BOUND_(n, r, a)                                              \
  LOGICAL(fns)[k] = _lcHost_##n != &lcNo##n;                            \
  SET_STRING_ELT(fnNames, k, Rf_mkChar(#n));                            \
  k++;
  RXLC_HOST_FNS(LC_BOUND_)
  Rf_setAttrib(fns, R_NamesSymbol, fnNames);
  SEXP ret = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(ret, 0, off);
  SET_VECTOR_ELT(ret, 1, fns);
  SEXP retNames = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(retNames, 0, Rf_mkChar("offsets"));
  SET_STRING_ELT(retNames, 1, Rf_mkChar("fns"));
  Rf_setAttrib(ret, R_NamesSymbol, retNames);
  UNPROTECT(5);
  return ret;
}

// Test hook: "struct_field" names in wire order
SEXP _rxode2lincmt_hostFieldNames(void) {
  static const char *names[] = {RXLC_HOST_FIELDS(RXLC_NAME1_)};
  int n = (int)RXLC_HOST_NFIELDS;
  SEXP ret = PROTECT(Rf_allocVector(STRSXP, n));
  for (int k = 0; k < n; ++k) {
    SET_STRING_ELT(ret, k, Rf_mkChar(names[k]));
  }
  UNPROTECT(1);
  return ret;
}
