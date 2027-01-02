// rxode2's solve-error recorder, bound by name in src/host.c
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <mutex>
#include <string>
#include "lcHost.h"

extern "C" {
lcSolveErr_t _lcSolveErr = NULL;
}

// ---- test hooks -------------------------------------------------------------

static std::mutex lcTestErrMutex;
static std::string lcTestErrMsg;
static bool lcTestErrSet = false;
static lcSolveErr_t lcTestErrSaved = NULL;

static void lcTestSolveErr(const char *msg) {
  std::lock_guard<std::mutex> lock(lcTestErrMutex);
  if (!lcTestErrSet) {
    lcTestErrMsg = msg;
    lcTestErrSet = true;
  }
}

static SEXP lcTestErrGet(void) {
  std::lock_guard<std::mutex> lock(lcTestErrMutex);
  return lcTestErrSet ? Rf_mkString(lcTestErrMsg.c_str()) : Rf_ScalarString(NA_STRING);
}

// Test hook: bind (TRUE) or restore (FALSE) a recorder standing in for
// rxode2's; returns the first message it recorded (NA for none).
extern "C" SEXP _rxode2lincmt_solveErrHook(SEXP onS) {
  SEXP ret = PROTECT(lcTestErrGet());
  if (Rf_asLogical(onS) == 1) {
    if (_lcSolveErr != &lcTestSolveErr) lcTestErrSaved = _lcSolveErr;
    _lcSolveErr = &lcTestSolveErr;
    std::lock_guard<std::mutex> lock(lcTestErrMutex);
    lcTestErrSet = false;
    lcTestErrMsg.clear();
  } else if (_lcSolveErr == &lcTestSolveErr) {
    _lcSolveErr = lcTestErrSaved;
    lcTestErrSaved = NULL;
  }
  UNPROTECT(1);
  return ret;
}

// Test hook: whether a solve-error recorder is bound
extern "C" SEXP _rxode2lincmt_hasSolveErr(void) {
  return Rf_ScalarLogical(_lcSolveErr != NULL);
}
