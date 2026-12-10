// Errors found inside rxode2's solve loop.  Rf_error() longjmps; on an OpenMP
// worker thread that jumps onto the main thread's stack and crashes R.  So
// linCmt code reports through lcSolveErr(), which hands the message to
// rxode2's recorder (raised on the main thread once the loop is over).
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <mutex>
#include <new>
#include <string>
#include <thread>
#include "lcHost.h"

extern "C" {
lcSolveErr_t _lcSolveErr = NULL;
}

static std::thread::id lcMainThread;

// R_init_rxode2lincmt() runs on R's main thread
extern "C" void lcMainThreadInit(void) {
  lcMainThread = std::this_thread::get_id();
}

extern "C" void lcSolveErr(const char *msg) {
  if (_lcSolveErr != NULL) {
    _lcSolveErr(msg);
    return;
  }
  if (std::this_thread::get_id() == lcMainThread) {
    (Rf_error)("%s", msg);
  }
  // an rxode2 without the recorder: its loop catches C++ exceptions (or, if
  // older, ends the process) rather than longjmp from this thread
  throw std::bad_alloc();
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

// Test hook: lcSolveErr(msg) on the main thread, or on another thread
// (worker = TRUE).  Returns "returned", or "bad_alloc" when it threw.
extern "C" SEXP _rxode2lincmt_solveErrRun(SEXP msgS, SEXP workerS) {
  // no C++ object with a destructor here: the main-thread path may longjmp
  const char *msg = CHAR(STRING_ELT(msgS, 0));
  const char *out = "returned";
  if (Rf_asLogical(workerS) == 1) {
    bool threw = false;
    std::thread th([msg, &threw]() {
      try {
        lcSolveErr(msg);
      } catch (const std::bad_alloc &) {
        threw = true;
      }
    });
    th.join();
    if (threw) out = "bad_alloc";
  } else {
    try {
      lcSolveErr(msg);
    } catch (const std::bad_alloc &) {
      out = "bad_alloc";
    }
  }
  return Rf_mkString(out);
}

// Test hook: whether a solve-error recorder is bound
extern "C" SEXP _rxode2lincmt_hasSolveErr(void) {
  return Rf_ScalarLogical(_lcSolveErr != NULL);
}
