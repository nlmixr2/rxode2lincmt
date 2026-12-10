# A failure inside rxode2's solve loop is never raised from a worker thread
# (#48): it goes to rxode2's recorder, else is raised on the main thread only.

.seBefore <- function() {
  if ("rxode2" %in% loadedNamespaces()) {
    get(".rxode2ptrs", envir = asNamespace("rxode2"))()
  } else {
    NULL
  }
}

test_that("rxode2's solve-error recorder is bound by name from its pointer table", {
  .seHas <- function() .Call(`_rxode2lincmt_hasSolveErr`)
  .seSet <- function(p) .Call(`_rxode2lincmt_iniRxode2Ptrs`, p)
  .before <- .seBefore()
  on.exit(.seSet(.before))
  .ptr <- .rxode2lincmtPtr()[[1]]
  .seSet(NULL)
  expect_false(.seHas())
  # unnamed, or named without it: not bound
  .seSet(rep(list(.ptr), 130L))
  expect_false(.seHas())
  .p <- rep(list(.ptr), 3L)
  names(.p) <- c("a", "b", "c")
  .seSet(.p)
  expect_false(.seHas())
  # at any slot
  names(.p) <- c("a", "rxode2LinCmtSolveErr", "c")
  .seSet(.p)
  expect_true(.seHas())
  # a non-pointer under the name is not bound
  .p[2] <- list(NULL)
  .seSet(.p)
  expect_false(.seHas())
  .seSet(NULL)
  expect_false(.seHas())
})

test_that("without a recorder the main thread raises and a worker throws", {
  .seRun <- function(msg, worker) .Call(`_rxode2lincmt_solveErrRun`, msg, worker)
  .seSet <- function(p) .Call(`_rxode2lincmt_iniRxode2Ptrs`, p)
  .before <- .seBefore()
  on.exit(.seSet(.before))
  .seSet(NULL)
  expect_error(.seRun("linCmt test failure", FALSE), "linCmt test failure")
  expect_identical(.seRun("linCmt test failure", TRUE), "bad_alloc")
})

test_that("with a recorder any thread records the first message and returns", {
  .seHook <- function(on) .Call(`_rxode2lincmt_solveErrHook`, on)
  .seRun <- function(msg, worker) .Call(`_rxode2lincmt_solveErrRun`, msg, worker)
  .seHas <- function() .Call(`_rxode2lincmt_hasSolveErr`)
  on.exit(.seHook(FALSE))
  .seHook(TRUE)
  expect_true(.seHas())
  expect_identical(.seRun("first", TRUE), "returned")
  expect_identical(.seRun("second", FALSE), "returned")
  expect_identical(.seHook(FALSE), "first")
  .seHook(TRUE)
  expect_identical(.seRun("main", FALSE), "returned")
  expect_identical(.seHook(TRUE), "main")
  expect_identical(.seHook(FALSE), NA_character_)
})

test_that("a failed linCmt history allocation is recorded, not raised (#48)", {
  .seHook <- function(on) .Call(`_rxode2lincmt_solveErrHook`, on)
  .seAllocFail <- function(on) .Call(`_rxode2lincmt_allocFailTest`, on)
  on.exit({
    .seAllocFail(FALSE)
    .seHook(FALSE)
  })
  .ev <- data.frame(
    time = c(0, 1, 2, 4, 8),
    cmt = c(0L, -1L, -1L, -1L, -1L),
    amt = c(100, 0, 0, 0, 0),
    rate = c(50, 0, 0, 0, 0)
  )
  .p <- .hsPar(1L, 0L)
  .ok <- .hsRun(.ev, .p, 1L, 0L, useB = TRUE)
  .seHook(TRUE)
  .seAllocFail(TRUE)
  .bad <- .hsRun(.ev, .p, 1L, 0L, useB = TRUE)
  .seAllocFail(FALSE)
  expect_identical(.seHook(FALSE), "cannot allocate linCmt rate history")
  # the solve pass itself does not read the cache
  expect_equal(.bad$val, .ok$val)
})

test_that("a C++ exception inside linCmtB() is recorded and the call returns NA (#48)", {
  .seHook <- function(on) .Call(`_rxode2lincmt_solveErrHook`, on)
  .seAllocFail <- function(mode) .Call(`_rxode2lincmt_allocFailTest`, mode)
  on.exit({
    .seAllocFail(0L)
    .seHook(FALSE)
  })
  .ev <- data.frame(
    time = c(0, 1, 2, 4, 8),
    cmt = c(0L, -1L, -1L, -1L, -1L),
    amt = c(100, 0, 0, 0, 0),
    rate = 0
  )
  .p <- .hsPar(1L, 0L)
  .ok <- .hsRun(.ev, .p, 1L, 0L, useB = TRUE)
  .seHook(TRUE)
  .seAllocFail(2L)
  .bad <- .hsRun(.ev, .p, 1L, 0L, useB = TRUE)
  .seAllocFail(0L)
  expect_identical(.seHook(FALSE), "not enough memory in linCmt()")
  expect_true(all(is.na(.bad$val)))
  # the next solve is unaffected
  expect_equal(.hsRun(.ev, .p, 1L, 0L, useB = TRUE)$val, .ok$val)
})
