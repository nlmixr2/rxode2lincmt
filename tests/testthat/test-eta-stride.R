# The eta-space carry's direction stride (linCmtB(which1 = -39), #29): more
# than 16 directions, against finite differences of closed-form one
# compartment bolus models with a time-varying clearance.

test_that("the eta carry takes more than 16 directions with a stride", {
  expect_identical(.linCmtEtaDirMax(), 1024L)
  .nDir <- 20L
  .w <- seq(-0.3, 0.3, length.out = .nDir)
  .u <- seq(0.2, -0.1, length.out = .nDir)
  .x <- .etaRun(.nDir, 24L, .w, .u)
  .out <- .x$r$calls
  .rows <- 2:nrow(.etaEv) # record 1 is the start of the pass
  .f <- function(d) {
    .etaRef(d, .etaEv, .etaCl, .etaV, .w, .u)[seq_len(nrow(.etaEv))]
  }
  .g <- .etaGrad(.f, .nDir)
  expect_equal(.out[.rows, .x$c$read1], .g[.rows, ], tolerance = 1e-6)
  .hs <- .etaHess(.f, .nDir, .x$c$pairs)
  expect_equal(.out[.rows, .x$c$read2], .hs[.rows, ], tolerance = 1e-5)
})

test_that("a stride carries the amounts and F on a compartment past the first", {
  .nDir <- 18L
  .w <- seq(-0.3, 0.3, length.out = .nDir)
  .u <- seq(0.2, -0.1, length.out = .nDir)
  .z <- seq(-0.2, 0.25, length.out = .nDir)
  .ka <- 1.5
  .ev <- data.frame(
    time = c(0, 1, 2, 4, 6, 8),
    cmt = c(0L, -1L, -1L, 1L, -1L, -1L),
    amt = c(100, 0, 0, 50, 0, 0),
    rate = 0
  )
  .n <- nrow(.ev)
  .c <- .etaCalls(
    .nDir,
    20L,
    .etaCl,
    .etaV,
    .w,
    .u,
    z = .z,
    m = 2L,
    amounts = TRUE
  )
  .r <- .hsRun(
    .ev,
    cbind(.etaCl, .etaV, 0, 0, 0, 0, .ka),
    1L,
    1L,
    useB = TRUE,
    calls = .c$calls,
    callVal = .c$callVal
  )
  .out <- .r$calls
  .f <- function(d) .etaRef(d, .ev, .etaCl, .etaV, .w, .u, ka = .ka, z = .z)
  .g <- .etaGrad(.f, .nDir)
  .hs <- .etaHess(.f, .nDir, .c$pairs)
  .rows <- 2:.n
  expect_equal(.out[.rows, .c$read1], .g[.rows, ], tolerance = 1e-6)
  expect_equal(.out[.rows, .c$read2], .hs[.rows, ], tolerance = 1e-5)
  for (.r0 in 1:2) {
    .ia <- .n + (seq_len(.n) - 1L) * 2L + .r0 # amount r0 after record i
    expect_equal(.out[.rows, .c$amt1[[.r0]]], .g[.ia[.rows], ], tolerance = 1e-6)
    expect_equal(
      .out[.rows, .c$amt2[[.r0]]],
      .hs[.ia[.rows], ],
      tolerance = 1e-5
    )
  }
  # the central bolus's F moved the central amount's derivatives
  expect_true(any(abs(.g[.ia[4:.n], ]) > 1e-3))
})

test_that("a stride gives the default stride's carry", {
  .nDir <- 5L
  .w <- seq(-0.3, 0.3, length.out = .nDir)
  .u <- seq(0.2, -0.1, length.out = .nDir)
  .d <- .etaRun(.nDir, integer(0), .w, .u)
  .s <- .etaRun(.nDir, 7L, .w, .u)
  expect_identical(.s$r$calls[, .s$c$read1], .d$r$calls[, .d$c$read1])
  expect_identical(.s$r$calls[, .s$c$read2], .d$r$calls[, .d$c$read2])
  expect_true(all(is.finite(.d$r$calls[, .d$c$read2])))
})

test_that("a stride change or an invalid stride reads NA for the rest of the pass", {
  .nDir <- 3L
  .w <- c(-0.3, 0.1, 0.3)
  .u <- c(0.2, 0.05, -0.1)
  .ok <- .etaRun(.nDir, 20L, .w, .u)
  .reads <- function(x) x$r$calls[, c(x$c$read1, x$c$read2)]
  expect_true(all(is.finite(.reads(.ok))))
  expect_identical(.ok$r$calls[, 1], rep(0, nrow(.etaEv)))
  # before the pass's first advance a change is the pass's stride; after it,
  # the carried state is gone
  .chg <- .etaRun(.nDir, c(24L, 20L), .w, .u)
  expect_identical(.reads(.chg)[1, ], .reads(.ok)[1, ])
  expect_true(all(is.na(.reads(.chg)[-1, ])))
  # an invalid stride reads NA, and so does the carry, even once a valid
  # stride follows
  .bad <- .etaRun(.nDir, c(20L, 1025L, 20L), .w, .u)
  expect_true(all(is.na(.bad$r$calls[, 2])))
  expect_identical(.reads(.bad)[1, ], .reads(.ok)[1, ])
  expect_true(all(is.na(.reads(.bad)[-1, ])))
  # under a refused stride alone the row's sets are ignored: every read is NA
  .last <- .etaRun(.nDir, 1025L, .w, .u)
  expect_true(all(is.na(.reads(.last))))
  .zero <- .etaRun(.nDir, c(0L, 20L), .w, .u)
  expect_true(all(is.na(.zero$r$calls[, 1])))
  expect_identical(.reads(.zero)[1, ], .reads(.ok)[1, ])
  expect_true(all(is.na(.reads(.zero)[-1, ])))
})
