# Extracted from test-eta-stride.R:61

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "rxode2lincmt", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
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
