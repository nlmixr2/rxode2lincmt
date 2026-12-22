# Extracted from test-eta-stride.R:19

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "rxode2lincmt", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
expect_identical(.linCmtEtaDirMax(), 1024L)
.nDir <- 20L
.w <- seq(-0.3, 0.3, length.out = .nDir)
.u <- seq(0.2, -0.1, length.out = .nDir)
.x <- .etaRun(.nDir, 24L, .w, .u)
.out <- .x$r$calls
.rows <- 2:nrow(.etaEv)
.f <- function(d) {
    .etaRef(d, .etaEv, .etaCl, .etaV, .w, .u)[seq_len(nrow(.etaEv))]
  }
.g <- .etaGrad(.f, .nDir)
expect_equal(.out[.rows, .x$c$read1], .g[.rows, ], tolerance = 1e-6)
.hs <- .etaHess(.f, .nDir, .x$c$pairs)
expect_equal(.out[.rows, .x$c$read2], .hs[.rows, ], tolerance = 1e-5)
