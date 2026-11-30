# The eta-space carry's direction stride (linCmtB(which1 = -39), #29): more
# than 16 directions, against finite differences of closed-form one
# compartment bolus models with a time-varying clearance.

# Per-record calls: the strides (each a -39), dCL/dV (and with z dF/deta of
# the central compartment c = m - 1) first and second order sets, the
# advance, then the dC and d2C reads and, with amounts, the d(amount) and
# d2(amount) reads of every compartment.
.etaCalls <- function(
  nDir,
  strides,
  cl,
  v,
  w,
  u,
  z = NULL,
  m = 1L,
  amounts = FALSE
) {
  .n <- length(cl)
  .acc <- new.env()
  .acc$k <- list()
  .acc$val <- list()
  .add <- function(w1, w2, val = rep(NA_real_, .n)) {
    .acc$k[[length(.acc$k) + 1L]] <- c(w1, w2)
    .acc$val[[length(.acc$val) + 1L]] <- val
    length(.acc$k)
  }
  for (.s in strides) {
    .add(-39L, .s)
  }
  .e <- if (length(strides) == 0L) 16L else strides[length(strides)]
  .dir <- seq_len(nDir) - 1L
  .pairs <- list()
  for (.a in .dir) {
    for (.b in .a:(nDir - 1L)) {
      .pairs[[length(.pairs) + 1L]] <- c(.a, .b)
    }
  }
  .c <- m - 1L
  for (.a in .dir) {
    .add(-30L, 0L * .e + .a, cl * w[.a + 1L])
    .add(-30L, 1L * .e + .a, rep(v * u[.a + 1L], .n))
    if (!is.null(z)) .add(-37L, .c * .e + .a, rep(z[.a + 1L], .n))
  }
  for (.p in .pairs) {
    .ww <- w[.p[1] + 1L] * w[.p[2] + 1L]
    .uu <- u[.p[1] + 1L] * u[.p[2] + 1L]
    .add(-31L, (0L * .e + .p[1]) * .e + .p[2], cl * .ww)
    .add(-31L, (1L * .e + .p[1]) * .e + .p[2], rep(v * .uu, .n))
    if (!is.null(z)) {
      .zz <- z[.p[1] + 1L] * z[.p[2] + 1L]
      .add(-38L, (.c * .e + .p[1]) * .e + .p[2], rep(.zz, .n))
    }
  }
  .add(-32L, 0L)
  .read1 <- vapply(.dir, function(a) .add(-33L, a), integer(1))
  .read2 <- vapply(.pairs, function(p) .add(-34L, p[1] * .e + p[2]), integer(1))
  .amt1 <- .amt2 <- NULL
  if (amounts) {
    .amt1 <- lapply(seq_len(m) - 1L, function(r) {
      vapply(.dir, function(a) .add(-35L, r * .e + a), integer(1))
    })
    .amt2 <- lapply(seq_len(m) - 1L, function(r) {
      vapply(
        .pairs,
        function(p) .add(-36L, (r * .e + p[1]) * .e + p[2]),
        integer(1)
      )
    })
  }
  list(
    calls = do.call(rbind, .acc$k),
    callVal = do.call(cbind, .acc$val),
    read1 = .read1,
    read2 = .read2,
    amt1 = .amt1,
    amt2 = .amt2,
    pairs = lapply(.pairs, function(p) p + 1L)
  )
}

# CL(d) = cl * exp(w . d), V(d) = v * exp(u . d), record i's interval under
# record i's clearance; with ka a depot (compartment 0) and F(d) = exp(z . d)
# on central boluses.  Returns the concentration before each record's dose
# followed by the amounts after it (record-major).
.etaRef <- function(d, ev, cl, v, w, u, ka = NULL, z = NULL) {
  .v <- v * exp(sum(u * d))
  .f <- if (is.null(z)) 1 else exp(sum(z * d))
  .oral <- !is.null(ka)
  .ad <- 0
  .ac <- 0
  .n <- nrow(ev)
  .c <- numeric(.n)
  .amt <- matrix(0, .n, 1L + .oral)
  for (.i in seq_len(.n)) {
    if (.i > 1) {
      .k <- cl[.i] * exp(sum(w * d)) / .v
      .dt <- ev$time[.i] - ev$time[.i - 1]
      .ek <- exp(-.k * .dt)
      if (.oral) {
        .eka <- exp(-ka * .dt)
        .ac <- .ac * .ek + ka * .ad / (ka - .k) * (.ek - .eka)
        .ad <- .ad * .eka
      } else {
        .ac <- .ac * .ek
      }
    }
    .c[.i] <- .ac / .v
    if (.oral && ev$cmt[.i] == 0L) {
      .ad <- .ad + ev$amt[.i]
    } else if (ev$cmt[.i] >= 0L) {
      .ac <- .ac + .f * ev$amt[.i]
    }
    .amt[.i, ] <- if (.oral) c(.ad, .ac) else .ac
  }
  c(.c, as.vector(t(.amt)))
}

.etaGrad <- function(f, nDir, h = 1e-5) {
  vapply(
    seq_len(nDir),
    function(a) {
      .e <- replace(numeric(nDir), a, h)
      (f(.e) - f(-.e)) / (2 * h)
    },
    numeric(length(f(numeric(nDir))))
  )
}

.etaHess <- function(f, nDir, pairs, h = 1e-3) {
  vapply(
    pairs,
    function(ab) {
      .ea <- replace(numeric(nDir), ab[1], h)
      .eb <- replace(numeric(nDir), ab[2], h)
      (f(.ea + .eb) - f(.ea - .eb) - f(-.ea + .eb) + f(-.ea - .eb)) / (4 * h^2)
    },
    numeric(length(f(numeric(nDir))))
  )
}

.etaEv <- data.frame(
  time = c(0, 1, 2, 4, 6, 8),
  cmt = c(0L, -1L, -1L, 0L, -1L, -1L),
  amt = c(100, 0, 0, 50, 0, 0),
  rate = 0
)
.etaCl <- c(2, 2, 2.5, 2.5, 3, 3)
.etaV <- 10

.etaRun <- function(nDir, strides, w, u) {
  .c <- .etaCalls(nDir, strides, .etaCl, .etaV, w, u)
  .th <- cbind(.etaCl, .etaV, 0, 0, 0, 0, 0)
  .r <- .hsRun(
    .etaEv,
    .th,
    1L,
    0L,
    useB = TRUE,
    calls = .c$calls,
    callVal = .c$callVal
  )
  list(r = .r, c = .c)
}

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
