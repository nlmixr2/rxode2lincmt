# The eta-space carry's direction stride (linCmtB(which1 = -39), #29): more
# than 16 directions, against finite differences of a closed-form one
# compartment bolus model with a time-varying clearance.

# Per-record calls: the stride (when given), dCL/dV first and second order
# sets, the advance, then the dC and d2C reads.
.etaCalls <- function(nDir, stride, cl, v, w, u) {
  .n <- length(cl)
  .acc <- new.env()
  .acc$k <- list()
  .acc$val <- list()
  .add <- function(w1, w2, val) {
    .acc$k[[length(.acc$k) + 1L]] <- c(w1, w2)
    .acc$val[[length(.acc$val) + 1L]] <- val
  }
  if (!is.null(stride)) {
    .add(-39L, stride, rep(NA_real_, .n))
  } else {
    stride <- 16L
  }
  for (.a in seq_len(nDir) - 1L) {
    .add(-30L, 0L * stride + .a, cl * w[.a + 1L])
    .add(-30L, 1L * stride + .a, rep(v * u[.a + 1L], .n))
  }
  for (.a in seq_len(nDir) - 1L) {
    for (.b in .a:(nDir - 1L)) {
      .add(-31L, (0L * stride + .a) * stride + .b, cl * w[.a + 1L] * w[.b + 1L])
      .add(-31L, (1L * stride + .a) * stride + .b, rep(v * u[.a + 1L] * u[.b + 1L], .n))
    }
  }
  .add(-32L, 0L, rep(NA_real_, .n))
  .read1 <- length(.acc$k) + seq_len(nDir)
  for (.a in seq_len(nDir) - 1L) {
    .add(-33L, .a, rep(NA_real_, .n))
  }
  .read2 <- integer(0)
  .pairs <- list()
  for (.a in seq_len(nDir) - 1L) {
    for (.b in .a:(nDir - 1L)) {
      .add(-34L, .a * stride + .b, rep(NA_real_, .n))
      .read2 <- c(.read2, length(.acc$k))
      .pairs[[length(.pairs) + 1L]] <- c(.a, .b) + 1L
    }
  }
  list(
    calls = do.call(rbind, .acc$k),
    callVal = do.call(cbind, .acc$val),
    read1 = .read1,
    read2 = .read2,
    pairs = .pairs
  )
}

# Concentration before each record's dose, CL(d) = cl * exp(w . d),
# V(d) = v * exp(u . d), record i's interval under record i's clearance.
.etaConc <- function(d, ev, cl, v, w, u) {
  .v <- v * exp(sum(u * d))
  .a <- 0
  .c <- numeric(nrow(ev))
  for (.i in seq_len(nrow(ev))) {
    if (.i > 1) {
      .k <- cl[.i] * exp(sum(w * d)) / .v
      .a <- .a * exp(-.k * (ev$time[.i] - ev$time[.i - 1]))
    }
    .c[.i] <- .a / .v
    .a <- .a + ev$amt[.i]
  }
  .c
}

.etaEv <- data.frame(
  time = c(0, 1, 2, 4, 6, 8),
  cmt = c(0L, -1L, -1L, 0L, -1L, -1L),
  amt = c(100, 0, 0, 50, 0, 0),
  rate = 0
)
.etaCl <- c(2, 2, 2.5, 2.5, 3, 3)
.etaV <- 10

.etaRun <- function(nDir, stride, w, u) {
  .c <- .etaCalls(nDir, stride, .etaCl, .etaV, w, u)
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
  .f <- function(d) .etaConc(d, .etaEv, .etaCl, .etaV, .w, .u)
  .h <- 1e-5
  .g <- vapply(
    seq_len(.nDir),
    function(a) {
      .e <- replace(numeric(.nDir), a, .h)
      (.f(.e) - .f(-.e)) / (2 * .h)
    },
    numeric(nrow(.etaEv))
  )
  expect_equal(.out[.rows, .x$c$read1], .g[.rows, ], tolerance = 1e-6)
  .h2 <- 1e-3
  .hs <- vapply(
    .x$c$pairs,
    function(ab) {
      .ea <- replace(numeric(.nDir), ab[1], .h2)
      .eb <- replace(numeric(.nDir), ab[2], .h2)
      (.f(.ea + .eb) - .f(.ea - .eb) - .f(-.ea + .eb) + .f(-.ea - .eb)) /
        (4 * .h2^2)
    },
    numeric(nrow(.etaEv))
  )
  expect_equal(.out[.rows, .x$c$read2], .hs[.rows, ], tolerance = 1e-5)
})

test_that("a stride gives the default stride's carry", {
  .nDir <- 5L
  .w <- seq(-0.3, 0.3, length.out = .nDir)
  .u <- seq(0.2, -0.1, length.out = .nDir)
  .d <- .etaRun(.nDir, NULL, .w, .u)
  .s <- .etaRun(.nDir, 7L, .w, .u)
  expect_identical(
    .s$r$calls[, .s$c$read1],
    .d$r$calls[, .d$c$read1]
  )
  expect_identical(
    .s$r$calls[, .s$c$read2],
    .d$r$calls[, .d$c$read2]
  )
  expect_true(all(is.finite(.d$r$calls[, .d$c$read2])))
})

test_that("an invalid stride reads NA", {
  .ev <- .etaEv[1:2, ]
  .th <- cbind(.etaCl[1:2], .etaV, 0, 0, 0, 0, 0)
  .r <- .hsRun(
    .ev,
    .th,
    1L,
    0L,
    useB = TRUE,
    calls = rbind(c(-39L, 0L), c(-39L, 1025L), c(-39L, 16L), c(-39L, 1024L))
  )
  expect_true(all(is.na(.r$calls[, 1:2])))
  expect_identical(unname(.r$calls[, 3:4]), matrix(0, 2, 2))
})
