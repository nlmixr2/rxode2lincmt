# The lag reads and the Hessian follow what rxode2 does between two records: the
# doses it pushes into an interval, the passes that place a lagged steady state,
# the rates that change at a record, and a reset.  References are differences of
# the value or of the first-order reads with the whole event script moved.

.leFd <- function(f, h) {
  .d <- lapply(h / c(1, 2, 4), function(s) (f(s) - f(-s)) / (2 * s))
  .r1 <- (4 * .d[[2]] - .d[[1]]) / 3
  .r2 <- (4 * .d[[3]] - .d[[2]]) / 3
  (16 * .r2 - .r1) / 15
}

.leStep <- function(rec, t0, t1, rate = 0, cmt = -1, amt = 0, idx = rec, doSS = 0, linSS = 0, tau = 0, var = 0) {
  c(rec, idx, doSS, linSS, tau, var, t0, t1, rate, cmt, amt)
}

.leEv <- function(time, cmt = -1L, amt = 0, rate = 0) data.frame(time = time, cmt = cmt, amt = amt, rate = rate)

# rxode2's script for an ss infusion (30 at rate 20, ii 6) with lag L at record
# 0: the closed form, the lag tail on the cycle clock with ind->idx at the stop
# record, then the pushed start and stop
.leSsInf <- function(L, cmt, times) {
  .ev <- .leEv(c(0, times), c(cmt, rep(-1L, length(times))), 0, c(20, rep(0, length(times))))
  .ss <- data.frame(type = c(2L, rep(0L, length(times))), tau = 6, var = 1.5, cmt = 0L)
  .at <- function(x) which(.ev$time > x)[1] - 1
  .e <- length(times)
  .st <- list(
    .leStep(0, 0, 0, 20, cmt, doSS = 1),
    .leStep(0, 0, 1.5, 0, doSS = 1, linSS = 2, tau = 6, var = 1.5, idx = .e),
    .leStep(0, 0, 1.5, -20, cmt, doSS = 1, idx = .e),
    .leStep(0, 1.5, 6 - L, 0, doSS = 1, idx = .e)
  )
  .from <- c(L, L + 1.5)
  .rec <- vapply(.from, .at, 0)
  .prev <- .ev$time[.rec]
  if (.rec[1] == .rec[2]) {
    .prev[2] <- .from[1]
  }
  .st <- c(
    .st,
    list(
      .leStep(.rec[1], .prev[1], .from[1], 20, cmt),
      .leStep(.rec[2], .prev[2], .from[2], -20, cmt)
    )
  )
  list(ev = .ev, ss = .ss, steps = do.call(rbind, .st))
}

.leRun <- function(s, p, ncmt, oral0, calls, mask = 1L, ndiff = 127L) {
  .hsRun(
    s$ev,
    p,
    ncmt,
    oral0,
    useB = TRUE,
    calls = calls,
    ndiff = ndiff,
    lagMask = mask,
    originMask = mask,
    ss = s$ss,
    steps = if (is.null(s$steps)) matrix(0, 0, 11) else s$steps
  )$calls
}

test_that("a lagged steady-state infusion: second-order and lag reads", {
  for (.ncmt in 1:2) {
    for (.oral0 in 0:1) {
      .p <- .hsPar(.ncmt, .oral0)
      .lab <- sprintf("ncmt %d oral0 %d", .ncmt, .oral0)
      .t <- c(0, 1, 2.3, 3, 5, 9)
      .s <- .leSsInf(0.5, 0L, .t)
      .slots <- .hsIdx(.ncmt, .oral0)
      .k <- ifelse(.slots == 7L, 2L * .ncmt, .slots - 1L)
      .g <- cbind(-2L, seq_along(.k) - 1L)
      .h <- .leRun(
        .s,
        .p,
        .ncmt,
        .oral0,
        cbind(-21L, as.vector(outer(.k, .k, function(a, b) a * 7L + b))),
        ndiff = 255L
      )
      expect_false(anyNA(.h), label = .lab)
      for (.l in seq_along(.k)) {
        .fd <- .leFd(
          function(d) {
            .q <- .p
            .q[.slots[.l]] <- .q[.slots[.l]] * (1 + d)
            .leRun(.s, .q, .ncmt, .oral0, .g)
          },
          1e-2
        ) /
          .p[.slots[.l]]
        .a <- .h[, (.l - 1L) * length(.k) + seq_along(.k)]
        expect_equal(unname(.a), unname(.fd), tolerance = 1e-6, label = paste(.lab, "slot", .l))
      }
      .r <- cbind(c(-3L, -14L, -9L), c(-3L, -3L, 7L))
      .v <- .leRun(.s, .p, .ncmt, .oral0, .r)
      .fd3 <- .leFd(function(d) .leRun(.leSsInf(0.5 + d, 0L, .t), .p, .ncmt, .oral0, cbind(-1L, -1L)), 1e-2)
      .fd14 <- .leFd(function(d) .leRun(.leSsInf(0.5 + d, 0L, .t), .p, .ncmt, .oral0, cbind(-3L, -3L)), 1e-2)
      expect_equal(.v[, 1], .fd3[, 1], tolerance = 1e-6, label = paste(.lab, "-3"))
      expect_equal(.v[, 2], .fd14[, 1], tolerance = 1e-6, label = paste(.lab, "-14"))
      expect_equal(.v[, 3], .fd3[, 1], tolerance = 1e-6, label = paste(.lab, "-9"))
    }
  }
})

test_that("records at one time read the rates in force after their own events", {
  .p <- .hsPar(1L, 0L)
  .tms <- c(0, 1.2, 1.2, 3, 3, 5, 5, 8)
  .ev <- function(L) {
    .e <- rbind(.leEv(.tms), .leEv(1.5 + L, 0L, 0, 25), .leEv(5.5 + L, 0L, 0, -25))
    .e[order(.e$time), ]
  }
  .obs <- .ev(0)$cmt < 0
  .run <- function(L, w) .leRun(list(ev = .ev(L)), .p, 1L, 0L, w)[.obs, 1]
  expect_equal(.run(0, cbind(-3L, -3L)), .leFd(function(d) .run(d, cbind(-1L, -1L)), 1e-2), tolerance = 1e-7)
  expect_equal(.run(0, cbind(-9L, 7L)), .leFd(function(d) .run(d, cbind(-1L, -1L)), 1e-2), tolerance = 1e-7)
  expect_equal(.run(0, cbind(-14L, -3L)), .leFd(function(d) .run(d, cbind(-3L, -3L)), 1e-2), tolerance = 1e-7)
  # the first record, before the infusion that starts at its time plus the lag
  .e2 <- .leEv(c(0, 0.5, 1, 4.5, 6), c(-1L, 0L, -1L, 0L, -1L), 0, c(0, 25, 0, -25, 0))
  expect_identical(.leRun(list(ev = .e2), .p, 1L, 0L, cbind(-3L, -3L))[1, 1], 0)
})

test_that("doses pushed into an interval are each booked to their own compartment", {
  .p <- .hsPar(1L, 1L)
  # a lagged depot dose lands between two records that also bracket no other
  # event; an unlagged central bolus came before
  .s <- function(L) {
    list(
      ev = .leEv(c(0, 0.1, 2, 5), c(0L, 1L, -1L, -1L), c(100, 40, 0, 0)),
      steps = rbind(.leStep(2, 0.1, 0.7 + L, 0, 0, 60), .leStep(2, 0.7 + L, 1.4 + L, 0, 0, 30))
    )
  }
  .run <- function(L, w) .leRun(.s(L), .p, 1L, 1L, w)[3:4, 1]
  # the depot dose at 0 stays: -9 of the depot moves every depot dose, so shift all but it
  .all <- function(L, w) {
    .x <- .s(L)
    .x$ev <- rbind(.leEv(-1), .x$ev)
    .x$ev$time[2] <- L
    .x$ev <- .x$ev[order(.x$ev$time), ]
    .x$steps[, 1:2] <- .x$steps[, 1:2] + 1
    .leRun(.x, .p, 1L, 1L, w)[4:5, 1]
  }
  .fd3 <- .leFd(function(d) .all(d, cbind(-1L, -1L)), 1e-2)
  expect_equal(.run(0, cbind(-3L, -3L)), .fd3, tolerance = 1e-7)
  expect_equal(.run(0, cbind(-9L, 7L)), .fd3, tolerance = 1e-7)
  expect_equal(.run(0, cbind(-14L, -3L)), .leFd(function(d) .all(d, cbind(-3L, -3L)), 1e-2), tolerance = 1e-7)
  for (.k in 0:2) {
    .fd <- .leFd(
      function(d) {
        .q <- .p
        .q[c(1, 2, 7)[.k + 1]] <- .q[c(1, 2, 7)[.k + 1]] + d
        .leRun(.s(0), .q, 1L, 1L, cbind(-3L, -3L))[3:4, 1]
      },
      1e-2
    )
    expect_equal(.run(0, cbind(-12L, .k)), .fd, tolerance = 1e-7)
  }
})

test_that("nothing before a reset is left in the reads at the reset's time", {
  .p <- .hsPar(1L, 1L)
  .ev <- .leEv(c(0, 0.1, 1, 5, 5, 5.5, 7), c(0L, 1L, -1L, -3L, -1L, 1L, -1L), c(100, 40, 0, 0, 0, 40, 0))
  .r <- cbind(c(-3L, -9L, -12L, -14L, -21L, -21L), c(-3L, 7L, 0L, -3L, 0L, 1L))
  .v <- .leRun(list(ev = .ev), .p, 1L, 1L, .r, ndiff = 255L)
  expect_false(anyNA(.v))
  expect_equal(.v[4:5, ], matrix(0, 2, 6))
  # after it only the unlagged bolus at 5.5 is left: no lag derivative, and its Hessian
  expect_equal(.v[7, 1:4], rep(0, 4))
  .one <- .leEv(c(0, 5.5, 7), c(-1L, 1L, -1L), c(0, 40, 0))
  .w <- .leRun(list(ev = .one), .p, 1L, 1L, .r[5:6, ], ndiff = 255L)
  expect_equal(.v[7, 5:6], .w[3, ], tolerance = 1e-12)
})
