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
.leSsInf <- function(lag, cmt, times) {
  .ev <- .leEv(c(0, times), c(cmt, rep(-1L, length(times))), 0, c(20, rep(0, length(times))))
  .ss <- data.frame(type = c(2L, rep(0L, length(times))), tau = 6, var = 1.5, cmt = 0L)
  .at <- function(x) which(.ev$time > x)[1] - 1
  .e <- length(times)
  .st <- list(
    .leStep(0, 0, 0, 20, cmt, doSS = 1),
    .leStep(0, 0, 1.5, 0, doSS = 1, linSS = 2, tau = 6, var = 1.5, idx = .e),
    .leStep(0, 0, 1.5, -20, cmt, doSS = 1, idx = .e),
    .leStep(0, 1.5, 6 - lag, 0, doSS = 1, idx = .e)
  )
  .from <- c(lag, lag + 1.5)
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
  .ev <- function(lag) {
    .e <- rbind(.leEv(.tms), .leEv(1.5 + lag, 0L, 0, 25), .leEv(5.5 + lag, 0L, 0, -25))
    .e[order(.e$time), ]
  }
  .obs <- .ev(0)$cmt < 0
  .run <- function(lag, w) .leRun(list(ev = .ev(lag)), .p, 1L, 0L, w)[.obs, 1]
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
  .s <- function(lag) {
    list(
      ev = .leEv(c(0, 0.1, 2, 5), c(0L, 1L, -1L, -1L), c(100, 40, 0, 0)),
      steps = rbind(.leStep(2, 0.1, 0.7 + lag, 0, 0, 60), .leStep(2, 0.7 + lag, 1.4 + lag, 0, 0, 30))
    )
  }
  .run <- function(lag, w) .leRun(.s(lag), .p, 1L, 1L, w)[3:4, 1]
  # the depot dose at 0 stays: -9 of the depot moves every depot dose, so shift all but it
  .all <- function(lag, w) {
    .x <- .s(lag)
    .x$ev <- rbind(.leEv(-1), .x$ev)
    .x$ev$time[2] <- lag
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

test_that("successive steady-state doses keep their own state at a tied record", {
  # ss boluses with ii 6 and 12 and another one, each with an observation after it
  # at its time; the first two are records 0 and 1
  for (.oral0 in 0:1) {
    .p <- .hsPar(1L, .oral0)
    .ev <- .leEv(c(0, 10, 10, 11, 20, 20, 24), c(0L, 0L, -1L, -1L, 0L, -1L, -1L))
    .s <- function(lag) {
      .one <- function(rec, prev, time, amt, tau) {
        .x <- if (time > prev) .leStep(rec, prev, time)
        rbind(
          .x,
          .leStep(rec, 0, 1, doSS = 1, linSS = 3, tau = tau, var = amt),
          .leStep(rec, 0, tau, 0, 0, amt, doSS = 1),
          if (lag > 0) .leStep(rec, 0, tau - lag, doSS = 1)
        )
      }
      .st <- rbind(.one(0, 0, 0, 30, 6), .one(1, 0, 10, 60, 12), .one(4, 11, 20, 45, 8))
      # the lagged doses themselves, pushed into the next interval
      if (lag > 0) {
        .st <- rbind(
          .one(0, 0, 0, 30, 6),
          .leStep(1, 0, lag, 0, 0, 30),
          .one(1, lag, 10, 60, 12),
          .leStep(3, 10, 10 + lag, 0, 0, 60),
          .one(4, 11, 20, 45, 8),
          .leStep(6, 20, 20 + lag, 0, 0, 45)
        )
      }
      .ss <- data.frame(type = c(3L, 3L, 0L, 0L, 3L, 0L, 0L), tau = 0, var = 0, cmt = 0L)
      list(ev = .ev, ss = .ss, steps = .st)
    }
    .obs <- c(3L, 4L, 6L, 7L)
    .h <- .leRun(.s(0.4), .p, 1L, .oral0, cbind(-21L, 0L), ndiff = 255L)[.obs, 1]
    .fd <- .leFd(
      function(d) {
        .q <- .p
        .q[1] <- .q[1] + d
        .leRun(.s(0.4), .q, 1L, .oral0, cbind(-2L, 0L))[.obs, 1]
      },
      1e-2
    )
    expect_equal(.h, .fd, tolerance = 1e-6)
    .v <- .leRun(.s(0.4), .p, 1L, .oral0, cbind(c(-9L, -3L, -10L), c(7L, -3L, 7L)))[.obs, ]
    .fd <- .leFd(function(d) .leRun(.s(0.4 + d), .p, 1L, .oral0, cbind(-1L, -1L))[.obs, 1], 1e-2)
    expect_equal(.v[, 1], .fd, tolerance = 1e-6)
    expect_equal(.v[, 2], .fd, tolerance = 1e-6)
    # every dose goes into compartment 0
    expect_equal(.v[, 3], .leRun(.s(0.4), .p, 1L, .oral0, cbind(-1L, -1L))[.obs, 1], tolerance = 1e-10)
  }
})

test_that("the lag reads after a parameter change: first order exact, second order NA", {
  for (.ncmt in 1:3) {
    for (.mixed in c(FALSE, TRUE)) {
      .p <- .hsPar(.ncmt, 1L)
      .ev <- function(lag) {
        .e <- rbind(
          .leEv(c(0.5, 2, 3, 3, 4, 6, 6.5, 9)),
          .leEv(lag, 0L, 100),
          .leEv(3.5 + lag, 0L, 60)
        )
        .e <- rbind(.e, if (.mixed) .leEv(c(0.2, 2.5, 5), 1L, c(40, 0, 0), c(0, 20, -20)))
        .e[order(.e$time), ]
      }
      # cl, v and ka change at 3 (the second record there sees yet another value) and cl at 6
      .run <- function(lag, w) {
        .e <- .ev(lag)
        .th <- .hsTheta(.p, nrow(.e))
        .late <- .e$time >= 3
        .th[.late, 1] <- .th[.late, 1] * 2
        .th[.late, 2] <- .th[.late, 2] * 1.3
        .th[.late, 7] <- .th[.late, 7] * 0.6
        .second <- which(.e$time == 3 & .e$cmt < 0)[2]
        .th[.second, 1] <- .p[1] * 3
        .th[.e$time >= 6, 1] <- .p[1] * 0.7
        .o <- .hsRun(.e, .th, .ncmt, 1L, useB = TRUE, calls = w, lagMask = 1L, originMask = 1L)
        .o$calls[.e$cmt < 0, 1]
      }
      .lab <- sprintf("ncmt %d mixed %d", .ncmt, .mixed)
      .fd <- .leFd(function(d) .run(0.1 + d, cbind(-1L, -1L)), 1e-2)
      expect_equal(.run(0.1, cbind(-3L, -3L)), .fd, tolerance = 1e-6, label = paste(.lab, "-3"))
      expect_equal(.run(0.1, cbind(-9L, 7L)), .fd, tolerance = 1e-6, label = paste(.lab, "-9"))
      for (.w in list(cbind(-12L, 0L), cbind(-13L, 7L), cbind(-14L, -3L))) {
        expect_identical(is.na(.run(0.1, .w)), c(FALSE, FALSE, rep(TRUE, 6)), label = paste(.lab, .w[1]))
      }
    }
  }
})

test_that("the concentration Hessian at a dose's time is of the amounts after the dose", {
  for (.ncmt in 1:3) {
    for (.oral0 in 0:1) {
      .p <- .hsPar(.ncmt, .oral0)
      # central doses: before a tied observation, after one, and at the first record
      .ev <- .leEv(c(0, 0, 4, 6, 6, 8, 8, 9), c(.oral0, -1L, -1L, .oral0, -1L, -1L, .oral0, -1L))
      .ev$amt[.ev$cmt >= 0] <- c(100, 80, 50)
      .run <- function(p, w, nd = 127L) .leRun(list(ev = .ev), p, .ncmt, .oral0, w, mask = 0L, ndiff = nd)[, 1]
      for (.l in 0:1) {
        .fd <- .leFd(
          function(d) {
            .q <- .p
            .q[.l + 1L] <- .q[.l + 1L] * (1 + d)
            .run(.q, cbind(-2L, 1L))
          },
          1e-2
        ) /
          .p[.l + 1L]
        expect_equal(.run(.p, cbind(-21L, 7L + .l), 255L), .fd, tolerance = 1e-6)
      }
    }
  }
})

test_that("a steady-state dose after rxode2's start record (evid 9) keeps its own record", {
  for (.oral0 in 0:1) {
    .p <- .hsPar(1L, .oral0)
    .s <- function(lag) {
      list(
        ev = .leEv(c(0, 4, 4, 5), c(-9L, 0L, -1L, -1L)),
        ss = data.frame(type = c(0L, 3L, 0L, 0L), tau = 0, var = 0, cmt = 0L),
        steps = rbind(
          .leStep(1, 0, 4),
          .leStep(1, 0, 1, doSS = 1, linSS = 3, tau = 6, var = 50),
          .leStep(1, 0, 6, 0, 0, 50, doSS = 1),
          .leStep(1, 0, 6 - lag, doSS = 1),
          .leStep(3, 4, 4 + lag, 0, 0, 50)
        )
      )
    }
    .v <- .leRun(.s(0.4), .p, 1L, .oral0, cbind(c(-9L, -21L), c(7L, 0L)), ndiff = 255L)[3:4, ]
    .lag <- .leFd(function(d) .leRun(.s(0.4 + d), .p, 1L, .oral0, cbind(-1L, -1L))[3:4, 1], 1e-2)
    .cl <- .leFd(
      function(d) {
        .q <- .p
        .q[1] <- .q[1] + d
        .leRun(.s(0.4), .q, 1L, .oral0, cbind(-2L, 0L))[3:4, 1]
      },
      1e-2
    )
    expect_equal(.v[, 1], .lag, tolerance = 1e-6)
    expect_equal(.v[, 2], .cl, tolerance = 1e-6)
  }
})

test_that("the Hessian of a record tied with one of other parameters is of its own volume", {
  .p <- .hsPar(1L, 0L)
  .ev <- .leEv(c(0, 2, 2, 2, 3), c(0L, -1L, -1L, -1L, -1L), c(100, 0, 0, 0, 0))
  .run <- function(p, w, nd = 127L) {
    .th <- .hsTheta(p, 5L)
    .th[3, 1:2] <- .th[3, 1:2] + c(1.5, 12)
    .leRun(list(ev = .ev), .th, 1L, 0L, w, mask = 0L, ndiff = nd)
  }
  .h <- .run(.p, cbind(-21L, c(0L, 1L, 7L, 8L)), 255L)
  .fd <- lapply(1:2, function(j) {
    .leFd(function(d) .run(replace(.p, j, .p[j] + d), cbind(-2L, 0:1)), 1e-2)
  })
  expect_equal(.h, cbind(.fd[[1]][, 1], .fd[[2]][, 1], .fd[[1]][, 2], .fd[[2]][, 2]), tolerance = 1e-6)
})

test_that("a mask without the model's parameters differentiates every lag slot", {
  # 65: ka and p5, which a one-compartment IV model does not have
  .p <- .hsPar(1L, 0L)
  .s <- list(ev = .leEv(c(0.5, 1, 3), c(0L, -1L, -1L), c(100, 0, 0)))
  .w <- cbind(-12L, 0:1)
  .all <- .leRun(.s, .p, 1L, 0L, .w)
  expect_false(anyNA(.all))
  expect_identical(.leRun(.s, .p, 1L, 0L, .w, ndiff = 65L), .all)
  # 2: cl only
  expect_identical(is.na(.leRun(.s, .p, 1L, 0L, .w, ndiff = 2L)[3, ]), c(FALSE, TRUE))
})
