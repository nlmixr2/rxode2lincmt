# linCmtB()'s eta-space carry (which1 = -30 .. -38) driven on stand-in solver
# structs (.linCmtEtaCarrySim(), no rxode2), against finite differences.
# Helpers are in helper-etaCarry.R and helper-hostSim.R.

# 1-cmt oral, clearance changing at t = 6 (a time-varying covariate)
.ecCase <- function() {
  .ev <- .hsEv(1L)
  .th <- .hsTheta(.hsPar(1L, 1L), nrow(.ev))
  .th[.ev$time >= 6, 1] <- 2.6
  list(ev = .ev, theta = .th)
}

# three directions: CL on 0, V on 1, ka on 0 and 2; curvature in CL and
# between V's and ka's directions
.ecLayoutA <- function() {
  .ecLayout(
    data.frame(r = c(0L, 1L, 2L, 2L), a = c(0L, 1L, 0L, 2L), g = c(0.3, 2, 0.1, 0.2)),
    data.frame(r = c(0L, 1L, 2L), a = c(0L, 1L, 0L), b = c(0L, 1L, 2L), g = c(0.05, 0.5, 0.02))
  )
}

test_that("the eta carry matches finite differences with a time-varying parameter", {
  .ecExpectFd(.ecCase(), 1L, 1L, .ecLayoutA(), 3L)
})

test_that("the eta carry follows a modeled bioavailability on the depot", {
  .lay <- .ecLayoutA()
  .f <- .ecLayout(
    f1 = data.frame(r = 0L, a = c(1L, 3L), g = c(0.2, -0.1)),
    f2 = data.frame(r = 0L, a = 3L, b = 3L, g = 0.04)
  )
  .lay$F <- .f$F
  .lay$FF <- .f$FF
  .ecExpectFd(.ecCase(), 1L, 1L, .lay, 4L)
})

test_that("a second pass of the same layout repeats the first", {
  .cs <- .ecCase()
  .lay <- .ecLayoutA()
  .r <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.lay, .lay))
  expect_identical(.r$passes[[2]], .r$passes[[1]])
})

test_that("the eta carry hook rejects a malformed layout", {
  .cs <- .ecCase()
  expect_error(
    .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(list(G = 1, GG = 1))),
    "inconsistent"
  )
})

# a bolus, then a steady state at t = 4 (ss = 1 with ii = 12: type 3 a
# bolus, 2 an infusion over 2, 1 a constant infusion; 13 and 12 the first two
# added to what is there, ss = 2), then observations; the clearance changes at
# time 6
.ecSsCase <- function(type, ncmt, oral0) {
  .full <- type
  type <- type %% 10L
  .obs <- c(1, 2, 5, 6, 8, 12, 16, 20)
  .cmt <- if (type == 3L) 0L else oral0
  .ev <- rbind(
    data.frame(time = 0, cmt = 0L, amt = 100, rate = 0),
    data.frame(time = 4, cmt = .cmt, amt = if (type == 3L) 100 else 0, rate = if (type == 3L) 0 else 25),
    if (type == 2L) data.frame(time = 6, cmt = .cmt, amt = 0, rate = -25),
    data.frame(time = .obs, cmt = -1L, amt = 0, rate = 0)
  )
  .ev <- .ev[order(.ev$time, -.ev$cmt), ]
  rownames(.ev) <- NULL
  .n <- nrow(.ev)
  .ss <- data.frame(type = integer(.n), tau = 0, var = 0)
  .w <- which(.ev$time == 4)
  .ss$type[.w] <- .full
  .ss$tau[.w] <- 12
  .ss$var[.w] <- switch(type, 0, 2, 100)
  .th <- .hsTheta(.hsPar(ncmt, oral0), .n)
  .th[.ev$time >= 6, 1] <- 2.6
  list(ev = .ev, theta = .th, ss = .ss)
}

# CL on 0, V on 1, ka (oral) on 0 and 2; a peripheral volume on 2 otherwise
.ecSsLayout <- function(ncmt, oral0) {
  .k3 <- if (oral0) {
    2L * ncmt
  } else if (ncmt > 1L) {
    3L
  } else {
    1L
  }
  .ecLayout(
    data.frame(r = c(0L, 1L, .k3), a = c(0L, 1L, 2L), g = c(0.3, 2, 0.15)),
    data.frame(r = c(0L, 1L, .k3), a = c(0L, 1L, 0L), b = c(0L, 1L, 2L), g = c(0.05, 0.5, 0.02))
  )
}

test_that("the eta carry follows a steady-state record", {
  skip_on_cran()
  for (.type in c(1:3, 12L, 13L)) {
    for (.ncmt in 1:3) {
      for (.oral0 in 0:1) {
        .ecExpectFd(.ecSsCase(.type, .ncmt, .oral0), .ncmt, .oral0, .ecSsLayout(.ncmt, .oral0), 3L)
      }
    }
  }
})

# the case with an infusion from 0 to 7 running through the steady state, and
# clearance and volume changing at t = 3 and t = 6: an added steady state takes
# the interval before it with its own rate and parameters
.ecSsRunning <- function(type, ncmt, oral0) {
  .cs <- .ecSsCase(type, ncmt, oral0)
  .add <- data.frame(time = c(0, 3, 7), cmt = c(oral0, -1L, oral0), amt = 0, rate = c(15, 0, -15))
  .ev <- rbind(.cs$ev, .add)
  .o <- order(.ev$time, -.ev$cmt)
  .ss <- rbind(.cs$ss, data.frame(type = integer(3), tau = 0, var = 0))[.o, ]
  .ev <- .ev[.o, ]
  .th <- .hsTheta(.hsPar(ncmt, oral0), nrow(.ev))
  .th[.ev$time >= 3, 1] <- 2.6
  .th[.ev$time >= 3, 2] <- .th[1, 2] * 1.2
  .th[.ev$time >= 6, 1] <- 1.7
  .th[.ev$time >= 6, 2] <- .th[1, 2] * 0.8
  list(ev = .ev, theta = .th, ss = .ss)
}

test_that("an added steady state keeps the carry of what was there", {
  for (.type in 12:13) {
    for (.ncmt in 1:3) {
      for (.oral0 in 0:1) {
        .cs <- .ecSsRunning(.type, .ncmt, .oral0)
        .lay <- .ecSsLayout(.ncmt, .oral0)
        .ecExpectFd(.cs, .ncmt, .oral0, .lay, 3L)
        # the solve evaluates the record after its interval and after its steady state
        .ecExpectFd(.cs, .ncmt, .oral0, c(.lay, list(advances = 2L)), 3L)
        .ecExpectFd(.cs, .ncmt, .oral0, c(.lay, list(advances = 3L)), 3L, locf = TRUE)
      }
    }
  }
})

test_that("the eta carry follows two steady-state records in one subject", {
  for (.type in c(2L, 3L, 13L)) {
    .cs <- .ecSsCase(.type, 2L, 0L)
    .w <- which(.cs$ev$time == 4)
    .at <- which(.cs$ev$time == 12)
    .cs$ev[.at, c("cmt", "amt", "rate")] <- .cs$ev[.w, c("cmt", "amt", "rate")]
    .cs$ss[.at, ] <- .cs$ss[.w, ]
    if (.type == 2L) {
      # its stop
      .cs$ev[.cs$ev$time == 16, c("cmt", "rate")] <- c(0, -25)
    }
    .ecExpectFd(.cs, 2L, 0L, .ecSsLayout(2L, 0L), 3L)
  }
})

test_that("the eta carry follows a modeled bioavailability on a steady-state bolus", {
  for (.oral0 in 0:1) {
    .lay <- .ecSsLayout(2L, .oral0)
    .f <- .ecLayout(
      f1 = data.frame(r = 0L, a = c(1L, 3L), g = c(0.2, -0.1)),
      f2 = data.frame(r = 0L, a = 3L, b = 3L, g = 0.04)
    )
    .lay$F <- .f$F
    .lay$FF <- .f$FF
    .ecExpectFd(.ecSsCase(3L, 2L, .oral0), 2L, .oral0, .lay, 4L)
    .ecExpectFd(.ecSsCase(13L, 2L, .oral0), 2L, .oral0, .lay, 4L)
  }
})

test_that("a modeled bioavailability on a steady-state infusion reads NA", {
  .cs <- .ecSsCase(2L, 1L, 0L)
  .lay <- .ecSsLayout(1L, 0L)
  .lay$F <- .ecLayout(f1 = data.frame(r = 0L, a = 1L, g = 0.2))$F
  .p <- .ecRun(.cs$ev, .cs$theta, 1L, 0L, list(.lay), .cs$ss)$passes[[1]]
  .w <- .cs$ev$time >= 4
  expect_true(all(is.na(.p$C1[.w, 1])))
  expect_true(all(!is.na(.p$C1[!.w, 1])))
})

test_that("a one-record subject starts a new pass at every solve", {
  # the record index and time never go back, so the pass is found by the
  # same record advancing again; the layouts set the same entries (inputs
  # left by an earlier pass are not this test's subject)
  .ev <- data.frame(time = 0, cmt = 0L, amt = 100, rate = 0)
  .th <- .hsTheta(.hsPar(1L, 0L), 1L)
  .f <- function(s) {
    .ecLayout(
      data.frame(r = c(0L, 1L), a = c(0L, 1L), g = s * c(0.3, 2)),
      data.frame(r = 1L, a = 1L, b = 1L, g = s * 0.5),
      data.frame(r = 0L, a = c(0L, 1L), g = s * c(0.2, -0.1)),
      data.frame(r = 0L, a = 0L, b = 1L, g = s * 0.04)
    )
  }
  .one <- .ecRun(.ev, .th, 1L, 0L, list(.f(-1.5)))
  .r <- .ecRun(.ev, .th, 1L, 0L, list(.f(1), .f(1), .f(-1.5)))
  expect_true(any(.one$passes[[1]]$C1 != 0))
  expect_identical(.r$passes[[2]], .r$passes[[1]])
  expect_identical(.r$passes[[3]], .one$passes[[1]])
})

# two directions in the other order: V on 0, CL on 1
.ecLayoutB <- function() {
  .ecLayout(
    data.frame(r = c(1L, 0L), a = c(0L, 1L), g = c(2, 0.3)),
    data.frame(r = 0L, a = 1L, b = 1L, g = 0.05)
  )
}

.ecFresh <- function(cs, lay) .ecRun(cs$ev, cs$theta, 1L, 1L, list(lay))$passes[[1]]

test_that("a pass's carry does not depend on the layout of the pass before it", {
  .cs <- .ecCase()
  .a <- .ecLayoutA()
  .b <- .ecLayoutB()
  .ab <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.a, .b))$passes
  expect_identical(.ab[[2]], .ecFresh(.cs, .b))
  .ba <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.b, .a))$passes
  expect_identical(.ba[[2]], .ecFresh(.cs, .a))
  # the second layout's carry is its own derivatives
  .ecExpectFd(.cs, 1L, 1L, .b, 2L, before = list(.a))
})

test_that("bioavailability inputs do not outlive their pass", {
  .cs <- .ecCase()
  .f <- .ecLayoutA()
  .f$F <- .ecLayout(f1 = data.frame(r = 0L, a = 3L, g = 0.5))$F
  .ab <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.f, .ecLayoutB()))$passes
  expect_identical(.ab[[2]], .ecFresh(.cs, .ecLayoutB()))
})

test_that("a pass with no directions reads zero after one with some", {
  .cs <- .ecCase()
  .r <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.ecLayoutA(), .ecLayout()))$passes[[2]]
  expect_true(all(.r$C1 == 0))
  expect_true(all(.r$C2 == 0))
})

test_that("an input a record leaves unset is zero, not the previous record's", {
  # CL's direction is set before t = 6 only (V's on every record)
  .cs <- .ecCase()
  .early <- .ecLayout(data.frame(r = c(0L, 1L), a = c(0L, 1L), g = c(0.3, 2)))
  .late <- .ecLayout(data.frame(r = 1L, a = 1L, g = 2))
  .lay <- .ecRows(ifelse(.cs$ev$time < 6, list(.early), list(.late)))
  .ecExpectFd(.cs, 1L, 1L, .lay, 2L)
})

test_that("a first-order carry (-29) gives the same gradient and no second-order reads", {
  .cs <- .ecCase()
  .lay <- .ecLayoutA()
  .one <- c(.lay, list(order = 1L))
  .r <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.lay, .one, .lay))
  .w <- !is.na(.r$val)
  expect_true(sum(.w) > 5L)
  expect_equal(.r$passes[[2]]$C1[.w, ], .r$passes[[1]]$C1[.w, ], tolerance = 1e-12)
  expect_true(all(is.na(.r$passes[[2]]$C2[.w, ])))
  # the next second-order pass is not affected
  expect_identical(.r$passes[[3]], .r$passes[[1]])
})

test_that("two identical advances of a record equal one (the solve runs -32 twice per record)", {
  # dydt() and the output function both advance the carry at the same record
  .cs <- .ecCase()
  .lay <- .ecLayoutA()
  .r <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.lay, c(.lay, list(advances = 2L)), .lay))
  expect_true(any(.r$passes[[1]]$C1 != 0))
  expect_identical(.r$passes[[2]], .r$passes[[1]])
  expect_identical(.r$passes[[3]], .r$passes[[1]])
})

test_that("a repeated advance leaves no input for the next record", {
  # CL's direction is set before t = 6 only; the second advance of a record must not carry it to the next
  .cs <- .ecCase()
  .early <- .ecLayout(data.frame(r = c(0L, 1L), a = c(0L, 1L), g = c(0.3, 2)))
  .late <- .ecLayout(data.frame(r = 1L, a = 1L, g = 2))
  .lay <- .ecRows(ifelse(.cs$ev$time < 6, list(.early), list(.late)))
  .r <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.lay, c(.lay, list(advances = 2L))))
  expect_identical(.r$passes[[2]], .r$passes[[1]])
})

test_that("a second-order pass after a first-order one on a one-record subject has its curvature", {
  .ev <- data.frame(time = 0, cmt = 0L, amt = 100, rate = 0)
  .th <- .hsTheta(.hsPar(1L, 0L), 1L)
  .lay <- .ecLayout(
    data.frame(r = c(0L, 1L), a = c(0L, 1L), g = c(0.3, 2)),
    data.frame(r = 1L, a = 1L, b = 1L, g = 0.5)
  )
  .one <- .ecRun(.ev, .th, 1L, 0L, list(.lay))$passes[[1]]
  expect_true(any(.one$C2 != 0))
  .r <- .ecRun(.ev, .th, 1L, 0L, list(c(.lay, list(order = 1L)), .lay))
  expect_identical(.r$passes[[2]], .one)
})

test_that("the eta carry divides by the row's own volume when the volume changes", {
  # under locf the step into a row uses the previous row's parameters, but the
  # row's concentration is over its own volume
  for (ncmt in 1:3) {
    for (oral0 in 0:1) {
      ev <- .hsEv(oral0)
      th <- .hsTheta(.hsPar(ncmt, oral0), nrow(ev))
      th[ev$time >= 6, 1] <- th[ev$time >= 6, 1] * 1.3
      th[ev$time >= 6, 2] <- th[ev$time >= 6, 2] * 0.7
      cs <- list(ev = ev, theta = th)
      for (locf in c(FALSE, TRUE)) {
        .ecExpectFd(cs, ncmt, oral0, .ecLayoutA(), 3L, locf = locf)
        # V = tvV cov exp(eta): dV/deta changes with the volume
        .ecExpectFd(cs, ncmt, oral0, .ecLayoutExp(th), 2L, locf = locf)
      }
    }
  }
})

test_that("which1 = -15 reads the part of the Jacobian a steady state brought", {
  for (.type in c(1:3, 12L, 13L)) {
    for (.ncmt in 1:3) {
      for (.oral0 in 0:1) {
        .cs <- .ecSsRunning(.type, .ncmt, .oral0)
        .m <- .ncmt + .oral0
        .g <- expand.grid(row = .oral0 + seq_len(.ncmt) - 1L, col = seq_len(2L * .ncmt) - 1L)
        .n <- nrow(.g)
        .j <- cbind(.g$row, .g$col)
        .q <- cbind(-15L, .g$row + .m * .g$col)
        .run <- function(ev, ss) {
          .r <- .hsRun(ev, .cs$theta, .ncmt, .oral0, useB = TRUE, calls = rbind(.j, .q), ss = .ecSsFull(ss, ev))
          .r$calls
        }
        .out <- .run(.cs$ev, .cs$ss)
        .w <- which(.cs$ss$type > 0L)
        expect_true(all(.out[-.w, .n + seq_len(.n)] == 0))
        # what is there without the steady state
        .prior <- 0
        if (.type > 10L) {
          .ev <- .cs$ev
          .ev[.w, c("amt", "rate")] <- 0
          .ev$cmt[.w] <- -1L
          .ss0 <- .cs$ss
          .ss0$type <- 0L
          .prior <- .run(.ev, .ss0)[.w, seq_len(.n)]
        }
        expect_equal(.out[.w, .n + seq_len(.n)], .out[.w, seq_len(.n)] - .prior, tolerance = 1e-10)
      }
    }
  }
})

test_that("second-order reads (-20) follow a steady state, an added one with what was there", {
  for (.type in c(1:3, 12L, 13L)) {
    for (.ncmt in 1:3) {
      for (.oral0 in 0:1) {
        .cs <- .ecSsRunning(.type, .ncmt, .oral0)
        .p <- .hsPar(.ncmt, .oral0)
        .k <- seq_len(2L * .ncmt) - 1L
        .run <- function(p, calls) {
          .hsRun(
            .cs$ev,
            p,
            .ncmt,
            .oral0,
            useB = TRUE,
            ndiff = 255L,
            calls = calls,
            ss = .ecSsFull(.cs$ss, .cs$ev)
          )$calls
        }
        # the central amount's: first order in .k, second in .k x .k
        .j <- cbind(.oral0, .k)
        .h <- .run(.p, cbind(-20L, .oral0 * 49L + as.vector(outer(.k, .k, function(k, l) k * 7L + l))))
        expect_false(anyNA(.h))
        .fd <- do.call(
          cbind,
          lapply(.k, function(l) {
            .d <- 1e-5 * .p[l + 1L]
            .up <- replace(.p, l + 1L, .p[l + 1L] + .d)
            .dn <- replace(.p, l + 1L, .p[l + 1L] - .d)
            (.run(.up, .j) - .run(.dn, .j)) / (2 * .d)
          })
        )
        expect_equal(.h, .fd, tolerance = 1e-6, ignore_attr = TRUE)
      }
    }
  }
})

test_that("a steady state that is the only solved record starts over at every pass", {
  # no later record is solved, so only reading the record back ends the pass
  for (.type in c(1:3, 12L, 13L)) {
    for (.ncmt in 1:3) {
      for (.oral0 in 0:1) {
        .cs <- .ecSsRunning(.type, .ncmt, .oral0)
        .w <- which(.cs$ss$type != 0L)[1L]
        .ev <- .cs$ev[c(1L, .w), ]
        .ss <- .ecSsFull(.cs$ss, .cs$ev)[c(1L, .w), ]
        .p <- .hsPar(.ncmt, .oral0)
        .k <- seq_len(2L * .ncmt) - 1L
        .j <- cbind(.oral0, .k)
        .calls <- rbind(.j, cbind(-20L, .oral0 * 49L + as.vector(outer(.k, .k, function(k, l) k * 7L + l))))
        .run <- function(before) {
          .hsRun(.ev, .p, .ncmt, .oral0, TRUE, ndiff = 255L, calls = .calls, ss = .ss, before = before)
        }
        .after <- .run(1.3 * .p)
        expect_equal(.after, .run(NULL), tolerance = 1e-12)
        # the reference: central differences of the first-order reads
        .first <- function(p) .hsRun(.ev, p, .ncmt, .oral0, TRUE, ndiff = 255L, calls = .j, ss = .ss)$calls
        .fd <- do.call(
          cbind,
          lapply(.k, function(l) {
            .d <- 1e-5 * .p[l + 1L]
            (.first(replace(.p, l + 1L, .p[l + 1L] + .d)) - .first(replace(.p, l + 1L, .p[l + 1L] - .d))) / (2 * .d)
          })
        )
        expect_equal(.after$calls[, -seq_along(.k)], .fd, tolerance = 1e-6, ignore_attr = TRUE)
      }
    }
  }
})

test_that("a value read again in one solver step is recorded once, whatever is called in between", {
  # 1 to 3 repeats, each with every sentinel that drops the value memo, for no
  # steady state, ss = 1 (constant, infusion, bolus) and ss = 2
  .sent <- c(-3L, -4L, -5L, -6L, -7L, -8L, -9L, -10L, -11L, -15L)
  .between <- c(as.list(.sent), lapply(.sent, rep, 2L), list(c(-5L, -15L, -5L), c(-15L, -5L, -3L)))
  .k <- 0:1
  for (.oral0 in 0:1) {
    .calls <- rbind(
      cbind(.oral0, .k),
      cbind(-20L, .oral0 * 49L + as.vector(outer(.k, .k, function(k, l) k * 7L + l)))
    )
    for (.type in c(0:3, 12L, 13L)) {
      .cs <- .ecSsRunning(if (.type == 0L) 3L else .type, 1L, .oral0)
      if (.type == 0L) {
        .cs$ss$type[] <- 0L
      }
      .ss <- .ecSsFull(.cs$ss, .cs$ev)
      .hess <- function(b) {
        .p <- .hsPar(1L, .oral0)
        .hsRun(.cs$ev, .p, 1L, .oral0, TRUE, ndiff = 255L, calls = .calls, ss = .ss, between = b)$calls
      }
      .lay <- list(.ecLayoutExp(.cs$theta))
      .carry <- function(b) .ecRun(.cs$ev, .cs$theta, 1L, .oral0, .lay, ss = .cs$ss, between = b)$passes[[1]]
      .h <- .hess(NULL)
      .c <- .carry(NULL)
      # the reads without a repeat are checked against differences above
      expect_false(anyNA(.h) || anyNA(.c$C1))
      for (.b in .between) {
        .lab <- paste("ss type", .type, "between", paste(.b, collapse = " "))
        expect_equal(.hess(.b), .h, tolerance = 1e-10, label = .lab)
        expect_equal(.carry(.b), .c, tolerance = 1e-10, label = .lab)
      }
    }
  }
})

test_that("under locf the eta carry takes the previous record's derivatives, also at equal parameter values", {
  .ev <- data.frame(time = c(0, 1:8), cmt = c(0L, rep(-1L, 8)), amt = c(100, rep(0, 8)), rate = 0)
  # cl = theta + eta * WT at eta = 0: the same value on every record, another derivative
  .wt <- c(0, 1, 3, 0.5, 2, 0, 1.5, 4, 1)
  .lays <- lapply(.wt, function(w) .ecLayout(g1 = data.frame(r = 0L, a = 0L, g = w * 0.1)))
  .cs <- list(ev = .ev, theta = .hsTheta(.hsPar(1L, 0L), nrow(.ev)), ss = NULL)
  .ecExpectFd(.cs, 1L, 0L, .ecRows(.lays), 1L, locf = TRUE)
})

test_that("a steady state takes its own record's derivatives with locf", {
  # CL = 2 + 0.1 WT eta at eta = 0: the values stay the same, the derivatives change with WT at the steady state
  .full <- c(3L, 13L, 2L, 12L)
  for (.type in .full) {
    .cs <- .ecSsCase(.type, 1L, 0L)
    .cs$theta[, 1] <- 2
    .wt <- ifelse(.cs$ev$time >= 4, 3, 1)
    .lay <- .ecRows(lapply(.wt, function(.w) {
      .ecLayout(data.frame(r = 0:1, a = 0:1, g = c(0.1 * .w, 2)), data.frame(r = 1L, a = 1L, b = 1L, g = 0.5))
    }))
    .ecExpectFd(.cs, 1L, 0L, .lay, 2L, locf = TRUE)
  }
})

test_that("a second-order f() alone on an infusion is refused, not dropped", {
  .lay <- .ecLayout(
    data.frame(r = 0L, a = 0L, g = 0.3),
    NULL,
    NULL,
    data.frame(r = 0L, a = 3L, b = 3L, g = 2)
  )
  # an ordinary infusion from 4 to 6; one of a steady state (type 2)
  .cs <- .ecSsCase(2L, 1L, 0L)
  for (.ss in list(NULL, .cs$ss)) {
    .p <- .ecRun(.cs$ev, .cs$theta, 1L, 0L, list(.lay), .ss)$passes[[1L]]
    expect_true(all(is.na(.p$C2[.cs$ev$time > 4, 1L])))
    expect_true(all(is.finite(.p$C2[.cs$ev$time < 4, 1L])))
  }
})
