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
# bolus, 2 an infusion over 2, 1 a constant infusion), then observations;
# clearance changes at t = 6
.ecSsCase <- function(type, ncmt, oral0) {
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
  .ss$type[.w] <- type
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
  for (.type in 1:3) {
    for (.ncmt in 1:3) {
      for (.oral0 in 0:1) {
        .ecExpectFd(.ecSsCase(.type, .ncmt, .oral0), .ncmt, .oral0, .ecSsLayout(.ncmt, .oral0), 3L)
      }
    }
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
