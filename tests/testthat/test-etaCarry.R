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
