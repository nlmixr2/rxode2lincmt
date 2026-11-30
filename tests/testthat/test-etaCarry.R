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

test_that("a pass's carry does not depend on the layout of the pass before it", {
  .cs <- .ecCase()
  .a <- .ecLayoutA()
  # two directions in the other order: V on 0, CL on 1
  .b <- .ecLayout(
    data.frame(k = c(1L, 0L), a = c(0L, 1L), g = c(2, 0.3)),
    data.frame(k = 0L, a = 1L, b = 1L, g = 0.05)
  )
  .fresh <- function(lay) .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(lay))$passes[[1]]
  .ab <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.a, .b))$passes
  expect_identical(.ab[[2]], .fresh(.b))
  .ba <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.b, .a))$passes
  expect_identical(.ba[[2]], .fresh(.a))
  # and the second layout's carry is its own derivatives
  .r <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.a, .b))
  .c <- .ecCarry(.r$passes[[2]], 2L)
  .fd <- .ecFd(.cs$ev, .cs$theta, 1L, 1L, .b, 2L)
  .w <- !is.na(.r$val)
  expect_equal(.c$C1[.w, ], .fd$C1[.w, ], tolerance = 1e-6)
  expect_equal(.c$C2[.w, , ], .fd$C2[.w, , ], tolerance = 1e-4)
  expect_true(all(.r$passes[[2]]$C1[, 3:16] == 0))
})
