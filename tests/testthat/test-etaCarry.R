# linCmtB()'s eta-space carry (which1 = -30 .. -34) driven on stand-in solver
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
    data.frame(k = c(0L, 1L, 2L, 2L), a = c(0L, 1L, 0L, 2L), g = c(0.3, 2, 0.1, 0.2)),
    data.frame(k = c(0L, 1L, 2L), a = c(0L, 1L, 0L), b = c(0L, 1L, 2L), g = c(0.05, 0.5, 0.02))
  )
}

test_that("the eta carry matches finite differences with a time-varying parameter", {
  .cs <- .ecCase()
  .lay <- .ecLayoutA()
  .r <- .ecRun(.cs$ev, .cs$theta, 1L, 1L, list(.lay))
  .c <- .ecCarry(.r$passes[[1]], 3L)
  .fd <- .ecFd(.cs$ev, .cs$theta, 1L, 1L, .lay, 3L)
  .w <- !is.na(.r$val)
  expect_true(sum(.w) > 5L)
  expect_equal(.c$C1[.w, ], .fd$C1[.w, ], tolerance = 1e-6)
  expect_equal(.c$C2[.w, , ], .fd$C2[.w, , ], tolerance = 1e-4)
  # directions past the layout's carry nothing
  expect_true(all(.r$passes[[1]]$C1[, 4:16] == 0))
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
