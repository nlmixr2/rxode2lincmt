# The second derivatives by one compartment's own lag (which1 = -17 with a
# parameter, -18 with the lag itself) in a model that lags both the depot and
# the central compartment, against Richardson central differences of the
# first-order read (which1 = -9), itself checked against the values.

test_that("second-order lag reads of a lagged depot and central match differences", {
  for (.ncmt in 1:3) {
    .ltCheck(.ncmt, infusion = FALSE, ss = FALSE)
  }
})

test_that("second-order lag reads follow infusions and a steady-state bolus", {
  skip_on_cran()
  for (.ncmt in 1:3) {
    .ltCheck(.ncmt, infusion = TRUE, ss = FALSE)
    .ltCheck(.ncmt, infusion = FALSE, ss = TRUE)
    .ltCheck(.ncmt, infusion = TRUE, ss = TRUE)
  }
})

test_that("an observation at a dose time has the second-order lag reads", {
  .c <- .ltCase(c(0, 0))
  .ev <- rbind(.c$ev, data.frame(time = c(0, 3, 12), cmt = -1L, amt = 0, rate = 0))
  .ord <- order(.ev$time, -.ev$cmt)
  .ev <- .ev[.ord, ]
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  .at <- .hsRun(.ev, .hsPar(2, 1), 2, 1L, useB = TRUE, calls = .calls, lagMask = 3L, originMask = 3L)$calls
  .same <- which(.ev$cmt == -1L & .ev$time %in% c(0, 3, 12))
  .ev$time[.same] <- .ev$time[.same] + 1e-7
  .after <- .hsRun(.ev, .hsPar(2, 1), 2, 1L, useB = TRUE, calls = .calls, lagMask = 3L, originMask = 3L)$calls
  expect_false(anyNA(.at[.same, ]))
  expect_equal(.at[.same, ], .after[.same, ], tolerance = 1e-5)
})

test_that("second-order lag reads are NA where they are not served", {
  .c <- .ltCase()
  .p <- .hsPar(2, 1)
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  .na <- function(...) expect_true(all(is.na(.ltRead(.c, .p, 2, ...))))
  expect_false(anyNA(.ltRead(.c, .p, 2, .calls)))
  # one lagged compartment, no derivatives asked for
  .na(.calls, lagMask = 1L)
  .na(.calls, ndiff = 0L)
  # out of range: parameter, output, origin, negative
  .na(cbind(-17L, c(.ltOut(0L, 7L) * 7L + 5L, .ltOut(0L, 5L) * 7L, .ltOut(3L, 7L) * 7L, -1L)))
  .na(cbind(-18L, c(.ltOut(0L, 5L), .ltOut(3L, 7L), -1L)))
  # a parameter that changes between the records: from the change on
  .th <- .hsTheta(.p, nrow(.c$ev))
  .late <- .c$ev$time > 10
  .th[.late, 1] <- 3
  .got <- .ltRead(.c, .th, 2, .calls)
  .late <- .late[.c$obs]
  expect_true(all(is.na(.got[.late, ])))
  expect_equal(.got[!.late, ], .ltRead(.c, .p, 2, .calls)[!.late, ])
})

test_that("a second solve of the subject reads nothing of the first", {
  # the second lag moves the dose of record 2 to the time of record 1, so
  # record 2 is advanced in the first solve only
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  .t <- c(1, 1, 2, 5, 9)
  .cmt <- c(0L, -1L, 1L, -1L, -1L)
  .amt <- c(100, 0, 60, 0, 0)
  .th <- .hsTheta(.hsPar(2, 1), 5L)
  .solve <- function(t0, t = .t, reset = 0L) .linCmtHostResolve(t0, t, .cmt, .amt, .th, 2L, .calls, reset, 0L)$out
  .fresh <- .solve(.t)
  expect_false(anyNA(.fresh))
  .again <- .solve(c(0, 1, 2, 5, 9))
  # record 2 is rebuilt, not read from the first solve's row
  expect_equal(.again, .fresh)
  expect_equal(.solve(.t - c(0.5, 0.2, 0, 0, 0))[3:5, ], .fresh[3:5, ])
})

test_that("a reset leaves nothing for the second-order lag reads", {
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  # doses, a reset at 6, a dose and an observation at its time, observations
  .t <- c(0, 2, 6, 6, 6, 8, 11)
  .cmt <- c(0L, 1L, -1L, 0L, -1L, -1L, -1L)
  .amt <- c(100, 60, 0, 80, 0, 0, 0)
  .th <- .hsTheta(.hsPar(2, 1), 7L)
  .got <- .linCmtHostResolve(.t, .t, .cmt, .amt, .th, 2L, .calls, 3L, 0L)$out
  expect_true(all(.got[3, ] == 0))
  .only <- .linCmtHostResolve(.t[4:7], .t[4:7], .cmt[4:7], .amt[4:7], .th[4:7, ], 2L, .calls, 0L, 0L)$out
  expect_equal(.got[4:7, ], .only)
})

# under a change at the time of a central dose: the depot's part was there when
# the parameters changed (NA), the central one entered under the new ones
.ltChanged <- function(got, new) {
  expect_true(all(is.na(got[, c(1, 3)])))
  expect_equal(got[, c(2, 4)], new[, c(2, 4)])
}

test_that("a record at the time of the one before it takes its own parameters", {
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  .t <- c(0, 3, 3, 5)
  .th <- .hsTheta(.hsPar(2, 1), 4L)
  .solve <- function(th) .linCmtHostResolve(.t, .t, c(0L, 1L, -1L, -1L), c(100, 60, 0, 0), th, 2L, .calls, 0L, 0L)$out
  expect_false(anyNA(.solve(.th)))
  .new <- .th
  .new[, 1] <- 3
  .th[3:4, 1] <- 3
  .got <- .solve(.th)
  expect_false(anyNA(.got[1:2, ]))
  .ltChanged(.got[3:4, ], .solve(.new)[3:4, ])
})

test_that("a steady state that has no solution is NA", {
  .c <- .ltCase(ss = TRUE)
  .c$ss$cmt[.c$ss$type == 3L] <- 2L
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  .got <- .ltRead(.c, .hsPar(2, 1), 2, .calls)
  .after <- .c$ev$time[.c$obs] > .c$ev$time[.c$ss$type == 3L]
  expect_true(all(is.na(.got[.after, ])))
})

test_that("second-order lag reads take other parameterizations and an IV model", {
  .fdPar <- function(ev, p, ncmt, oral0, trans, first, second, k) {
    .rd <- function(p, calls) {
      .hsRun(ev, p, ncmt, oral0, useB = TRUE, calls = calls, trans = trans, lagMask = 3L, originMask = 3L)$calls
    }
    .obs <- ev$cmt == -1L
    .col <- .hsIdx(ncmt, oral0)[k]
    .fd <- .ltRich(function(h) .rd(replace(p, .col, p[.col] + h), first)[.obs, ], 1e-2 * p[.col])
    .got <- .rd(p, second)[.obs, ]
    expect_false(anyNA(.got))
    expect_equal(.got, .fd, tolerance = 1e-6, label = sprintf("trans %d oral %d theta %d", trans, oral0, k))
  }
  .ev <- .ltCase()$ev
  .q <- .ltOut(0:1, 7L)
  # trans 10: the central volume depends on several of A, alpha, B, beta
  for (.k in 1:5) {
    .fdPar(.ev, c(0.05, 0.9, 0.02, 0.1, 0, 0, 1.4), 2, 1L, 10L, cbind(-9L, .q), cbind(-17L, .q * 7L + .k - 1L), .k)
    .fdPar(.ev, .hsPar(2, 1), 2, 1L, 1L, cbind(-9L, .q), cbind(-17L, .q * 7L + .k - 1L), .k)
  }
  # IV: the central and the peripheral compartment lagged
  for (.k in 1:4) {
    .fdPar(.ev, .hsPar(2, 0), 2, 0L, 1L, cbind(-9L, .q), cbind(-17L, .q * 7L + .k - 1L), .k)
  }
})

test_that("the solve's own pass reads what the output pass does", {
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  # a dose and an observation at the time of the record before
  .t <- c(0, 3, 3, 3, 5, 9)
  .cmt <- c(0L, -1L, 1L, -1L, -1L, -1L)
  .amt <- c(100, 0, 60, 0, 0, 0)
  .th <- .hsTheta(.hsPar(2, 1), 6L)
  .solve <- function(th) .linCmtHostResolve(.t, .t, .cmt, .amt, th, 2L, .calls, 0L, 0L)
  .got <- .solve(.th)
  expect_false(anyNA(.got$live))
  expect_equal(.got$live[-1, ], .got$out[-1, ])
  # other parameters at that time
  .new <- .th
  .new[, 1] <- 3
  .th[4:6, 1] <- 3
  .got <- .solve(.th)
  expect_equal(.got$live[-1, ], .got$out[-1, ])
  .ltChanged(.got$live[4:6, ], .solve(.new)$out[4:6, ])
})

# the stand-in's iterated record is one advance with rxode2's steady-state flag:
# test-lagTwoSolve.R has the real iteration
test_that("a record solved with the steady-state flag has the second-order lag reads", {
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  .t <- c(0, 2, 4, 6, 9)
  .th <- .hsTheta(.hsPar(2, 1), 5L)
  .solve <- function(ssAt) {
    .linCmtHostResolve(.t, .t, c(1L, -1L, 0L, -1L, -1L), c(60, 0, 100, 0, 0), .th, 2L, .calls, 0L, ssAt)
  }
  .got <- .solve(3L)
  expect_equal(.got$out, .solve(0L)$out)
  expect_equal(.got$live, .got$out)
})

test_that("initial amounts are no dose for the second-order lag reads", {
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  .c <- .ltCase()
  .p <- .hsPar(2, 1)
  expect_equal(.ltRead(.c, .p, 2, .calls, inits = c(30, 50, 10)), .ltRead(.c, .p, 2, .calls), tolerance = 1e-10)
})
