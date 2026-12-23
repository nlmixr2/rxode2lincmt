# The steady states the costate sweep follows besides those of a dose at its record: against central differences of the
# solved central amounts (helper-adjSweep.R)

test_that("a steady-state infusion into the depot next to a running central infusion", {
  for (nm in c("P1", "P2", "P3")) {
    m <- .asTheta[[nm]]
    # the central infusion starts at 0 and stops at 40, the depot's steady state is at 24
    ev <- data.frame(
      time = c(0, 5, 24, 25, 27, 30, 40, 45, 60),
      cmt = c(1L, -1L, 0L, -1L, 0L, -1L, 1L, -1L, -1L),
      amt = 0,
      rate = c(30, 0, 100, 0, -100, 0, -30, 0, 0)
    )
    for (type in 1:2) {
      ss <- .asSs("none", nrow(ev))
      ss[3, ] <- list(type, 12, 3, 0L)
      r <- .asFdCheck(m, ev, ss, paste(nm, "ss type", type))
      # the forward solve's steady state is that of the depot's rate alone
      expect_identical(unname(r$tape$rows[r$tape$rows[, 5] != 0, 3:4]), c(100, 0))
    }
  }
})

# rxode2's passes for a steady-state bolus whose closed form gives no positive amount (amt <= 0), at record 3 (24 h):
# the closed form, then n doses, from amounts off by 57
.asIterated <- function(amt, n) {
  ev <- data.frame(
    time = c(0, 5, 24, 25, 30, 36, 40),
    cmt = c(0L, -1L, 0L, -1L, -1L, 0L, -1L),
    amt = c(500, 0, amt, 0, 0, 200, 0),
    rate = 0
  )
  ss <- .asSs("none", nrow(ev))
  ss[3, ] <- list(3L, 12, amt, 0L)
  cycle <- c(2, 2, 1, 0, 0, 0, 0, 12, 0, 0, amt)
  closed <- c(2, 2, 1, 3, 12, amt, 0, 12, 0, 0, 57)
  list(ev = ev, ss = ss, closed = closed, steps = rbind(closed, matrix(cycle, n, 11, byrow = TRUE)))
}

test_that("a steady state that rxode2 iterates because its dose is zero or negative", {
  for (nm in c("P1", "P2", "IV2")) {
    m <- .asTheta[[nm]]
    for (amt in c(0, -100)) {
      s <- .asIterated(amt, 80)
      .asFdCheck(m, s$ev, s$ss, paste(nm, amt), s$steps)
    }
  }
})

test_that("a steady state that is not that of its dose is refused", {
  m <- .asTheta$P1
  s <- .asIterated(-100, 2)
  nO <- sum(s$ev$cmt < 0)
  .why <- function(steps) .asRun(m, s$ev, s$ss, 0:2, numeric(nO), numeric(3 * nO), steps)$adj$why
  # out of doses before it converged
  expect_identical(.why(s$steps), 4L)
  # iterated without a closed form
  expect_identical(.why(s$steps[-1, ]), 4L)
  # what is left is small next to the amounts before the dose, not next to the steady state
  for (amt in c(-1, 0)) {
    s <- .asIterated(amt, 9)
    s$steps[1, 11] <- 1e6
    r <- .asRun(m, s$ev, s$ss, 0:2, numeric(nO), numeric(3 * nO), s$steps)
    expect_lt(max(abs(r$state[3, ])), 100)
    expect_gt(max(abs(r$state[3, ])), 1e-3)
    expect_identical(r$adj$why, 4L)
  }
})

test_that("passes that run at another record belong to the steady-state dose", {
  # as those of an infusion, at its stop record
  s <- .asIterated(-100, 80)
  s$steps[, 2] <- 5
  r <- .asFdCheck(.asTheta$P1, s$ev, s$ss, "P1", s$steps)
  expect_identical(unname(r$tape$rows[r$tape$rows[, 5] != 0, 1]), 2)
})

test_that("steady states at the first two records", {
  m <- .asTheta$P1
  ev <- data.frame(time = c(0, 0, 3, 30, 50), cmt = c(0L, 0L, -1L, -1L, -1L), amt = c(-100, 0, 0, 0, 0), rate = 0)
  ss <- .asSs("none", nrow(ev))
  ss[1, ] <- list(3L, 12, -100, 0L)
  ss[2, ] <- list(2L, 12, 3, 0L)
  first <- rbind(c(0, 0, 1, 3, 12, -100, 0, 12, 0, 0, 57), matrix(c(0, 0, 1, 0, 0, 0, 0, 12, 0, 0, -100), 80, 11, TRUE))
  # passes of the second one at its stop record, iterated only: they could be of the first one
  cycle <- rbind(c(1, 3, 1, 0, 0, 0, 0, 3, -100, 0, 0), c(1, 3, 1, 0, 0, 0, 3, 12, 100, 0, 0))
  second <- rbind(c(1, 3, 1, 0, 0, 0, 0, 0, 100, 0, 0), cycle[rep(1:2, 40), ])
  r <- .asRun(m, ev, ss, 0:2, numeric(3), numeric(9), rbind(first, second))
  expect_identical(r$adj$why, 4L)
  # the same bolus twice, the second one iterated at another record before its closed form
  ss[1:2, ] <- data.frame(type = 23L, tau = 12, var = 100, cmt = 0L)
  .closed <- function(rec, idx) {
    rbind(c(rec, idx, 1, 3, 12, 100, 0, 12, 0, 0, 0), c(rec, idx, 1, 0, 0, 0, 12, 24, 0, 0, 100))
  }
  passes <- matrix(c(1, 3, 1, 0, 0, 0, 0, 12, 0, 0, 100), 40, 11, byrow = TRUE)
  r <- .asRun(m, ev, ss, 0:2, numeric(3), numeric(9), rbind(.closed(0, 0), passes, .closed(1, 3)))
  expect_identical(r$adj$why, 4L)
  # and iterated only, in few passes (a low maxSS)
  r <- .asRun(m, ev, ss, 0:2, numeric(3), numeric(9), rbind(.closed(0, 0), passes[1:2, ]))
  expect_identical(r$adj$why, 4L)
  # the first one iterated only, the closed form of the second one at another record
  first <- passes
  first[, 1:2] <- 0
  ss$type <- c(3L, 3L, 0L, 0L, 0L)
  r <- .asRun(m, ev, ss, 0:2, numeric(3), numeric(9), rbind(first, .closed(1, 3)))
  expect_identical(r$adj$why, 4L)
})

test_that("a steady state that is added to the amounts, with iterations before its closed form", {
  for (nm in c("P1", "IV2")) {
    m <- .asTheta[[nm]]
    for (amt in c(100, 0, -100)) {
      s <- .asIterated(amt, 80)
      s$ss[3, 1] <- 23L
      own <- c(2, 2, 0, 0, 0, 0, 5, 24, 0, -1, 0)
      before <- s$steps[2:4, ]
      closed <- c(2, 2, 1, 3, 12, amt, 0, 12, 0, 0, 0)
      after <- if (amt > 0) c(2, 2, 1, 0, 0, 0, 12, 24, 0, 0, amt) else s$steps[-1, ]
      steps <- rbind(own, before, closed, after)
      r <- .asFdCheck(m, s$ev, s$ss, paste(nm, amt), steps)
      # the record's own advance, then its steady state
      expect_identical(unname(r$tape$rows[r$tape$rows[, 1] == 2, 5]), c(0, 1))
    }
  }
})

test_that("a steady state behind another one that was iterated without a closed form is refused", {
  m <- .asTheta$P1
  ev <- data.frame(time = c(0, 5, 24, 24, 30, 50), cmt = c(0L, -1L, 0L, 0L, -1L, -1L), amt = c(500, 0, 100, 100, 0, 0))
  ev$rate <- 0
  ss <- .asSs("none", nrow(ev))
  ss[3, ] <- list(3L, 12, 100, 0L)
  ss[4, ] <- list(23L, 12, 100, 0L)
  .iter <- function(rec) c(rec, rec, 1, 0, 0, 0, 0, 12, 0, 0, 100)
  .closed <- function(rec) {
    rbind(c(rec, rec, 1, 3, 12, 100, 0, 12, 0, 0, 0), c(rec, rec, 1, 0, 0, 0, 12, 24, 0, 0, 100))
  }
  first <- matrix(.iter(2), 40, 11, byrow = TRUE)
  .why <- function(steps) .asRun(m, ev, ss, 0:2, numeric(3), numeric(9), steps)$adj$why
  expect_identical(.why(rbind(first, .closed(3))), 4L)
  expect_identical(.why(rbind(first, .iter(3), .closed(3))), 4L)
  expect_identical(.why(rbind(first, .closed(2), .iter(3), .closed(3))), 0L)
  # an observation at that time may have read the first one
  ss[4, 1] <- 3L
  expect_identical(.why(rbind(first, .closed(3))), 4L)
})
