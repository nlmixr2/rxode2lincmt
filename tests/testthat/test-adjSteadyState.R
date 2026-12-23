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

test_that("a constant steady-state infusion with a rate of zero", {
  for (nm in c("P1", "IV2")) {
    m <- .asTheta[[nm]]
    s <- .asIterated(0, 80)
    s$ss[3, ] <- list(1L, 0, 0, 0L)
    # rxode2's passes run at the infusion's stop record, not at the dose's
    s$steps[, 2] <- 5
    s$steps[1, 4:6] <- c(1, 0, 0)
    r <- .asFdCheck(m, s$ev, s$ss, nm, s$steps)
    expect_identical(unname(r$tape$rows[r$tape$rows[, 5] == 3, 1]), 2)
  }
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
})
