# The derivatives of a dose by its parameters where the clearance changes too (#86).

test_that("a lagged dose where the clearance changes with it (nonmem) is NA, not wrong", {
  .covSkip()
  m <- .covClear("alag(central)", 1L, "exp(t1)", "WT")
  # t1 = 0: the dose lands on the observation at 7
  dose <- function(time, rate = 0) data.frame(time = time, evid = 1, amt = 50, rate = rate)
  obs <- function(...) data.frame(time = c(...), evid = 0, amt = 0, rate = 0)
  one <- rbind(dose(0), obs(3), dose(6), obs(9, 12))
  one$WT <- c(1, 1, 0.5, 2, 2)
  tied <- rbind(dose(0), dose(8), dose(8, 20), obs(8.3, 10, 14))
  tied$WT <- c(1, 1, 0.4, 0.4, 0.7, 0.7)
  met <- rbind(dose(0), obs(3), dose(6), obs(7, 9))
  met$WT <- c(1, 1, 0.5, 2, 2)
  p <- c(cl0 = 0.4, v = 3, t1 = -0.2)
  for (e in list(one, tied)) {
    for (nm in c(FALSE, TRUE)) {
      z <- .covClearRead(m, p, "t1", e, nonmem = nm)
      if (!nm) {
        expect_false(anyNA(z$s))
      }
      expect_lt(max(0, abs(z$s - z$fd), na.rm = TRUE), 1e-4)
    }
  }
  z <- .covClearRead(m, replace(p, "t1", 0), "t1", met, nonmem = TRUE)
  expect_true(is.na(z$s[z$time == 7]))
})

test_that("the clearance changes where a constant infusion arrives, or a cancelled dose would: right or NA", {
  .covSkip()
  m <- .covClear("alag(central)", 1L, "exp(t1+0.4*WT)", "W2")
  p <- c(cl0 = 0.4, v = 3, t1 = -0.4)
  right <- function(e, ...) {
    z <- .covClearRead(m, p, "t1", e, ...)
    expect_lt(max(0, abs(z$s - z$fd), na.rm = TRUE), 1e-4)
  }
  constant <- data.frame(time = c(0, 10, 11.5, 15), evid = c(1, 1, 0, 0), amt = c(50, 0, 0, 0))
  constant[c("rate", "ss", "ii")] <- list(c(0, 20, 0, 0), c(0, 1, 0, 0), 0)
  constant[c("WT", "W2")] <- list(0, c(1, 1, 0.4, 1.3))
  for (cov in c("locf", "nocb", "midpoint")) {
    right(constant, covsInterpolation = cov)
  }
  cancelled <- data.frame(time = c(2, 2, 2.2, 3.861, 6), evid = c(1, 1, 0, 0, 0), amt = c(50, 50, 0, 0, 0))
  cancelled[c("rate", "ss", "ii")] <- list(c(0, 20, 0, 0, 0), c(1, 0, 0, 0, 0), c(12, 0, 0, 0, 0))
  cancelled[c("WT", "W2")] <- list(c(1, 0.4, 1, 1, 0.7), c(1, 0.4, 0.4, 1, 1))
  for (cov in c("locf", "nocb")) {
    right(cancelled, covsInterpolation = cov, addlKeepsCov = TRUE)
  }
})

test_that("a steady-state infusion whose times do not move keeps its derivatives where the clearance changes", {
  .covSkip()
  m <- .covClear("f(central)", 0L, "exp(t0)", "W2")
  p <- c(cl0 = 0.4, v = 3, t0 = -0.4)
  constant <- data.frame(time = c(0, 5, 10, 11.5, 15), evid = c(1, 0, 1, 0, 0), amt = c(50, 0, 0, 0, 0))
  constant[c("rate", "ss", "ii")] <- list(c(0, 0, 20, 0, 0), c(0, 0, 1, 0, 0), 0)
  constant$W2 <- c(1, 1, 0.4, 0.4, 1.3)
  # observed as the infusion stops
  stops <- data.frame(time = c(0, 1, 2, 5, 9), evid = c(1, 0, 0, 0, 0), amt = c(50, 0, 0, 0, 0))
  stops[c("dur", "ss", "ii")] <- list(c(2, 0, 0, 0, 0), c(1, 0, 0, 0, 0), c(12, 0, 0, 0, 0))
  stops$W2 <- c(1, 1, 0.4, 0.4, 1.3)
  for (e in list(constant, stops)) {
    z <- .covClearRead(m, p, "t0", e)
    expect_equal(z$s, z$fd, tolerance = 1e-5)
  }
})

test_that("a dose that lands or stops before a reset leaves the derivatives after it", {
  .covSkip()
  obs <- data.frame(time = c(8, 12, 14), evid = 0, amt = 0, rate = 0, W2 = c(1, 1, 0.7))
  # nothing is read between the dose and the reset, where the clearance changes
  one <- function(evid, rate) {
    rbind(
      data.frame(time = c(0, 6), evid = c(1, evid), amt = c(60, 60 * (evid == 4)), rate = rate, W2 = c(1, 0.4)),
      obs
    )
  }
  lag <- .covClear("alag(central)", 1L, "exp(t1)", "W2")
  f <- .covClear("f(central)", 0L, "exp(t0)", "W2")
  for (evid in 3:4) {
    z <- .covClearRead(lag, c(cl0 = 0.4, v = 3, t1 = -0.4), "t1", one(evid, 0))
    expect_equal(z$s, z$fd, tolerance = 1e-5)
    z <- .covClearRead(f, c(cl0 = 0.4, v = 3, t0 = -0.4), "t0", one(evid, c(20, 0)))
    expect_equal(z$s, z$fd, tolerance = 1e-5)
  }
})

test_that("a reset during a lagged steady-state infusion leaves the derivatives after it", {
  .covSkip()
  e <- data.frame(time = c(2.5, 4, 5.5, 6, 20), evid = c(1, 0, 3, 1, 0), amt = c(46, 0, 0, 50, 0))
  e[c("rate", "ss", "ii")] <- list(c(20, 0, 0, 20, 0), c(1, 0, 0, 0, 0), c(12, 0, 0, 0, 0))
  e$WT <- c(1, 0, 0, 0.5, 0)
  e$W2 <- c(1, 1, 1.3, 1, 1)
  z <- .covClearRead(
    .covClear("alag(central)", 1L, "(0.7+b1*WT)*exp(t1)", "W2"),
    c(cl0 = 0.4, v = 3, b1 = 0.4, t1 = 0),
    "t1",
    e
  )
  expect_equal(z$s, z$fd, tolerance = 1e-5)
})
