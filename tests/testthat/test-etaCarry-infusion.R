# The eta-space carry across an infusion's stop, with a parameter that changes
# between records (a time-varying covariate on clearance).  .linCmtEtaCarrySim()
# runs rxode2's calc_lhs pass at each row of the solve, after the row's event
# (an infusion's stop included) has changed the rate; the carry has to use the
# rate of the interval it advances, not the one after the stop.
# Helpers are in helper-etaCarry.R and helper-hostSim.R.

.ecInfLayout <- function(ncmt, oral0) {
  .g1 <- data.frame(r = c(0L, 1L), a = c(0L, 1L), g = c(0.3, 2))
  .g2 <- data.frame(r = c(0L, 1L), a = c(0L, 1L), b = c(0L, 1L), g = c(0.05, 0.5))
  if (ncmt > 1L) {
    .g1 <- rbind(.g1, data.frame(r = 2L, a = 0L, g = 0.1))
  }
  if (oral0) {
    .k <- 2L * ncmt
    .g1 <- rbind(.g1, data.frame(r = .k, a = 2L, g = 0.2))
    .g2 <- rbind(.g2, data.frame(r = .k, a = 0L, b = 2L, g = 0.02))
  }
  .ecLayout(.g1, .g2)
}

# two infusions (stops at 2 and 14), clearance changing after each stop and
# at an observation between them
.ecInfCase <- function(ncmt, oral0) {
  .ev <- .hsEv(oral0, infusion = TRUE)
  .th <- .hsTheta(.hsPar(ncmt, oral0), nrow(.ev))
  .th[.ev$time >= 3, 1] <- 2.6
  .th[.ev$time >= 9, 1] <- 3.1
  .th[.ev$time >= 15, 1] <- 1.7
  list(ev = .ev, theta = .th)
}

test_that("the eta carry follows the rate of an interval ended by an infusion's stop", {
  for (.ncmt in 1:3) {
    for (.oral in 0:1) {
      .ecExpectFd(
        .ecInfCase(.ncmt, .oral),
        .ncmt,
        .oral,
        .ecInfLayout(.ncmt, .oral),
        if (.oral) 3L else 2L
      )
    }
  }
})

test_that("a bolus subject's carry does not change with the calc_lhs pass", {
  .ev <- .hsEv(0L)
  .th <- .hsTheta(.hsPar(1L, 0L), nrow(.ev))
  .th[.ev$time >= 6, 1] <- 2.6
  .ecExpectFd(list(ev = .ev, theta = .th), 1L, 0L, .ecInfLayout(1L, 0L), 2L)
})

test_that("the dose-time read has the rate at each of two records at one time", {
  .p <- .hsPar(1L, 0L)
  .hsEvRate <- function(lag) {
    .e <- rbind(
      data.frame(time = c(0, 2, 2, 3, 3, 8, 8), cmt = -1L, amt = 0, rate = 0),
      data.frame(time = c(1, 5) + lag, cmt = 0L, amt = 0, rate = c(25, -25))
    )
    .e[order(.e$time), ]
  }
  .obs <- .hsEvRate(0)$cmt < 0
  .hsRunCalls <- function(lag, w) {
    .hsRun(.hsEvRate(lag), .p, 1L, 0L, useB = TRUE, calls = w, lagMask = 1L, originMask = 1L)$calls[.obs, 1]
  }
  .fd <- (.hsRunCalls(1e-3, cbind(-1L, -1L)) - .hsRunCalls(-1e-3, cbind(-1L, -1L))) / 2e-3
  expect_equal(.hsRunCalls(0, cbind(-3L, -3L)), .fd, tolerance = 1e-6)
})

test_that("the lag read is right at two records at one time before an infusion's start or stop", {
  .p <- .hsPar(1L, 0L)
  .ev <- function(lag) {
    data.frame(
      time = c(0, 0.5, 0.5, 1 + lag, 3, 3, 5 + lag, 6, 8, 8),
      cmt = c(-1L, -1L, -1L, 0L, -1L, -1L, 0L, -1L, -1L, -1L),
      amt = 0,
      rate = c(0, 0, 0, 25, 0, 0, -25, 0, 0, 0)
    )
  }
  .obs <- .ev(0)$cmt < 0
  .run <- function(lag, w) {
    .hsRun(.ev(lag), .p, 1L, 0L, useB = TRUE, calls = w, lagMask = 1L, originMask = 1L)$calls[.obs, 1]
  }
  .val <- cbind(-1L, -1L)
  .fd <- (.run(1e-3, .val) - .run(-1e-3, .val)) / 2e-3
  expect_equal(.run(0, cbind(-9L, 7L)), .fd, tolerance = 1e-6)
})
