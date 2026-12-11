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
