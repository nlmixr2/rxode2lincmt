# linCmtThird() at steady states: beside estimated dose parameters, lagged, iterated and stopped early (.ahChecker())

.tsDose <- function(ss, rate = 0) list(.ahRec(0, 1, 40), .ahRec(2.2, 1, 60, rate = rate, ii = 3, ss = ss))

test_that("a steady state beside estimated dose parameters, to the third order", {
  .third <- .ahChecker(TRUE)
  for (.s in 1:2) {
    .third(.tsDose(.s), dose = c("F", "LAG"), par = c(LAG = 7.7))
    .third(.tsDose(.s, 11), dose = c("F", "LAG"), par = c(LAG = 0.8))
    .third(.tsDose(.s, -2), dose = c("LAG", "DUR"), par = c(LAG = 0.8, DUR = 4.1))
  }
  .third(.tsDose(1, -1), dose = c("F", "RTE"))
  .third(list(.ahRec(0, 1, 40), .ahRec(2.2, 1, 0, rate = 9, ss = 1)), dose = c("F", "LAG"))
})

test_that("a lagged steady state, and one that rxode2 iterated or stopped early, to the third order", {
  .third <- .ahChecker(TRUE)
  for (.s in 1:2) {
    .third(.tsDose(.s, 24), "alag(central)=7.7")
    .third(.tsDose(.s, 11), "alag(central)=0.8")
    .third(.tsDose(.s, 11), "alag(central)=0.8", maxSS = 5)
    .third(.tsDose(.s), "f(central)=-0.5", maxSS = 5)
  }
})

# f(), rate() and dur() that differ between the doses: the lanes' values are those of the first ones
.tvLine <- c(
  F = "f(central)=F+0.2*(t>3)",
  LAG = "alag(central)=LAG",
  RTE = "rate(central)=RTE+5*(t>3)",
  DUR = "dur(central)=DUR+0.7*(t>3)"
)
.tvDose <- function(rate) list(.ahRec(0, 1, 40, rate = rate), .ahRec(4, 1, 60, rate = rate))

test_that("dose parameters that differ between the doses, to the third order", {
  .third <- .ahChecker(TRUE)
  .third(.tvDose(0), dose = c("F", "LAG"), line = .tvLine)
  .third(.tvDose(-1), dose = c("F", "RTE"), line = .tvLine)
  .third(.tvDose(-2), dose = c("F", "DUR"), line = .tvLine)
})

test_that("two compartments and a depot on a solve, to the third order", {
  .third <- .ahChecker(TRUE)
  .two <- c(
    list(.ahRec(0, 1, 60, 1), .ahRec(1.5, 1, 30, 3), .ahRec(4, 6, 0.6, 3), .ahRec(5, 1, 50, 1, ii = 3, ss = 2)),
    .tvDose(-2)
  )
  .third(.two[1:4], two = TRUE)
  .third(.two[c(1, 2, 5, 6)], two = TRUE, dose = c("F", "DUR"), line = .tvLine)
})

test_that("steady states with a depot, and one stopped early, beside estimated dose parameters", {
  .third <- .ahChecker(TRUE)
  .depot <- list(.ahRec(0, 1, 60, 1), .ahRec(1.5, 1, 50, 1, ii = 3, ss = 2), .ahRec(5, 1, 40))
  .third(.depot, two = TRUE, dose = c("F", "LAG"))
  .third(list(.ahRec(0, 1, 60, 1), .ahRec(2.2, 1, 0, rate = 9, ss = 1)), two = TRUE, dose = c("F", "LAG"))
  .third(.tsDose(1, 24), dose = "F", maxSS = 5)
  # one whose infusion is longer than the interval has unlike cycles: refused
  for (.s in 1:2) {
    .third(.tsDose(.s, 11), dose = "F", maxSS = 5, why = 4L)
  }
})

test_that("a fixed dur() of 0 is a bolus", {
  .third <- .ahChecker(TRUE)
  .third(.tvDose(-2), "dur(central)=0", dose = c("F", "LAG"))
})

test_that("what linCmtThird() does not follow is refused", {
  .third <- .ahChecker(TRUE)
  # a dur() of 0, a modeled dur() at f() = 0, and a slot twice
  .third(.tvDose(-2), dose = "DUR", par = c(DUR = 0), why = 6L)
  .third(.tvDose(-2), "dur(central)=2", dose = "F", par = c(F = 0), why = 6L)
  .third(.tvDose(0), slots = c(0L, 0L), why = 1L)
  # slots that are not those of the solve
  .third(.tvDose(0), dose = "F", th = c(1.01, 1), why = 6L)
})

test_that("an observation at the time of a dose, a start or a stop that moves with a lane is refused", {
  .third <- .ahChecker(TRUE)
  # the observations are at 0.9, 2.45, 3.1, 4.7, 7.6 and 9.1
  .at <- function(time, rate = 0) list(.ahRec(0, 1, 40), .ahRec(time, 1, 60, rate = rate))
  .third(.at(2.6), dose = "LAG", why = 7L)
  .third(.at(2.4, -2), dose = "DUR", why = 7L)
  .third(.at(2.7, 30), dose = "F", par = c(F = 1), why = 7L)
  # the last observation, the dose at its time or behind it by rounding
  .third(.at(8.6), dose = "LAG", why = 7L)
  .third(.at(8.6), dose = "LAG", par = c(LAG = 0.5 + 4e-15), why = 7L)
  # doses and starts that stay where they are
  .third(.at(3.1), dose = "F")
  .third(.at(3.1, -2), dose = "DUR")
  for (.s in 1:2) {
    .ss <- function(time, rate = 0, amt = 60, ii = 3) {
      list(.ahRec(0, 1, 40), .ahRec(time, 1, amt, rate = rate, ii = ii, ss = .s))
    }
    .third(.ss(3.1), dose = "LAG", par = c(LAG = 0), why = 7L)
    .third(.ss(2.6), dose = "LAG", why = 7L)
    .third(.ss(6.8, -2), dose = "DUR", why = 7L)
    # a constant infusion
    .third(.ss(2.6, 9, 0, 0), dose = "LAG", why = 7L)
  }
})
