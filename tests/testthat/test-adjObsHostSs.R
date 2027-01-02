# Steady states beside estimated dose parameters, and steady states that stopped early, in the costate sweep on a real
# solve, checked through the ahChecker helper

.asDose <- function(ss, rate = 0, amt = 60) list(.ahRec(0, 1, 40), .ahRec(2.2, 1, amt, rate = rate, ii = 3, ss = ss))

test_that("a steady state beside an estimated f() and alag(), lag shorter and longer than the interval", {
  .check <- .ahChecker()
  for (.lag in c(0.8, 7.7)) {
    for (.s in 1:2) {
      # a bolus, an infusion shorter and one longer than the interval
      for (.rate in c(0, 60, 11)) {
        .check(.asDose(.s, .rate), dose = c("F", "LAG"), par = c(LAG = .lag))
      }
    }
  }
  .check(.asDose(1), dose = "F")
  .check(.asDose(2, 60), dose = "F")
})

test_that("a steady state beside an estimated rate() or dur()", {
  .check <- .ahChecker()
  for (.s in 1:2) {
    .check(.asDose(.s, -1), dose = c("F", "RTE"))
    .check(.asDose(.s, -2), dose = c("F", "LAG", "DUR"), par = c(LAG = 0.8))
    .check(.asDose(.s, -2), dose = c("LAG", "DUR"), par = c(LAG = 2.4, DUR = 4.1))
  }
})

test_that("a constant infusion moves with its lag", {
  .check <- .ahChecker()
  for (.s in 1:2) {
    .const <- list(.ahRec(0, 1, 40), .ahRec(2.2, 1, 0, rate = 9, ss = .s), .ahRec(5, 1, 30))
    .check(.const, dose = c("F", "LAG"))
  }
})

test_that("records behind a lagged steady state, while its doses are still to come", {
  .check <- .ahChecker()
  .ss <- .asDose(1, 24)
  .par <- c(LAG = 7.7)
  .check(c(.ss, list(.ahRec(4, 1, 30))), dose = c("F", "LAG"), par = .par)
  .check(c(.ss, list(.ahRec(4, 6, 0.6))), dose = c("F", "LAG"), par = .par)
  .check(c(.ss, list(.ahRec(4, 3))), dose = c("F", "LAG"), par = .par)
  .check(c(.ss, list(.ahRec(4, 1, 25, ii = 3, ss = 2))), dose = c("F", "LAG"), par = .par)
})

test_that("steady states at the first two records", {
  .check <- .ahChecker()
  .check(list(.ahRec(0, 1, 60, ii = 3, ss = 2), .ahRec(5.2, 1, 25, ii = 3, ss = 2)), dose = "F")
  .check(list(.ahRec(0, 1, 60, ii = 3, ss = 1), .ahRec(5.2, 1, 25, ii = 3, ss = 2)), lag = FALSE)
  # at one time: no interval between them, and an armed solve does not evaluate the model at a record
  for (.s in list(c(2, 1), c(1, 2), c(2, 2))) {
    for (.rate in list(c(30, 10), c(0, 10), c(30, 0))) {
      .ev <- Map(function(s, r, amt) .ahRec(0, 1, amt, rate = r, ii = 6, ss = s), .s, .rate, c(60, 25))
      .check(.ev, lag = FALSE)
    }
  }
})

test_that("a steady state that rxode2 iterated and stopped early has the derivatives of the doses it gave", {
  .check <- .ahChecker()
  for (.s in 1:2) {
    for (.n in c(2, 5)) {
      .check(.asDose(.s), "f(central)=-0.5", lag = FALSE, maxSS = .n)
      .check(.asDose(.s), dose = "F", par = c(F = -0.5), maxSS = .n)
      # an infusion longer than its interval: the first intervals have fewer of them
      .check(.asDose(.s, 11), "alag(central)=0.8", lag = FALSE, maxSS = .n)
    }
  }
})
