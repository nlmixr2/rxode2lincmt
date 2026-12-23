# linCmtAdjObs() on the tape of a real solve: the dosing records as rxode2 holds them, against the ODE model
test_that("the host's dosing records: fixed f(), a reset, initial amounts, a compartment off", {
  .check <- .ahChecker()
  .bolus <- list(.ahRec(0, 1, 100), .ahRec(5, 1, 60))
  .check(.bolus, "f(central)=0.5")
  .check(c(.bolus, list(.ahRec(3, 6, 1.5))), "f(central)=0.5")
  .check(c(.bolus, list(.ahRec(4, 3))), "central(0)=7")
  .check(.bolus, "central(0)=7")
  .check(c(.bolus, list(.ahRec(3.5, 2, cmt = "-central"))), lag = FALSE)
  .check(c(.bolus, list(.ahRec(3.5, 3))), "central(0)=7", lag = FALSE)
})

test_that("the host's steady-state doses: a fixed lag shorter and longer than the interval, a dose below zero", {
  .check <- .ahChecker()
  .ss <- function(ss, rate = 0) list(.ahRec(0, 1, 40), .ahRec(2.2, 1, 60, rate = rate, ii = 3, ss = ss))
  for (.lag in c("alag(central)=0.8", "alag(central)=7.7", "alag(central)=0")) {
    for (.s in 1:2) {
      .check(.ss(.s), .lag, lag = FALSE)
      .check(.ss(.s, 60), .lag, lag = FALSE)
      .check(.ss(.s, 24), .lag, lag = FALSE)
    }
  }
  # no positive amount: rxode2 iterates
  .check(.ss(1), "f(central)=-0.5", lag = FALSE)
  # an infusion with a rate of zero
  .zero <- list(.ahRec(0, 1, 40), .ahRec(2.2, 1, 60, rate = -2, ii = 3, ss = 1), .ahRec(5, 1, 30))
  .check(.zero, "f(central)=(t<2)\ndur(central)=1", lag = FALSE)
  .check(.zero, "f(central)=(t<2)\ndur(central)=1\nalag(central)=0.8", lag = FALSE)
})
