# linCmtThird() at steady states: beside estimated dose parameters, with a lag, iterated and stopped early (.ahChecker())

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
