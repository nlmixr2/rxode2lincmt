# Extracted from test-lagSecond.R:112

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "rxode2lincmt", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
.lsRun <- function(.cs, .p, ncmt, calls, lag = 0) {
  .ev <- .cs$ev
  .ev$time[.cs$dose] <- .ev$time[.cs$dose] + lag
  .hsRun(.ev, .p, ncmt, 1L, useB = TRUE, calls = calls, lagMask = 1L, ss = .cs$ss)$calls
}
.lsRich <- function(f, h) {
  .d <- lapply(c(1, 2, 4), function(s) (f(h / s) - f(-h / s)) / (2 * h / s))
  .r1 <- (4 * .d[[2]] - .d[[1]]) / 3
  .r2 <- (4 * .d[[3]] - .d[[2]]) / 3
  (16 * .r2 - .r1) / 15
}
.lsCases <- function() {
  .many <- .hsEv(1L)
  .one <- .many[!(.many$time == 12 & .many$cmt == 0L), ]
  rownames(.one) <- NULL
  .ss <- .hsSsCase(3L, 1L)
  .z <- function(.e) data.frame(type = 0L, tau = 0, var = 0, cmt = 0L)[rep(1L, nrow(.e)), ]
  list(
    single = list(ev = .one, ss = .z(.one), dose = which(.one$amt > 0)),
    multiple = list(ev = .many, ss = .z(.many), dose = which(.many$amt > 0)),
    ss = list(ev = .ss$ev, ss = .ss$ss, dose = 1L)
  )
}

# test -------------------------------------------------------------------------
.ev <- data.frame(time = c(0, 1, 2), cmt = c(0L, -1L, 0L), amt = 0, rate = c(10, 0, -10))
.p <- .hsPar(1L, 0L)
.run <- function(type) {
    .ss <- data.frame(type = c(type, 0L, 0L), tau = c(12, 0, 0), var = c(2, 0, 0), cmt = 0L)
    .calls <- cbind(-21L, c(0L, 1L, 7L, 8L))
    .hsRun(.ev, .p, 1L, 0L, useB = TRUE, ndiff = 255L, calls = .calls, ss = .ss)$calls
  }
expect_equal(.run(12L), .run(2L))
