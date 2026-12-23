# Extracted from test-etaCarry.R:410

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "rxode2lincmt", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
.ecCase <- function() {
  .ev <- .hsEv(1L)
  .th <- .hsTheta(.hsPar(1L, 1L), nrow(.ev))
  .th[.ev$time >= 6, 1] <- 2.6
  list(ev = .ev, theta = .th)
}
.ecLayoutA <- function() {
  .ecLayout(
    data.frame(r = c(0L, 1L, 2L, 2L), a = c(0L, 1L, 0L, 2L), g = c(0.3, 2, 0.1, 0.2)),
    data.frame(r = c(0L, 1L, 2L), a = c(0L, 1L, 0L), b = c(0L, 1L, 2L), g = c(0.05, 0.5, 0.02))
  )
}
.ecSsCase <- function(type, ncmt, oral0) {
  .full <- type
  type <- type %% 10L
  .obs <- c(1, 2, 5, 6, 8, 12, 16, 20)
  .cmt <- if (type == 3L) 0L else oral0
  .ev <- rbind(
    data.frame(time = 0, cmt = 0L, amt = 100, rate = 0),
    data.frame(time = 4, cmt = .cmt, amt = if (type == 3L) 100 else 0, rate = if (type == 3L) 0 else 25),
    if (type == 2L) data.frame(time = 6, cmt = .cmt, amt = 0, rate = -25),
    data.frame(time = .obs, cmt = -1L, amt = 0, rate = 0)
  )
  .ev <- .ev[order(.ev$time, -.ev$cmt), ]
  rownames(.ev) <- NULL
  .n <- nrow(.ev)
  .ss <- data.frame(type = integer(.n), tau = 0, var = 0)
  .w <- which(.ev$time == 4)
  .ss$type[.w] <- .full
  .ss$tau[.w] <- 12
  .ss$var[.w] <- switch(type, 0, 2, 100)
  .th <- .hsTheta(.hsPar(ncmt, oral0), .n)
  .th[.ev$time >= 6, 1] <- 2.6
  list(ev = .ev, theta = .th, ss = .ss)
}
.ecSsLayout <- function(ncmt, oral0) {
  .k3 <- if (oral0) {
    2L * ncmt
  } else if (ncmt > 1L) {
    3L
  } else {
    1L
  }
  .ecLayout(
    data.frame(r = c(0L, 1L, .k3), a = c(0L, 1L, 2L), g = c(0.3, 2, 0.15)),
    data.frame(r = c(0L, 1L, .k3), a = c(0L, 1L, 0L), b = c(0L, 1L, 2L), g = c(0.05, 0.5, 0.02))
  )
}
.ecSsRunning <- function(type, ncmt, oral0) {
  .cs <- .ecSsCase(type, ncmt, oral0)
  .add <- data.frame(time = c(0, 3, 7), cmt = c(oral0, -1L, oral0), amt = 0, rate = c(15, 0, -15))
  .ev <- rbind(.cs$ev, .add)
  .o <- order(.ev$time, -.ev$cmt)
  .ss <- rbind(.cs$ss, data.frame(type = integer(3), tau = 0, var = 0))[.o, ]
  .ev <- .ev[.o, ]
  .th <- .hsTheta(.hsPar(ncmt, oral0), nrow(.ev))
  .th[.ev$time >= 3, 1] <- 2.6
  .th[.ev$time >= 3, 2] <- .th[1, 2] * 1.2
  .th[.ev$time >= 6, 1] <- 1.7
  .th[.ev$time >= 6, 2] <- .th[1, 2] * 0.8
  list(ev = .ev, theta = .th, ss = .ss)
}
.ecLayoutB <- function() {
  .ecLayout(
    data.frame(r = c(1L, 0L), a = c(0L, 1L), g = c(2, 0.3)),
    data.frame(r = 0L, a = 1L, b = 1L, g = 0.05)
  )
}
.ecFresh <- function(cs, lay) .ecRun(cs$ev, cs$theta, 1L, 1L, list(lay))$passes[[1]]

# test -------------------------------------------------------------------------
.ev <- data.frame(time = c(0, 1:8), cmt = c(0L, rep(-1L, 8)), amt = c(100, rep(0, 8)), rate = 0)
.wt <- c(0, 1, 3, 0.5, 2, 0, 1.5, 4, 1)
.lays <- lapply(.wt, function(w) .ecLayout(g1 = data.frame(r = 0L, a = 0L, g = w * 0.1)))
.cs <- list(ev = .ev, theta = .hsPar(1L, 0L), ss = NULL)
.ecExpectFd(.cs, 1L, 0L, .ecRows(.lays), 1L, locf = TRUE)
