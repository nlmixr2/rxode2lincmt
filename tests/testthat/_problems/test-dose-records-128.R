# Extracted from test-dose-records.R:128

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "rxode2lincmt", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
.drLin <- function(w1, w2, p = "0,0,0,0", nc = 1) {
  sprintf("linCmtB(rx__PTR__, t, 0, %d, 0, %d, %d, 1, cl, v, %s, 0.0)", nc, w1, w2, p)
}
.drEv <- function(...) {
  e <- do.call(rbind, list(...))
  e[order(e$time), ]
}
.drRec <- function(time, evid = 0, amt = 0, rate = 0, ss = 0, ii = 0, cmt = "central") {
  data.frame(time = time, evid = evid, amt = amt, rate = rate, ss = ss, ii = ii, cmt = cmt)
}
.drDose <- function(time, amt = 100, rate = 0, ss = 0, ii = 0) .drRec(time, 1, amt, rate, ss, ii)
.drObs <- function(...) .drRec(c(...))
.drRun <- function(m, p, e, ...) {
  suppressWarnings(rxode2::rxSolve(
    m,
    p[intersect(names(p), m$params)],
    e,
    returnType = "data.frame",
    cores = 1L,
    atol = 1e-12,
    rtol = 1e-12,
    ...
  ))
}
.drExpect <- function(e, mods, kind, drv, p, extra = NULL, pre = NULL, tol = 1e-5, ...) {
  lm <- rxode2::rxode2(paste(
    c(pre, paste0("cp=", .drLin(-1, -1)), mods, paste0("s=", .drLin(-16, kind * 8 + 7)), extra),
    collapse = "\n"
  ))
  om <- rxode2::rxode2(paste(c(pre, "d/dt(central)=-cl/v*central", "cp=central/v", mods, extra), collapse = "\n"))
  z <- .drRun(lm, p, e, ...)
  h <- 1e-5
  f <- function(d) {
    q <- p
    q[drv] <- q[drv] + d
    .drRun(om, q, e, ...)$cp
  }
  expect_equal(z$cp, .drRun(om, p, e, ...)$cp, tolerance = 1e-6)
  expect_equal(z$s, (f(h) - f(-h)) / (2 * h), tolerance = tol)
}
.drSkip <- function(what = "doseSens") {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not(what %in% .linCmtCapabilities(), paste("needs an rxode2 with", what))
}
.drP <- c(cl = 0.1, v = 1, tF = 0)
.drDirs <- function(e, mods, kind, der, p) {
  m <- rxode2::rxode2(paste(
    c(
      mods,
      paste0("w=", .drLin(-37, -1 - kind * 16, paste0(der, ",0,0,0"))),
      paste0("cp=", .drLin(-1, -1)),
      paste0("s=", .drLin(-16, 16 * 8 + 7))
    ),
    collapse = "\n"
  ))
  .drRun(m, p, e)$s
}

# test -------------------------------------------------------------------------
.drSkip("doseDirs")
e <- .drEv(
    cbind(.drDose(0), WT = 1),
    cbind(.drObs(1, 5), WT = 1),
    cbind(.drDose(6), WT = 1),
    cbind(.drObs(6.3, 9), WT = 2)
  )
p <- c(cl = 0.1, v = 1, e1 = -1)
s <- .drDirs(e, "alag(central)=exp(e1)*2*WT", 1, "exp(e1)*2*WT", p)
om <- rxode2::rxode2("d/dt(central)=-cl/v*central\ncp=central/v\nalag(central)=exp(e1)*2*WT")
fd <- (.drRun(om, replace(p, "e1", -1 + 1e-5), e)$cp - .drRun(om, replace(p, "e1", -1 - 1e-5), e)$cp) / 2e-5
expect_equal(s[1:2], fd[1:2], tolerance = 1e-5)
expect_true(all(is.na(s[3:4])))
