# Dose parameters read at another record: model times, and modeled infusions read again (nonmem = TRUE)

test_that("a rate() of the next data record (nonmem) is right or NA", {
  .covSkip()
  e <- data.frame(id = 1, time = c(1.1, 3, 4.5, 9), evid = c(1, 0, 0, 0), amt = c(50, 0, 0, 0), rate = c(-1, 0, 0, 0))
  e[c("cmt", "WT")] <- list("central", c(0.7, 0.4, 0.4, 0.4))
  for (keep in c(FALSE, TRUE)) {
    .covNa(e, 2L, nonmem = TRUE, addlKeepsCov = keep)
  }
})

test_that("a model time right after the first dose keeps the interval up to it", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0, 3.2, 6), evid = c(1, 0, 0), amt = c(50, 0, 0), rate = c(20, 0, 0))
  e$cmt <- "central"
  for (wt in list(1, c(1, 0.3, 0.3))) {
    e$WT <- wt
    expect_equal(.covNa(e, 0L, more = "mtime(m1)=1"), 0)
    expect_equal(.covNa(transform(e, rate = 0), 0L, more = "mtime(m1)=1"), 0)
  }
})

test_that("a re-read tied with an arriving dose gives the infusion its derivative", {
  .covSkip()
  # b2 = 0: the rate stays, its derivative does not; the lagged depot dose arrives at the record at 2
  e <- data.frame(id = 1, time = c(0, 1.5, 2, 3, 5, 9), evid = c(1, 1, 1, 0, 0, 0), amt = c(60, 40, 20, 0, 0, 0))
  e$rate <- c(-1, 0, 0, 0, 0, 0)
  e$cmt <- c("central", "depot", rep("central", 4))
  e$WT <- c(0.5, 0.5, 1.3, 0.9, 1, 1)
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 1, %d, %d, 1, cl, v, %s, 0, 0, 0, ka)", w1, w2, v)
  }
  rate <- "exp(t2+b2*WT)"
  cmd <- c(paste0("rate(central)=", rate), "alag(depot)=0.5")
  w <- paste0("w", 1:2, "=", c(call(-37, -1 - 6 * 16, rate), call(-37, -2 - 6 * 16, paste0(rate, "*WT"))))
  s <- paste0("s", 1:2, "=", c(call(-16, 135), call(-16, 143)))
  lin <- .rx("rxode2")(paste(c(cmd, w, paste0("cp=", call(-1, -1)), s), collapse = "\n"))
  des <- c("d/dt(depot)=-ka*depot", "d/dt(central)=ka*depot-cl/v*central", "cp=central/v")
  ode <- .rx("rxode2")(paste(c(des, cmd), collapse = "\n"))
  p <- c(cl = 0.4, v = 3, ka = 0.6, t2 = log(12), b2 = 0)
  z <- .drRun(lin, p, e, addDosing = FALSE)
  cp <- function(d) .drRun(ode, replace(p, "b2", d), e, addDosing = FALSE)$cp
  # the infusion stops on the observation at 5
  ok <- z$time != 5
  expect_equal(z$s2[ok], ((cp(1e-4) - cp(-1e-4)) / 2e-4)[ok], tolerance = 1e-5)
})

test_that("a model time that the states move leaves the derivatives right or NA", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0, 0.7, 0.9, 1.5, 4, 8), evid = c(1, 0, 0, 0, 0, 0), amt = c(30, 0, 0, 0, 0, 0))
  e$rate <- 0
  e$cmt <- "central"
  m <- .rx("rxode2")(.covLin(1L, c("alag(central)=exp(t1+b1*WT)", "mtime(m1)=1+0.1*cp")))
  for (wt in list(1, c(0.2, 1, 1, 0.5, 1, 1))) {
    e$WT <- wt
    for (cov in c("locf", "nocb")) {
      # its own differences: the ODE solve reads another amount after the moved model time
      z <- function(d) .drRun(m, replace(.covPar, "t1", -0.7 + d), e, addDosing = FALSE, covsInterpolation = cov)
      fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
      s <- z(0)$s1
      ok <- !is.na(s)
      expect_false(anyNA(s[1:2]))
      expect_equal(s[ok], fd[ok], tolerance = 1e-5)
    }
  }
  # the row of a dose tied with a model time that moved
  e <- data.frame(id = 1, time = c(1.5, 2, 3, 13), evid = c(0, 1, 1, 0), amt = c(0, 50, 40, 0), rate = c(0, -2, -2, 0))
  e <- cbind(e, cmt = "central", WT = c(1, 0.5, 1, 0.3))
  dose <- c("f(central)=exp(t0+b0*WT)", "dur(central)=1.7+0.5*WT")
  m <- .rx("rxode2")(.covLin(0L, c(dose, "mtime(m1)=2+0.05*cp", "mtime(m2)=3+0.1*cp")))
  z <- function(d) .drRun(m, replace(.covPar, "t0", -0.1 + d), e, addDosing = TRUE)
  fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
  s <- z(0)$s1
  expect_lt(max(0, abs(s - fd), na.rm = TRUE), 1e-4)
  # the first of these model times moves at the dose at 2
  e <- data.frame(id = 1, time = c(0, 1, 2, 3), evid = c(1, 0, 1, 0), amt = c(30, 0, 40, 0), rate = 0, cmt = "central")
  e$WT <- c(1, 0.5, 0.3, 1)
  m <- .rx("rxode2")(.covLin(0L, c(dose[1], "mtime(m1)=2+0.05*cp")))
  z <- function(d) .drRun(m, replace(.covPar, "t0", -0.1 + d), e, addDosing = TRUE, nonmem = TRUE)
  fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
  s <- z(0)$s1
  expect_lt(max(0, abs(s - fd), na.rm = TRUE), 1e-4)
})

test_that("a start read again at the next record (nonmem) is right or NA", {
  .covSkip()
  cmd <- c("alag(central)=exp(t1+b1*WT)", "rate(central)=exp(t2+b2*WT)")
  p <- replace(.covPar, c("t1", "b1"), c(log(0.8), log(1.1 / 0.8)))
  # a lagged start at 3.1, where an observation and a model time are
  e <- data.frame(id = 1, time = c(2, 3.1, 4, 6, 9), evid = c(1, 0, 0, 0, 0), amt = c(40, 0, 0, 0, 0))
  e$rate <- c(-1, 0, 0, 0, 0)
  e$cmt <- "central"
  e$WT <- c(1, 0.3, 0.5, 0.5, 0.5)
  mt <- .rx("rxode2")(.covLin(1:2, c("mtime(m1)=3.1", cmd)))
  z <- function(d) .drRun(mt, replace(p, "t1", p[["t1"]] + d), e, addDosing = FALSE, nonmem = TRUE)
  fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
  s <- z(0)
  ok <- !is.na(s$s1) & s$time > 3.2
  expect_lt(max(0, abs(s$s1 - fd)[ok]), 1e-4)
  # the row of a steady-state dose has the rate of the next record, too
  e <- data.frame(id = 1, time = c(1, 2, 3, 5), evid = c(0, 1, 0, 0), amt = c(0, 40, 0, 0), rate = c(0, -1, 0, 0))
  e <- cbind(e, ss = c(0, 1, 0, 0), ii = c(0, 12, 0, 0), cmt = "central", WT = c(0.5, 0.5, 0.3, 1))
  ss <- .rx("rxode2")(.covLin(2L, cmd[2]))
  z <- function(d) .drRun(ss, replace(p, "b2", p[["b2"]] + d), e, addDosing = TRUE, nonmem = TRUE)
  fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
  s <- z(0)$s2
  expect_lt(max(0, abs(s - fd), na.rm = TRUE), 1e-4)
})

test_that("a steady-state rate() of the next record (nonmem) is right or NA with one weight, too", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0, 1, 1.5, 3.5, 7.5), evid = c(1, 0, 1, 0, 0), amt = c(60, 0, 60, 0, 0))
  e$rate <- c(-1, 0, -1, 0, 0)
  e <- cbind(e, ss = c(0, 0, 1, 0, 0), ii = c(0, 0, 12, 0, 0), cmt = "central", WT = c(0, 1, 0, 1, 1))
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, %s, 0, 0, 0, 0.0)", w1, w2, v)
  }
  cp <- paste0("cp=", call(-1, -1))
  m <- list(
    direction = c("rate(central)=20+tr+5*WT", paste0("w=", call(-37, -33, "1")), cp, paste0("s=", call(-16, 135))),
    none = c("rate(central)=(20+5*WT)*exp(tr)", cp, paste0("s=", call(-16, 23)))
  )
  for (k in names(m)) {
    lin <- .rx("rxode2")(paste(m[[k]], collapse = "\n"))
    z <- function(d) .drRun(lin, c(cl = 0.4, v = 3, tr = d), e, addDosing = TRUE, nonmem = TRUE)
    fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
    expect_lt(max(0, abs(z(0)$s - fd), na.rm = TRUE), 1e-4)
  }
})
