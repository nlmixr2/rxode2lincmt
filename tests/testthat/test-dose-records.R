# The dose-parameter sensitivities (linCmtB() which1 = -16) and the second-order reads beside the awkward dosing
# records, against central differences of the same model written as ODEs.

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

# the read of the parameter kind (0 f(), 1 alag(), 2 rate(), 3 dur()) of central, driven by p[drv], against the ODE
# model; pre: lines before linCmtB()
.drExpect <- function(e, mods, kind, drv, p, extra = NULL, pre = NULL, tol = 1e-5, ...) {
  lm <- .rx("rxode2")(paste(
    c(pre, paste0("cp=", .drLin(-1, -1)), mods, paste0("s=", .drLin(-16, kind * 8 + 7)), extra),
    collapse = "\n"
  ))
  om <- .rx("rxode2")(paste(c(pre, "d/dt(central)=-cl/v*central", "cp=central/v", mods, extra), collapse = "\n"))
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

test_that("overlapping infusions of one rate stop as the solve pairs them", {
  .drSkip()
  e <- .drEv(.drDose(0, 100, 10), .drDose(1, 10, 10), .drObs(1.5, 3, 12))
  .drExpect(e, "f(central)=exp(tF)", 0, "tF", .drP)
})

test_that("an interval evaluated again (linCmt() beside ODEs) moves the infusion's clock", {
  .drSkip()
  e <- .drEv(.drDose(0, 20, 10), .drObs(0.5, 1, 3))
  .drExpect(e, "f(central)=exp(tF)", 0, "tF", .drP, extra = "d/dt(eff)=cp-eff")
})

test_that("a second read of the value keeps the dose reads at a lagged steady-state infusion", {
  .drSkip()
  # the landing of the lagged steady-state dose is a record at the time of the one before it
  e <- .drEv(.drDose(0, 100, 25, ss = 1, ii = 12), .drDose(12, 80, 25), .drObs(0.83, 2.17, 5.31, 13.13, 16.4))
  p <- c(.drP[1:2], tL = 0.4847)
  .m <- function(extra) {
    .rx("rxode2")(paste(
      c(paste0("cp=", .drLin(-1, -1)), "alag(central)=tL", paste0("s=", .drLin(-16, 1 * 8 + 7)), extra),
      collapse = "\n"
    ))
  }
  once <- .drRun(.m(NULL), p, e, addDosing = TRUE)
  twice <- .drRun(.m(paste0("zz=", .drLin(-1, -1))), p, e, addDosing = TRUE)
  expect_false(anyNA(once$s))
  expect_equal(twice$s, once$s, tolerance = 1e-12)
})

test_that("the dose row is read with its own dose", {
  .drSkip()
  e <- .drEv(.drDose(0), .drObs(1), .drDose(2), .drObs(3))
  .drExpect(e, "f(central)=exp(tF)", 0, "tF", .drP, addDosing = TRUE)
})

test_that("a constant infusion at a modeled rate, at steady state", {
  .drSkip()
  e <- .drEv(.drDose(0, 0, -1, ss = 1), .drObs(1, 3))
  .drExpect(e, c("f(central)=exp(tF)", "rate(central)=exp(tR)*10"), 2, "tR", c(.drP, tR = 0))
})

test_that("a modeled duration of zero is a bolus", {
  .drSkip()
  e <- .drEv(.drDose(0, 100, -2), .drObs(1, 3))
  .drExpect(e, c("f(central)=0.8*exp(tF)", "dur(central)=0"), 0, "tF", .drP)
})

test_that("a steady state is rebuilt with its record's parameters", {
  .drSkip()
  e <- .drEv(cbind(.drDose(0, ss = 1, ii = 12), CL = 0.1), cbind(.drObs(1, 3), CL = 0.2))
  .drExpect(e, "f(central)=exp(tF)", 0, "tF", .drP[-1], pre = "cl=CL", covsInterpolation = "nocb")
})

# d output / d direction of the f() (kind 0) or alag() (kind 1) weight der of central
.drDirs <- function(e, mods, kind, der, p, ...) {
  m <- .rx("rxode2")(paste(
    c(
      mods,
      paste0("w=", .drLin(-37, -1 - kind * 16, paste0(der, ",0,0,0"))),
      paste0("cp=", .drLin(-1, -1)),
      paste0("s=", .drLin(-16, 16 * 8 + 7))
    ),
    collapse = "\n"
  ))
  .drRun(m, p, e, ...)$s
}

test_that("a direction read at the time of the only dose follows it", {
  .drSkip("doseDirs")
  e <- .drEv(.drDose(0), .drObs(0))
  expect_equal(.drDirs(e, "f(central)=exp(e1)", 0, "exp(e1)", c(cl = 0.1, v = 1, e1 = 0)), 100)
})

test_that("a record that cannot be followed leaves the rows before it", {
  .drSkip("doseDirs")
  # the covariate of alag() steps inside the second dose's lag window
  e <- .drEv(
    cbind(.drDose(0), WT = 1),
    cbind(.drObs(1, 5), WT = 1),
    cbind(.drDose(6), WT = 1),
    cbind(.drObs(6.3, 9), WT = 2)
  )
  p <- c(cl = 0.1, v = 1, e1 = -1)
  s <- .drDirs(e, "alag(central)=exp(e1)*2*WT", 1, "exp(e1)*2*WT", p)
  om <- .rx("rxode2")("d/dt(central)=-cl/v*central\ncp=central/v\nalag(central)=exp(e1)*2*WT")
  fd <- (.drRun(om, replace(p, "e1", -1 + 1e-5), e)$cp - .drRun(om, replace(p, "e1", -1 - 1e-5), e)$cp) / 2e-5
  # the dose arrives at 6.7
  expect_equal(s[1:3], fd[1:3], tolerance = 1e-5)
  expect_true(is.na(s[4]))
  # its own row has its amount, so it cannot have the derivative of before it
  z <- .drDirs(e, "alag(central)=exp(e1)*2*WT", 1, "exp(e1)*2*WT", p, addDosing = TRUE)
  expect_equal(sum(is.na(z)), 2)
  expect_equal(z[!is.na(z)][-1], s[1:3])
})

.drPk2 <- c(cl = 1, v = 10, q = 0, vp = 20, tF = 0)

test_that("central off beside a peripheral compartment without exchange", {
  .drSkip("compOff")
  m <- .rx("rxode2")(paste0("cp=", .drLin(-1, -1, "q,vp,0,0", 2)))
  e <- .drEv(.drDose(0), .drRec(1, 2, cmt = "-central"), .drObs(0.5, 2))
  z <- .drRun(m, .drPk2, e)
  expect_equal(z$cp, c(10 * exp(-0.05), 0))
})

test_that("turning a compartment off drops its second derivatives", {
  .drSkip("compOff")
  m <- .rx("rxode2")(paste(c(paste0("cp=", .drLin(-1, -1)), paste0("h=", .drLin(-20, 0))), collapse = "\n"))
  z <- .drRun(m, c(cl = 0.1, v = 1), .drEv(.drDose(0), .drRec(2, 2, cmt = "-central"), .drObs(1, 3)))
  expect_equal(z$h[z$time == 3], 0)
  expect_true(z$h[z$time == 1] > 0)
})

test_that("the host simulator keeps rxode2's dose records away from its own subject", {
  .ev <- data.frame(time = c(0, 1), cmt = c(0L, -1L), amt = c(100, 0), rate = 0)
  .z <- .hsRun(.ev, .hsPar(1L, 0L), 1L, 0L, useB = TRUE, originMask = 256L)
  expect_equal(.z$val[2L], .hsRun(.ev, .hsPar(1L, 0L), 1L, 0L, useB = TRUE)$val[2L])
})

test_that("a steady state's lag or infusion far past its interval: listed only as far as the data, and exact", {
  .drSkip()
  # alag(): many intervals of doses still to come, of which only those before the last observation act
  e <- .drEv(.drDose(0), .drDose(4, ss = 2, ii = 12), .drObs(5.3, 9.1, 29.7, 70.4))
  for (lag in c(5, 40, 100, 1000)) {
    .drExpect(e, "alag(central)=tF", 1, "tF", c(.drP[1:2], tF = lag))
  }
  # an infusion far longer than ii: the doses that never stop before the last observation are one entry
  for (rate in c(20, 2, 0.3, 0.03)) {
    e <- .drEv(.drDose(0), .drDose(4, rate = rate, ss = 1, ii = 12), .drObs(5.3, 9.1, 29.7, 70.4), .drDose(80, 0))
    .drExpect(e, "f(central)=exp(tF)", 0, "tF", .drP)
  }
})

test_that("a steady state with an enormous lag solves often without keeping memory", {
  .drSkip()
  m <- .rx("rxode2")(paste(
    c(paste0("cp=", .drLin(-1, -1)), "alag(central)=exp(tL)", paste0("s=", .drLin(-16, 1 * 8 + 7))),
    collapse = "\n"
  ))
  e <- .drEv(.drDose(0), .drDose(4, ss = 2, ii = 12), .drObs(5, 9, 30))
  run <- function(lag) .drRun(m, c(.drP, tL = log(lag)), e)$s
  # one entry per interval of the lag took minutes and, at an infinite lag, all of the memory
  t0 <- proc.time()[[3L]]
  expect_true(all(is.finite(run(1e6))))
  expect_lt(proc.time()[[3L]] - t0, 60)
  skip_if_not(file.exists("/proc/self/statm"))
  rss <- function() {
    gc()
    scan("/proc/self/statm", quiet = TRUE)[2L]
  }
  for (i in 1:50) {
    run(1e4)
  }
  before <- rss()
  for (i in 1:2000) {
    run(1e4)
  }
  expect_lt(rss() - before, 5000) # pages: 20 MB
})

test_that("steady state with central switched off: only the depot fills, as the ODE model", {
  .drSkip()
  lm <- .rx("rxode2")("cp=linCmtB(rx__PTR__, t, 0, 1, 1, -1, -1, 1, cl, v, 0, 0, 0, 0, ka)")
  om <- .rx("rxode2")("d/dt(depot)=-ka*depot\nd/dt(central)=ka*depot-cl/v*central\ncp=central/v")
  for (ss in 1:2) {
    for (rate in c(0, 40)) {
      e <- .drEv(
        .drRec(0, 1, 50, cmt = "depot"),
        .drRec(1, 2, cmt = "-central"),
        .drRec(3, 1, 100, rate = rate, ss = ss, ii = 12, cmt = "depot"),
        .drRec(15, 2, cmt = "central"),
        .drObs(3.5, 5, 9, 14, 16, 30)
      )
      p <- c(cl = 0.37, v = 2.7, ka = 1.2)
      # absolute: what is left in the depot by then is below the accuracy of the ODE solve
      expect_lt(max(abs(.drRun(lm, p, e)$cp - .drRun(om, p, e)$cp)), 1e-6, label = paste("ss", ss, "rate", rate))
    }
  }
})

# a dosing record at the time of an observation (the last one and a middle one), f() fixed, estimated or absent
test_that("a dose, a steady state (also ss = 2 over a running infusion), an infusion or a reset at an observation", {
  .drSkip()
  pk <- c("0,0,0,0", "q,vp,0,0", "q,vp,q2,vp2")
  odes <- list(
    "d/dt(central)=-cl/v*central",
    c("d/dt(central)=-(cl+q)/v*central+q/vp*per", "d/dt(per)=q/v*central-q/vp*per"),
    c(
      "d/dt(central)=-(cl+q+q2)/v*central+q/vp*per+q2/vp2*per2",
      "d/dt(per)=q/v*central-q/vp*per",
      "d/dt(per2)=q2/v*central-q2/vp2*per2"
    )
  )
  regimens <- function(at) {
    list(
      dose = list(.drDose(at, 80)),
      ss = list(.drDose(at, 100, ss = 1, ii = 12), .drDose(at, 80)),
      start = list(.drDose(at, 60, 20)),
      stop = list(.drDose(at - 3, 60, 20)),
      ss2run = list(.drDose(at - 2, 60, 20), .drDose(at, 80, 20, ss = 2, ii = 12)),
      reset = list(.drRec(at, 3))
    )
  }
  p <- c(cl = 1.2, v = 10, q = 1.7, vp = 25, q2 = 0.4, vp2 = 9, tF = -0.3)
  obs <- .drObs(2, 9, 12, 14, 20, 30)
  h <- 1e-5
  for (nc in 1:3) {
    for (f in c("", "f(central)=0.5", "f(central)=exp(tF)")) {
      reads <- c(paste0("cp=", .drLin(-1, -1, pk[nc], nc)), paste0("dcl=", .drLin(-2, 0, pk[nc], nc)))
      if (f == "f(central)=exp(tF)") {
        reads <- c(reads, paste0("s=", .drLin(-16, 7, pk[nc], nc)))
      }
      lm <- .rx("rxode2")(paste(c(reads[1], if (f != "") f, reads[-1]), collapse = "\n"))
      om <- .rx("rxode2")(paste(c(odes[[nc]], "cp=central/v", if (f != "") f), collapse = "\n"))
      fd <- function(par, e) {
        q <- p
        q[par] <- p[par] + h
        up <- .drRun(om, q, e)$cp
        q[par] <- p[par] - h
        (up - .drRun(om, q, e)$cp) / (2 * h)
      }
      for (at in c(12, 30)) {
        for (r in names(regimens(at))) {
          e <- do.call(.drEv, c(list(.drDose(0)), regimens(at)[[r]], list(obs)))
          z <- .drRun(lm, p, e)
          info <- paste(nc, "cmt", f, r, "at", at)
          expect_equal(z$cp, .drRun(om, p, e)$cp, tolerance = 1e-6, info = info)
          expect_equal(z$dcl, fd("cl", e), tolerance = 1e-5, info = info)
          if (!is.null(z$s)) expect_equal(z$s, fd("tF", e), tolerance = 1e-5, info = info)
        }
      }
    }
  }
})

# the model with nc (1 or 2) compartments, oral or not: linCmtB(which1, which2) and the ODEs, with the lines `mods`
# before and `extra` after
.drPair <- function(nc, mods = NULL, reads = NULL, extra = NULL, oral = 0L) {
  l <- function(w1, w2) {
    .p <- c("0,0,0,0", "q,vp,0,0")[nc]
    sprintf(
      "linCmtB(rx__PTR__, t, 0, %d, %d, %d, %d, 1, cl, v, %s, %s)",
      nc,
      oral,
      w1,
      w2,
      .p,
      c("0.0", "ka")[oral + 1L]
    )
  }
  r <- vapply(reads, function(w) l(w[1L], w[2L]), "")
  per <- if (nc == 2) c("-q/v*central+q/vp*per", "\nd/dt(per)=q/v*central-q/vp*per") else c("", "")
  dep <- if (oral) c("d/dt(depot)=-ka*depot", "ka*depot") else c("", "")
  ode <- c(dep[1L], paste0("d/dt(central)=", dep[2L], "-cl/v*central", per[1L], per[2L]), "cp=central/v")
  list(
    lin = .rx("rxode2")(paste(
      c(mods, paste0("cp=", l(-1, -1)), sprintf("%s=%s", names(reads), r), extra),
      collapse = "\n"
    )),
    ode = .rx("rxode2")(paste(c(mods, ode, extra), collapse = "\n"))
  )
}
.drOral <- function(nc, mods, reads = NULL) .drPair(nc, mods, reads, oral = 1L)
.drOralP <- c(cl = 0.37, v = 2.7, ka = 1.2, q = 0.4, vp = 3, tF = 0.7)
.drFd <- function(m, p, drv, e, h = 1e-5, ...) {
  f <- function(d) {
    p[drv] <- p[drv] + d
    .drRun(m, p, e, ...)$cp
  }
  (f(h) - f(-h)) / (2 * h)
}

test_that("a reset that sets the time back: a second period", {
  .drSkip()
  e <- rbind(
    .drDose(0, 100, 20),
    .drObs(4, 10),
    .drRec(0, 3),
    .drDose(1, 60, 10, ss = 1, ii = 12),
    .drObs(4, 8, 12),
    .drRec(0, 3),
    .drDose(0, 60),
    .drObs(3)
  )
  .drExpect(e, "f(central)=exp(tF)", 0, "tF", .drP)
  .drExpect(e, "alag(central)=tF", 1, "tF", c(.drP[1:2], tF = 0.7))
})

test_that("a steady state while a compartment is off", {
  .drSkip()
  for (nc in 1:2) {
    for (ss in 1:2) {
      e <- .drEv(
        .drRec(0, 1, 50, cmt = "depot"),
        .drRec(1, 2, cmt = "-central"),
        .drRec(3, 1, 100, ss = ss, ii = 12, cmt = "depot"),
        .drRec(15, 2, cmt = "central"),
        .drObs(0.9, 3.5, 5, 14, 16, 30)
      )
      m <- .drOral(nc, "alag(depot)=tF", list(s = c(-16, 1 * 8 + 7)))
      z <- .drRun(m$lin, .drOralP, e)
      expect_lt(max(abs(z$cp - .drRun(m$ode, .drOralP, e)$cp)), 1e-6)
      expect_lt(max(abs(z$s - .drFd(m$ode, .drOralP, "tF", e))), 1e-5)
    }
  }
  # the depot off, a steady state into central
  e <- .drEv(
    .drRec(0, 1, 50, cmt = "depot"),
    .drRec(1, 2, cmt = "-depot"),
    .drDose(3, 100, ss = 1, ii = 12),
    .drRec(15, 2, cmt = "depot"),
    .drRec(16, 1, 50, cmt = "depot"),
    .drObs(0.5, 3.5, 14, 17, 30)
  )
  m <- .drOral(1, "f(central)=exp(tF)", list(s = c(-16, 4 * 8 + 7)))
  expect_equal(.drRun(m$lin, .drOralP, e)$s, .drFd(m$ode, .drOralP, "tF", e), tolerance = 1e-5)
})

test_that("two steady states at one time keep their own rates and parameters", {
  .drSkip()
  e <- rbind(
    .drRec(0, 1, 0, rate = -1, ss = 1),
    .drRec(0, 1, 100, ss = 2, ii = 12, cmt = "depot"),
    .drObs(4, 8, 20)
  )
  m <- .drOral(1, "rate(central)=20*exp(tF)", list(s = c(-16, 6 * 8 + 7)))
  expect_equal(.drRun(m$lin, .drOralP, e)$s, .drFd(m$ode, .drOralP, "tF", e), tolerance = 1e-5)
})

test_that("the regimen of a steady state goes on after the last observation", {
  .drSkip()
  e <- .drEv(.drDose(0, 200, 10, ss = 1, ii = 12), .drObs(6), .drDose(12, 50))
  .drExpect(e, "f(central)=exp(tF)", 0, "tF", .drP, addDosing = TRUE)
})

# a fit solves a subject again and again: nothing of the solve before may be left
test_that("the second solve of a subject gives what a first one gives", {
  .drSkip()
  .twSkip()
  lin <- function(nc, w1, w2, p = c("0,0,0,0", "q,vp,0,0")[nc]) {
    sprintf("linCmtB(rx__PTR__, t, 0, %d, 0, %d, %d, 1, cl, v, %s, 0.0)", nc, w1, w2, p)
  }
  p <- c(.drOralP[c("cl", "v", "q", "vp")], tF = 0.4)
  es <- list(
    single = .drEv(.drDose(0), .drObs(1, 5)),
    pair = .drEv(.drDose(0), .drObs(5)),
    oneTime = .drEv(.drDose(0), .drObs(0)),
    ssOneTime = .drEv(.drDose(0, ss = 1, ii = 12), .drObs(0)),
    ss2first = .drEv(.drDose(0, ss = 2, ii = 12), .drObs(1, 5, 20)),
    ss2infusion = .drEv(.drDose(0, 100, 25, ss = 2, ii = 12), .drObs(1, 4, 20)),
    reset = .drEv(.drDose(0), .drObs(2), .drRec(3, 3), .drDose(4), .drObs(6)),
    ties = .drEv(.drDose(0), .drDose(0, 60, 30, ss = 1, ii = 8), .drObs(4, 9))
  )
  for (nc in 1:2) {
    kinds <- .rx("rxode2")(paste(
      c("f(central)=exp(tF)", paste0("cp=", lin(nc, -1, -1)), paste0("s=", lin(nc, -16, 7))),
      collapse = "\n"
    ))
    # the parameter's derivative per record, before the linCmt() call
    dirs <- .rx("rxode2")(paste(
      c(
        "f(central)=exp(tF)",
        paste0("w=", lin(nc, -37, -1, "exp(tF),0,0,0")),
        paste0("cp=", lin(nc, -1, -1)),
        paste0("s=", lin(nc, -16, 16 * 8 + 7))
      ),
      collapse = "\n"
    ))
    for (n in names(es)) {
      for (m in c(list(kinds), if ("doseDirs" %in% .linCmtCapabilities()) list(dirs))) {
        first <- .drRun(m, p, es[[n]])
        z <- .twRun(m, list(replace(p, "tF", 0), p, p), es[[n]])
        expect_true(all(is.finite(first$s)), label = paste(nc, n))
        # f() = exp(tF): the amounts of boluses are proportional to it
        if (all(es[[n]]$rate == 0)) {
          expect_equal(first$s, first$cp, tolerance = 1e-6, info = paste(nc, n))
        }
        for (i in 2:3) {
          expect_equal(z[[i]]$cp, first$cp, tolerance = 1e-10, info = paste(nc, n, i))
          expect_equal(z[[i]]$s, first$s, tolerance = 1e-10, info = paste(nc, n, i))
        }
      }
    }
  }
})

# the solved subject has one record, the second one only observations: rxode2 adds none then
test_that("the second solve of a subject with one record", {
  .drSkip()
  .twSkip()
  m <- .rx("rxode2")(paste(
    c("f(central)=exp(tF)", paste0("cp=", .drLin(-1, -1)), paste0("s=", .drLin(-16, 7)), paste0("h=", .drLin(-21, 0))),
    collapse = "\n"
  ))
  p <- c(cl = 0.1, v = 1, tF = 0.5)
  for (d in list(.drDose(0), .drDose(0, ss = 1, ii = 12), .drDose(0, 100, 25, ss = 1, ii = 12))) {
    e <- rbind(cbind(id = 1, d), cbind(id = 2, .drObs(1, 2)))
    first <- .twRun(m, list(p), e, all = TRUE)[[1L]]
    expect_equal(nrow(first), if (d$rate > 0) 2L else 1L) # an infusion's stop is a record
    expect_true(all(is.finite(first$s)))
    for (q in list(c(cl = 0.3, v = 2, tF = 0), replace(p, "tF", 0))) {
      expect_equal(.twRun(m, list(q, p), e, all = TRUE)[[2L]], first, tolerance = 1e-12)
    }
  }
})

# d2 cp / d cl2 or d v2 (which1 = -21) against differences of the ODEs; beside: with an ODE next to linCmt(), so that
# rxode2 iterates a steady state
.drHess <- function(e, par = "cl", nc = 1, oral = 0L, mods = NULL, beside = TRUE, ...) {
  m <- .drPair(nc, mods, list(h = c(-21, c(cl = 0, v = 8)[[par]])), if (beside) "d/dt(eff)=cp-eff", oral)
  h <- 1e-3
  f <- vapply(
    -2:2 * h,
    function(d) .drRun(m$ode, replace(.drOralP, par, .drOralP[[par]] + d), e, ...)$cp,
    numeric(sum(e$evid == 0))
  )
  fd <- (16 * (f[, 4] + f[, 2]) - 30 * f[, 3] - f[, 5] - f[, 1]) / (12 * h^2)
  expect_equal(.drRun(m$lin, .drOralP, e, ...)$h, fd, tolerance = 1e-5, info = paste(par, nc, oral, mods, beside))
}

test_that("second derivatives at a steady state, alone and beside ODEs", {
  .drSkip()
  tight <- function(...) .drHess(..., ssAtol = 1e-13, ssRtol = 1e-13, maxSS = 5000)
  # an added one as the first record
  first <- .drEv(.drRec(0, 1, 100, ss = 2, ii = 12, cmt = "depot"), .drObs(1, 2, 4, 20))
  tight(first, oral = 1L, beside = FALSE)
  for (rate in c(0, 25)) {
    # lagged: the step that puts the dose on its cycle counts
    e <- .drEv(.drDose(0, 60), .drDose(3, 100, rate, ss = 2, ii = 12), .drObs(1, 4, 6, 13, 20))
    for (beside in c(FALSE, TRUE)) {
      tight(e, mods = "alag(central)=2", beside = beside)
    }
  }
  for (e in list(
    rbind(.drDose(0, 100, 25, ss = 1, ii = 12), .drObs(1, 6, 9)),
    rbind(.drDose(0, 80), .drDose(5, 100, 25, ss = 2, ii = 12), .drObs(6, 9, 17)),
    # an infusion longer than the interval, and a constant one
    rbind(.drDose(0, 300, 20, ss = 1, ii = 12), .drObs(1, 6, 12, 20)),
    rbind(.drDose(0, 80), .drDose(5, 0, 10, ss = 1), .drObs(6, 9)),
    # the interval after the steady state has the times of its last cycle
    rbind(.drDose(4, 100, 25, ss = 1, ii = 8), .drDose(4, 30, 10), .drDose(4, 20), .drObs(8, 12, 13))
  )) {
    tight(e, "v")
  }
  # an added one at the start of an infusion into empty compartments, which changes the rates only
  for (t0 in c(0, 1, 2.5)) {
    for (rate in c(0, 10)) {
      tight(rbind(.drDose(t0, 50, 25), .drDose(t0, 100, rate, ss = 2, ii = 12), .drObs(3, 6, 27.5)))
    }
  }
  # accelerated (rxode2's default) or not, and a fixed number of doses
  for (rate in c(0, 25, 7)) {
    for (ss in 1:2) {
      e <- rbind(.drDose(0, 80), .drDose(5, 100, rate, ss = ss, ii = 12), .drObs(6, 9, 17))
      tight(e, nc = 2)
      tight(e, nc = 2, ssMethod = "iterate")
      .drHess(e, nc = 2, minSS = 40, maxSS = 40)
      # too few to be a steady state: the derivatives of the doses that were given
      .drHess(e, nc = 2, minSS = 4, maxSS = 4)
    }
  }
  # the first two records are steady states
  .drHess(rbind(.drDose(0, 50, ss = 2, ii = 12), .drDose(5, 100, ss = 2, ii = 12), .drObs(6, 9, 17)), nc = 2)
})

test_that("second derivatives after a multiply record with a modeled f() or alag()", {
  .drSkip()
  e <- .drEv(.drDose(0), .drRec(3, 6, 0.5), .drObs(1, 4, 9))
  for (mods in c("f(central)=0.8", "alag(central)=0.7")) {
    .drHess(e, mods = mods, beside = FALSE)
  }
})

test_that("second derivatives beside ODEs with central turned off", {
  .drSkip("compOff")
  # nothing is in central, and nothing moves it
  hess <- function(nc, e, ...) {
    m <- .drPair(nc, NULL, list(h = c(-21, 0)), "d/dt(eff)=cp-eff", 1L)
    z <- .drRun(m$lin, .drOralP, e, ...)
    expect_equal(c(z$cp, z$h), numeric(2 * nrow(z)))
  }
  # at the time of an added steady state of the depot
  hess(
    1,
    .drEv(
      .drDose(0),
      .drRec(9, 1, 50, ss = 2, ii = 6, cmt = "depot"),
      .drRec(9, 2, cmt = "-central"),
      .drObs(9, 9.5, 16)
    )
  )
  # the depot empty long before the next dose: only rounding is left to accelerate
  washed <- .drRec(6, 1, 50, rate = 25, ss = 1, ii = 24, cmt = "depot")
  e <- .drEv(.drDose(0, 50, ss = 2, ii = 24), .drRec(0.3, 2, cmt = "-central"), washed, .drObs(13))
  hess(2, e, ssAtol = 1e-13, ssRtol = 1e-13, maxSS = 5000)
})

test_that("a steady state that stopped early is told from one that did not, also beside a large amount", {
  .drSkip()
  # two intervals and the record's own dose
  m <- .drOral(1, "f(central)=exp(tF)", list(s = c(-16, 4 * 8 + 1)))
  p <- c(cl = 0.1, v = 1, ka = 0.1, tF = 0)
  e <- rbind(.drDose(0, 1, ss = 1, ii = 1), .drRec(0, 1, 2e9, cmt = "depot"), .drObs(1))
  expect_equal(.drRun(m$lin, p, e, minSS = 2, maxSS = 2)$s, sum(exp(-0.1 * 1:3)), tolerance = 1e-6)
  z <- .drRun(m$lin, p, e, ssAtol = 1e-13, ssRtol = 1e-13, maxSS = 1000)
  expect_equal(z$s, exp(-0.1) / (1 - exp(-0.1)), tolerance = 1e-6)
})

test_that("an interval of the solve is one here, however short", {
  .drSkip()
  for (dt in c(5e-11, 1e-13)) {
    e <- rbind(.drDose(0), .drObs(1), .drRec(2, 3), .drDose(2), .drObs(2 + dt))
    .drExpect(e, "f(central)=exp(tF)", 0, "tF", .drP)
  }
})

test_that("the rates at a dose rxode2 pushed itself read no row", {
  .drSkip()
  # the stop of a steady-state infusion has no record; a second-derivative read made such a call write outside the rows
  ex <- "d/dt(eff)=cp-eff"
  lm <- .rx("rxode2")(paste(c(paste0("cp=", .drLin(-1, -1)), paste0("h=", .drLin(-21, 8)), ex), collapse = "\n"))
  om <- .rx("rxode2")(paste(c("d/dt(central)=-cl/v*central", "cp=central/v", ex), collapse = "\n"))
  for (ss in 1:2) {
    e <- rbind(.drDose(0, 100, 25, ss = ss, ii = 12), .drObs(1, 6, 9))
    o <- .drRun(om, .drP, e)
    for (i in 1:5) {
      z <- .drRun(lm, .drP, e)
      gc()
      expect_equal(z$cp, o$cp, tolerance = 1e-5)
      expect_equal(z$eff, o$eff, tolerance = 1e-5)
    }
  }
})

test_that("the eta-space carry and the dose sensitivities at a steady state whose trough is washed out", {
  .drSkip("compOff")
  l <- function(w1, w2, p = "q,vp,0,0") sprintf("linCmtB(rx__PTR__, t, 0, 2, 1, %d, %d, 1, cl, v, %s, ka)", w1, w2, p)
  carry <- c(paste0("g=", l(-30, 0, "cl,0,0,0")), paste0("a=", l(-32, 0)), paste0("c1=", l(-33, 0)))
  p <- c(cl = 1, v = 2.7, q = 0.4, vp = 3, ka = 1.2, tF = 0)
  m <- .rx("rxode2")(paste(
    c(paste0("cp=", l(-1, -1)), "f(depot)=exp(tF)", paste0("s=", l(-16, 7))),
    collapse = "\n"
  ))
  me <- .rx("rxode2")(paste(c(paste0("cp=", l(-1, -1)), carry), collapse = "\n"))
  e <- .drEv(
    .drDose(0, 50),
    .drRec(0.3, 2, cmt = "-central"),
    .drRec(5, 1, 100, rate = 25, ss = 1, ii = 72, cmt = "depot"),
    .drObs(5.5, 6, 14)
  )
  # central is off: nothing in it, and nothing moves it
  for (minSS in c(5, 10)) {
    expect_equal(.drRun(m, p, e, minSS = minSS)$s, c(0, 0, 0))
    expect_equal(.drRun(me, p, e, minSS = minSS)$c1, c(0, 0, 0))
  }
})

test_that("the eta-space carry is no input of an ODE", {
  .drSkip()
  l <- function(w1, w2, p = "0,0,0,0") .drLin(w1, w2, p)
  carry <- c(paste0("g=", l(-30, 0, "cl,0,0,0")), paste0("a=", l(-32, 0)), paste0("c1=", l(-33, 0)))
  e <- rbind(.drDose(0), .drObs(1, 3, 6))
  p <- c(cl = 0.3, v = 2)
  k <- 0.3 / 2
  # an output beside an ODE: exact
  m <- .rx("rxode2")(paste(c(paste0("cp=", l(-1, -1)), carry, "d/dt(eff)=cp-eff"), collapse = "\n"))
  expect_equal(.drRun(m, p, e)$c1, -k * c(1, 3, 6) * 50 * exp(-k * c(1, 3, 6)), tolerance = 1e-8)
  # feeding one: refused, before a wrong solve without a message
  m <- .rx("rxode2")(paste(c(paste0("cp=", l(-1, -1)), carry, "d/dt(eff)=c1-eff"), collapse = "\n"))
  z <- tryCatch(.drRun(m, p, e)$eff, error = function(x) NA_real_)
  expect_true(all(is.na(z)))
})

test_that("a lagged dose that a reset or a steady-state dose cancels before it arrives does nothing", {
  .drSkip()
  # the dose at 9 would arrive at 10.5, after the record at 10 (9.5 for the steady state)
  p <- c(.drP, tL = 1.5)
  cases <- list(
    .drEv(.drDose(0), .drDose(9), .drRec(10, 3), .drObs(1.13, 4.11, 7.9, 10.2, 11.3, 13.17)),
    .drEv(.drDose(0), .drDose(9, 100, 25), .drRec(10, 3), .drObs(1.13, 4.11, 7.9, 10.2, 11.3, 13.17)),
    .drEv(.drDose(0), .drDose(9), .drRec(10, 4, 80), .drObs(1.13, 4.11, 7.9, 10.2, 11.3, 13.17)),
    .drEv(.drDose(0), .drDose(8), .drDose(9, 80, ss = 1, ii = 12), .drObs(1.13, 4.11, 7.9, 10.2, 11.3, 13.17))
  )
  for (e in cases) {
    .drExpect(e, c("f(central)=exp(tF)", "alag(central)=tL"), 0, "tF", p)
    .drExpect(e, c("f(central)=exp(tF)", "alag(central)=tL"), 1, "tL", p)
  }
})

# Every derivative of one model at the records e, against the same model as ODEs: first and second in the clearance
# (-2, -21), by f() and alag() of central (-16), by the lag alone (-3, -9); mods: the modeled inputs, lines of both
.drAll <- function(e, mods, p) {
  q2 <- "q,vp,0,0"
  l <- function(w1, w2) .drLin(w1, w2, q2, 2)
  lag <- any(grepl("alag", mods))
  reads <- c(
    paste0("g=", l(-2, 0)),
    paste0("h=", l(-21, 0)),
    paste0("hp=", l(-20, 49)),
    paste0("sF=", l(-16, 7)),
    if (lag) c(paste0("sL=", l(-16, 15)), paste0("d3=", l(-3, -3)), paste0("d9=", l(-9, 7)))
  )
  lm <- .rx("rxode2")(paste(c(paste0("cp=", l(-1, -1)), mods, reads), collapse = "\n"))
  om <- .rx("rxode2")(paste(
    c(
      "d/dt(central)=-(cl+q)/v*central+q/vp*peripheral1",
      "d/dt(peripheral1)=q/v*central-q/vp*peripheral1",
      "cp=central/v",
      mods
    ),
    collapse = "\n"
  ))
  run <- function(m, p) .drRun(m, p, e, ssAtol = 1e-13, ssRtol = 1e-13, maxSS = 5000)
  fd <- function(m, nm, col, h = 1e-4) {
    at <- function(d) run(m, replace(p, nm, p[[nm]] + d))[[col]]
    (at(h) - at(-h)) / (2 * h)
  }
  z <- run(lm, p)
  o <- run(om, p)
  expect_equal(z$cp, o$cp, tolerance = 1e-7)
  expect_equal(z$peripheral1, o$peripheral1, tolerance = 1e-7)
  expect_equal(z$g, fd(om, "cl", "cp"), tolerance = 1e-5)
  expect_equal(z$h, fd(lm, "cl", "g"), tolerance = 1e-5)
  expect_false(anyNA(z$hp))
  if ("tF" %in% names(p)) {
    expect_equal(z$sF, fd(om, "tF", "cp"), tolerance = 1e-5)
  }
  if (lag) {
    for (n in c("sL", "d3", "d9")) {
      expect_equal(z[[n]], fd(om, "tL", "cp"), tolerance = 1e-5, info = n)
    }
  }
}
.drP2 <- c(cl = 0.4, v = 3, q = 0.5, vp = 4)

test_that("a compartment turned off with an initial amount keeps it and feeds nothing", {
  .drSkip("compOff")
  e <- .drEv(
    .drDose(0),
    .drRec(4, 2, cmt = "-central"),
    .drRec(12, 2),
    .drObs(2, 6, 11, 13, 20)
  )
  .drAll(e, "central(0)=7", .drP2)
})

test_that("the dose sensitivities do not depend on the second derivatives read beside them", {
  .drSkip()
  mods <- c("f(central)=0.7*exp(tF)", "alag(central)=tL")
  p <- c(.drP2, tF = 0, tL = 0.9)
  for (r in list(.drRec(4, 5, 20), .drRec(4, 6, 0.5))) {
    .drAll(.drEv(.drDose(0), r, .drObs(1, 5.5, 8)), mods, p)
    .drAll(.drEv(.drDose(0, 100, 30), r, .drObs(1, 5.5, 8)), mods, p)
  }
})

test_that("a record that a steady-state dose cancels changes no derivative", {
  .drSkip("compOff")
  off <- .drRec(9, 2, cmt = "-central")
  for (ss in 1:3) {
    for (rate in c(0, 25)) {
      .drAll(.drEv(off, .drDose(9, 50, rate, ss, 6), .drObs(10, 12)), "alag(central)=tL", c(.drP2, tL = 0.3))
    }
  }
})

test_that("two steady states as the first two records", {
  .drSkip()
  # one, with the stop of its infusion as the second record
  for (ss in 1:2) {
    .drAll(.drEv(.drDose(0, 50, 25, ss, 6), .drObs(3, 8)), NULL, .drP2)
    .drAll(.drEv(.drDose(0, 50, 25, ss, 6), .drDose(4, 80, ss = 1, ii = 6), .drObs(3, 8)), NULL, .drP2)
  }
  for (rate in c(0, 25)) {
    .drAll(.drEv(.drDose(0, 50, rate, 2, 6), .drDose(0, 100, 4, 1, 6), .drObs(1, 8)), NULL, .drP2)
    .drAll(.drEv(.drDose(0, 50, rate, 1, 6), .drDose(0, 100, 4, 2, 6), .drObs(1, 8)), NULL, .drP2)
  }
})

test_that("what was dosed before a compartment is turned off does not move with the lag any more", {
  .drSkip("compOff")
  e <- .drEv(.drDose(0), .drRec(4, 2, cmt = "-central"), .drDose(9), .drObs(2, 5, 8, 11, 15))
  .drAll(e, "alag(central)=tL", c(.drP2, tL = 0.9))
})

test_that("the lag reads follow a replace after a parameter changed under the dose", {
  .drSkip()
  e <- .drEv(.drDose(0), .drRec(5, 5, 30), .drObs(1, 3, 6.5, 9, 14))
  e$WT <- c(1, 1.3, 0.8, 1.2, 0.7, 1.1, 0.9)
  p <- c(TCL = 0.4, v = 3, tL = 0.7)
  l <- c("cl=TCL*WT", paste0("cp=", .drLin(-1, -1)), "alag(central)=tL")
  m <- .rx("rxode2")(paste(c(l, paste0("d3=", .drLin(-3, -3)), paste0("d9=", .drLin(-9, 7))), collapse = "\n"))
  o <- .rx("rxode2")("cl=TCL*WT\nd/dt(central)=-cl/v*central\ncp=central/v\nalag(central)=tL")
  for (ci in c("locf", "nocb")) {
    cp <- function(d) .drRun(o, replace(p, "tL", 0.7 + d), e, covsInterpolation = ci)$cp
    z <- .drRun(m, p, e, covsInterpolation = ci)
    expect_equal(z$d3, (cp(1e-4) - cp(-1e-4)) / 2e-4, tolerance = 1e-5)
    expect_equal(z$d9, z$d3, tolerance = 1e-8)
  }
})

test_that("the dose reads leave the solve alone where a constant infusion meets another dose", {
  .drSkip()
  # rxode2 turns the constant infusion off again by the compartment it is at, which a look-up of a record's time moves
  l <- function(w1, w2) sprintf("linCmtB(rx__PTR__, t, 0, 1, 1, %d, %d, 1, cl, v, 0, 0, 0, 0, ka)", w1, w2)
  m <- .rx("rxode2")(paste(c(paste0("cp=", l(-1, -1)), "f(central)=0.7", paste0("s=", l(-16, 39))), collapse = "\n"))
  o <- .rx("rxode2")("d/dt(depot)=-ka*depot\nd/dt(central)=ka*depot-cl/v*central\ncp=central/v\nf(central)=0.7")
  p <- c(cl = 0.4, v = 3, ka = 0.12)
  e <- .drEv(.drRec(0, 1, 0, 4, 1, cmt = "depot"), .drDose(0, 100, 25), .drObs(3, 10, 30))
  expect_equal(.drRun(m, p, e)$cp, .drRun(o, p, e)$cp, tolerance = 1e-6)
})

test_that("second derivatives beside an ODE at an added steady-state infusion stay inside the solved rows", {
  .drSkip()
  # an earlier version wrote outside them, which ended R after some solves
  l <- function(w1, w2) sprintf("linCmtB(rx__PTR__, t, 0, 2, 1, %d, %d, 1, cl, v, q, vp, 0, 0, ka)", w1, w2)
  m <- .rx("rxode2")(paste(
    c(paste0("cp=", l(-1, -1)), paste0("g=", l(-2, 0)), paste0("h=", l(-21, 0)), "d/dt(eff)=cp-eff"),
    collapse = "\n"
  ))
  p <- c(cl = 0.47, v = 2.2, q = 0.5, vp = 1.4, ka = 1.3)
  e <- .drEv(.drRec(9, 1, 50, 4, 2, 6, "depot"), .drRec(9, 1, 170), .drObs(21))
  run <- function(d) .drRun(m, replace(p, "cl", 0.47 + d), e, ssAtol = 1e-13, ssRtol = 1e-13)
  for (i in 1:10) {
    z <- run(0)
  }
  expect_equal(z$h, (run(1e-4)$g - run(-1e-4)$g) / 2e-4, tolerance = 1e-5)
})
