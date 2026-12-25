# The eta-space carry (linCmtB() which1 = -30 .. -38) beside dosing records that the stand-in solver of
# test-etaCarry.R does not have, against differences of the same model written as ODEs: one eta on every parameter.

.erModels <- function(nc, oral, eF) {
  l <- function(w1, w2, p = c("0,0,0,0", "q,vp,0,0")[nc]) {
    sprintf(
      "linCmtB(rx__PTR__, t, 0, %d, %d, %d, %d, 1, cl, v, %s, %s)",
      nc,
      oral,
      w1,
      w2,
      p,
      if (oral) "ka" else "0.0"
    )
  }
  # d/d(eta) and d2/d(eta)2 of x = tv * exp(b * eta): b x and b^2 x
  slot <- c(cl = 0, v = 1, ka = 2 * nc)[c("cl", "v", if (oral) "ka")]
  b <- c(cl = "1", v = "0.3", ka = "-0.5")
  put <- c(
    vapply(names(slot), function(n) paste0("g", n, "=", l(-30, slot[n] * 16, sprintf("%s*%s,0,0,0", b[n], n))), ""),
    vapply(names(slot), function(n) paste0("h", n, "=", l(-31, slot[n] * 256, sprintf("(%s)^2*%s,0,0,0", b[n], n))), "")
  )
  pre <- c("cl=0.37*exp(e)", "v=2.7*exp(0.3*e)", if (oral) "ka=1.2*exp(-0.5*e)")
  f <- if (eF) sprintf("f(%s)=exp(0.5*e)", if (oral) "depot" else "central")
  if (eF) {
    put <- c(put, paste0("gf=", l(-37, 0, "0.5*exp(0.5*e),0,0,0")), paste0("hf=", l(-38, 0, "0.25*exp(0.5*e),0,0,0")))
  }
  per <- if (nc == 2) c("-q/v*central+q/vp*per", "\nd/dt(per)=q/v*central-q/vp*per") else c("", "")
  ode <- c(
    if (oral) "d/dt(depot)=-ka*depot",
    paste0("d/dt(central)=", if (oral) "ka*depot", "-cl/v*central", per[1L], per[2L]),
    "cp=central/v"
  )
  read <- c(paste0("c1=", l(-33, 0)), paste0("c2=", l(-34, 0)))
  list(
    lin = rxode2::rxode2(paste(
      c(pre, paste0("cp=", l(-1, -1)), f, put, paste0("a=", l(-32, 0)), read),
      collapse = "\n"
    )),
    ode = rxode2::rxode2(paste(c(pre, ode, f), collapse = "\n"))
  )
}

.erExpect <- function(e, nc, oral, eF = FALSE) {
  m <- .erModels(nc, oral, eF)
  p <- c(q = 0.4, vp = 3, e = 0.1)
  z <- .erRun(m$lin, p, e)
  h <- 1e-3
  f <- lapply(-2:2 * h, function(d) .erRun(m$ode, replace(p, "e", p[["e"]] + d), e)$cp)
  sc <- max(abs(f[[3L]]))
  expect_lt(max(abs(z$cp - f[[3L]])) / sc, 1e-6)
  expect_lt(max(abs(z$c1 - (8 * (f[[4L]] - f[[2L]]) - (f[[5L]] - f[[1L]])) / (12 * h))) / sc, 1e-6)
  expect_lt(max(abs(z$c2 - (16 * (f[[4L]] + f[[2L]]) - 30 * f[[3L]] - f[[5L]] - f[[1L]]) / (12 * h^2))) / sc, 1e-4)
}

# needs an rxode2 that keeps a compartment off (as the dose reads do)
.erSkip <- function() {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not("doseSens" %in% .linCmtCapabilities(), "needs an rxode2 with doseSens")
}

# tight steady-state tolerances: mostly the closed form
.erRun <- function(m, p, e) .drRun(m, p, e, ssAtol = 1e-13, ssRtol = 1e-13)
.erRec <- function(time, evid = 0, amt = 0, rate = 0, ss = 0, ii = 0, cmt = "central") {
  data.frame(time = time, evid = evid, amt = amt, rate = rate, ss = ss, ii = ii, cmt = cmt)
}

test_that("the eta carry of a turned-off compartment starts again from nothing", {
  .erSkip()
  e <- rbind(
    .erRec(0, 1, 100),
    .erRec(1),
    .erRec(2, 2, cmt = "-central"),
    .erRec(c(3, 4)),
    .erRec(5, 1, 40),
    .erRec(c(6, 8))
  )
  for (nc in 1:2) {
    .erExpect(e, nc, 0L)
  }
})

test_that("the eta carry follows a steady state while central is off", {
  .erSkip()
  for (ss in 1:2) {
    for (rate in c(0, 40)) {
      e <- rbind(
        .erRec(0, 1, 50, cmt = "depot"),
        .erRec(0.5),
        .erRec(1, 2, cmt = "-central"),
        .erRec(3, 1, 100, rate, ss, 4, "depot"),
        .erRec(c(3.5, 5)),
        .erRec(5, 2, cmt = "central"),
        .erRec(c(6, 9, 20))
      )
      for (nc in 1:2) {
        .erExpect(e, nc, 1L)
      }
    }
  }
})

test_that("the eta carry follows ss = 2 as the first record, with a modeled f()", {
  .erSkip()
  for (oral in 0:1) {
    e <- rbind(.erRec(0, 1, 100, ss = 2, ii = 12, cmt = if (oral) "depot" else "central"), .erRec(c(0, 1, 4, 20)))
    for (nc in 1:2) {
      .erExpect(e, nc, oral, TRUE)
    }
  }
})

# rxode2 iterates first and takes the closed form only when that has not converged: a short half-life beside `ii`
test_that("the eta carry follows a steady state that rxode2 iterated, also one that stopped early", {
  .erSkip()
  h <- 1e-3
  p <- c(q = 2, vp = 3, e = 0.1)
  for (nc in 1:2) {
    for (oral in 0:1) {
      m <- .erModels(nc, oral, FALSE)
      for (ss in 1:2) {
        for (rate in c(0, 20)) {
          cmt <- if (oral) "depot" else "central"
          e <- rbind(
            .erRec(0, 1, 50, cmt = cmt),
            .erRec(1),
            .erRec(5, 1, 100, rate, ss, 60, cmt),
            .erRec(c(6, 9, 14, 30))
          )
          f <- lapply(-2:2 * h, function(d) .erRun(m$ode, replace(p, "e", p[["e"]] + d), e)$cp)
          z <- .drRun(m$lin, p, e) # the default tolerances
          tag <- paste("ncmt", nc, "oral", oral, "ss", ss, "rate", rate)
          d1 <- (8 * (f[[4L]] - f[[2L]]) - (f[[5L]] - f[[1L]])) / (12 * h)
          d2 <- (16 * (f[[4L]] + f[[2L]]) - 30 * f[[3L]] - f[[5L]] - f[[1L]]) / (12 * h^2)
          expect_equal(z$c1, d1, tolerance = 1e-6, info = tag)
          expect_equal(z$c2, d2, tolerance = 1e-4, info = tag)
        }
      }
      # two doses, half-life long beside ii: no steady state
      e <- rbind(.erRec(0, 1, 100, 0, 1, 4, cmt), .erRec(c(1, 3)))
      .stop <- function(d) .drRun(m$lin, replace(p, "e", p[["e"]] + d), e, minSS = 2, maxSS = 2)
      f <- lapply(-2:2 * h, function(d) .stop(d)$cp)
      z <- .stop(0) # the derivatives of the stopped solve
      expect_equal(z$c1, (8 * (f[[4L]] - f[[2L]]) - (f[[5L]] - f[[1L]])) / (12 * h), tolerance = 1e-6)
      expect_equal(z$c2, (16 * (f[[4L]] + f[[2L]]) - 30 * f[[3L]] - f[[5L]] - f[[1L]]) / (12 * h^2), tolerance = 1e-4)
    }
  }
})

# the reset's record is the second one, where ind->solvedIdx is still 0 as at the start of a solve
test_that("a reset as the second record keeps the derivatives of the steady state before it", {
  .erSkip()
  e <- rbind(.erRec(0, 1, 100, ss = 1, ii = 12), .erRec(1, 3), .erRec(2, 1, 50), .erRec(3))
  m <- .erModels(1L, 0L, FALSE)
  # the carry at the record of a dose is that before the dose
  dose <- c(100, 0, 50, 0)
  run <- function(m, d) {
    .drRun(m, c(e = 0.1 + d), e, addDosing = TRUE, ssAtol = 1e-13, ssRtol = 1e-13)
  }
  z <- run(m$lin, 0)
  h <- 1e-3
  f <- lapply(-1:1 * h, function(d) run(m$ode, d)$cp - dose / (2.7 * exp(0.3 * (0.1 + d))))
  expect_equal(z$c1, (f[[3L]] - f[[1L]]) / (2 * h), tolerance = 1e-5)
  expect_equal(z$c2, (f[[3L]] - 2 * f[[2L]] + f[[1L]]) / h^2, tolerance = 1e-4)
})

test_that("the eta carry reads NA where a midpoint covariate moves that only multiplies eta", {
  .erSkip()
  l <- function(w1, w2, p = "0,0,0,0") sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, %s, 0.0)", w1, w2, p)
  lin <- rxode2::rxode2(paste(
    c(
      "cl=0.37*exp(e*WT)\nv=2.7",
      paste0("cp=", l(-1, -1)),
      paste0("g=", l(-30, 0, "WT*cl,0,0,0")),
      paste0("h=", l(-31, 0, "WT*WT*cl,0,0,0")),
      paste0("a=", l(-32, 0)),
      paste0("c1=", l(-33, 0))
    ),
    collapse = "\n"
  ))
  ode <- rxode2::rxode2("cl=0.37*exp(e*WT)\nv=2.7\nd/dt(central)=-cl/v*central\ncp=central/v")
  # at e = 0 every record has the same clearance, and another derivative of it
  for (dose in list(.erRec(0, 1, 100), .erRec(0, 1, 100, 20, ss = 1, ii = 60))) {
    e <- rbind(dose, .erRec(c(2, 4, 8, 20)))
    for (at in c(Inf, 4)) {
      e$WT <- ifelse(e$time >= at, 2, 1)
      run <- function(m, d) {
        .drRun(m, c(e = d), e, ssAtol = 1e-13, ssRtol = 1e-13, maxSS = 5000, covsInterpolation = "midpoint")
      }
      fd <- (run(ode, 1e-4)$cp - run(ode, -1e-4)$cp) / 2e-4
      z <- run(lin, 0)$c1
      still <- e$time[e$evid == 0] < at
      expect_equal(z[still], fd[still], tolerance = 1e-6)
      expect_true(all(is.na(z[!still])))
    }
  }
})

test_that("the eta carry follows replace and multiply records of a compartment with a modeled f()", {
  .erSkip()
  # after the infusion into the other compartment has stopped too, between two observations
  for (oral in 0:1) {
    dosed <- if (oral) "depot" else "central"
    e <- rbind(
      .erRec(0, 1, 100, cmt = dosed),
      .erRec(1),
      .erRec(2, 6, 0.5, cmt = dosed),
      .erRec(3),
      if (oral) .erRec(3, 1, 50, 25),
      .erRec(6),
      .erRec(7, 5, 30, cmt = dosed),
      .erRec(8, 6, 2, cmt = dosed),
      .erRec(c(9, 12))
    )
    for (nc in 1:2) {
      .erExpect(e, nc, oral, TRUE)
    }
  }
})
