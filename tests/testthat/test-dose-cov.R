# The derivatives of a dose by its parameters where a covariate changes between its record and its arrival, its stop, or
# (a modeled infusion) the records that read rate() or dur() again (#86).  Random schedules against central differences
# of the same model written as an ODE.

test_that("a dose that lands on a row with another covariate has the derivative of its own", {
  .covSkip()
  # the covariate of alag() steps inside the second dose's lag window, 6 to 6.8
  e <- data.frame(time = c(0, 1, 5, 6, 6.3, 9), evid = c(1, 0, 0, 1, 0, 0), amt = c(100, 0, 0, 100, 0, 0))
  e$WT <- c(1, 1, 1, 1, 2, 2)
  e$cmt <- "central"
  expect_equal(.covNa(e, 1L), 0)
})

test_that("random boluses and fixed infusions with a covariate on f() and alag() are read everywhere", {
  .covSkip()
  set.seed(86)
  expect_equal(.covNa(.covRandom(0), 0:1), 0)
  expect_equal(.covNa(.covRandom(20), 0:1), 0)
  expect_equal(.covNa(.covRandom(20), 1L), 0)
})

test_that("a weight that is not given where the parameter is read leaves the reads NA, not wrong", {
  .covSkip()
  # b1 on a line that also solves, which f(), alag(), rate() and dur() do not run, in every record or in some
  w <- function(a, der) sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, -37, %d, 1, cl, v, %s, 0, 0, 0, 0.0)", -17 - a, der)
  r <- function(w1, w2) sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, 0, 0, 0, 0, 0.0)", w1, w2)
  cmd <- "alag(central)=exp(t1+b1*WT)"
  w0 <- w(0, "exp(t1+b1*WT)")
  w1 <- w(1, "exp(t1+b1*WT)*WT")
  cp <- paste0("cp=", r(-1, -1))
  s <- sprintf("s%d=%s", 1:2, r(-16, c(135, 143)))
  e <- data.frame(id = 1, time = c(0, 0.2, 1, 4), evid = c(1, 0, 0, 0), amt = c(100, 0, 0, 0), cmt = "central")
  e$WT <- c(1, 0.4, 0.4, 1.3)
  part <- .rx("rxode2")(paste(c(cmd, paste0("a=", w0), paste0("cpb=", w1, "*0+", r(-1, -1)), cp, s), collapse = "\n"))
  z <- .drRun(part, .covPar, e, addDosing = FALSE)
  expect_true(all(is.na(z$s1[-1]) & is.na(z$s2[-1])))
  some <- paste0("if (WT>0.5) {\ncpb=", w1, "*0+", r(-1, -1), "\n} else {\nb=", w1, "\n}")
  some <- .rx("rxode2")(paste(c(cmd, paste0("a=", w0), some, cp, s), collapse = "\n"))
  z <- .drRun(some, .covPar, e, addDosing = FALSE)
  expect_true(all(is.na(z$s1[-1]) & is.na(z$s2[-1])))
  # both on one line
  one <- .rx("rxode2")(paste(c(cmd, paste0("a=", w0, "+", w1), cp, s), collapse = "\n"))
  two <- .rx("rxode2")(paste(c(cmd, paste0("a=", w0), paste0("b=", w1), cp, s), collapse = "\n"))
  z <- .drRun(one, .covPar, e, addDosing = FALSE)
  expect_false(anyNA(z$s2))
  expect_equal(z[c("s1", "s2")], .drRun(two, .covPar, e, addDosing = FALSE)[c("s1", "s2")])
})

test_that("a lagged steady state tied with a dose of another covariate: right or NA", {
  .covSkip()
  # .covNa() compares what is not NA
  p <- replace(.covPar, c("t1", "b1"), c(-0.7, 0.5))
  e <- data.frame(id = 1, time = c(5, 5, 5, 8), evid = c(1, 0, 1, 0), amt = c(20, 0, 50, 0), rate = 0)
  e[c("ss", "ii", "cmt", "WT")] <- list(c(0, 0, 1, 0), c(0, 0, 12, 0), "central", c(1, 1.3, 0.7, 0.7))
  .covNa(e, 1L, par = p)
  d <- data.frame(id = 1, time = c(7, 16, 18, 18, 18), evid = c(1, 0, 4, 0, 1), amt = c(50, 0, 20, 0, 50))
  d$dur <- c(7, 0, 3, 0, 1.5)
  d[c("ss", "ii", "cmt")] <- list(c(0, 0, 0, 0, 2), c(0, 0, 0, 0, 12), "central")
  d$WT <- c(1.3, 0.7, 1, 1.3, 0.7)
  .covNa(d, 1L, par = p, covsInterpolation = "nocb")
  # the steady state has the alag() of its record, but the rate() or dur() of its arrival
  for (kind in 2:3) {
    for (first in c(TRUE, FALSE)) {
      z <- data.frame(id = 1, time = c(18, 18, 18.431, 19.3, 23), evid = c(1, 1, 0, 0, 0), amt = c(20, 20, 0, 0, 0))
      z$rate <- (1 - kind) * z$evid
      z[c("ss", "ii", "cmt", "WT")] <- list(c(1, 0, 0, 0, 0), c(12, 0, 0, 0, 0), "central", c(1.3, 1, 0.7, 0.7, 0.7))
      if (!first) {
        z[1:2, ] <- z[2:1, ]
      }
      for (cov in c("locf", "nocb")) {
        .covNa(z, c(1L, kind), covsInterpolation = cov)
      }
    }
  }
})

test_that("the stop of a fixed rate is timed by its start beside an f() without weights", {
  .covSkip()
  e <- data.frame(id = 1, time = c(12, 12.17, 20, 26.897), evid = c(1, 0, 0, 0), amt = c(50, 0, 0, 0))
  e$rate <- c(35, 0, 0, 0)
  e[c("cmt", "WT")] <- list("central", c(1, 0.7, 0.7, 0.7))
  for (more in list(NULL, "f(central)=0.7", "f(central)=1")) {
    expect_equal(.covNa(e, 1L, more = more), 0)
  }
})

test_that("an infusion that starts as another one stops has the f() of its own record", {
  .covSkip()
  cmd <- "f(depot)=exp(t0+b0*WT)\nalag(central)=exp(-0.4+0.4*WT)"
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 1, %d, %d, 1, cl, v, %s, 0, 0, 0, 0.6)", w1, w2, v)
  }
  # alag() of central and f() of the depot; t0 and b0 are the directions 0 and 1
  w <- c(call(-37, -1, "exp(t0+b0*WT)"), call(-37, -2, "exp(t0+b0*WT)*WT"), call(-37, -81))
  m <- c(
    cmd,
    sprintf("w%d=%s", 1:3, w),
    paste0("cp=", call(-1, -1)),
    sprintf("s%d=%s", 1:2, c(call(-16, 135), call(-16, 143)))
  )
  lin <- .rx("rxode2")(paste(m, collapse = "\n"))
  ode <- .rx("rxode2")(paste(
    c("d/dt(depot)=-0.6*depot", "d/dt(central)=0.6*depot-cl/v*central", "cp=central/v", cmd),
    collapse = "\n"
  ))
  # with nocb the first one has a lag of 1 h: it stops at 16
  e <- data.frame(time = c(14, 16, 21.229), evid = c(1, 1, 0), amt = c(20, 50, 0), rate = c(20, 20, 0))
  e$cmt <- c("central", "depot", "central")
  e$WT <- c(1, 1.3, 0.4)
  p <- c(cl = 0.4, v = 3, t0 = -0.1, b0 = 0.2)
  z <- .drRun(lin, p, e, addDosing = FALSE, covsInterpolation = "nocb")
  for (i in 1:2) {
    n <- c("t0", "b0")[i]
    cp <- function(d) .drRun(ode, replace(p, n, p[[n]] + d), e, addDosing = FALSE, covsInterpolation = "nocb")$cp
    expect_equal(z[[paste0("s", i)]], (cp(1e-4) - cp(-1e-4)) / 2e-4, tolerance = 1e-5)
  }
})

test_that("a lagged ss = 2 that ends a running infusion is right or NA", {
  .covSkip()
  e <- data.frame(id = 1, time = c(17, 17, 18.26, 20, 24), evid = c(1, 1, 0, 0, 0), amt = c(20, 20, 0, 0, 0))
  e$rate <- c(35, 20, 0, 0, 0)
  e[c("ss", "ii", "cmt")] <- list(c(0, 2, 0, 0, 0), c(0, 12, 0, 0, 0), "central")
  e$WT <- c(0.7, 1.3, 1, 1, 1)
  p <- replace(.covPar, c("t1", "b1"), c(-0.4, 0.4))
  for (at in c(FALSE, TRUE)) {
    .covNa(e, 1L, par = p, ssAtDoseTime = at)
  }
  # no infusion is running
  e$rate[1] <- 0
  expect_equal(.covNa(e, 1L, par = p, ssAtDoseTime = FALSE), 0)
})

test_that("a lagged steady-state infusion tied with one of its rate but another length: right or NA", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0.5, 1, 2, 2, 2, 9), evid = c(1, 0, 1, 1, 0, 0), amt = c(50, 0, 50, 30, 0, 0))
  e[c("rate", "ss", "ii")] <- list(c(20, 0, 20, 20, 0, 0), c(0, 0, 0, 2, 0, 0), c(0, 0, 0, 12, 0, 0))
  e$cmt <- "central"
  e$WT <- c(0, rep(0.5, 5))
  p <- replace(.covPar, c("t1", "b1"), c(-0.3, 0.4))
  .covNa(e, 1L, par = p)
  .covNa(e, 0:1, par = p)
})

test_that("an evid = 2 row tied with steady states is right or NA", {
  .covSkip()
  e <- data.frame(id = 1, time = c(1, 1.5, 2, 2, 2, 20), evid = c(1, 0, 1, 1, 2, 0), amt = c(40, 0, 40, 40, 0, 0))
  e[c("rate", "ss", "ii")] <- list(c(20, 0, 20, 20, 0, 0), c(0, 0, 2, 1, 0, 0), c(0, 0, 12, 12, 0, 0))
  e$cmt <- "central"
  e$WT <- c(0.5, 0, 0.5, 0, 0, 0)
  .covNa(e, 1L, par = replace(.covPar, c("t1", "b1"), c(-0.3, 0.4)))
})
