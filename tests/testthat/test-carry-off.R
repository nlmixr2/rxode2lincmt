# The first-order eta carry (linCmtB() which1 = -5 / -6 / -7) beside turned-off compartments, the way a model
# with a time-varying parameter uses it, against differences of the same model written as ODEs.

test_that("the carry empties and holds a turned-off compartment", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not("compOff" %in% .linCmtCapabilities(), "needs an rxode2 that tells which compartments are off")
  l <- function(w1, w2, x = 0, p = "cl, v") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 1, %d, %d, 1, %s, %s, 0, 0, 0, ka)", w1, w2, p, x)
  }
  pre <- "cl = 0.37*exp(e)*WT\nv = 2.7\nka = 1.2"
  lin <- .rx("rxode2")(paste(
    c(
      pre,
      paste0("cp = ", l(-1, -1)),
      paste0("adv = ", l(-5, 0)),
      # which2 = row + 2 * pair; pair 0: the sensitivity, pair 1: the part of the closed form's Jacobian seen
      sprintf("j%d = %s", 0:1, c(l(0, 0, p = "0, 0"), l(1, 0, p = "0, 0"))),
      sprintf("p%d = %s", 0:1, c(l(-6, 2, p = "0, 0"), l(-6, 3, p = "0, 0"))),
      sprintf("s%d = %s", 0:1, c(l(-7, 0, "cl*(j0 - p0)", "0, 0"), l(-7, 1, "cl*(j1 - p1)", "0, 0"))),
      sprintf("u%d = %s", 0:1, c(l(-7, 2, "j0 - p0", "0, 0"), l(-7, 3, "j1 - p1", "0, 0"))),
      "d = s1/v"
    ),
    collapse = "\n"
  ))
  ode <- .rx("rxode2")(paste(
    c(pre, "d/dt(depot) = -ka*depot", "d/dt(central) = ka*depot - cl/v*central", "cp = central/v"),
    collapse = "\n"
  ))
  rec <- function(time, evid = 0, amt = 0, cmt = "central") {
    data.frame(time = time, evid = evid, amt = amt, cmt = cmt)
  }
  off <- function(time, cmt) rec(time, 2, cmt = paste0("-", cmt))
  obs <- c(1, 3, 4, 6, 7, 9)
  cases <- list(
    central = rbind(rec(0, 1, 100, "depot"), off(2, "central"), rec(5, 1, 40), rec(obs)),
    centralStaysOff = rbind(rec(0, 1, 100), off(2, "central"), rec(obs)),
    depot = rbind(rec(0, 1, 100, "depot"), off(2, "depot"), rec(5, 1, 40), rec(obs)),
    both = rbind(rec(0, 1, 100, "depot"), off(2, "depot"), off(3.5, "central"), rec(5, 1, 40), rec(8, 2), rec(obs))
  )
  for (n in names(cases)) {
    e <- cases[[n]][order(cases[[n]]$time), ]
    e$WT <- seq(0.7, 1.4, length.out = nrow(e))
    run <- function(m, eta) {
      .rx("rxSolve")(
        m,
        c(e = eta),
        e,
        returnType = "data.frame",
        covsInterpolation = "nocb",
        addDosing = TRUE,
        atol = 1e-12,
        rtol = 1e-12,
        cores = 1L
      )
    }
    h <- 1e-4
    fd <- (run(ode, 0.2 + h)$cp - run(ode, 0.2 - h)$cp) / (2 * h)
    z <- run(lin, 0.2)
    expect_equal(z$cp, run(ode, 0.2)$cp, tolerance = 1e-6, info = n)
    expect_equal(z$d, fd, tolerance = 1e-5, info = n)
  }
})

test_that("a steady state leaves a turned-off central compartment with its initial amount", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not("compOff" %in% .linCmtCapabilities(), "needs an rxode2 that tells which compartments are off")
  pre <- "k = 0.1\nv = 3\nka = 0.5\ncentral(0) = 7"
  lin <- .rx("rxode2")(paste(c(pre, "cp = linCmt()"), collapse = "\n"))
  ode <- .rx("rxode2")(paste(
    c(pre, "d/dt(depot) = -ka*depot", "d/dt(central) = ka*depot - k*central", "cp = central/v"),
    collapse = "\n"
  ))
  rec <- function(time, evid = 0, amt = 0, rate = 0, ss = 0, ii = 0, cmt = "central") {
    data.frame(time = time, evid = evid, amt = amt, rate = rate, ss = ss, ii = ii, cmt = cmt)
  }
  doses <- list(
    bolus = rec(10, 1, 100, ss = 1, ii = 6, cmt = "depot"),
    added = rec(10, 1, 100, ss = 2, ii = 6, cmt = "depot"),
    infusion = rec(10, 1, 100, 50, 1, 6, "depot"),
    constant = rec(10, 1, 0, 20, 1, 0, "depot")
  )
  for (n in names(doses)) {
    e <- rbind(rec(5, 2, cmt = "-central"), doses[[n]], rec(c(7, 10.5, 11, 17, 22, 30)), rec(20, 2))
    run <- function(m) {
      .rx("rxSolve")(
        m,
        e[order(e$time), ],
        returnType = "data.frame",
        atol = 1e-12,
        rtol = 1e-12,
        ssAtol = 1e-12,
        ssRtol = 1e-12,
        cores = 1L
      )$cp
    }
    expect_equal(run(lin), run(ode), tolerance = 1e-6, info = n)
  }
})
