# linCmtAdjObs() on the tape of a real solve: the dosing records as rxode2 holds them, against the ODE model
test_that("the host's dosing records: fixed f(), a reset, initial amounts, a compartment off", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not_installed("Rcpp")
  skip_if_not(exists(".rxode2ptrs", envir = asNamespace("rxode2"), inherits = FALSE))
  skip_if_not("rxode2LinCmtAdjArm" %in% names(rxode2::.rxode2ptrs()), "rxode2 without the costate-sweep hook")
  .inc <- function(p) paste0("-I", system.file("include", package = p))
  .old <- Sys.getenv("PKG_CPPFLAGS", unset = NA)
  on.exit(if (is.na(.old)) Sys.unsetenv("PKG_CPPFLAGS") else Sys.setenv(PKG_CPPFLAGS = .old))
  Sys.setenv(PKG_CPPFLAGS = paste(.inc("rxode2"), .inc("lotri"), .inc("RcppArmadillo")))
  Rcpp::sourceCpp(testthat::test_path("adjObsHost.cpp"), env = environment(), verbose = FALSE)

  .lin <- "cp=linCmtB(rx__PTR__, t, 0, 1, 0, -1, -1, 1, cl, v, 0,0,0,0, 0.0)"
  .ode <- "d/dt(central)=-cl/v*central\ncp=central/v"
  .par <- c(cl = 0.37, v = 2.7, LAG = 0.5)
  .obs <- c(0.9, 2.45, 3.1, 4.7, 7.6, 9.1)
  .x <- function(time, evid, amt = 0, cmt = "central") data.frame(time = time, evid = evid, amt = amt, cmt = cmt)
  .solve <- function(mod, par, ev) {
    rxode2::rxSolve(
      mod,
      par[intersect(names(par), mod$params)],
      ev,
      returnType = "data.frame",
      cores = 1,
      addDosing = FALSE,
      atol = 1e-13,
      rtol = 1e-13
    )
  }
  .check <- function(records, extra = NULL, lag = TRUE) {
    .more <- c(extra, if (lag) "alag(central)=LAG")
    .ml <- rxode2::rxode2(paste(c(.lin, .more), collapse = "\n"))
    .mo <- rxode2::rxode2(paste(c(.ode, .more), collapse = "\n"))
    .ev <- do.call(rbind, c(records, lapply(.obs, .x, evid = 0)))
    .ev <- .ev[order(.ev$time), ]
    .prm <- c("cl", "v", if (lag) "LAG")
    # lane 8: alag() of the central compartment
    adjHostArm(
      rxode2::.rxode2ptrs(),
      1L,
      0L,
      .par[c("cl", "v")],
      c(0L, 1L, if (lag) 8L),
      c(0, 0, if (lag) .par[["LAG"]])
    )
    on.exit(adjHostDisarm())
    .solve(.ml, .par, .ev)
    .r <- adjHostDisarm()
    on.exit()
    expect_identical(.r$why, 0L)
    .fd <- vapply(
      .prm,
      function(j) {
        h <- 1e-4 * .par[[j]]
        up <- replace(.par, j, .par[[j]] + h)
        dn <- replace(.par, j, .par[[j]] - h)
        a <- .solve(.mo, up, .ev)
        b <- .solve(.mo, dn, .ev)
        (a$central[a$time %in% .obs] - b$central[b$time %in% .obs]) / (2 * h)
      },
      numeric(length(.obs))
    )
    expect_equal(matrix(.r$g, ncol = length(.prm), byrow = TRUE), unname(.fd), tolerance = 1e-5)
  }
  .bolus <- list(.x(0, 1, 100), .x(5, 1, 60))
  .check(.bolus, "f(central)=0.5")
  .check(c(.bolus, list(.x(3, 6, 1.5))), "f(central)=0.5")
  .check(c(.bolus, list(.x(4, 3))), "central(0)=7")
  .check(.bolus, "central(0)=7")
  .check(c(.bolus, list(.x(3.5, 2, cmt = "-central"))), lag = FALSE)
  .check(c(.bolus, list(.x(3.5, 3))), "central(0)=7", lag = FALSE)
})

test_that("steady state with central switched off: only the depot fills, forward and sweep as the ODE model", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  .inc <- function(p) paste0("-I", system.file("include", package = p))
  .old <- Sys.getenv("PKG_CPPFLAGS", NA)
  on.exit(if (is.na(.old)) Sys.unsetenv("PKG_CPPFLAGS") else Sys.setenv(PKG_CPPFLAGS = .old))
  Sys.setenv(PKG_CPPFLAGS = paste(.inc("rxode2"), .inc("lotri"), .inc("RcppArmadillo")))
  Rcpp::sourceCpp(test_path("adjObsHost.cpp"), env = environment())
  .lin <- "cp=linCmtB(rx__PTR__, t, 0, 1, 1, -1, -1, 1, cl, v, 0, 0, 0, 0, ka)"
  .ode <- "d/dt(depot)=-ka*depot\nd/dt(central)=ka*depot-cl/v*central\ncp=central/v"
  .par <- c(cl = 0.37, v = 2.7, ka = 1.2)
  .obs <- c(3.5, 5, 9, 14, 16, 30)
  .x <- function(time, evid, amt = 0, cmt = "depot", ss = 0, ii = 0, rate = 0) {
    data.frame(time = time, evid = evid, amt = amt, cmt = cmt, ss = ss, ii = ii, rate = rate)
  }
  .solve <- function(mod, par, ev) {
    rxode2::rxSolve(
      mod,
      par[mod$params[mod$params %in% names(par)]],
      ev,
      returnType = "data.frame",
      cores = 1,
      addDosing = FALSE,
      atol = 1e-13,
      rtol = 1e-13
    )
  }
  .ml <- rxode2::rxode2(.lin)
  .mo <- rxode2::rxode2(.ode)
  for (.ss in 1:2) {
    for (.rate in c(0, 40)) {
      .ev <- do.call(
        rbind,
        c(
          list(
            .x(0, 1, 50),
            .x(1, 2, cmt = "-central"),
            .x(3, 1, 100, ss = .ss, ii = 12, rate = .rate),
            .x(15, 2, cmt = "central")
          ),
          lapply(.obs, .x, evid = 0, cmt = "central")
        )
      )
      .ev <- .ev[order(.ev$time), ]
      .info <- paste("ss", .ss, "rate", .rate)
      adjHostArm(rxode2::.rxode2ptrs(), 1L, 1L, .par[c("cl", "v", "ka")], c(0L, 1L, 2L), c(0, 0, 0))
      .l <- .solve(.ml, .par, .ev)
      .r <- adjHostDisarm()
      .o <- .solve(.mo, .par, .ev)
      expect_equal(.l$cp, .o$cp, tolerance = 1e-8, info = .info)
      expect_identical(.r$why, 0L, info = .info)
      .fd <- vapply(
        c("cl", "v", "ka"),
        function(j) {
          h <- 1e-4 * .par[[j]]
          a <- .solve(.mo, replace(.par, j, .par[[j]] + h), .ev)
          b <- .solve(.mo, replace(.par, j, .par[[j]] - h), .ev)
          (a$central[a$time %in% .obs] - b$central[b$time %in% .obs]) / (2 * h)
        },
        numeric(length(.obs))
      )
      expect_equal(matrix(.r$g, ncol = 3, byrow = TRUE), unname(.fd), tolerance = 1e-5, info = .info)
    }
  }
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
  for (.s in 1:2) {
    .check(.ss(.s), "f(central)=-0.5", lag = FALSE)
    .check(.ss(.s), "f(central)=-0.5\nalag(central)=0.8", lag = FALSE)
  }
  # an infusion with a rate of zero
  .zero <- list(.ahRec(0, 1, 40), .ahRec(2.2, 1, 60, rate = -2, ii = 3, ss = 1), .ahRec(5, 1, 30))
  .check(.zero, "f(central)=(t<2)\ndur(central)=1", lag = FALSE)
  .check(.zero, "f(central)=(t<2)\ndur(central)=1\nalag(central)=0.8", lag = FALSE)
  # an infusion that stops between the last observation and a steady-state dose
  .stop <- list(.ahRec(0, 1, 40), .ahRec(7.7, 1, 60, rate = 60), .ahRec(9, 1, 60, ii = 3, ss = 1))
  .check(.stop, "alag(central)=0", lag = FALSE)
  # an infusion longer than the interval, which rxode2 iterates, also with a second steady state added to it
  .long <- .ahRec(2.2, 1, 60, rate = 15, ii = 3, ss = 1)
  .added <- .ahRec(2.2, 1, 60, ii = 3, ss = 2)
  .check(list(.long), "alag(central)=0.8", lag = FALSE)
  .check(list(.long, .added), "alag(central)=0.8", lag = FALSE)
  .check(list(.long, .added), "f(central)=1", lag = FALSE)
})
