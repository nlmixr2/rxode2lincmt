# linCmtAdjObs() on the tape of a real solve against the ODE model: the check of a list of records (.ahRec()), or a skip
# without rxode2 and its hook
.ahRec <- function(time, evid, amt = 0, cmt = "central", rate = 0, ii = 0, ss = 0) {
  data.frame(time = time, evid = evid, amt = amt, cmt = cmt, rate = rate, ii = ii, ss = ss)
}

.ahChecker <- function() {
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
  .solve <- function(mod, par, ev) {
    rxode2::rxSolve(
      mod,
      par[intersect(names(par), mod$params)],
      ev,
      returnType = "data.frame",
      cores = 1,
      addDosing = FALSE,
      atol = 1e-13,
      rtol = 1e-13,
      ssAtol = 1e-13,
      ssRtol = 1e-13,
      maxSS = 5000
    )
  }
  .models <- new.env()
  .model <- function(lines) {
    k <- paste(lines, collapse = "\n")
    if (!exists(k, envir = .models, inherits = FALSE)) {
      assign(k, rxode2::rxode2(k), envir = .models)
    }
    get(k, envir = .models)
  }
  .check <- function(records, extra = NULL, lag = TRUE, why = 0L) {
    .more <- c(extra, if (lag) "alag(central)=LAG")
    .ml <- .model(c(.lin, .more))
    .mo <- .model(c(.ode, .more))
    .ev <- do.call(rbind, c(records, lapply(.obs, .ahRec, evid = 0)))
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
    expect_identical(.r$why, why)
    if (why != 0L) {
      return(invisible())
    }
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
  .check
}
