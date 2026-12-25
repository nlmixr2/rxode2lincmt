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
  .par <- c(cl = 0.37, v = 2.7, LAG = 0.5, F = 0.74, RATE = 21, DUR = 2.3)
  # the dose parameters of the central compartment: their lanes and lines of the model
  .lane <- c(F = 7L, LAG = 8L, RATE = 9L, DUR = 10L)
  .line <- c(F = "f(central)=F", LAG = "alag(central)=LAG", RATE = "rate(central)=RATE", DUR = "dur(central)=DUR")
  .obs <- c(0.9, 2.45, 3.1, 4.7, 7.6, 9.1)
  .solve <- function(mod, par, ev, maxSS = 5000) {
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
      minSS = min(10, maxSS),
      maxSS = maxSS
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
  # dose: the estimated dose parameters, with the values par; the second derivatives (their sum over the observations)
  # against differences of the first
  .check <- function(records, extra = NULL, lag = TRUE, why = 0L, dose = if (lag) "LAG", par = NULL, maxSS = 5000) {
    .p <- replace(.par, names(par), par)
    .ml <- .model(c(.lin, extra, .line[dose]))
    .mo <- .model(c(.ode, extra, .line[dose]))
    .ev <- do.call(rbind, c(records, lapply(.obs, .ahRec, evid = 0)))
    .ev <- .ev[order(.ev$time), ]
    .prm <- c("cl", "v", dose)
    .sweep <- function(p) {
      adjHostArm(rxode2::.rxode2ptrs(), 1L, 0L, p[c("cl", "v")], c(0L, 1L, .lane[dose]), c(0, 0, p[dose]))
      on.exit(adjHostDisarm())
      .solve(.ml, p, .ev, maxSS)
      .r <- adjHostDisarm()
      on.exit()
      .r$g <- matrix(.r$g, ncol = length(.prm), byrow = TRUE)
      .r
    }
    .r <- .sweep(.p)
    expect_identical(.r$why, why)
    if (why != 0L) {
      return(invisible())
    }
    .amounts <- function(p) {
      .s <- .solve(.mo, p, .ev, maxSS)
      .s$central[.s$time %in% .obs]
    }
    .diff <- function(f) {
      vapply(
        .prm,
        function(j) {
          h <- 1e-4 * .p[[j]]
          (f(replace(.p, j, .p[[j]] + h)) - f(replace(.p, j, .p[[j]] - h))) / (2 * h)
        },
        f(.p)
      )
    }
    expect_equal(.r$g, unname(.diff(.amounts)), tolerance = 1e-5)
    expect_equal(matrix(.r$H, length(.prm)), unname(.diff(function(p) colSums(.sweep(p)$g))), tolerance = 1e-5)
  }
  .check
}
