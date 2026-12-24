# Solves one subject several times in one set-up, as a fit does (rxSolve() starts from new structures each time):
# `m` an rxode2 model, `ps` a list of parameter vectors, `e` its events; the observation rows of every solve.
# Compiles fixtures/solveTwice.cpp once per session.
.twEnv <- new.env(parent = emptyenv())

.twSkip <- function() {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  if (is.null(.twEnv$solve)) {
    .ok <- tryCatch(
      {
        .old <- Sys.getenv("PKG_CXXFLAGS")
        on.exit(Sys.setenv(PKG_CXXFLAGS = .old))
        Sys.setenv(PKG_CXXFLAGS = paste0(.old, " -I'", system.file("include", package = "rxode2"), "'"))
        Rcpp::sourceCpp(test_path("fixtures", "solveTwice.cpp"), env = .twEnv)
        .twEnv$lcTwiceIni(rxode2::.rxode2ptrs())
        TRUE
      },
      error = function(e) FALSE
    )
    skip_if_not(.ok, "the solver loop could not be compiled")
    .twEnv$solve <- .twEnv$lcTwiceSolve
  }
}

.twRun <- function(m, ps, e, ...) {
  .mv <- rxode2::rxModelVars(m)
  .nm <- intersect(.mv$params, names(ps[[1L]]))
  .ctl <- rxode2::rxControl(returnType = "data.frame", cores = 1L, atol = 1e-12, rtol = 1e-12, ...)
  rxode2::rxDynLoad(m)
  suppressWarnings(utils::getFromNamespace("rxSolve_", "rxode2")(m, .ctl, NULL, NULL, ps[[1L]][.nm], e, NULL, 1L))
  on.exit(rxode2::rxSolveFree())
  .par <- do.call(rbind, lapply(ps, `[`, .nm))
  lapply(.twEnv$solve(.mv$trans, .par, match(.nm, .mv$params) - 1L, length(.mv$lhs)), function(z) {
    colnames(z) <- c("evid", "time", .mv$lhs)
    as.data.frame(z[z[, 1L] == 0, , drop = FALSE])
  })
}

# One rxSolve() at tight tolerances with the parameters the model has.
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
