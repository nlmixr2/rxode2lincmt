# For the test-dose-cov*.R files

.covSkip <- function() {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not("doseCov" %in% .linCmtCapabilities(), "needs an rxode2 that gives the weights where it reads")
}

.covOde <- function(cmd) paste(c("d/dt(central)=-cl/v*central", "cp=central/v", cmd), collapse = "\n")

# random doses of one kind (rate: 0, a rate, or -1 / -2 for a modeled rate() or dur()) with a covariate that changes at
# any record, a steady state in every third subject
.covSubject <- function(id, rate) {
  .t <- sort(sample(0:20, sample(1:4, 1)))
  .z <- data.frame(time = .t, evid = 1, amt = sample(c(20, 50), length(.t), TRUE), rate = rate, ss = 0, ii = 0)
  if (id %% 3 == 0) {
    .z$ss[1L] <- 1
    .z$ii[1L] <- 12
  }
  .z <- rbind(.z, data.frame(time = round(runif(8, 0, 27), 3), evid = 0, amt = 0, rate = 0, ss = 0, ii = 0))
  .z <- .z[order(.z$time), ]
  cbind(id = id, .z, cmt = "central", WT = sample(c(0.4, 0.7, 1, 1.3), nrow(.z), TRUE))
}

.covRandom <- function(rate, n = 40) do.call(rbind, lapply(seq_len(n), .covSubject, rate = rate))

.covKinds <- c("f", "alag", "rate", "dur")
.covPar <- c(cl = 0.4, v = 3, t0 = -0.1, b0 = 0.2, t1 = -0.7, b1 = 0.5, t2 = 3, b2 = 0.3, t3 = 0.7, b3 = 0.3)

# the linCmtB() model with the dose parameters exp(t<k> + b<k>*WT) of the given kinds, a direction for each t and b
.covLin <- function(kinds, cmd) {
  call <- function(w1, w2, p) sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, %s, 0, 0, 0, 0.0)", w1, w2, p)
  nz <- seq_len(2 * length(kinds))
  k <- rep(kinds, each = 2)
  der <- paste0("exp(t", k, "+b", k, "*WT)", rep(c("", "*WT"), length(kinds)))
  paste(
    c(
      paste0("cp=", call(-1, -1, "0")),
      cmd,
      sprintf("w%d=%s", nz, call(-37, -1 - (k * 16 + nz - 1), der)),
      sprintf("s%d=%s", nz, call(-16, (15 + nz) * 8 + 7, "0"))
    ),
    collapse = "\n"
  )
}

# The reads of the events e against central differences of the ODE model; the share of the rows that read NA
# more: a further line of the model, with no derivative
.covNa <- function(e, kinds, ..., par = .covPar, more = NULL) {
  cmd <- sprintf("%s(central)=exp(t%d+b%d*WT)", .covKinds[kinds + 1L], kinds, kinds)
  cmd <- c(more, cmd)
  lm <- .rx("rxode2")(.covLin(kinds, cmd))
  om <- .rx("rxode2")(.covOde(cmd))
  z <- .drRun(lm, par, e, addDosing = FALSE, ...)
  cp <- function(n, d) .drRun(om, replace(par, n, par[[n]] + d), e, addDosing = FALSE, ...)$cp
  expect_equal(z$cp, cp("cl", 0), tolerance = 1e-7)
  drv <- paste0(c("t", "b"), rep(kinds, each = 2))
  na <- rep(FALSE, nrow(z))
  for (i in seq_along(drv)) {
    fd <- vapply(c(1e-4, 3e-5), function(h) (cp(drv[i], h) - cp(drv[i], -h)) / (2 * h), z$cp)
    s <- z[[paste0("s", i)]]
    # not where the difference steps over a kink (a dose or stop at an observation)
    ok <- abs(fd[, 1] - fd[, 2]) < 1e-5 * (0.1 + abs(fd[, 1])) & !is.na(s)
    expect_lt(max(0, abs(s - fd[, 2])[ok] / (0.1 + abs(fd[ok, 2]))), 1e-4)
    na <- na | is.na(s)
  }
  mean(na)
}

# The linCmtB() and ODE models of a clearance cl0 * `cov` with one dose parameter: `par` its line's left side, `kind` as
# in .covLin(), `value` its expression, the direction the derivative by its log.
.covClear <- function(par, kind, value, cov) {
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl0*%s, v, %s, 0, 0, 0, 0.0)", w1, w2, cov, v)
  }
  cmd <- paste0(par, "=", value)
  weight <- paste0("w1=", call(-37, -1 - 16 * kind, value))
  lin <- c(cmd, weight, paste0("cp=", call(-1, -1)), paste0("s1=", call(-16, 135)))
  ode <- c(paste0("d/dt(central)=-cl0*", cov, "/v*central"), "cp=central/v", cmd)
  lapply(list(lin = lin, ode = ode), function(m) .rx("rxode2")(paste(m, collapse = "\n")))
}

# The derivative by `n` that the models m of .covClear() give for the events e, and its central difference
.covClearRead <- function(m, p, n, e, ...) {
  e$cmt <- "central"
  cp <- function(d) .drRun(m$ode, replace(p, n, p[[n]] + d), e, addDosing = FALSE, ...)$cp
  z <- .drRun(m$lin, p, e, addDosing = FALSE, ...)
  data.frame(time = z$time, s = z$s1, fd = (cp(1e-4) - cp(-1e-4)) / 2e-4)
}
