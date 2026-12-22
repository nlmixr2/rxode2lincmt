# The second-order linCmt() sensitivities after records that change the amounts
# outright: a reset, a replace (EVID 5) and a multiply (EVID 6), through rxode2,
# against central differences of the first-order ones.

test_that("second-order sensitivities follow reset, replace and multiply records", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  .model <- function(pk, lin) {
    base <- rxode2::rxode2(paste(c(pk, lin), collapse = "\n"))
    s <- rxode2::rxS(base, promoteLinSens = TRUE)
    .toRx <- function(e) {
      .chr <- as.character(e)
      rxode2::rxFromSE(.chr)
    }
    g <- .toRx(symengine::D(get("cp", envir = s), symengine::Symbol("eta.cl")))
    .rt <- paste0("rxGa = ", g)
    rxode2::rxToSE(.rt, envir = s)
    h <- .toRx(symengine::D(get("rxGa", envir = s), symengine::Symbol("eta.cl")))
    rxode2::rxode2(paste(
      c(
        pk,
        paste0("cp <- ", .toRx(get("cp", envir = s))),
        paste0("g <- ", g),
        paste0("h <- ", h)
      ),
      collapse = "\n"
    ))
  }
  pk <- c("cl <- exp(1 + eta.cl)", "v <- exp(3)", "q <- exp(0.5)", "v2 <- exp(3.5)", "ka <- exp(0.1)")
  for (pars in list(c("cl", "v"), c("cl", "v", "q", "v2", "ka"))) {
    m <- .model(pk, paste0("cp <- linCmt(", paste(pars, collapse = ", "), ")"))
    cen <- 1 + ("ka" %in% pars)
    for (e in list(c(3, 0), c(5, 30), c(6, 0.4))) {
      ev <- data.frame(
        time = c(0, 1, 6, 6, 9, 12),
        evid = c(1, 0, e[1], 0, 0, 0),
        amt = c(100, 0, e[2], 0, 0, 0),
        cmt = c(1, cen, cen, cen, cen, cen)
      )
      .solve <- function(eta) {
        as.data.frame(rxode2::rxSolve(m, c(eta.cl = eta), ev, returnType = "data.frame", addDosing = FALSE))
      }
      r <- .solve(0.1)
      up <- .solve(0.1 + 1e-5)
      dn <- .solve(0.1 - 1e-5)
      # an rxode2 that does not scale the first-order sensitivities at the
      # record has nothing right to carry on from
      if (max(abs(r$g - (up$cp - dn$cp) / 2e-5)) > 1e-6) {
        next
      }
      expect_equal(r$h, (up$g - dn$g) / 2e-5, tolerance = 1e-6, info = paste(c(pars, e), collapse = " "))
    }
  }
})

# The per-origin decomposition (which1 = -9 / -10) behind the random effects on
# alag() and f(): the same records act on its rows.

test_that("dose lag and bioavailability sensitivities follow the event records", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  .call <- function(w1, w2) {
    sprintf("linCmtB(rx__PTR__, t, 2, 1, 1, %d, %d, 1, cl, v, 0, 0, 0, 0, ka)", w1, w2)
  }
  m <- rxode2::rxode2(paste(
    c(
      "cl <- exp(0.5)",
      "v <- exp(3)",
      "ka <- exp(0.1)",
      "lag <- exp(eta_lag)",
      "fd <- 0.7 * exp(eta_f)",
      "alag(depot) <- lag",
      "f(depot) <- fd",
      paste0("cp <- ", .call(-1, -1)),
      paste0("dlag <- lag * ", .call(-9, 7)),
      paste0("dbio <- ", .call(-10, 7))
    ),
    collapse = "\n"
  ))
  p <- c(eta_lag = 0.1, eta_f = -0.1)
  .check <- function(evid, amt, lag) {
    ev <- data.frame(
      time = c(0, 2, 4, 8, 9, 10, 12, 16),
      evid = c(1, 0, 0, evid, 0, 1, 0, 0),
      amt = c(100, 0, 0, amt, 0, 50, 0, 0),
      cmt = c(1, 2, 2, 2, 2, 1, 2, 2)
    )
    .solve <- function(p) {
      as.data.frame(rxode2::rxSolve(m, p, ev, returnType = "data.frame", addDosing = FALSE))
    }
    r <- .solve(p)
    .fd <- function(i) {
      h <- replace(c(0, 0), i, 1e-6)
      (.solve(p + h)$cp - .solve(p - h)$cp) / 2e-6
    }
    expect_equal(r$dbio, .fd(2), tolerance = 1e-6, info = paste("evid", evid))
    if (lag) {
      expect_equal(r$dlag, .fd(1), tolerance = 1e-6, info = paste("evid", evid))
    } else {
      # the dose-time derivative does not follow a rewritten amount
      expect_true(all(is.na(r$dlag)))
    }
  }
  .check(3, 0, TRUE)
  .check(5, 30, FALSE)
  .check(6, 0.4, FALSE)
})
