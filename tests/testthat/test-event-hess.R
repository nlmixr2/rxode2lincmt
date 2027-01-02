# The second-order linCmt() sensitivities after records that change the amounts
# outright: a reset, a replace (EVID 5) and a multiply (EVID 6), through rxode2,
# against central differences of the first-order ones.

test_that("second-order sensitivities follow reset, replace and multiply records", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not_installed("symengine")
  .sym <- function(name) getExportedValue("symengine", name)
  .model <- function(pk, lin) {
    base <- .rx("rxode2")(paste(c(pk, lin), collapse = "\n"))
    s <- .rx("rxS")(base, promoteLinSens = TRUE)
    .toRx <- function(e) {
      .chr <- as.character(e)
      .rx("rxFromSE")(.chr)
    }
    g <- .toRx(.sym("D")(get("cp", envir = s), .sym("Symbol")("eta.cl")))
    .rt <- paste0("rxGa = ", g)
    .rx("rxToSE")(.rt, envir = s)
    h <- .toRx(.sym("D")(get("rxGa", envir = s), .sym("Symbol")("eta.cl")))
    .rx("rxode2")(paste(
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
  unscaled <- character(0)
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
        as.data.frame(.rx("rxSolve")(m, c(eta.cl = eta), ev, returnType = "data.frame", addDosing = FALSE))
      }
      r <- .solve(0.1)
      up <- .solve(0.1 + 1e-5)
      dn <- .solve(0.1 - 1e-5)
      # an rxode2 that does not scale the first-order sensitivities at the
      # record (before nlmixr2/rxode2#2927) has nothing right to carry on from
      if (max(abs(r$g - (up$cp - dn$cp) / 2e-5)) > 1e-6) {
        unscaled <- c(unscaled, paste(c(pars, e), collapse = " "))
        next
      }
      expect_equal(r$h, (up$g - dn$g) / 2e-5, tolerance = 1e-6, info = paste(c(pars, e), collapse = " "))
    }
  }
  if (length(unscaled) > 0) {
    skip(paste("needs nlmixr2/rxode2#2927 for:", paste(unscaled, collapse = "; ")))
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
  m <- .rx("rxode2")(paste(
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
      as.data.frame(.rx("rxSolve")(m, p, ev, returnType = "data.frame", addDosing = FALSE))
    }
    r <- .solve(p)
    .fd <- function(i) {
      h <- replace(c(0, 0), i, 1e-6)
      (.solve(p + h)$cp - .solve(p - h)$cp) / 2e-6
    }
    expect_equal(r$dbio, .fd(2), tolerance = 1e-6, info = paste("evid", evid))
    if (lag || "doseSens" %in% .linCmtCapabilities()) {
      expect_equal(r$dlag, .fd(1), tolerance = 1e-6, info = paste("evid", evid))
    } else {
      # the decomposition's dose-time derivative does not follow a rewritten amount; the dose sensitivities do
      expect_true(all(is.na(r$dlag)))
    }
  }
  .check(3, 0, TRUE)
  .check(5, 30, FALSE)
  .check(6, 0.4, FALSE)
})

# A replace or multiply before the first advance (at the subject's first time, or
# at the time of a reset) acts on the initial amounts, which are no dose.

test_that("the event records before the first advance act on the initial amounts", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  .call <- function(w1, w2) {
    sprintf("linCmtB(rx__PTR__, t, 2, 1, 1, %d, %d, 1, cl, v, 0, 0, 0, 0, ka)", w1, w2)
  }
  # f() on the depot (q = 0) or the central compartment (q = 1).  A multiply
  # is declined where central(0) is modeled, so the depot's model takes the
  # initial amount from rxSolve(inits=).
  .model <- function(q) {
    .rx("rxode2")(paste(
      c(
        "cl <- exp(0.5)",
        "v <- exp(3)",
        "ka <- exp(0.1)",
        sprintf("f(%s) <- fd", c("depot", "central")[q + 1]),
        if (q == 1) "central(0) <- a0",
        paste0("cp <- ", .call(-1, -1)),
        paste0("dbio <- ", .call(-10, 8 * q + 7), " / fd"),
        paste0("dini <- ", .call(-11, 8 + 7))
      ),
      collapse = "\n"
    ))
  }
  p <- c(fd = 0.7, a0 = 48.9)
  .check <- function(m, time, evid, amt, cmt) {
    ev <- data.frame(time = time, evid = evid, amt = amt, cmt = cmt)
    .solve <- function(p) {
      as.data.frame(.rx("rxSolve")(
        m,
        p,
        ev,
        inits = c(central = p[["a0"]]),
        returnType = "data.frame",
        addDosing = FALSE
      ))
    }
    r <- .solve(p)
    .fd <- function(i) {
      h <- replace(c(0, 0), i, 1e-3)
      (.solve(p + h)$cp - .solve(p - h)$cp) / 2e-3
    }
    info <- paste(evid, collapse = " ")
    expect_equal(r$dbio, .fd(1), tolerance = 1e-7, info = info)
    expect_equal(r$dini, .fd(2), tolerance = 1e-7, info = info)
  }
  .cen <- .model(1)
  # replace of central at the first record, with observations at that time
  .check(.cen, c(0, 0, 1, 2, 3, 5), c(5, 0, 0, 1, 0, 0), c(30, 0, 0, 40, 0, 0), 2)
  # a replace after a bolus at the first time, and after a reset
  .check(.cen, c(0, 0, 0, 1, 4), c(1, 5, 0, 0, 0), c(40, 30, 0, 0, 0), 2)
  .check(.cen, c(0, 1, 2, 2, 2, 3, 6), c(1, 0, 3, 5, 0, 0, 0), c(40, 0, 0, 30, 0, 0, 0), 2)
  # the depot is dosed; the replace and the multiply are of central
  .dep <- .model(0)
  .check(.dep, c(0, 0, 0, 1, 4), c(1, 5, 0, 0, 0), c(100, 30, 0, 0, 0), c(1, 2, 2, 2, 2))
  .check(.dep, c(0, 0, 0, 1, 4), c(1, 6, 0, 0, 0), c(100, 0.4, 0, 0, 0), c(1, 2, 2, 2, 2))
  .check(
    .dep,
    c(0, 1, 2, 2, 2, 3, 6),
    c(1, 0, 3, 6, 0, 0, 0),
    c(100, 0, 0, 0.4, 0, 0, 0),
    2 - (c(0, 1, 2, 2, 2, 3, 6) == 0)
  )
  .check(.dep, c(0, 1, 2, 2, 2, 3, 6), c(1, 0, 3, 1, 0, 0, 0), c(100, 0, 0, 50, 0, 0, 0), c(1, 2, 2, 1, 2, 2, 2))
})

# An observation at the time of a dose into the central compartment: the
# concentration Hessian (which1 = -21) is of the amounts after the dose.

test_that("the concentration Hessian at a dose's time follows the dose", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  .d2v <- function(oral) {
    .call <- function(w1, w2) {
      sprintf(
        "linCmtB(rx__PTR__, t, 2, 1, %d, %d, %d, 1, cl, v, 0, 0, 0, 0, %s)",
        oral,
        w1,
        w2,
        if (oral) "ka" else "0"
      )
    }
    # v is parameter 1 of 2 (3 with a depot); -21 packs k*7 + l
    .rx("rxode2")(paste(
      c(
        "cl <- exp(1)",
        "v <- v0",
        if (oral) "ka <- 1.1",
        paste0("cp <- ", .call(-1, -1)),
        paste0("h <- ", .call(-21, 8))
      ),
      collapse = "\n"
    ))
  }
  for (oral in 0:1) {
    m <- .d2v(oral)
    for (evid in list(c(1, 1, 0, 0), c(1, 0, 1, 0), c(1, 1, 1, 0))) {
      ev <- data.frame(
        time = c(0, 6, 6, 6, 9),
        evid = c(evid, 0),
        amt = c(100, 80, 80, 0, 0) * c(evid, 0),
        cmt = 1 + oral
      )
      .solve <- function(v) {
        as.data.frame(.rx("rxSolve")(m, c(v0 = v), ev, returnType = "data.frame", addDosing = FALSE))
      }
      d <- 0.02
      .fd <- function(d) (.solve(20 + d)$cp - 2 * .solve(20)$cp + .solve(20 - d)$cp) / d^2
      expect_equal(
        .solve(20)$h,
        (4 * .fd(d) - .fd(2 * d)) / 3,
        tolerance = 1e-6,
        info = paste(oral, paste(evid, collapse = " "))
      )
    }
  }
})

# rxode2 evaluates the initial amounts again at a reset: the records before it keep their sensitivities

test_that("a reset with an initial amount in the model keeps the sensitivities of the records before it", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  .call <- function(w1, w2) {
    sprintf("linCmtB(rx__PTR__, t, 2, 1, 1, %d, %d, 1, cl, v, 0, 0, 0, 0, ka)", w1, w2)
  }
  .new <- "doseSens" %in% .linCmtCapabilities()
  m <- .rx("rxode2")(paste(
    c(
      "cl <- exp(0.5)",
      "v <- exp(3)",
      "ka <- exp(0.1)",
      "f(central) <- fd",
      "central(0) <- a0",
      paste0("cp <- ", .call(-1, -1)),
      paste0("dbio <- ", .call(-10, 15), " / fd"),
      if (.new) paste0("dnew <- ", .call(-16, 39), " / fd")
    ),
    collapse = "\n"
  ))
  ev <- data.frame(time = c(0, 0.5, 1, 2, 2, 3), evid = c(1, 0, 0, 3, 0, 0), amt = c(40, 0, 0, 0, 0, 0), cmt = 2)
  .solve <- function(fd) {
    as.data.frame(.rx("rxSolve")(m, c(fd = fd, a0 = 48.9), ev, returnType = "data.frame", addDosing = FALSE))
  }
  r <- .solve(0.7)
  .fd <- (.solve(0.701)$cp - .solve(0.699)$cp) / 2e-3
  expect_gt(max(abs(.fd)), 1)
  expect_equal(r$dbio, .fd, tolerance = 1e-7)
  if (.new) expect_equal(r$dnew, .fd, tolerance = 1e-7)
})
