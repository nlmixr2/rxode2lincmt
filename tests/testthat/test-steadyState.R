# Steady-state kernels (type 1 infinite infusion, 2 repeated infusion, 3
# repeated bolus) against the base-R fixed point of the dosing cycle.
.ssPar <- c(cl = 2, v = 20, q = 3, vp = 40, q2 = 1, vp2 = 80, ka = 1.1)

.ssCall <- function(
  par,
  ncmt,
  oral0,
  rate,
  type,
  tau = 0,
  tinf = 0,
  amt = 0,
  bolusCmt = 0L,
  deriv = FALSE,
  sensType = 3L,
  trans = 1L
) {
  .alast <- numeric(.lcNalast(ncmt, oral0, deriv))
  linCmtModelDouble(
    1.0,
    par[["cl"]],
    par[["v"]],
    par[["q"]],
    par[["vp"]],
    par[["q2"]],
    par[["vp2"]],
    par[["ka"]],
    .alast,
    as.double(rate),
    as.integer(ncmt),
    as.integer(oral0),
    as.integer(trans),
    deriv,
    as.integer(type),
    tau,
    tinf,
    amt,
    as.integer(bolusCmt),
    0L,
    as.integer(sensType),
    0.001
  )
}

# full-state rate vector from the kernel's (depot, central) rates
.ssRateFull <- function(ncmt, oral0, rate) {
  .r <- numeric(ncmt + oral0)
  .r[seq_len(1L + oral0)] <- rate
  .r
}

.ssRef <- function(par, ncmt, oral0, rate, type, tau = 0, tinf = 0, amt = 0, bolusCmt = 0L) {
  .km <- .lcRateMatrix(
    ncmt,
    oral0,
    par[["cl"]],
    par[["v"]],
    par[["q"]],
    par[["vp"]],
    par[["q2"]],
    par[["vp2"]],
    par[["ka"]]
  )
  .n <- nrow(.km)
  .eye <- diag(.n)
  .r <- .ssRateFull(ncmt, oral0, rate)
  if (type == 1L) {
    return(drop(-solve(.km, .r)))
  }
  if (type == 2L) {
    .inf <- solve(.km, (.lcExpm(.km, tinf) - .eye) %*% .r)
    return(drop(solve(.eye - .lcExpm(.km, tau), .lcExpm(.km, tau - tinf) %*% .inf)))
  }
  .d <- numeric(.n)
  .d[bolusCmt + 1L] <- amt
  drop(solve(.eye - .lcExpm(.km, tau), .d))
}

.ssCases <- function(ncmt, oral0) {
  .rates <- if (oral0 == 1L) list(c(7, 0), c(0, 7)) else list(7)
  .bolus <- if (oral0 == 1L) 0:1 else 0L
  c(
    lapply(.rates, function(.r) list(type = 1L, rate = .r)),
    lapply(.rates, function(.r) list(type = 2L, rate = .r, tau = 12, tinf = 2)),
    lapply(.bolus, function(.b) list(type = 3L, rate = numeric(1 + oral0), tau = 12, amt = 100, bolusCmt = .b))
  )
}

.ssArgs <- function(cs) {
  list(
    rate = cs$rate,
    type = cs$type,
    tau = if (is.null(cs$tau)) 0 else cs$tau,
    tinf = if (is.null(cs$tinf)) 0 else cs$tinf,
    amt = if (is.null(cs$amt)) 0 else cs$amt,
    bolusCmt = if (is.null(cs$bolusCmt)) 0L else cs$bolusCmt
  )
}

for (.ncmt in 1:3) {
  for (.oral0 in 0:1) {
    test_that(sprintf("steady-state amounts match the dosing-cycle fixed point (ncmt %d, oral %d)", .ncmt, .oral0), {
      for (.cs in .ssCases(.ncmt, .oral0)) {
        .a <- .ssArgs(.cs)
        .ref <- do.call(.ssRef, c(list(.ssPar, .ncmt, .oral0), .a))
        .r <- do.call(.ssCall, c(list(.ssPar, .ncmt, .oral0), .a))
        .lab <- sprintf("type %d rate %s bolusCmt %d", .a$type, paste(.a$rate, collapse = ","), .a$bolusCmt)
        expect_equal(.r$Alast[seq_len(.ncmt + .oral0)], .ref, tolerance = 1e-8, label = .lab)
        expect_equal(.r$val, .ref[.oral0 + 1L] / .ssPar[["v"]], tolerance = 1e-8, label = .lab)
      }
    })

    test_that(sprintf("steady-state gradients match finite differences (ncmt %d, oral %d)", .ncmt, .oral0), {
      .idx <- c(seq_len(2L * .ncmt), if (.oral0 == 1L) 7L)
      for (.cs in .ssCases(.ncmt, .oral0)) {
        .a <- .ssArgs(.cs)
        .r <- do.call(.ssCall, c(list(.ssPar, .ncmt, .oral0), .a, list(deriv = TRUE)))
        expect_length(.r$Jg, length(.idx))
        .fd <- vapply(
          .idx,
          function(.j) {
            .h <- 1e-6 * .ssPar[[.j]]
            .up <- .ssPar
            .up[.j] <- .up[.j] + .h
            .dn <- .ssPar
            .dn[.j] <- .dn[.j] - .h
            .vUp <- do.call(.ssCall, c(list(.up, .ncmt, .oral0), .a))$val
            .vDn <- do.call(.ssCall, c(list(.dn, .ncmt, .oral0), .a))$val
            (.vUp - .vDn) / (2 * .h)
          },
          numeric(1)
        )
        expect_equal(.r$Jg, .fd, tolerance = 1e-5, label = sprintf("type %d", .a$type))
      }
    })
  }
}

test_that("steady state with no dose into a valid compartment is NA", {
  # oral with no rate, and a bolus into a compartment past the depot/central
  for (.ncmt in 1:3) {
    expect_true(is.na(.ssCall(.ssPar, .ncmt, 1L, c(0, 0), 1L)$val))
    expect_true(is.na(.ssCall(.ssPar, .ncmt, 1L, c(0, 0), 2L, tau = 12, tinf = 2)$val))
    expect_true(is.na(.ssCall(.ssPar, .ncmt, 1L, c(0, 0), 3L, tau = 12, amt = 100, bolusCmt = 2L)$val))
    expect_true(is.na(.ssCall(.ssPar, .ncmt, 0L, 0, 3L, tau = 12, amt = 100, bolusCmt = 1L)$val))
  }
})

# infusion longer than the interval: n = floor(tinf / tau) infusions overlap
# all the time, one more during the first tinf - n * tau of each interval
.ssRefLong <- function(par, ncmt, oral0, rate, tau, tinf) {
  .km <- .lcRateMatrix(
    ncmt,
    oral0,
    par[["cl"]],
    par[["v"]],
    par[["q"]],
    par[["vp"]],
    par[["q2"]],
    par[["vp2"]],
    par[["ka"]]
  )
  .eye <- diag(nrow(.km))
  .r <- .ssRateFull(ncmt, oral0, rate)
  .n <- floor(tinf / tau)
  .t1 <- tinf - .n * tau
  .seg <- function(.rr, .t) {
    .e <- .lcExpm(.km, .t)
    list(P = .e, u = solve(.km, (.e - .eye) %*% .rr))
  }
  .s1 <- .seg((.n + 1) * .r, .t1)
  .s2 <- .seg(.n * .r, tau - .t1)
  drop(solve(.eye - .s2$P %*% .s1$P, .s2$P %*% .s1$u + .s2$u))
}

for (.ncmt in 1:3) {
  for (.oral0 in 0:1) {
    test_that(sprintf("steady-state infusion longer than tau (ncmt %d, oral %d)", .ncmt, .oral0), {
      .rates <- if (.oral0 == 1L) list(c(7, 0), c(0, 7)) else list(7)
      for (.rt in .rates) {
        for (.tinf in c(30, 24, 18)) {
          .ref <- .ssRefLong(.ssPar, .ncmt, .oral0, .rt, 12, .tinf)
          .r <- .ssCall(.ssPar, .ncmt, .oral0, .rt, 2L, tau = 12, tinf = .tinf)
          expect_equal(.r$Alast[seq_len(.ncmt + .oral0)], .ref, tolerance = 1e-8, label = paste(.rt, .tinf))
        }
      }
    })
  }
}

test_that("degenerate rate sets give the matrix exponential, not NaN", {
  # 2 cmt with cl = q = 0: no elimination, no distribution: amounts unchanged
  .a <- linCmtModelDouble(
    2,
    0,
    20,
    0,
    40,
    0,
    0,
    0,
    c(100, 50),
    0,
    2L,
    0L,
    1L,
    FALSE,
    0L,
    0,
    0,
    0,
    0L,
    0L,
    3L,
    0.001
  )
  expect_equal(.a$Alast, c(100, 50))
  # 3 cmt, k10 = k12 = k13 = 1/4, k21 = k31 = 1: the first bisection midpoint of
  # the cubic root search is a critical point (p'(x) = 0)
  .p <- c(cl = 0.25, v = 1, q = 0.25, vp = 0.25, q2 = 0.25, vp2 = 0.25)
  .km <- .lcRateMatrix(3L, 0L, .p[["cl"]], .p[["v"]], .p[["q"]], .p[["vp"]], .p[["q2"]], .p[["vp2"]])
  .b <- linCmtModelDouble(
    2,
    .p[["cl"]],
    .p[["v"]],
    .p[["q"]],
    .p[["vp"]],
    .p[["q2"]],
    .p[["vp2"]],
    0,
    c(100, 0, 0),
    0,
    3L,
    0L,
    1L,
    FALSE,
    0L,
    0,
    0,
    0,
    0L,
    0L,
    3L,
    0.001
  )
  expect_equal(.b$Alast, drop(.lcExpm(.km, 2) %*% c(100, 0, 0)), tolerance = 1e-10)
})

test_that("2 cmt with cl = q = 0 has the Jacobian of the limit, not NaN", {
  .f <- function(cl, q) {
    linCmtModelDouble(
      2,
      cl,
      20,
      q,
      40,
      0,
      0,
      0,
      c(100, 50, rep(0, 8)),
      0,
      2L,
      0L,
      1L,
      TRUE,
      0L,
      0,
      0,
      0,
      0L,
      0L,
      3L,
      0.001
    )
  }
  .a <- .f(0, 0)
  .b <- .f(1e-9, 1e-9)
  expect_true(all(is.finite(.a$J)))
  expect_true(all(is.finite(.a$Jg)))
  expect_equal(.a$J, .b$J, tolerance = 1e-7)
  expect_equal(.a$Jg, .b$Jg, tolerance = 1e-7)
})

# A compartment without exchange (q = 0) stays empty: its closed-form steady
# state is what repeating the dose from empty compartments gives, to second
# order.  Its own derivative in q and the second one of the central amount in q
# grow with every dose, so those are left out.
.ssCycles <- function(par, ncmt, oral0, cs, n = 400L) {
  .step <- function(s, dt, rate, type = 0L) {
    linCmtModelHess(
      dt,
      par[["cl"]],
      par[["v"]],
      par[["q"]],
      par[["vp"]],
      par[["q2"]],
      par[["vp2"]],
      par[["ka"]],
      s$Alast,
      s$H,
      rate,
      ncmt,
      oral0,
      1L,
      type,
      cs$tau,
      cs$tinf,
      cs$amt,
      cs$bolusCmt
    )
  }
  .m <- ncmt + oral0
  .s <- list(Alast = numeric(.lcNalast(ncmt, oral0, TRUE)), H = numeric(.m * (2L * ncmt + oral0)^2))
  .closed <- .step(.s, 1, cs$rate, cs$type)
  .dose <- function(s) {
    s$Alast[cs$bolusCmt + 1L] <- s$Alast[cs$bolusCmt + 1L] + cs$amt
    s
  }
  # floor(tinf / tau) infusions overlap all the time, one more at the start
  .over <- if (cs$type == 2L) cs$tinf %/% cs$tau else 0
  .rest <- cs$tinf - .over * cs$tau
  .off <- .over * cs$rate
  for (.i in seq_len(n)) {
    .s <- switch(
      cs$type,
      .step(.s, 24, cs$rate),
      .step(if (.rest > 0) .step(.s, .rest, .off + cs$rate) else .s, cs$tau - .rest, .off),
      .step(.dose(.s), cs$tau, .off)
    )
  }
  if (cs$type == 3L) {
    .s <- .dose(.s)
  }
  list(closed = .closed, cycles = .s)
}

test_that("steady states with q = 0 or q2 = 0 match repeated doses, to second order", {
  for (.ncmt in 2:3) {
    for (.zero in c(list("q"), if (.ncmt == 3L) list("q2", c("q", "q2")))) {
      .par <- replace(.ssPar, .zero, 0)
      .iq <- match(.zero, names(.ssPar))
      for (.oral0 in 0:1) {
        .m <- .ncmt + .oral0
        .per <- .oral0 + (.iq + 1L) / 2L
        .cases <- .ssCases(.ncmt, .oral0)
        .long <- lapply(c(12, 30), function(.t) {
          utils::modifyList(Find(function(.c) .c$type == 2L, .cases), list(tinf = .t))
        })
        for (.cs in c(.cases, .long)) {
          .cs <- .ssArgs(.cs)
          .r <- .ssCycles(.par, .ncmt, .oral0, .cs)
          .lab <- sprintf(
            "ncmt %d %s oral %d type %d tinf %g bolusCmt %d",
            .ncmt,
            paste(.zero, collapse = " "),
            .oral0,
            .cs$type,
            .cs$tinf,
            .cs$bolusCmt
          )
          .amt <- lapply(.r, function(.x) .x$Alast[seq_len(.m)])
          expect_identical(.amt$closed[.per], 0 * .per, label = .lab)
          expect_equal(.amt$closed, .amt$cycles, tolerance = 1e-10, label = .lab)
          .j <- lapply(.r, function(.x) {
            .x <- matrix(.x$J, .m)
            .x[.per, .iq] <- 0
            .x
          })
          expect_equal(.j$closed, .j$cycles, tolerance = 1e-10, label = .lab)
          .h <- lapply(.r, function(.x) {
            .x <- array(.x$H, c(2L * .ncmt + .oral0, 2L * .ncmt + .oral0, .m))
            .x[,, .per] <- 0
            for (.i in .iq) {
              .x[.i, .i, ] <- 0
            }
            .x
          })
          expect_equal(.h$closed, .h$cycles, tolerance = 1e-9, label = .lab)
        }
      }
    }
  }
})

test_that("the derivative in q at q = 0 is that of an empty compartment, not the limit from above", {
  # just above q = 0 the compartment is filled to the average concentration,
  # and what returns from it adds that concentration over cl
  for (.ncmt in 2:3) {
    for (.oral0 in 0:1) {
      for (.cs in .ssCases(.ncmt, .oral0)) {
        .a <- .ssArgs(.cs)
        .at <- function(.q) {
          do.call(.ssCall, c(list(replace(.ssPar, "q", .q), .ncmt, .oral0), .a, list(deriv = TRUE)))
        }
        .zero <- .at(0)
        .near <- .at(1e-9)
        .input <- switch(.a$type, sum(.a$rate), sum(.a$rate) * .a$tinf / .a$tau, .a$amt / .a$tau)
        expect_equal(.near$val, .zero$val, tolerance = 1e-8)
        expect_equal(.near$Jg[-3], .zero$Jg[-3], tolerance = 1e-8)
        expect_equal(.near$Jg[3] - .zero$Jg[3], .input / .ssPar[["cl"]]^2, tolerance = 1e-7)
      }
    }
  }
})

test_that("without a steady state every amount is NaN", {
  .allNaN <- function(par, ncmt, oral0, cs, trans = 1L) {
    .r <- do.call(.ssCall, c(list(par, ncmt, oral0), .ssArgs(cs), list(trans = trans)))
    all(is.nan(c(.r$val, .r$Alast[seq_len(ncmt + oral0)])))
  }
  .noOut <- replace(.ssPar, c("cl", "q", "q2"), 0)
  # kel, v, k12, k21, k13, k31: a peripheral compartment that only takes up
  .trap <- replace(.ssPar, 1:6, c(0.1, 20, 0.15, 0, 0.05, 0.0125))
  for (.oral0 in 0:1) {
    for (.ncmt in 1:3) {
      for (.cs in .ssCases(.ncmt, .oral0)) {
        .lab <- sprintf("ncmt %d oral %d type %d", .ncmt, .oral0, .cs$type)
        expect_true(.allNaN(.noOut, .ncmt, .oral0, .cs), label = .lab)
        if (.ncmt > 1L) {
          expect_true(.allNaN(.trap, .ncmt, .oral0, .cs, 2L), label = .lab)
        }
      }
    }
  }
})

test_that("a growing model has no steady state: NaN (#78)", {
  .isNan <- function(par, ncmt, oral0, cs) {
    .a <- .ssArgs(cs)
    for (.deriv in c(FALSE, TRUE)) {
      expect_warning(
        .r <- do.call(.ssCall, c(list(par, ncmt, oral0), .a, list(deriv = .deriv))),
        "no steady state"
      )
      .lab <- sprintf("ncmt %d oral %d type %d deriv %d", ncmt, oral0, .a$type, .deriv)
      expect_true(all(is.nan(.r$Alast[seq_len(ncmt + oral0)])), label = .lab)
    }
  }
  for (.ncmt in 1:3) {
    for (.oral0 in 0:1) {
      .par <- .ssPar
      .par[["cl"]] <- -0.5
      for (.cs in .ssCases(.ncmt, .oral0)) {
        .isNan(.par, .ncmt, .oral0, .cs)
      }
      # infusions longer than the interval
      .isNan(.par, .ncmt, .oral0, list(type = 2L, rate = c(numeric(.oral0), 7), tau = 12, tinf = 30))
    }
  }
})

test_that("a growing depot has a steady state only while nothing enters it (#78)", {
  .par <- .ssPar
  .par[["ka"]] <- -0.1
  for (.ncmt in 1:3) {
    for (.cs in .ssCases(.ncmt, 1L)) {
      .a <- .ssArgs(.cs)
      .depot <- if (.a$type == 3L) .a$bolusCmt == 0L else .a$rate[1L] != 0
      if (.depot) {
        expect_warning(.r <- do.call(.ssCall, c(list(.par, .ncmt, 1L), .a)), "no steady state")
        expect_true(all(is.nan(.r$Alast[seq_len(.ncmt + 1L)])))
      } else {
        expect_no_warning(.r <- do.call(.ssCall, c(list(.par, .ncmt, 1L), .a)))
        .amt <- .r$Alast[seq_len(.ncmt + 1L)]
        expect_equal(.amt, do.call(.ssRef, c(list(.par, .ncmt, 1L), .a)), tolerance = 1e-8)
      }
    }
  }
})

test_that("a solve reports a growing model's steady state to rxode2's recorder (#78)", {
  .seHook <- function(on) .Call(`_rxode2lincmt_solveErrHook`, on)
  on.exit(.seHook(FALSE))
  .ev <- data.frame(time = c(0, 1, 2), cmt = c(0L, -1L, -1L), amt = c(100, 0, 0), rate = 0)
  .ss <- data.frame(type = c(3L, 0L, 0L), tau = 12, var = 100, cmt = 0L)
  .solve <- function(cl, useB) {
    .par <- .hsPar(1L, 0L)
    .par[1L] <- cl
    .seHook(TRUE)
    .hsRun(.ev, .par, 1L, 0L, useB = useB, ss = .ss)
    .seHook(FALSE)
  }
  for (.useB in c(FALSE, TRUE)) {
    expect_match(.solve(-2, .useB), "no steady state")
    expect_identical(.solve(2, .useB), NA_character_)
  }
})
