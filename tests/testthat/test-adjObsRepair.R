# Cases of the costate sweep (linCmtAdjObs.h) that gave wrong numbers or NaN: each against the
# second-order forward lanes of the kernel on the same records, a closed form, or differences

# the records: dt rd rc ss tau tinf amt cmt
.rrec <- function(dt, rd = 0, rc = 0, ss = 0, tau = 0, tinf = 0, amt = 0, cmt = 0) {
  c(dt, rd, rc, ss, tau, tinf, amt, cmt)
}
.rrun <- function(ncmt, oral, trans, th, rows) {
  rec <- do.call(rbind, rows)
  n <- nrow(rec)
  nL <- length(th)
  .lcAdjObs(ncmt, oral, trans, th, seq_len(nL) - 1L, rec, sin(seq_len(n)), matrix(cos(seq_len(n * nL)), n))
}
.rsame <- function(o, info) {
  expect_null(attr(o, "why"), info = info)
  expect_equal(o$g0, o$g, tolerance = 1e-9, info = info)
  expect_equal(o$H0, o$H, tolerance = 1e-9, info = info)
  expect_equal(o$p0, o$p, tolerance = 1e-9, info = info)
}
.rth <- function(ncmt, oral) c(c(2.1, 21, 3.3, 43, 0.9, 61)[seq_len(2 * ncmt)], if (oral) 1.3)

test_that("a steady-state infusion longer than its interval overlaps itself, as in the forward solve", {
  # one compartment, k = 0.1, rate 10, tau 12, tinf 24: amount 200, derivative in k -2000
  o <- .rrun(1L, 0L, 2L, c(0.1, 1), list(.rrec(0, rc = 10, ss = 2, tau = 12, tinf = 24)))
  expect_equal(as.vector(o$g)[1], -2000, tolerance = 1e-10)
  for (ncmt in 1:3) {
    for (oral in 0:1) {
      for (tinf in c(24, 30)) {
        for (depot in unique(c(0, oral))) {
          rows <- list(
            .rrec(0, rd = 10 * depot, rc = 10 * (1 - depot), ss = 2, tau = 12, tinf = tinf),
            .rrec(3),
            .rrec(8, rc = 2)
          )
          .rsame(.rrun(ncmt, oral, 1L, .rth(ncmt, oral), rows), paste(ncmt, oral, tinf, depot))
        }
      }
    }
  }
})

test_that("an estimated rate() keeps a fixed f() in the time the infusion stops", {
  # f = 0.5 without a lane: length f amt / rate, observed at 6
  y <- function(x) x[2] / x[1] * (1 - exp(-x[1] * 0.5 * 100 / x[2])) * exp(-x[1] * (6 - 0.5 * 100 / x[2]))
  fd <- vapply(
    1:2,
    function(i) {
      h <- replace(numeric(2), i, 1e-5)
      (y(c(0.1, 10) + h) - y(c(0.1, 10) - h)) / 2e-5
    },
    numeric(1)
  )
  ev <- rbind(c(0, 7, 0, 100, 10, -1), c(1, 9, 0, 0, 0, 0))
  o <- .lcAdjObsDose(1L, 0L, 2L, c(0.1, 1), c(0L, 9L), c(0.1, 10), ev, c(5, 1), c(0, 1), matrix(0, 2, 2))
  expect_equal(o$y[2], y(c(0.1, 10)), tolerance = 1e-10)
  expect_equal(o$g[2, ], fd, tolerance = 1e-7)
})

test_that("an exchange of 0 in one direction", {
  # k12 = 0 and k21 next to k10: the central compartment alone, A = 100 exp(-k t)
  o <- .rrun(2L, 0L, 2L, c(0.2, 20, 0, 0.1), list(.rrec(1, amt = 100)))
  expect_equal(o$g[1, 1], -100 * exp(-0.2), tolerance = 1e-10)
  for (th in list(c(0.2, 20, 0, 0.1), c(0.1, 20, 0, 0.1), c(0.2, 20, 0.3, 0))) {
    .rsame(.rrun(2L, 0L, 2L, th, list(.rrec(1, amt = 100), .rrec(3, rc = 5))), paste(th, collapse = " "))
  }
  th <- c(0.2, 20, 0, 0.1, 0.15, 0.3)
  .rsame(.rrun(3L, 0L, 2L, th, list(.rrec(1, amt = 100), .rrec(3, rc = 5))), "3 compartments")
})

test_that("ka = 0 at steady state: a depot nothing feeds is empty", {
  .rsame(.rrun(1L, 1L, 2L, c(2, 20, 0), list(.rrec(1, ss = 1, tau = 12, amt = 100, cmt = 1), .rrec(2))), "bolus")
  .rsame(.rrun(1L, 1L, 2L, c(2, 20, 0), list(.rrec(1, rc = 5, ss = 2, tau = 12, tinf = 2), .rrec(2))), "infusion")
  .rsame(.rrun(1L, 1L, 2L, c(2, 20, 0), list(.rrec(1, rc = 5, ss = 3), .rrec(2))), "infinite")
  # a fed depot has no steady state
  o <- .rrun(1L, 1L, 2L, c(2, 20, 0), list(.rrec(1, ss = 1, tau = 12, amt = 100, cmt = 0)))
  expect_identical(attr(o, "why"), 4L)
})

test_that("a depot infusion at ka = 0 keeps the amount it delivered, with close rates", {
  a <- linCmtModelDouble(
    1,
    0.3,
    20,
    0,
    0.3,
    0,
    0,
    0,
    rep(0, 3),
    c(10, 0),
    2L,
    1L,
    2L,
    FALSE,
    0L,
    0,
    0,
    0,
    0L,
    127L
  )$Alast
  expect_equal(a[1], 10, tolerance = 1e-12)
  expect_false(anyNA(a))
})

test_that("f() = 0 keeps the mixed second derivative in f() and the duration", {
  # k = 0: A(1) = f amt / dur, so d2 / df ddur = -amt / dur^2 = -25
  ev <- rbind(c(0, 8, 0, 100, 0, -1), c(1, 9, 0, 0, 0, 0))
  o <- .lcAdjObsDose(1L, 0L, 2L, c(0, 1), c(0L, 7L, 10L), c(0, 0, 2), ev, c(1, 1), c(1, 0), matrix(0, 3, 2))
  expect_equal(o$H[2, 3], -25, tolerance = 1e-10)
  expect_equal(o$H, t(o$H))
})

test_that("what has no derivative is refused, not NaN with success", {
  # complex rates (a negative micro constant)
  o <- .rrun(2L, 0L, 2L, c(0.3, 20, -0.05, 0.3), list(.rrec(1, amt = 100)))
  expect_identical(attr(o, "why"), 4L)
  expect_true(all(is.na(o$g)) && all(is.na(o$H)) && all(is.na(o$p)))
  # a parameterization that is none
  for (trans in c(0L, 6L, 99L)) {
    expect_error(.rrun(2L, 0L, trans, c(4, 40, 8, 80), list(.rrec(1, amt = 100))), "bad model")
  }
  # events of the test hook that point nowhere
  for (ev in list(c(0, 9, 0, 0, 0, 0), c(0, 11, 0, 0, 0, -1), c(0, 0, 1, 0, 0, -1))) {
    expect_error(
      .lcAdjObsDose(1L, 0L, 2L, c(0.1, 1), 0L, 0.1, matrix(ev, 1), 1, 1, 1),
      "bad event"
    )
  }
})

test_that("a dosing interval that is not positive has no steady state", {
  v <- linCmtModelDouble(1, 0.1, 1, 0, 0, 0, 0, 0, 0, 10, 1L, 0L, 2L, FALSE, 2L, -1, 2, 0, 0L, 0L)$val
  expect_true(is.nan(v))
})

test_that("observation rows outside the subject's records are refused", {
  ev <- data.frame(time = c(0, 1), cmt = c(0L, -1L), amt = c(100, 0), rate = 0)
  for (row in list(2L, -1L, c(1L, 0L))) {
    r <- .hsRun(
      ev,
      c(2, 10, 0, 0, 0, 0, 0),
      1L,
      0L,
      useB = TRUE,
      tape = TRUE,
      adj = list(th = c(2, 10), lane = 0L, obsRow = row, wH = numeric(length(row)), wA = numeric(length(row)))
    )
    expect_identical(r$adj$why, 1L)
  }
})

test_that("an overlapping steady-state infusion equals its long history, to the third order", {
  # tau = 12, tinf = 30: three infusions run for the first 6 h of an interval, two for the other 6
  tail <- list(.rrec(3, rc = 30), .rrec(5, rc = 20), .rrec(6, rc = 10))
  history <- c(rep(list(.rrec(6, rc = 30), .rrec(6, rc = 20)), 160), tail)
  steady <- c(list(.rrec(0, rc = 10, ss = 2, tau = 12, tinf = 30)), tail)
  for (ncmt in 1:2) {
    th <- .rth(ncmt, 0)
    lane <- seq_along(th) - 1L
    run <- function(rows) {
      rec <- do.call(rbind, rows)
      w <- matrix(0, nrow(rec), 1)
      w[nrow(rec) - 2:0, 1] <- c(1, -0.5, 2)
      wA <- matrix(w, length(th), nrow(rec), byrow = TRUE)
      list(
        adj = .lcAdjObs(ncmt, 0L, 1L, th, lane, rec, w[, 1], wA),
        third = .Call(`_rxode2lincmt_lcThird`, ncmt, 0L, as.double(th), lane, rec, w)
      )
    }
    a <- run(history)
    b <- run(steady)
    expect_equal(a$adj$H, b$adj$H, tolerance = 1e-8)
    expect_equal(a$adj$p, b$adj$p, tolerance = 1e-8)
    expect_equal(a$third, b$third, tolerance = 1e-8)
  }
})
