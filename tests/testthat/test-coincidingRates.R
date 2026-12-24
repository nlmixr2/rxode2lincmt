# Value, gradient and Hessian of the central concentration where the rates
# coincide, nearly coincide (relative distance 1e-1 .. 1e-16), are 0 or lie far
# apart, against 90-digit references (fixtures/coinciding_rates_ref.txt, made
# by fixtures/coinciding_rates_ref.py): 1 to 3 rates in every pair and all three,
# with and without a depot, bolus, infusion and steady state.  Also negative micro constants
# (real and complex rates), one model in hours, days, seconds and years, and
# the late phase after a close fast pair.  150 random models with
# micro constants of both signs (fixed seed): positive, negative, zero and
# complex rates.

.crCases <- function() {
  .l <- readLines(test_path("fixtures", "coinciding_rates_ref.txt"))
  .num <- function(s) as.numeric(strsplit(s, ",", fixed = TRUE)[[1]])
  lapply(.l[nzchar(.l)], function(l) {
    f <- strsplit(l, ";", fixed = TRUE)[[1]]
    s <- as.integer(.num(f[1]))
    list(
      ncmt = s[1],
      oral = s[2],
      trans = s[3],
      kind = s[4],
      theta = .num(f[2]),
      dt = as.numeric(f[3]),
      val = as.numeric(f[4]),
      grad = .num(f[5]),
      hess = .num(f[6]),
      id = paste(f[1:3], collapse = ";")
    )
  })
}

# the step of a case: from its start amounts, or from its steady state
.crRun <- function(cs) {
  .m <- cs$ncmt + cs$oral
  .n <- 2L * cs$ncmt + cs$oral
  .p <- c(cs$theta[seq_len(2L * cs$ncmt)], rep(0, 6L - 2L * cs$ncmt), if (cs$oral) cs$theta[.n] else 0)
  .rate <- c(if (cs$oral) 0, if (cs$kind %in% c(1L, 3L)) 50 else 0)
  .y0 <- if (cs$kind == 0L) 100 / 2^(seq_len(.m) - 1L) else rep(0, .m)
  .d <- function(y, deriv, type, dt, sensType) {
    linCmtModelDouble(
      dt,
      .p[1],
      .p[2],
      .p[3],
      .p[4],
      .p[5],
      .p[6],
      .p[7],
      y,
      .rate,
      cs$ncmt,
      cs$oral,
      cs$trans,
      deriv,
      type,
      12,
      2,
      if (type == 3L) 100 else 0,
      0L,
      0L,
      sensType,
      0.001
    )
  }
  .h <- function(y, h, type, dt) {
    linCmtModelHess(
      dt,
      .p[1],
      .p[2],
      .p[3],
      .p[4],
      .p[5],
      .p[6],
      .p[7],
      y,
      h,
      .rate,
      cs$ncmt,
      cs$oral,
      cs$trans,
      type,
      12,
      2,
      if (type == 3L) 100 else 0,
      0L
    )
  }
  .yd <- c(.y0, rep(0, cs$ncmt * .n + cs$oral))
  .y <- list(.y0, .yd, .yd, .yd)
  .hh <- rep(0, .m * .n * .n)
  if (cs$kind > 1L) {
    .t <- if (cs$kind == 2L) 3L else 2L
    .s <- .h(.yd, .hh, .t, 0)
    .hh <- as.numeric(.s$H)
    .y <- list(
      .d(.y0, FALSE, .t, 0, 3L)$Alast,
      .d(.yd, TRUE, .t, 0, 3L)$Alast,
      .d(.yd, TRUE, .t, 0, 32L)$Alast,
      .s$Alast
    )
  }
  list(
    .d(.y[[1]], FALSE, 0L, cs$dt, 3L),
    .d(.y[[2]], TRUE, 0L, cs$dt, 3L),
    .d(.y[[3]], TRUE, 0L, cs$dt, 32L),
    .h(.y[[4]], .hh, 0L, cs$dt)
  )
}

# worst errors: the value relative, derivatives relative to the largest one (Inf when not finite)
.crErr <- function(cs) {
  .r <- .crRun(cs)
  .up <- t(.r[[4]]$Hc)[lower.tri(.r[[4]]$Hc, diag = TRUE)] # row-major upper triangle
  .e <- function(x, ref) max(abs(x - ref)) / max(abs(ref))
  .e <- c(
    value = max(vapply(.r, function(x) .e(x$val, cs$val), 0)),
    grad = max(vapply(.r[-1], function(x) .e(as.numeric(x$Jg), cs$grad), 0)),
    hess = .e(.up, cs$hess)
  )
  .e[!is.finite(.e)] <- Inf
  .e
}

test_that("coinciding, zero and widely separated rates match the high-precision references", {
  .cs <- .crCases()
  expect_gt(length(.cs), 150L)
  .e <- vapply(.cs, .crErr, numeric(3))
  .id <- vapply(.cs, `[[`, "", "id")
  # with a negative constant the amounts are no longer sums of positive terms: they cancel
  .neg <- vapply(.cs, function(x) any(x$theta < 0), NA)
  for (.k in 1:3) {
    .bad <- .e[.k, ] > c(1e-13, 1e-11, 1e-9)[.k] * ifelse(.neg, 10, 1)
    expect_identical(.id[.bad], character(0), info = rownames(.e)[.k])
  }
})
