# Drives .linCmtEtaCarrySim(): linCmtB()'s eta-space carry (which1 = -30 ..
# -38) on one synthetic subject, with each slot's parameter
# p_k(eta) = theta_k + G_k . eta + 1/2 eta' GG_k eta and each compartment's
# bolus scaled by F_c(eta) = 1 + F_c . eta + 1/2 eta' FF_c eta.

# One input block from data.frame(r, a, g) first-order and data.frame(r, a,
# b, g) second-order entries (rows r, directions a and b 0-based)
.ecBlock <- function(rows, g1, g2) {
  .e <- 16L
  .g <- numeric(rows * .e)
  if (!is.null(g1)) {
    .g[g1$r * .e + g1$a + 1L] <- g1$g
  }
  .gg <- numeric(rows * .e * .e)
  if (!is.null(g2)) {
    .gg[(g2$r * .e + g2$a) * .e + g2$b + 1L] <- g2$g
    .gg[(g2$r * .e + g2$b) * .e + g2$a + 1L] <- g2$g
  }
  list(.g, .gg)
}

# A direction layout: slot entries (r = slot k) and compartment
# bioavailability entries (r = compartment c)
.ecLayout <- function(g1 = NULL, g2 = NULL, f1 = NULL, f2 = NULL) {
  .p <- .ecBlock(7L, g1, g2)
  .f <- .ecBlock(4L, f1, f2)
  list(G = .p[[1]], GG = .p[[2]], F = .f[[1]], FF = .f[[2]])
}

# A layout per record (a list of .ecLayout()s) as one record-major layout
.ecRows <- function(lays) {
  .nm <- c("G", "GG", "F", "FF")
  stats::setNames(lapply(.nm, function(.x) unlist(lapply(lays, `[[`, .x))), .nm)
}

# ss: NULL or data.frame(type, tau, var) as for .hsRun() (the steady state
# goes into the record's dose compartment)
.ecRun <- function(ev, theta, ncmt, oral0, passes, ss = NULL, locf = FALSE, between = NULL) {
  .linCmtEtaCarrySim(
    as.double(ev$time),
    as.integer(ev$cmt),
    as.double(ev$amt),
    as.double(ev$rate),
    .hsTheta(theta, nrow(ev)),
    as.integer(ncmt),
    as.integer(oral0),
    1L,
    passes,
    if (is.null(ss)) NULL else as.integer(ss$type),
    if (is.null(ss)) NULL else as.double(ss$tau),
    if (is.null(ss)) NULL else as.double(ss$var),
    locf,
    if (!is.null(between)) as.integer(between)
  )
}

# record i's block of input x (rows x 16, or rows x 16 x 16 when 2nd order)
.ecRowBlock <- function(layout, x, rows, i, n, second) {
  .len <- rows * 16L * (if (second) 16L else 1L)
  .v <- layout[[x]]
  if (length(.v) != .len) {
    .v <- .v[(i - 1L) * .len + seq_len(.len)]
  }
  .v
}

# 1 + g . eta + 1/2 eta' gg eta for entry r of a block
.ecQuad <- function(g, gg, r, eta) {
  .e <- 16L
  .gr <- g[r * .e + seq_len(.e)]
  .ggr <- matrix(gg[r * .e * .e + seq_len(.e * .e)], .e, .e, byrow = TRUE)
  sum(.gr * eta) + 0.5 * drop(eta %*% .ggr %*% eta)
}

# theta, the event table and the steady states at eta: slot k is theta
# column k + 1, ka (slot 2 * ncmt) column 7; F scales a bolus, a
# steady-state one's amount included
.ecAt <- function(ev, theta, layout, eta, ncmt, oral0, ss = NULL) {
  .eta <- c(eta, numeric(16L - length(eta)))
  .n <- nrow(ev)
  .th <- theta
  for (.i in seq_len(.n)) {
    .g <- .ecRowBlock(layout, "G", 7L, .i, .n, FALSE)
    .gg <- .ecRowBlock(layout, "GG", 7L, .i, .n, TRUE)
    for (.k in seq_len(2L * ncmt + oral0) - 1L) {
      .col <- if (.k == 2L * ncmt) 7L else .k + 1L
      .th[.i, .col] <- .th[.i, .col] + .ecQuad(.g, .gg, .k, .eta)
    }
    if (ev$cmt[.i] >= 0 && ev$rate[.i] == 0) {
      .f <- .ecRowBlock(layout, "F", 4L, .i, .n, FALSE)
      .ff <- .ecRowBlock(layout, "FF", 4L, .i, .n, TRUE)
      .s <- 1 + .ecQuad(.f, .ff, ev$cmt[.i], .eta)
      ev$amt[.i] <- ev$amt[.i] * .s
      if (!is.null(ss) && ss$type[.i] %% 10L == 3L) {
        ss$var[.i] <- ss$var[.i] * .s
      }
    }
  }
  list(ev = ev, theta = .th, ss = ss)
}

# central finite differences of the advanced concentration (linCmtA()'s
# `val`) in the first nE directions: list(C1 = records x nE, C2 = records x
# nE x nE)
.ecFd <- function(ev, theta, ncmt, oral0, layout, nE, h1 = 1e-5, h2 = 1e-3, ss = NULL, locf = FALSE) {
  .val <- function(eta) {
    .x <- .ecAt(ev, theta, layout, eta, ncmt, oral0, ss)
    if (locf) {
      # .hsRun() solves an interval with the record's own parameters only
      return(.ecRun(.x$ev, .x$theta, ncmt, oral0, list(), .x$ss, locf)$val)
    }
    .hsRun(.x$ev, .x$theta, ncmt, oral0, ss = .ecSsFull(.x$ss, .x$ev))$val
  }
  .u <- function(a, h) {
    .x <- numeric(nE)
    .x[a] <- h
    .x
  }
  .c1 <- vapply(
    seq_len(nE),
    function(.a) (.val(.u(.a, h1)) - .val(-.u(.a, h1))) / (2 * h1),
    numeric(nrow(ev))
  )
  .c2 <- array(0, c(nrow(ev), nE, nE))
  for (.a in seq_len(nE)) {
    for (.b in seq_len(nE)) {
      .ua <- .u(.a, h2)
      .ub <- .u(.b, h2)
      .c2[, .a, .b] <- (.val(.ua + .ub) - .val(.ua - .ub) - .val(-.ua + .ub) + .val(-.ua - .ub)) /
        (4 * h2 * h2)
    }
  }
  list(C1 = .c1, C2 = .c2)
}

# .hsRun()'s steady-state table (with the compartment) from .ecRun()'s
.ecSsFull <- function(ss, ev) {
  if (is.null(ss)) {
    return(NULL)
  }
  data.frame(type = ss$type, tau = ss$tau, var = ss$var, cmt = pmax(ev$cmt, 0L))
}

# the carry's C1/C2 for the first nE directions, in .ecFd()'s shape
.ecCarry <- function(pass, nE) {
  .n <- nrow(pass$C1)
  .c2 <- array(0, c(.n, nE, nE))
  for (.a in seq_len(nE)) {
    for (.b in seq_len(nE)) {
      .c2[, .a, .b] <- pass$C2[, (.a - 1L) * 16L + .b]
    }
  }
  list(C1 = pass$C1[, seq_len(nE), drop = FALSE], C2 = .c2)
}

# the layout of CL = tvCL cov exp(eta_1), V = tvV cov exp(eta_2) (cov within
# theta): the derivatives change with the record's parameters
.ecLayoutExp <- function(theta) {
  .ecRows(lapply(seq_len(nrow(theta)), function(.i) {
    .p <- theta[.i, 1:2]
    .ecLayout(
      data.frame(r = 0:1, a = 0:1, g = .p),
      data.frame(r = 0:1, a = 0:1, b = 0:1, g = .p)
    )
  }))
}

# the carry against finite differences on every advanced record
.ecExpectFd <- function(cs, ncmt, oral0, layout, nE, before = list(), locf = FALSE) {
  .r <- .ecRun(cs$ev, cs$theta, ncmt, oral0, c(before, list(layout)), cs$ss, locf)
  .p <- .r$passes[[length(before) + 1L]]
  if (length(before) == 0L) {
    # driven by the solve's own calc_lhs pass, the carry is the output pass's
    testthat::expect_equal(.r$inSolve, .p, tolerance = 1e-12)
  }
  .c <- .ecCarry(.p, nE)
  .fd <- .ecFd(cs$ev, cs$theta, ncmt, oral0, layout, nE, ss = cs$ss, locf = locf)
  .w <- !is.na(.r$val)
  testthat::expect_true(sum(.w) > 5L)
  testthat::expect_equal(.c$C1[.w, ], .fd$C1[.w, ], tolerance = 1e-6)
  testthat::expect_equal(.c$C2[.w, , ], .fd$C2[.w, , ], tolerance = 1e-4)
  # directions past the layout's carry nothing
  .u <- setdiff(seq_len(16L), seq_len(nE))
  testthat::expect_true(all(.p$C1[, .u] == 0))
  .uu <- as.vector(outer(seq_len(16L), seq_len(16L), function(.a, .b) {
    .a %in% .u | .b %in% .u
  }))
  testthat::expect_true(all(.p$C2[, .uu] == 0))
  invisible(.p)
}
