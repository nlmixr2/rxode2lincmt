# Drives .linCmtEtaCarrySim(): linCmtB()'s eta-space carry (which1 = -30 ..
# -34) on one synthetic subject, with each slot's parameter
# p_k(eta) = theta_k + G_k . eta + 1/2 eta' GG_k eta.

# A direction layout from data.frame(k, a, g) first-order and
# data.frame(k, a, b, g) second-order entries (slots and directions 0-based)
.ecLayout <- function(g1, g2 = NULL) {
  .e <- 16L
  .g <- numeric(7L * .e)
  .g[g1$k * .e + g1$a + 1L] <- g1$g
  .gg <- numeric(7L * .e * .e)
  if (!is.null(g2)) {
    .gg[(g2$k * .e + g2$a) * .e + g2$b + 1L] <- g2$g
    .gg[(g2$k * .e + g2$b) * .e + g2$a + 1L] <- g2$g
  }
  list(G = .g, GG = .gg)
}

.ecRun <- function(ev, theta, ncmt, oral0, passes) {
  .linCmtEtaCarrySim(
    as.double(ev$time),
    as.integer(ev$cmt),
    as.double(ev$amt),
    as.double(ev$rate),
    .hsTheta(theta, nrow(ev)),
    as.integer(ncmt),
    as.integer(oral0),
    1L,
    passes
  )
}

# theta at eta: slot k is theta column k + 1, ka (slot 2 * ncmt) column 7
.ecTheta <- function(theta, layout, eta, ncmt, oral0) {
  .e <- 16L
  .g <- matrix(layout$G, 7L, .e, byrow = TRUE)
  .eta <- c(eta, numeric(.e - length(eta)))
  .th <- theta
  for (.k in seq_len(2L * ncmt + oral0) - 1L) {
    .col <- if (.k == 2L * ncmt) 7L else .k + 1L
    .gg <- matrix(layout$GG[.k * .e * .e + seq_len(.e * .e)], .e, .e, byrow = TRUE)
    .th[, .col] <- .th[, .col] + sum(.g[.k + 1L, ] * .eta) + 0.5 * drop(.eta %*% .gg %*% .eta)
  }
  .th
}

# central finite differences of the advanced concentration (linCmtA()'s
# `val`) in the first nE directions: list(C1 = records x nE, C2 = records x
# nE x nE)
.ecFd <- function(ev, theta, ncmt, oral0, layout, nE, h1 = 1e-5, h2 = 1e-3) {
  .val <- function(eta) {
    .hsRun(ev, .ecTheta(theta, layout, eta, ncmt, oral0), ncmt, oral0)$val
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
