# Value rows with a new parameter set on every row (rxode2lincmt#102): what the kernel keeps per parameter set
# is built again at each of them.

# n rows of (p1, v1, p2, p3, p4, p5, ka), log-normal, in micro constants
.vtPar <- function(n, ncmt, oral0, sd) {
  set.seed(102)
  .p <- c(0.13, 1, 0.27, 0.13, 0.1, 0.015, 1.2)
  .p[c(FALSE, FALSE, ncmt < 2, ncmt < 2, ncmt < 3, ncmt < 3, oral0 == 0)] <- 0
  .par <- matrix(rep(.p, each = n), n) * exp(matrix(rnorm(7 * n, 0, sd), n))
  .par[, 2] <- 1
  .par
}

test_that("a new parameter set on every row gives the amounts of the matrix exponential", {
  .dt <- rep(c(0.02, 0.7, 1.9, 6, 0.2, 24), 20)
  for (.ncmt in 1:3) {
    for (.oral in 0:1) {
      .par <- .vtPar(length(.dt), .ncmt, .oral, 0.4)
      .y0 <- c(100, 30, 20, 10)[seq_len(.ncmt + .oral)]
      for (.rate in list(numeric(1 + .oral), rep(25, 1 + .oral))) {
        .r <- .linCmtValueCacheCheck(.dt, .par, .ncmt, .oral, 2L, .y0, .rate)
        expect_identical(.r$cached, .r$direct)
        # each row starts from the amounts of the row before; the difference is relative to their sum
        .from <- rbind(.y0, .r$cached)
        .err <- vapply(
          seq_along(.dt),
          function(i) {
            .p <- .par[i, ]
            .k <- .lcRateMatrix(.ncmt, .oral, .p[1], 1, .p[3], .p[3] / .p[4], .p[5], .p[5] / .p[6], .p[7])
            .ref <- .lcAmounts(.k, .dt[i], .from[i, ], c(.rate, numeric(.ncmt - 1)))
            max(abs(.r$cached[i, ] - .ref)) / sum(.ref)
          },
          0
        )
        expect_lt(max(.err), 1e-9)
      }
    }
  }
})

test_that("the rates of 3 compartments are right where they are close, 0 or far apart", {
  # k10, k12, k21, k13, k31
  .k <- rbind(
    c(0.1, 0.3, 0.2, 0.1, 0.2 * (1 + 1e-9)), # the peripheral compartments alike
    c(0.1, 0.3, 0.2, 0.1, 0.2),
    c(0.2, 1e-7, 0.2, 1e-7, 0.2 * (1 + 1e-6)), # all three rates close
    c(0, 0.3, 0.2, 0.1, 0.05), # a rate of 0
    c(1e-9, 0.3, 0.2, 0.1, 0.05),
    c(50, 0.3, 0.2, 0.1, 1e-3),
    c(0.1, 40, 1e-4, 0.1, 30),
    c(0.1, 1e-3, 3, 2, 1e-5)
  )
  .par <- cbind(.k[, 1], 1, .k[, 2:5], 0)
  .r <- function(dt, scale) {
    .p <- .par
    .p[, 3:6] <- .p[, 3:6] * scale
    .p[, 1] <- .p[, 1] * scale
    vapply(
      seq_len(nrow(.p)),
      function(i) {
        .linCmtValueCacheCheck(dt / scale, .p[i, , drop = FALSE], 3L, 0L, 2L, c(100, 30, 20), 0)$cached
      },
      numeric(3)
    )
  }
  for (.dt in c(0.01, 0.7, 6, 90)) {
    .a <- .r(.dt, 1)
    .ref <- vapply(
      seq_len(nrow(.k)),
      function(i) {
        # symmetric after scaling the peripheral amounts, so exact also where rates coincide
        .x <- .k[i, ]
        .s <- c(1, sqrt(.x[2] / .x[3]), sqrt(.x[4] / .x[5]))
        .m <- diag(-c(.x[1] + .x[2] + .x[4], .x[3], .x[5]))
        .m[1, 2] <- .m[2, 1] <- sqrt(.x[2] * .x[3])
        .m[1, 3] <- .m[3, 1] <- sqrt(.x[4] * .x[5])
        .e <- eigen(.m, symmetric = TRUE)
        drop(.e$vectors %*% (exp(.e$values * .dt) * crossprod(.e$vectors, c(100, 30, 20) / .s))) * .s
      },
      numeric(3)
    )
    expect_lt(max(abs(.a - .ref) / rep(colSums(.ref), each = 3)), 1e-10)
    # the same in any time unit
    expect_equal(.r(.dt, 2^30), .a, tolerance = 1e-14)
    expect_equal(.r(.dt, 2^-30), .a, tolerance = 1e-14)
  }
})
