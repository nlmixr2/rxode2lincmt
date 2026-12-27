# Value rows with a new parameter set on every row (rxode2lincmt#102): what the kernel keeps per parameter set
# is built again at each of them.

# n rows of (p1, v1, p2, p3, p4, p5, ka), log-normal around rates of 1 / 12 to 1 / 70, in micro constants
.vtPar <- function(n, ncmt, oral0, sd) {
  set.seed(102)
  .p <- c(0.13, 1, 0.27, 0.13, 0.1, 0.015, 1.2)
  .p[c(FALSE, FALSE, ncmt < 2, ncmt < 2, ncmt < 3, ncmt < 3, oral0 == 0)] <- 0
  .par <- matrix(rep(.p, each = n), n) * exp(matrix(rnorm(7 * n, 0, sd), n))
  .par[, 2] <- 1
  .par
}

# the largest difference of a row, relative to its sum, to the matrix exponential of the same step; rows in turn start
# from the amounts of the row before
.vtErr <- function(dt, par, ncmt, oral0, rate) {
  .y0 <- c(100, 30, 20, 10)[seq_len(ncmt + oral0)]
  .r <- .linCmtValueCacheCheck(dt, par, ncmt, oral0, 2L, .y0, rate)
  expect_identical(.r$cached, .r$direct)
  .from <- rbind(.y0, .r$cached)
  .err <- vapply(
    seq_along(dt),
    function(i) {
      .p <- par[i, ]
      .k <- .lcRateMatrix(ncmt, oral0, .p[1], 1, .p[3], .p[3] / .p[4], .p[5], .p[5] / .p[6], .p[7])
      .ref <- .lcAmounts(.k, dt[i], .from[i, ], c(rate, numeric(ncmt - 1)))
      max(abs(.r$cached[i, ] - .ref)) / sum(.ref)
    },
    0
  )
  max(.err)
}

test_that("a new parameter set on every row gives the amounts of the matrix exponential", {
  .dt <- rep(c(0.02, 0.7, 1.9, 6, 0.2, 24), 20)
  for (.ncmt in 1:3) {
    for (.oral in 0:1) {
      .par <- .vtPar(length(.dt), .ncmt, .oral, 0.4)
      for (.rate in list(numeric(1 + .oral), rep(25, 1 + .oral))) {
        expect_lt(.vtErr(.dt, .par, .ncmt, .oral, .rate), 1e-9)
      }
    }
  }
})
