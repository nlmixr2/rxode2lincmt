# The second-order reads (which1 = -21) at events: differences of the value
# with the parameters moved, two at a time.

.heCheck <- function(ev, ncmt, oral0) {
  .p <- .hsPar(ncmt, oral0)
  .k <- c(seq_len(2L * ncmt), if (oral0) 7L) # position in theta
  .id <- c(seq_len(2L * ncmt), if (oral0) 2L * ncmt + 1L) - 1L # position in the read
  .kl <- subset(expand.grid(i = seq_along(.k), j = seq_along(.k)), i <= j)
  .b <- .hsRun(ev, .p, ncmt, oral0, useB = TRUE, ndiff = 255L, calls = cbind(-21L, .id[.kl$i] * 7L + .id[.kl$j]))$calls
  .f <- function(d) .hsRun(ev, .p + d, ncmt, oral0)$lhs
  for (.r in seq_len(nrow(.kl))) {
    .d1 <- replace(numeric(7), .k[.kl$i[.r]], .p[.k[.kl$i[.r]]] * 1e-3)
    .d2 <- replace(numeric(7), .k[.kl$j[.r]], .p[.k[.kl$j[.r]]] * 1e-3)
    .fd <- (.f(.d1 + .d2) - .f(.d1 - .d2) - .f(.d2 - .d1) + .f(-.d1 - .d2)) / (4 * sum(.d1) * sum(.d2))
    expect_equal(.b[, .r], .fd, tolerance = 1e-4)
  }
}
.heShapes <- list(c(1L, 0L), c(1L, 1L), c(2L, 0L), c(3L, 1L))

test_that("the second derivatives start over at a reset", {
  .ev <- data.frame(
    time = c(0, 3, 6, 6.5, 7, 9, 12),
    cmt = c(0, -1, -3, -1, 0, -1, -1),
    amt = c(100, 0, 0, 0, 80, 0, 0),
    rate = 0
  )
  for (.s in .heShapes) {
    .heCheck(.ev, .s[1], .s[2])
  }
})

test_that("the concentration's second derivatives hold a dose given at the record", {
  for (.s in .heShapes) {
    .c <- .s[2] # the central compartment
    .ev <- data.frame(
      time = c(0, 0, 3, 6, 6, 9),
      cmt = c(.c, -1, -1, .c, -1, -1),
      amt = c(100, 0, 0, 50, 0, 0),
      rate = 0
    )
    .heCheck(.ev, .s[1], .s[2])
  }
})
