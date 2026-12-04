# The sensitivity to the initial amounts (which1 = -11): d (output) / d A0_j,
# so a model whose initial amounts depend on the parameters (an initial
# concentration, A0 = c0*v) gets its gradient as the kernel's (-2) plus this
# read times d A0 / d theta.

.isW2 <- function(j, out = 7L) as.integer(j * 8L + out)

.isInits <- function(m) c(30, 50, 10, 5)[seq_len(m)]

.isEv <- function(oral0) {
  data.frame(
    time = c(0, 0, 0.5, 2, 6, 12, 12, 12.5, 18, 24),
    cmt = c(-1L, 0L, -1L, -1L, -1L, oral0, -1L, -1L, -1L, -1L),
    amt = c(0, 100, 0, 0, 0, 40, 0, 0, 0, 0),
    rate = 0
  )
}

.isMask <- function(m) bitwShiftL(1L, m) - 1L

.isRel <- function(a, b) max(abs(a - b)) / (max(abs(b)) + 1e-8)

test_that("which1 = -11 is the derivative in each initial amount", {
  for (.oral0 in 0:1) {
    for (.ncmt in 1:3) {
      .m <- .ncmt + .oral0
      .ev <- .isEv(.oral0)
      .p <- .hsPar(.ncmt, .oral0)
      .ini <- .isInits(.m)
      .j <- seq_len(.m) - 1L
      # the concentration, then every amount, per initial amount
      .w2 <- c(.isW2(.j), as.vector(outer(.j, .j, function(j, r) .isW2(j, r))))
      .b <- .hsRun(
        .ev,
        .p,
        .ncmt,
        .oral0,
        useB = TRUE,
        calls = cbind(-11L, .w2),
        originMask = .isMask(.m),
        inits = .ini
      )
      expect_false(anyNA(.b$calls))
      for (.k in seq_along(.j)) {
        .h <- 1e-3
        .up <- .ini
        .up[.k] <- .up[.k] + .h
        .dn <- .ini
        .dn[.k] <- .dn[.k] - .h
        .su <- .hsRun(.ev, .p, .ncmt, .oral0, inits = .up)
        .sd <- .hsRun(.ev, .p, .ncmt, .oral0, inits = .dn)
        expect_lt(.isRel(.b$calls[, .k], (.su$lhs - .sd$lhs) / (2 * .h)), 1e-7)
        for (.r in seq_len(.m)) {
          .col <- .m + (.r - 1L) * .m + .k
          .fd <- (.su$state[, .r] - .sd$state[, .r]) / (2 * .h)
          expect_lt(.isRel(.b$calls[, .col], .fd), 1e-7)
        }
      }
    }
  }
})

test_that("-2 plus -11 times d A0 / d v is the gradient of an initial concentration", {
  .c0 <- 2.5
  for (.oral0 in 0:1) {
    for (.ncmt in 1:3) {
      .m <- .ncmt + .oral0
      .ev <- .isEv(.oral0)
      .p <- .hsPar(.ncmt, .oral0)
      # central starts at c0 * v
      .iniOf <- function(p) {
        .i <- numeric(.m)
        .i[.oral0 + 1L] <- .c0 * p[2]
        .i
      }
      .b <- .hsRun(
        .ev,
        .p,
        .ncmt,
        .oral0,
        useB = TRUE,
        calls = rbind(c(-2L, 1L), c(-11L, .isW2(.oral0))),
        originMask = .isMask(.m),
        inits = .iniOf(.p)
      )
      .grad <- .b$calls[, 1] + .b$calls[, 2] * .c0
      .h <- 1e-6 * .p[2]
      .up <- .p
      .up[2] <- .up[2] + .h
      .dn <- .p
      .dn[2] <- .dn[2] - .h
      .fUp <- .hsRun(.ev, .up, .ncmt, .oral0, inits = .iniOf(.up))$lhs
      .fDn <- .hsRun(.ev, .dn, .ncmt, .oral0, inits = .iniOf(.dn))$lhs
      .fd <- (.fUp - .fDn) / (2 * .h)
      expect_lt(.isRel(.grad, .fd), 1e-6)
    }
  }
})

test_that("a steady state leaves nothing of the initial amounts", {
  .ev <- data.frame(
    time = c(0, 2, 6, 12),
    cmt = c(0L, -1L, -1L, -1L),
    amt = c(100, 0, 0, 0),
    rate = 0
  )
  .ss <- data.frame(
    type = c(3L, 0L, 0L, 0L),
    tau = c(12, 0, 0, 0),
    var = c(100, 0, 0, 0),
    cmt = 0L
  )
  .b <- .hsRun(
    .ev,
    .hsPar(2L, 1L),
    2L,
    1L,
    useB = TRUE,
    calls = cbind(-11L, .isW2(0:2)),
    originMask = 7L,
    ss = .ss,
    inits = c(30, 50, 10)
  )
  expect_equal(.b$calls[-1, ], matrix(0, 3, 3))
})

test_that("which1 = -11 is NA without the per-origin decomposition", {
  .b <- .hsRun(.isEv(0L), .hsPar(1L, 0L), 1L, 0L, useB = TRUE, calls = cbind(-11L, .isW2(0L)), inits = 30)
  expect_true(all(is.na(.b$calls)))
})
