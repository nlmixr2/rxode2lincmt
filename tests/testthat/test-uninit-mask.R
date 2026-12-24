# An ndiff mask with none of the model's own parameters (here only ka and p5
# for a 2-compartment model without a depot) selects no sensitivity
# direction.  linCmtB() used to return a concentration read from memory
# nobody wrote; it now treats the mask as "every parameter", like ndiff = 0.
test_that("a linCmtB() mask without the model's parameters gives the concentration", {
  ev <- data.frame(time = c(0, 0.5, 1, 2, 4, 8), cmt = c(1L, rep(-1L, 5)), amt = c(100, rep(0, 5)), rate = 0)
  th <- c(2, 20, 3, 40, 1, 80, 1.1)
  for (trans in c(1L, 2L, 11L)) {
    if (trans == 2L) {
      th <- c(0.1, 20, 0.15, 0.5, 0.01, 0.2, 1.1)
    }
    ref <- .hsRun(ev, th, 2L, 0L, useB = TRUE, ndiff = 3L, trans = trans)$val
    expect_true(all(is.finite(ref[-1])))
    for (nd in c(1L, 64L, 65L)) {
      for (rep in 1:2) {
        got <- .hsRun(ev, th, 2L, 0L, useB = TRUE, ndiff = nd, trans = trans)$val
        expect_equal(got, ref, tolerance = 1e-10)
      }
    }
  }
})

# A Hessian-only mask (diffHess alone) differentiates every parameter too.
test_that("a linCmtB() Hessian-only mask gives the full-mask Hessians", {
  ev <- data.frame(time = c(0, 0.5, 1, 2, 4, 8), cmt = c(1L, rep(-1L, 5)), amt = c(100, rep(0, 5)), rate = 0)
  th <- c(2, 20, 3, 40, 1, 80, 1.1)
  .kl <- expand.grid(k = 0:3, l = 0:3)
  .calls <- cbind(-21L, .kl$k * 7L + .kl$l)
  ref <- .hsRun(ev, th, 2L, 0L, useB = TRUE, ndiff = 255L, calls = .calls)$calls
  expect_true(all(is.finite(ref[-1, ])))
  expect_true(any(ref[-1, ] != 0))
  for (nd in c(128L, 129L)) {
    got <- .hsRun(ev, th, 2L, 0L, useB = TRUE, ndiff = nd, calls = .calls)$calls
    expect_equal(got, ref, tolerance = 1e-10)
  }
})

test_that("linCmtModelDouble() rejects an unknown compartment count", {
  expect_error(
    linCmtModelDouble(
      0.5,
      2,
      20,
      3,
      40,
      1,
      80,
      0,
      rep(0, 4 + 4 * 8),
      0,
      4L,
      0L,
      1L,
      TRUE,
      0L,
      0,
      0,
      0,
      0L,
      0L,
      3L
    ),
    "Unknown linear compartment model"
  )
})
