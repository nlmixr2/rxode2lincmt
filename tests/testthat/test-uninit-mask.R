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
