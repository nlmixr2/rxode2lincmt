# The model evaluated at a dose rxode2 pushed itself (#99): ind->idx is -1 - k
# there, no record.  It was taken for a solved record: the amounts were read and
# the Hessians written before the start of their buffers.

# every read of the row: J, amounts, the concentration gradient and Hessian
.pdCalls <- function(ncmt, oral0) {
  .m <- ncmt + oral0
  .n <- 2L * ncmt + oral0
  .h <- expand.grid(k = seq_len(.n) - 1L, l = seq_len(.n) - 1L)
  .j <- expand.grid(r = seq_len(.m) - 1L, p = seq_len(.n) - 1L)
  rbind(
    cbind(.j$r, .j$p),
    cbind(seq_len(.m) - 1L, -2L),
    cbind(-2L, seq_len(.n) - 1L),
    cbind(-21L, .h$k * 7L + .h$l)
  )
}

for (.ncmt in 1:3) {
  for (.oral0 in 0:1) {
    test_that(sprintf("a pushed dose reads the row just solved (ncmt %d, oral %d)", .ncmt, .oral0), {
      .p <- .hsPar(.ncmt, .oral0)
      # a dose at 0 only, so the output pass reads each later record's amounts before a dose
      .ev <- data.frame(time = c(0, 0.5, 2, 6, 12), cmt = c(0L, rep(-1L, 4)), amt = c(100, 0, 0, 0, 0), rate = 0)
      .calls <- .pdCalls(.ncmt, .oral0)
      .b <- .hsRun(.ev, .p, .ncmt, .oral0, useB = TRUE, ndiff = 255L, calls = .calls, pushed = TRUE)
      expect_false(anyNA(.b$calls))
      expect_equal(.b$pushed[-1, 1], .b$val[-1], tolerance = 1e-14)
      expect_equal(.b$pushed[-1, -1], .b$calls[-1, ], tolerance = 1e-12)

      .which <- cbind(seq_len(.ncmt + .oral0) - 1L, 0L)
      .a <- .hsRun(.ev, .p, .ncmt, .oral0, calls = .which, pushed = TRUE)
      expect_equal(.a$pushed[-1, 1], .a$val[-1], tolerance = 1e-14)
      expect_equal(.a$pushed[-1, -1], .a$calls[-1, ], tolerance = 1e-14)
    })

    test_that(sprintf("a pushed dose leaves the solve as it is (ncmt %d, oral %d)", .ncmt, .oral0), {
      .p <- .hsPar(.ncmt, .oral0)
      .ev <- .hsEv(.oral0, infusion = TRUE)
      # the dose-time, origin and carry calls too
      .calls <- rbind(.pdCalls(.ncmt, .oral0), cbind(c(-3L, -9L, -10L, -11L), c(-3L, 7L, 7L, 7L)))
      .run <- function(pushed, calls, ...) {
        .r <- .hsRun(.ev, .p, .ncmt, .oral0, ndiff = 255L, calls = calls, pushed = pushed, ...)
        .r[c("val", "lhs", "state", "calls")]
      }
      expect_identical(
        .run(TRUE, .calls, useB = TRUE, originMask = 1L),
        .run(FALSE, .calls, useB = TRUE, originMask = 1L)
      )
      .which <- cbind(seq_len(.ncmt + .oral0) - 1L, 0L)
      expect_identical(.run(TRUE, .which), .run(FALSE, .which))
    })
  }
}

test_that("a pushed dose sees the doses given at its time", {
  # records 2 and 5 are at the time of the bolus before them: no advance between
  .ev <- data.frame(
    time = c(0, 0, 1, 2, 2, 3),
    cmt = c(1L, -1L, -1L, 1L, -1L, -1L),
    amt = c(100, 0, 0, 40, 0, 0),
    rate = 0
  )
  .p <- .hsPar(2L, 1L)
  .ini <- c(5, 30, 7)
  .calls <- .pdCalls(2L, 1L)
  .b <- .hsRun(.ev, .p, 2L, 1L, useB = TRUE, ndiff = 255L, calls = .calls, inits = .ini, pushed = TRUE)
  .a <- .hsRun(.ev, .p, 2L, 1L, inits = .ini, pushed = TRUE)
  expect_equal(.b$pushed[2, 1], 130 / .p[2])
  for (.i in c(2L, 5L)) {
    expect_equal(.b$pushed[.i, 1], .b$lhs[.i], tolerance = 1e-14)
    expect_equal(.a$pushed[.i, 1], .a$lhs[.i], tolerance = 1e-14)
  }
  # the Hessian's amounts have the later bolus too, which adds none to the amounts' own
  .jac <- .calls[, 1] >= 0L
  expect_equal(.b$pushed[5, -1][.jac], .b$calls[5, .jac], tolerance = 1e-12)
})

test_that("a pushed dose before the first advance has no Hessians of the solve before", {
  .ev <- data.frame(time = c(0, 0, 1, 4), cmt = c(0L, -1L, -1L, -1L), amt = c(100, 0, 0, 0), rate = 0)
  .calls <- cbind(-21L, c(0L, 1L, 7L))
  .h <- .hsRun(.ev, .hsPar(1L, 0L), 1L, 0L, useB = TRUE, ndiff = 255L, calls = .calls, pushed = 2L)
  expect_true(all(.h$calls[4, ] != 0)) # what the first solve ended with
  expect_equal(.h$pushed[2, -1], c(0, 0, 0))
  expect_equal(.h$pushed[4, -1], .h$calls[4, ], tolerance = 1e-12)
})

test_that("a pushed dose steps no carry", {
  .ev <- .hsEv(1L)
  .r <- .hsRun(.ev, .hsPar(2L, 1L), 2L, 1L, useB = TRUE, calls = cbind(c(-4L, -5L, -7L, -32L), 0L), pushed = TRUE)
  expect_true(all(is.na(.r$pushed[, -1])))
  expect_false(anyNA(.r$pushed[-1, 1]))
})
