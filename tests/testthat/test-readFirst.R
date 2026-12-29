# linCmtB() derivative reads made before the row's value call (#108): they
# used to index the thread slot's empty or left-over Jacobian.  A read now
# takes the row's value first, so its order does not matter.

# every read of the row: the concentration gradient, the amounts' Jacobian,
# the amounts and the dose-time derivative
.rfCalls <- function(ncmt, oral0) {
  .n <- seq_len(2L * ncmt + oral0) - 1L
  .m <- seq_len(ncmt + oral0) - 1L
  rbind(cbind(-2L, .n), as.matrix(expand.grid(.m, .n)), cbind(.m, -2L), cbind(-3L, -3L))
}

# what a run that reads after the value returns too
.rfOut <- c("val", "lhs", "state", "calls")

test_that("linCmtB() reads made before the value call match those made after it", {
  for (.ncmt in 1:3) {
    for (.oral0 in 0:1) {
      for (.inf in c(FALSE, TRUE)) {
        .ev <- .hsEv(.oral0, infusion = .inf)
        .p <- .hsPar(.ncmt, .oral0)
        .calls <- .rfCalls(.ncmt, .oral0)
        .other <- if (.ncmt == 1L) 2L else 1L
        for (.st in c(3L, 31L, 1L)) {
          .after <- .hsRun(.ev, .p, .ncmt, .oral0, useB = TRUE, sensType = .st, calls = .calls)
          # leave a row of another shape in the thread slot
          .hsRun(.ev, .hsPar(.other, .oral0) * 1.7, .other, .oral0, useB = TRUE)
          .first <- .hsRun(.ev, .p, .ncmt, .oral0, useB = TRUE, sensType = .st, calls = .calls, readFirst = TRUE)[
            .rfOut
          ]
          expect_true(all(is.finite(.after$calls)))
          expect_identical(
            .first,
            .after,
            label = sprintf("%d cmt, oral %d, inf %s, sens %d", .ncmt, .oral0, .inf, .st)
          )
        }
      }
    }
  }
})

test_that("a read before the value call takes its own subject's row", {
  .ev <- .hsEv(1L)
  .p <- .hsPar(2L, 1L)
  .calls <- .rfCalls(2L, 1L)
  .after <- .hsRun(.ev, .p, 2L, 1L, useB = TRUE, calls = .calls)
  .hsRun(.ev, .p * 1.7, 2L, 1L, useB = TRUE, calls = .calls)
  expect_identical(.hsRun(.ev, .p, 2L, 1L, useB = TRUE, calls = .calls, readFirst = TRUE)[.rfOut], .after)
})

test_that("a read before the value call is 0 without a dose", {
  .ev <- data.frame(time = c(1, 2), cmt = -1L, amt = 0, rate = 0)
  .hsRun(.hsEv(0L), .hsPar(2L, 0L), 2L, 0L, useB = TRUE)
  .b <- .hsRun(.ev, .hsPar(1L, 0L), 1L, 0L, useB = TRUE, calls = .hsJgCalls(1L, 0L), readFirst = TRUE)
  expect_identical(.b$calls, matrix(0, 2, 2))
})

test_that("a first-order read before the value call keeps the carried Hessians", {
  .ev <- .hsEv(1L)
  .p <- .hsPar(2L, 1L)
  .kl <- expand.grid(k = 0:4, l = 0:4)
  .hess <- cbind(-21L, .kl$k * 7L + .kl$l)
  # the last: a carry sentinel between the read and the value call
  for (.read in list(cbind(-3L, -3L), cbind(-2L, 0L), cbind(0L, 0L), cbind(c(-2L, -4L), 0L))) {
    .calls <- rbind(.read, .hess)
    .after <- .hsRun(.ev, .p, 2L, 1L, useB = TRUE, ndiff = 255L, calls = .calls)
    expect_true(all(is.finite(.after$calls)) && any(.after$calls[, -seq_len(nrow(.read))] != 0))
    .first <- .hsRun(.ev, .p, 2L, 1L, useB = TRUE, ndiff = 255L, calls = .calls, readFirst = TRUE)[.rfOut]
    expect_identical(.first, .after)
  }
})

test_that("after a sentinel the calc_lhs pass reads the amounts its record's dose left", {
  .ev <- data.frame(time = 0:2, cmt = c(-1L, 0L, -1L), amt = c(0, 100, 0), rate = 0)
  for (.sentinel in c(-3L, -4L)) {
    .calls <- rbind(c(0L, -2L), c(.sentinel, 0L))
    .b <- .hsRun(.ev, .hsPar(1L, 0L), 1L, 0L, useB = TRUE, calls = .calls, readFirst = TRUE)
    expect_equal(.b$solveCalls[, 1], c(0, 100, 100 * exp(-0.1)))
  }
})

test_that("a sentinel between the value and a read leaves the read on the value's row", {
  .ev <- data.frame(time = 0:2, cmt = c(-1L, 0L, -1L), amt = c(0, 100, 0), rate = 0)
  for (.sentinel in c(-3L, -4L)) {
    .calls <- rbind(c(-1L, -1L), c(.sentinel, 0L), c(0L, -2L))
    .b <- .hsRun(.ev, .hsPar(1L, 0L), 1L, 0L, useB = TRUE, calls = .calls, readFirst = TRUE)
    expect_equal(.b$solveCalls[, 3], 20 * .b$solveCalls[, 1])
    # without the value call the reads are the same
    .r <- .hsRun(.ev, .hsPar(1L, 0L), 1L, 0L, useB = TRUE, calls = .calls[-1, ], readFirst = TRUE)
    expect_identical(.r$solveCalls, .b$solveCalls[, -1])
  }
})

test_that("a carry sentinel between the value and a read does not solve the row again", {
  .solves <- function(calls) {
    .linCmtSeqStats(TRUE)
    .hsRun(.hsEv(0L), .hsPar(1L, 0L), 1L, 0L, useB = TRUE, calls = calls)
    .linCmtSeqStats(TRUE)
  }
  .read <- cbind(-2L, 0L)
  .carry <- cbind(-4L, 0L)
  expect_identical(.solves(rbind(.carry, .read)), .solves(rbind(.read, .carry)))
})
