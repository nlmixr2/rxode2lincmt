# linCmtB() derivative reads made before the row's value call (#108): they
# used to index the thread slot's empty or left-over Jacobian.  A read now
# takes the row's value first, so its order does not matter.

# every read of the row: amounts and their Jacobian, the concentration
# gradient, and the dose-time derivative
.rfCalls <- function(ncmt, oral0) {
  .m <- ncmt + oral0
  .n <- 2L * ncmt + oral0
  .j <- expand.grid(r = seq_len(.m) - 1L, k = seq_len(.n) - 1L)
  rbind(
    .hsJgCalls(ncmt, oral0),
    cbind(.j$r, .j$k),
    cbind(seq_len(.m) - 1L, -2L),
    cbind(-3L, -3L)
  )
}

# leave a row of another shape (and other amounts) in the thread slot
.rfOther <- function(ncmt, oral0) {
  .n <- if (ncmt == 1L) 2L else 1L
  .hsRun(.hsEv(oral0), .hsPar(.n, oral0) * 1.7, .n, oral0, useB = TRUE)
}

test_that("linCmtB() reads made before the value call match those made after it", {
  for (.ncmt in 1:3) {
    for (.oral0 in 0:1) {
      for (.inf in c(FALSE, TRUE)) {
        .ev <- .hsEv(.oral0, infusion = .inf)
        .p <- .hsPar(.ncmt, .oral0)
        .calls <- .rfCalls(.ncmt, .oral0)
        for (.st in c(3L, 31L, 1L)) {
          .after <- .hsRun(.ev, .p, .ncmt, .oral0, useB = TRUE, sensType = .st, calls = .calls)
          .rfOther(.ncmt, .oral0)
          .first <- .hsRun(.ev, .p, .ncmt, .oral0, useB = TRUE, sensType = .st, calls = .calls, readFirst = TRUE)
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
  expect_identical(.hsRun(.ev, .p, 2L, 1L, useB = TRUE, calls = .calls, readFirst = TRUE), .after)
})

test_that("a read before the value call is 0 without a dose", {
  .ev <- data.frame(time = c(1, 2), cmt = -1L, amt = 0, rate = 0)
  .rfOther(1L, 0L)
  .b <- .hsRun(.ev, .hsPar(1L, 0L), 1L, 0L, useB = TRUE, calls = .hsJgCalls(1L, 0L), readFirst = TRUE)
  expect_identical(.b$calls, matrix(0, 2, 2))
})

test_that("a carry sentinel between the value and a read does not solve the row again", {
  .ev <- .hsEv(0L)
  .p <- .hsPar(1L, 0L)
  .solves <- function(calls) {
    .linCmtSeqStats(TRUE)
    .hsRun(.ev, .p, 1L, 0L, useB = TRUE, calls = calls)
    .linCmtSeqStats(TRUE)
  }
  .read <- cbind(-2L, 0L)
  .carry <- cbind(-4L, 0L)
  expect_identical(.solves(rbind(.carry, .read)), .solves(rbind(.read, .carry)))
})
