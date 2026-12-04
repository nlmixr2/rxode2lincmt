# The subject's evaluated initial amounts (ind->linCmtIni): rxode2 evaluates
# cmt(0) per subject (an initial concentration, central(0) <- c0*v), so
# op->inits holds only the model's default and the per-origin decomposition
# takes the subject's amounts from rxode2's accessor (.rxode2ptrs() slot 121).

.ihW2 <- function(q, out = 7L) as.integer(q * 8L + out)

.ihEv <- function(oral0) {
  data.frame(
    time = c(0, 0, 0.5, 2, 6, 12, 12, 12.5, 18, 24),
    cmt = c(-1L, 0L, -1L, -1L, -1L, oral0, -1L, -1L, -1L, -1L),
    amt = c(0, 100, 0, 0, 0, 40, 0, 0, 0, 0),
    rate = 0
  )
}

.ihCalls <- function(m) {
  .q <- seq_len(m) - 1L
  rbind(cbind(-10L, .ihW2(.q)), cbind(-9L, .ihW2(.q)), cbind(-11L, .ihW2(.q)))
}

test_that("the per-origin reads use the subject's initial amounts, not op->inits", {
  .c0 <- 2.5
  for (.oral0 in 0:1) {
    for (.ncmt in 1:3) {
      .m <- .ncmt + .oral0
      .ev <- .ihEv(.oral0)
      .p <- .hsPar(.ncmt, .oral0)
      .ini <- numeric(.m)
      .ini[.oral0 + 1L] <- .c0 * .p[2]
      .mask <- bitwShiftL(1L, .m) - 1L
      .calls <- .ihCalls(.m)
      # op->inits is the model's default 0; the subject starts at c0*v
      .b <- .hsRun(
        .ev,
        .p,
        .ncmt,
        .oral0,
        useB = TRUE,
        calls = .calls,
        originMask = .mask,
        inits = .ini,
        opInits = numeric(.m)
      )
      # the same as when op->inits holds the subject's amounts
      .ref <- .hsRun(.ev, .p, .ncmt, .oral0, useB = TRUE, calls = .calls, originMask = .mask, inits = .ini)
      expect_false(anyNA(.b$calls))
      expect_equal(.b$calls, .ref$calls, tolerance = 1e-12)
      # and the dose reads are the doses' alone
      .none <- .hsRun(.ev, .p, .ncmt, .oral0, useB = TRUE, calls = .calls, originMask = .mask)
      .dose <- seq_len(2L * .m)
      expect_equal(.b$calls[, .dose], .none$calls[, .dose], tolerance = 1e-10)
    }
  }
})

test_that("an rxode2 without the initial-amounts accessor falls back to op->inits", {
  .ev <- .ihEv(1L)
  .p <- .hsPar(2L, 1L)
  .ini <- c(30, 50, 10)
  .calls <- .ihCalls(3L)
  .b <- .hsRun(.ev, .p, 2L, 1L, useB = TRUE, calls = .calls, originMask = 7L, inits = .ini, hostIni = FALSE)
  .ref <- .hsRun(.ev, .p, 2L, 1L, useB = TRUE, calls = .calls, originMask = 7L, inits = .ini)
  expect_identical(.b$calls, .ref$calls)
})

test_that("linCmtHostSim refuses op->inits of the wrong length", {
  expect_error(
    .hsRun(.ihEv(1L), .hsPar(1L, 1L), 1L, 1L, inits = c(1, 2), opInits = 1),
    "inconsistent inputs"
  )
})
