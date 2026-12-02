# The eta carry's pair selection (which1 = -40): selected pairs are bitwise
# the full carry's, the others read NA.  Helpers are in helper-etaCarry.R
# and helper-hostSim.R.

# every slot and pair of nE directions populated, F on the depot when oral
.epLayout <- function(ncmt, oral0, nE, seed = 7L) {
  set.seed(seed)
  .p <- .hsPar(ncmt, oral0)
  .k <- seq_len(2L * ncmt + oral0) - 1L
  .sc <- .p[ifelse(.k == 2L * ncmt, 7L, .k + 1L)]
  .g1 <- expand.grid(r = .k, a = seq_len(nE) - 1L)
  .g1$g <- .sc[.g1$r + 1L] * runif(nrow(.g1), -0.3, 0.3)
  .pr <- expand.grid(a = seq_len(nE) - 1L, b = seq_len(nE) - 1L)
  .pr <- .pr[.pr$a <= .pr$b, ]
  .g2 <- merge(data.frame(r = .k), .pr)
  .g2$g <- .sc[.g2$r + 1L] * runif(nrow(.g2), -0.1, 0.1)
  .f1 <- NULL
  .f2 <- NULL
  if (oral0) {
    .f1 <- data.frame(r = 0L, a = seq_len(nE) - 1L, g = runif(nE, -0.2, 0.2))
    .f2 <- data.frame(r = 0L, .pr, g = runif(nrow(.pr), -0.05, 0.05))
  }
  .ecLayout(.g1, .g2, .f1, .f2)
}

.epCase <- function(ncmt, oral0) {
  .ev <- .hsEv(oral0)
  .th <- .hsTheta(.hsPar(ncmt, oral0), nrow(.ev))
  .th[.ev$time >= 6, 1] <- 1.3 * .th[1, 1]
  list(ev = .ev, theta = .th)
}

# C2 columns (and S2 columns for m amounts) of the 0-based pairs in p, both
# orders
.epCols <- function(p) {
  unique(c(p[, 1] * 16L + p[, 2], p[, 2] * 16L + p[, 1])) + 1L
}
.epColsS <- function(cols, m) {
  as.vector(outer(cols - 1L, seq_len(m) - 1L, function(.c, .r) .r * 256L + .c)) + 1L
}

.epPairs <- function(p, from = 0L) cbind(p, from)

test_that("a pair selection gives the full carry's selected pairs bitwise, NA elsewhere", {
  .nE <- 4L
  # an eta x theta block with two diagonals, so directions 2 and 3 run their
  # diagonal pass for the first order only; and one without direction 0's diagonal
  .sets <- list(
    rbind(c(0L, 0L), c(1L, 1L), c(0L, 2L), c(0L, 3L), c(1L, 2L), c(1L, 3L)),
    rbind(c(2L, 1L), c(3L, 3L))
  )
  for (.cfg in list(c(1L, 0L), c(2L, 1L), c(3L, 1L))) {
    .cs <- .epCase(.cfg[1], .cfg[2])
    .m <- sum(.cfg)
    .lay <- .epLayout(.cfg[1], .cfg[2], .nE)
    .full <- .ecRun(.cs$ev, .cs$theta, .cfg[1], .cfg[2], list(.lay))$passes[[1]]
    .all <- .epCols(as.matrix(expand.grid(seq_len(.nE) - 1L, seq_len(.nE) - 1L)))
    expect_false(anyNA(.full$C2[, .all]))
    expect_true(any(.full$C2[, .all] != 0))
    for (.p in .sets) {
      .sel <- .lay
      .sel$pairs <- .epPairs(.p)
      .r <- .ecRun(.cs$ev, .cs$theta, .cfg[1], .cfg[2], list(.sel))$passes[[1]]
      expect_identical(.r$C1, .full$C1)
      .col <- .epCols(.p)
      expect_identical(.r$C2[, .col], .full$C2[, .col])
      expect_true(all(is.na(.r$C2[, -.col])))
      .colS <- .epColsS(.col, .m)
      expect_identical(.r$S2[, .colS], .full$S2[, .colS])
      expect_true(all(is.na(.r$S2[, -.colS])))
    }
  }
})

test_that("a pair selected mid-pass reads NA until the next pass; the selection is row-local", {
  .cs <- .epCase(2L, 1L)
  .lay <- .epLayout(2L, 1L, 3L)
  .full <- .ecRun(.cs$ev, .cs$theta, 2L, 1L, list(.lay))$passes[[1]]
  .sel <- .lay
  .sel$pairs <- rbind(.epPairs(rbind(c(0L, 0L))), .epPairs(rbind(c(1L, 2L)), 5L))
  .now <- .lay
  .now$pairs <- .epPairs(rbind(c(0L, 0L), c(1L, 2L)))
  .r <- .ecRun(.cs$ev, .cs$theta, 2L, 1L, list(.sel, .now, .lay))$passes
  expect_true(all(is.na(.r[[1]]$C2[, .epCols(rbind(c(1L, 2L)))])))
  .c00 <- .epCols(rbind(c(0L, 0L)))
  expect_identical(.r[[1]]$C2[, .c00], .full$C2[, .c00])
  # selected from the first record: exact
  .c <- .epCols(rbind(c(0L, 0L), c(1L, 2L)))
  expect_identical(.r[[2]]$C2[, .c], .full$C2[, .c])
  expect_true(all(is.na(.r[[2]]$C2[, -.c])))
  # a pass that selects nothing carries every pair, whatever came before
  expect_identical(.r[[3]], .full)
})

test_that("the eta carry hook rejects a pair outside the directions", {
  .cs <- .epCase(1L, 0L)
  .lay <- .epLayout(1L, 0L, 2L)
  .lay$pairs <- .epPairs(rbind(c(0L, 16L)))
  expect_error(.ecRun(.cs$ev, .cs$theta, 1L, 0L, list(.lay)), "out of range")
  expect_identical(.linCmtEtaPairMask(), 1L)
})

test_that("a pair selection is encoded with the stride (which1 = -39)", {
  .nDir <- 18L
  .w <- seq(-0.3, 0.3, length.out = .nDir)
  .u <- seq(0.2, -0.1, length.out = .nDir)
  .sel <- list(c(0L, 0L), c(3L, 17L), c(17L, 17L), c(2L, 5L))
  .full <- .etaRun(.nDir, 20L, .w, .u)
  .x <- .etaRun(.nDir, 20L, .w, .u, sel = .sel)
  .on <- vapply(
    .x$c$pairs,
    function(p) any(vapply(.sel, function(s) all(s + 1L == p), logical(1))),
    logical(1)
  )
  expect_identical(sum(.on), length(.sel))
  expect_identical(.x$r$calls[, .x$c$read1], .full$r$calls[, .full$c$read1])
  .r2 <- .x$r$calls[, .x$c$read2]
  .f2 <- .full$r$calls[, .full$c$read2]
  expect_identical(.r2[, .on], .f2[, .on])
  expect_true(all(is.finite(.f2)))
  expect_true(all(is.na(.r2[, !.on])))
})
