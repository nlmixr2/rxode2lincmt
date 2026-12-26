# Second-order reads (which1 = -21, the Hessian of the central concentration
# over the linCmt() parameters) follow a modeled lag, rate or duration: the
# kernel solves the doses rxode2 hands it (shifted in time, with the
# infusion's rate and stop), so the reads match central differences of the
# first-order reads (which1 = -2) for those doses.

# Doses at a lagged time (lag 0.37) and an infusion whose rate and stop are
# the modeled ones (rate 50, duration 2.13), observations off every kink
.hlEv <- function(infusion, lag = 0.37) {
  .t <- c(0, 12) + lag
  .d <- if (infusion) {
    data.frame(time = c(.t[1], .t[1] + 2.13, .t[2], .t[2] + 2.13), cmt = 1L, amt = 0, rate = c(50, -50, 50, -50))
  } else {
    data.frame(time = .t, cmt = 0L, amt = 100, rate = 0)
  }
  .ev <- rbind(.d, data.frame(time = c(0.2, 1.1, 3.3, 5.9, 9.4, 13.1, 14.7, 20.3), cmt = -1L, amt = 0, rate = 0))
  .ev <- .ev[order(.ev$time), ]
  rownames(.ev) <- NULL
  .ev
}

test_that("second-order reads follow a lagged bolus and a modeled rate/duration infusion", {
  .p <- .hsPar(1L, 1L)
  .slots <- c(0L, 1L, 2L) # p1 (cl), v1, ka
  for (.inf in c(FALSE, TRUE)) {
    .ev <- .hlEv(.inf)
    .calls <- cbind(-21L, as.vector(outer(.slots, .slots, function(k, l) k * 7L + ifelse(l == 2L, 2L, l))))
    .h <- .hsRun(.ev, .p, 1L, 1L, useB = TRUE, ndiff = 255L, calls = .calls, lagMask = 1L, originMask = 1L)$calls
    expect_false(anyNA(.h))
    .col <- c(1L, 2L, 7L)
    for (.k in seq_along(.slots)) {
      for (.l in seq_along(.slots)) {
        .up <- .p
        .dn <- .p
        .step <- 1e-5 * abs(.p[.col[.l]])
        .up[.col[.l]] <- .up[.col[.l]] + .step
        .dn[.col[.l]] <- .dn[.col[.l]] - .step
        .g <- cbind(-2L, .slots[.k])
        .cUp <- .hsRun(.ev, .up, 1L, 1L, useB = TRUE, calls = .g, lagMask = 1L, originMask = 1L)$calls
        .cDn <- .hsRun(.ev, .dn, 1L, 1L, useB = TRUE, calls = .g, lagMask = 1L, originMask = 1L)$calls
        .fd <- (.cUp - .cDn) / (2 * .step)
        .a <- .h[, (.k - 1L) * length(.slots) + .l]
        .w <- !is.na(.a) & is.finite(.fd)
        expect_true(sum(.w) > 5L)
        expect_equal(.a[.w], as.vector(.fd)[.w], tolerance = 1e-6)
      }
    }
  }
})
