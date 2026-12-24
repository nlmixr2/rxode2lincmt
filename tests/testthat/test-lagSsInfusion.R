# The lag reads beside a steady-state infusion: the running infusion's rate is in the system's
# right-hand side, so d/dL = -dA/dt holds there as for any other record.  The reference is the
# central difference (Richardson) of the value with the dose moved by the lag.

# .hsSsCase() with the infusion's stop: a constant infusion (type 1) ends at its record, one with an interval
# (type 2) two hours later
.lssCase <- function(type, to) {
  .cs <- .hsSsCase(type, to)
  .stop <- .cs$ev[1L, ]
  .stop$time <- if (type == 1L) 0 else .cs$ss$var[1L]
  .stop$rate <- -.cs$ev$rate[1L]
  .at <- sum(.cs$ev$time < .stop$time) + (type == 1L)
  .cs$ev <- rbind(.cs$ev[seq_len(.at), ], .stop, .cs$ev[-seq_len(.at), ])
  .cs$ss <- rbind(.cs$ss[seq_len(.at), ], data.frame(type = 0L, tau = 0, var = 0, cmt = 0L), .cs$ss[-seq_len(.at), ])
  .cs$stop <- .at + 1L
  .cs
}

.lssRun <- function(.cs, .p, ncmt, oral0, calls = matrix(integer(0), 0, 2), lag = 0, mask = 1L) {
  .ev <- .cs$ev
  .i <- c(1L, .cs$stop) # the lag moves the infusion's start and stop
  .ev$time[.i] <- .ev$time[.i] + lag
  .hsRun(.ev, .p, ncmt, oral0, useB = TRUE, calls = calls, lagMask = mask, originMask = mask, ss = .cs$ss)
}

test_that("lag reads of a steady-state infusion match differences in the dose time", {
  for (.ncmt in 1:3) {
    for (.oral0 in 0:1) {
      # type 1 a constant infusion, type 2 an infusion with an interval; into each dosable
      # compartment, which is the lagged one
      for (.type in 1:2) {
        for (.to in 0:.oral0) {
          .lab <- sprintf("ncmt %d oral0 %d ss type %d into %d", .ncmt, .oral0, .type, .to)
          .cs <- .lssCase(.type, .to)
          .p <- .hsPar(.ncmt, .oral0)
          .mask <- as.integer(2^.to)
          .obs <- which(.cs$ev$cmt < 0L & .cs$ev$time > 0)
          .h <- 1e-2
          .d <- lapply(c(1, 2, 4), function(s) {
            (.lssRun(.cs, .p, .ncmt, .oral0, lag = .h / s, mask = .mask)$val[.obs] -
               .lssRun(.cs, .p, .ncmt, .oral0, lag = -.h / s, mask = .mask)$val[.obs]) /
              (2 * .h / s)
          })
          .r1 <- (4 * .d[[2]] - .d[[1]]) / 3
          .r2 <- (4 * .d[[3]] - .d[[2]]) / 3
          .fd <- (16 * .r2 - .r1) / 15
          # -3, and -9 summed over the origins
          .calls <- rbind(c(-3L, -3L), cbind(-9L, (0:.oral0) * 8L + 7L))
          .got <- .lssRun(.cs, .p, .ncmt, .oral0, .calls, mask = .mask)$calls[.obs, , drop = FALSE]
          expect_false(anyNA(.got), label = .lab)
          expect_equal(.got[, 1L], .fd, tolerance = 1e-7, label = paste(.lab, "-3"))
          expect_equal(rowSums(.got[, -1L, drop = FALSE]), .fd, tolerance = 1e-7, label = paste(.lab, "-9"))
        }
      }
    }
  }
})
