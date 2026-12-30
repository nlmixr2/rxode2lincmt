test_that("linCmtAdjObs transposes records that drop amounts and dose several compartments", {
  set.seed(1)
  worst <- 0
  for (ncmt in 1:3) {
    for (oral in 0:1) {
      .na <- ncmt + oral
      th <- c(2.1, 21, 3.3, 43, 0.9, 61)[seq_len(2 * ncmt)]
      if (oral) {
        th <- c(th, 1.3)
      }
      nr <- 8
      # columns dt rd rc ss tau tinf amt cmt carry drop[4] more[4]
      m <- matrix(0, nr, 17)
      m[, 1] <- c(0, 1, 2, 1.5, 3, 1, 2, 4)
      m[, 3] <- c(0, 0, 10, 10, 0, 0, 0, 0)
      m[, 7] <- c(100, 0, 0, 0, 40, 0, 25, 0)
      m[, 8] <- c(0, 0, 0, 0, if (ncmt > 1) oral + 1 else oral, 0, oral + ncmt - 1, 0)
      m[3, 9 + seq_len(.na)] <- 1 # reset
      m[5, 9 + oral + 1] <- 1 # replace central
      m[7, 9 + oral + ncmt] <- 0.6 # multiply the last compartment
      m[5, 13 + .na] <- 15 # a second dose on the record
      lane <- seq_along(th) - 1L
      nl <- length(lane)
      wH <- rnorm(nr)
      wA <- rnorm(nr * nl)
      o <- .Call(
        rxode2lincmt:::`_rxode2lincmt_lcAdjObs`,
        as.integer(ncmt),
        as.integer(oral),
        1L,
        th,
        as.integer(lane),
        m,
        wH,
        wA
      )
      for (i in 1:3) {
        worst <- max(worst, abs(o[[i]] - o[[i + 3]]) / (abs(o[[i + 3]]) + 1e-3))
      }
    }
  }
  expect_lt(worst, 1e-8)
})
