# Reads of linCmtB() beside dosing records at one time and outside its range, on the stand-in host.

.rvEv <- function() data.frame(time = 0:3, cmt = c(0L, -1L, -1L, -1L), amt = c(100, 0, 0, 0), rate = 0)

test_that("an added steady state leaves the doses before it at its time as they are", {
  # everything is dosed with one f(): d A / d log f() is A
  .ev <- data.frame(time = c(0, 0, 3, 6), cmt = c(0L, 0L, -1L, -1L), amt = c(100, 50, 0, 0), rate = 0)
  .ss <- data.frame(type = c(0L, 13L, 0L, 0L), tau = c(0, 12, 0, 0), var = c(0, 50, 0, 0), cmt = 0L)
  .calls <- rbind(c(-16L, 0L), c(-16L, 7L), c(0L, -2L))
  # f() of central: bit 0 for -10, bit 8 for its lane of -16
  .got <- .hsRun(.ev, .hsPar(1, 0), 1, 0, useB = TRUE, calls = .calls, originMask = 257L, ss = .ss)$calls
  expect_equal(.got[, 1], .got[, 3], tolerance = 1e-10)
  expect_equal(.got[, 2], .got[, 3] / .hsPar(1, 0)[2], tolerance = 1e-10)
})

test_that("a delay the caller gives every dose follows a parameter that changes", {
  .th <- .hsTheta(c(1, 1, 0, 0, 0, 0, 0), 4)
  .th[3:4, 1] <- 2
  .calls <- rbind(c(-3L, -3L), c(-3L, 0L), c(-14L, -3L))
  .run <- function(lagMask) {
    .hsRun(.rvEv(), .th, 1, 0, useB = TRUE, calls = .calls, lagMask = lagMask, originMask = 1L)$calls
  }
  .got <- .run(0L)
  expect_equal(.got, .run(1L))
  expect_equal(.got[2:4, 1], 100 * exp(-c(1, 3, 5)), tolerance = 1e-10)
  expect_true(all(is.na(.got[3:4, 3])))
})

test_that("a read by a compartment the model does not have is NA", {
  .calls <- rbind(cbind(-9L, c(8L, 31L * 8L, 32L * 8L)), cbind(-10L, c(8L, 31L * 8L, 32L * 8L)))
  .got <- .hsRun(.rvEv(), .hsPar(1, 0), 1, 0, useB = TRUE, calls = .calls, lagMask = 1L, originMask = 1L)$calls
  expect_true(all(is.na(.got)))
})

test_that(".linCmtHostResolve() refuses a compartment vector of another length", {
  .t <- c(0, 1, 2)
  expect_error(
    .linCmtHostResolve(.t, .t, 0L, c(100, 0, 0), .hsTheta(.hsPar(1, 1), 3), 1L, matrix(-1L, 1, 2), 3L, 0L),
    "inconsistent inputs"
  )
})
