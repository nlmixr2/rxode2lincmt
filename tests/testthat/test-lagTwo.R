# The second derivatives by one compartment's own lag (which1 = -17 with a
# parameter, -18 with the lag itself) in a model that lags both the depot and
# the central compartment, against Richardson central differences of the
# first-order read (which1 = -9), itself checked against the values.

.ltOut <- function(q, out) as.integer(q * 8L + out)
.ltOuts <- function(ncmt) c(7L, seq_len(ncmt + 1L) - 1L)

.ltRich <- function(f, h) {
  .d <- lapply(c(1, 2, 4), function(s) (f(h / s) - f(-h / s)) / (2 * h / s))
  .r1 <- (4 * .d[[2]] - .d[[1]]) / 3
  .r2 <- (4 * .d[[3]] - .d[[2]]) / 3
  (16 * .r2 - .r1) / 15
}

# depot boluses at 0 and 12 and central doses (boluses, or 2 h infusions) at 3
# and 15, moved by `lag` = (depot, central); ss: a steady-state depot bolus first
.ltCase <- function(lag = c(0.4, 0.7), infusion = FALSE, ss = FALSE) {
  .obs <- c(0.2, 0.9, 2, 2.9, 4.1, 5, 6.5, 9, 11.8, 13, 14.5, 16.2, 17, 20, 24)
  .ev <- rbind(
    data.frame(time = c(0, 12) + lag[1], cmt = 0L, amt = 100, rate = 0),
    if (infusion) {
      data.frame(time = c(3, 5, 15, 17) + lag[2], cmt = 1L, amt = 0, rate = c(30, -30, 30, -30))
    } else {
      data.frame(time = c(3, 15) + lag[2], cmt = 1L, amt = 60, rate = 0)
    },
    data.frame(time = .obs, cmt = -1L, amt = 0, rate = 0)
  )
  .ev <- .ev[order(.ev$time, -.ev$cmt), ]
  rownames(.ev) <- NULL
  .s <- data.frame(type = rep(0L, nrow(.ev)), tau = 0, var = 0, cmt = 0L)
  if (ss) {
    .first <- which(.ev$cmt == 0L)[1]
    .s$type[.first] <- 3L
    .s$tau[.first] <- 12
    .s$var[.first] <- 100
  }
  list(ev = .ev, ss = .s, obs = which(.ev$cmt == -1L))
}

.ltRun <- function(.c, p, ncmt, calls, lagMask = 3L, ...) {
  .hsRun(.c$ev, p, ncmt, 1L, useB = TRUE, calls = calls, lagMask = lagMask, originMask = 3L, ss = .c$ss, ...)
}

.ltRead <- function(.c, p, ncmt, calls, ...) {
  .ltRun(.c, p, ncmt, calls, ...)$calls[.c$obs, , drop = FALSE]
}

.ltCheck <- function(ncmt, infusion, ss) {
  .lag <- c(0.4, 0.7)
  .case <- function(lag) .ltCase(lag, infusion, ss)
  .c <- .case(.lag)
  .p <- .hsPar(ncmt, 1L)
  .idx <- .hsIdx(ncmt, 1L)
  .outs <- .ltOuts(ncmt)
  for (.q in 0:1) {
    .lab <- sprintf("ncmt %d infusion %s ss %s origin %d", ncmt, infusion, ss, .q)
    .first <- cbind(-9L, .ltOut(.q, .outs))
    .shift <- function(h) .lag + h * (0:1 == .q)
    .fd <- .ltRich(function(h) .ltRun(.case(.shift(h)), .p, ncmt, .first)$lhs[.c$obs], 1e-2)
    expect_equal(.ltRead(.c, .p, ncmt, .first)[, 1], .fd, tolerance = 1e-6, label = paste(.lab, "-9"))
    .second <- .ltRead(.c, .p, ncmt, cbind(-18L, .ltOut(.q, .outs)))
    .fd <- .ltRich(function(h) .ltRead(.case(.shift(h)), .p, ncmt, .first), 1e-2)
    expect_equal(.second, .fd, tolerance = 1e-6, label = paste(.lab, "-18"))
    # the other compartment's lag does not move this one's part
    .other <- .ltRead(.case(.lag + 0.05 * (0:1 != .q)), .p, ncmt, .first)
    expect_equal(.other, .ltRead(.c, .p, ncmt, .first), tolerance = 1e-10, label = paste(.lab, "cross"))
    for (.k in seq_along(.idx)) {
      .mixed <- .ltRead(.c, .p, ncmt, cbind(-17L, .ltOut(.q, .outs) * 7L + .k - 1L))
      .fd <- .ltRich(
        function(h) {
          .pp <- .p
          .pp[.idx[.k]] <- .pp[.idx[.k]] + h
          .ltRead(.c, .pp, ncmt, .first)
        },
        1e-2 * .p[.idx[.k]]
      )
      expect_equal(.mixed, .fd, tolerance = 1e-6, label = paste(.lab, "-17 theta", .k))
    }
  }
}

test_that("second-order lag reads of a lagged depot and central match differences", {
  for (.ncmt in 1:3) {
    .ltCheck(.ncmt, infusion = FALSE, ss = FALSE)
  }
})

test_that("second-order lag reads follow infusions and a steady-state bolus", {
  skip_on_cran()
  for (.ncmt in 1:3) {
    .ltCheck(.ncmt, infusion = TRUE, ss = FALSE)
    .ltCheck(.ncmt, infusion = FALSE, ss = TRUE)
    .ltCheck(.ncmt, infusion = TRUE, ss = TRUE)
  }
})

test_that("an observation at a dose time has the second-order lag reads", {
  .c <- .ltCase(c(0, 0))
  .ev <- rbind(.c$ev, data.frame(time = c(0, 3, 12), cmt = -1L, amt = 0, rate = 0))
  .ord <- order(.ev$time, -.ev$cmt)
  .ev <- .ev[.ord, ]
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  .at <- .hsRun(.ev, .hsPar(2, 1), 2, 1L, useB = TRUE, calls = .calls, lagMask = 3L, originMask = 3L)$calls
  .same <- which(.ev$cmt == -1L & .ev$time %in% c(0, 3, 12))
  .ev$time[.same] <- .ev$time[.same] + 1e-7
  .after <- .hsRun(.ev, .hsPar(2, 1), 2, 1L, useB = TRUE, calls = .calls, lagMask = 3L, originMask = 3L)$calls
  expect_false(anyNA(.at[.same, ]))
  expect_equal(.at[.same, ], .after[.same, ], tolerance = 1e-5)
})

test_that("second-order lag reads are NA where they are not served", {
  .c <- .ltCase()
  .p <- .hsPar(2, 1)
  .calls <- rbind(cbind(-17L, .ltOut(0:1, 7L) * 7L), cbind(-18L, .ltOut(0:1, 7L)))
  .na <- function(...) expect_true(all(is.na(.ltRead(.c, .p, 2, ...))))
  expect_false(anyNA(.ltRead(.c, .p, 2, .calls)))
  # one lagged compartment, no derivatives asked for
  .na(.calls, lagMask = 1L)
  .na(.calls, ndiff = 0L)
  # out of range: parameter, output, origin, negative
  .na(cbind(-17L, c(.ltOut(0L, 7L) * 7L + 5L, .ltOut(0L, 5L) * 7L, .ltOut(3L, 7L) * 7L, -1L)))
  .na(cbind(-18L, c(.ltOut(0L, 5L), .ltOut(3L, 7L), -1L)))
  # a parameter that changes between the records: from the change on
  .th <- .hsTheta(.p, nrow(.c$ev))
  .late <- .c$ev$time > 10
  .th[.late, 1] <- 3
  .got <- .ltRead(.c, .th, 2, .calls)
  .late <- .late[.c$obs]
  expect_true(all(is.na(.got[.late, ])))
  expect_equal(.got[!.late, ], .ltRead(.c, .p, 2, .calls)[!.late, ])
})
