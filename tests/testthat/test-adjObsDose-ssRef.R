# linCmtAdjObs with estimated f(), alag(), rate() and dur() at a steady state against 50-digit references
# (fixtures/dose_lanes_ss_ref.txt, made by fixtures/dose_lanes_ss_ref.py, which solves the periodic state as a fixed
# point): boluses, infusions shorter and longer than the interval, constant infusions, ss = 1 and ss = 2 and a lag
# longer than the interval, on the close-rate grid of test-adjObsDose-ref.R.

.dssRef <- function() {
  .l <- strsplit(readLines(test_path("fixtures", "dose_lanes_ss_ref.txt")), ";", fixed = TRUE)
  .kind <- vapply(.l, `[[`, "", 1L)
  .k <- .l[.kind == "kind"]
  .times <- .l[[which(.kind == "times")]]
  list(
    t0 = as.numeric(.times[2]),
    obs = .dlNum(.times[3]),
    bolus = as.numeric(.times[4]),
    infusion = as.numeric(.times[5:6]), # rate, length
    kinds = stats::setNames(.k, vapply(.k, `[[`, "", 2L)),
    val = do.call(rbind, lapply(.l[[which(.kind == "val")]][-1], .dlNum)),
    cases = .l[!(.kind %in% c("times", "kind", "val")) & !startsWith(.kind, "#")]
  )
}

# The events and steps of a case for the test hook, and its steady state.  The grid has every time a dose or a stop of
# the regimen is due; DoseBuild finds them itself
.dssSeq <- function(cs, ref, val) {
  .h <- strsplit(cs[1], ",", fixed = TRUE)[[1]]
  .kind <- ref$kinds[[.h[4]]]
  .cmt <- as.integer(.h[5])
  .ii <- as.numeric(.h[6])
  .type <- .dtype[[.kind[3]]]
  .amt <- as.numeric(.kind[4])
  .v <- val[.cmt + 1, ]
  .lag <- .v[2]
  .rate <- switch(.kind[3], modelRate = .v[3], modelDur = .v[1] * .amt / .v[4], 0)
  .len <- switch(
    .kind[3],
    bolus = 0,
    fixedRate = .v[1] * as.numeric(.kind[5]),
    fixedDur = as.numeric(.kind[5]),
    modelRate = .v[1] * .amt / .v[3],
    modelDur = .v[4]
  )
  .constant <- .ii == 0
  .t0 <- ref$t0
  # type, ii, lag, len, lagged, constant, adds
  .ss <- matrix(c(.type, .ii, if (.constant) c(0, 0) else c(.lag, .len), !.constant, .constant, as.integer(.h[7])), 1)
  # time, type, cmt, amt, rate, on
  .ev <- list(c(if (.constant) .t0 + .lag else .t0, 12, .cmt, .amt, .rate, 0))
  .due <- numeric(0)
  if (.h[8] == "1") {
    .ev <- c(list(c(.lag, 0, .cmt, ref$bolus, 0, -1)), .ev)
  } else if (.h[8] == "2") {
    # on at the record, which ends it: its stop (of event 0, the first in time) then does nothing
    .stop <- .lag + .v[1] * ref$infusion[2]
    .ev <- c(list(c(.lag, 5, .cmt, ref$infusion[1], 0, -1), c(.stop, 9, .cmt, 0, 0, 0)), .ev)
  }
  if (!.constant) {
    .k <- floor(.lag / .ii)
    .a <- .lag - .k * .ii
    .due <- .t0 + .a + seq(-ceiling(.len / .ii), .k) * .ii
    .due <- c(.due, .due + .len)
    if (.type == 0) {
      # the last dose of a lagged bolus is its own record
      .ev <- c(.ev, list(c(.t0 + .lag, 0, .cmt, .amt, 0, -1)))
    }
  }
  .ev <- do.call(rbind, .ev)
  .ev <- .ev[order(.ev[, 1]), , drop = FALSE]
  .tm <- sort(c(0, .ev[, 1], ref$obs, .due[.due > .t0 & .due < max(ref$obs)]))
  .tm <- .tm[c(TRUE, diff(.tm) > 1e-9)]
  .at <- vapply(.ev[, 1], function(t) which.min(abs(.tm - t)), 1L)
  .keep <- .at < length(.tm)
  list(
    ev = cbind(.at - 1, .ev[, 2:6, drop = FALSE])[.keep, , drop = FALSE],
    dt = diff(.tm),
    obs = vapply(ref$obs, function(t) which.min(abs(.tm - t)), 1L) - 1L,
    ss = .ss
  )
}

.dssCase <- function(cs, ref) {
  .h <- strsplit(cs[1], ",", fixed = TRUE)[[1]]
  .ncmt <- as.integer(.h[1])
  .oral <- as.integer(.h[2])
  .x <- .dlNum(cs[2])
  .lane <- .dlNum(cs[3])
  .ns <- 2 * .ncmt + .oral
  .m <- length(.lane)
  .no <- length(ref$obs)
  .val <- ref$val[seq_len(1 + .oral), , drop = FALSE]
  .dose <- .lane[-seq_len(.ns)] - 7
  .val[cbind(.dose %/% 4 + 1, .dose %% 4 + 1)] <- .x[-seq_len(.ns)]
  .s <- .dssSeq(cs, ref, .val)
  .o <- seq_len(.no) - 1
  .wH <- numeric(length(.s$dt))
  .wH[.s$obs] <- 1 + (.o %% 3) / 4
  .wA <- matrix(0, .m, length(.s$dt))
  .wA[, .s$obs] <- outer(seq_len(.m) - 1, .o, function(s, o) 1 + ((o + 2 * s) %% 5) / 8)
  .r <- .lcAdjObsDose(.ncmt, .oral, as.integer(.h[3]), .x[seq_len(.ns)], .lane, .x, .s$ev, .s$dt, .wH, .wA, .s$ss)
  .H <- matrix(0, .m, .m)
  .H[lower.tri(.H, diag = TRUE)] <- .dlNum(cs[6])
  .H <- .H + t(.H) - diag(diag(.H), .m)
  list(
    got = list(y = .r$y[1, .s$obs], g = .r$g[.s$obs, , drop = FALSE], H = .r$H, p = as.vector(.r$p)),
    ref = list(y = .dlNum(cs[4]), g = matrix(.dlNum(cs[5]), .no, byrow = TRUE), H = .H, p = .dlNum(cs[7])),
    floored = .dlFloored(as.integer(.h[3]), .ncmt),
    why = attr(.r$H, "why"),
    id = paste(cs[1], paste(signif(.x[seq_len(.ns)], 17), collapse = " "))
  )
}

test_that("a steady state: the dose lanes match the high-precision references", {
  .ref <- .dssRef()
  expect_gt(length(.ref$cases), 70L)
  # p sums second derivatives of both signs over observations and lanes, so it loses more to rounding
  .tol <- c(y = 1e-12, g = 1e-11, H = 1e-11, p = 1e-10)
  for (.cs in .ref$cases) {
    .r <- .dssCase(.cs, .ref)
    .e <- c(
      y = max(abs(.r$got$y - .r$ref$y)) / max(abs(.r$ref$y)),
      g = .dlColErr(.r$got$g, .r$ref$g, .r$floored),
      H = .dlColErr(.r$got$H, .r$ref$H, .r$floored),
      p = .dlColErr(rbind(.r$got$p), rbind(.r$ref$p), .r$floored)
    )
    .e[!is.finite(.e)] <- Inf
    expect_identical(names(.e)[!(.e <= .tol)], character(0), info = paste(.r$id, paste(signif(.e, 2), collapse = " ")))
  }
})

test_that("the hook refuses a steady state that a solve cannot give", {
  # one steady-state record into cmt of a two-compartment iv model
  run <- function(ss, cmt = 0) {
    .lcAdjObsDose(
      2,
      0,
      1,
      c(2, 20, 3, 40),
      0:3,
      c(2, 20, 3, 40),
      matrix(c(0, 12, cmt, 100, 0, 0), 1),
      1,
      1,
      rep(1, 4),
      matrix(ss, 1)
    )
  }
  expect_true(all(is.finite(run(c(0, 12, 0.35, 0, 1, 0, 0))$H)))
  expect_error(run(c(0, 12, 0.35, 0, 1, 0, 0), cmt = 1), "bad event") # into a peripheral compartment
  expect_error(run(c(0, 12, 0.35, 3, 1, 0, 0)), "bad event") # a bolus with a length
  expect_error(run(c(5, 12, 0.35, 0, 1, 0, 0)), "bad event") # an infusion without one
  expect_error(run(c(0, 0, 0, 0, 0, 1, 0)), "bad event") # a constant bolus
  expect_error(run(c(5, 0, 0, 0, 0, 1, 1)), "bad event") # a constant infusion with ss = 2
  expect_error(run(c(0, 12, 0.35, 0, 0, 0, 0)), "bad event") # a lag, not lagged
  expect_error(run(c(0, 1e-20, 1, 0, 1, 0, 0)), "bad event") # more intervals than the list can hold
  expect_error(run(c(0, 12, 0.35, 0, NA, 0, 0)), "bad event")
})
