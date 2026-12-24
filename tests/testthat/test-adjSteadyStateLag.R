# A steady-state dose with a lag: at the record the subject is in the cycle before the dose arrives.  The host simulator
# takes the advances rxode2 takes: the closed form, a bolus's trough, the way to the record (the tail), then the doses
# still to come, pushed between the records.

# one advance of the script (`steps` of .linCmtHostSim()): record, idx, doSS, linSS, tau, var, start, end, then the
# event that ends it: rate change, compartment, amount
.alStep <- function(rec, from, to, rate = 0, cmt = -1, amt = 0, doSS = 0, linSS = 0, tau = 0, var = 0) {
  c(rec, rec, doSS, linSS, tau, var, from, to, rate, cmt, amt)
}

# the advances inside the steady state at record rec: a bolus of 500, or a rate of 100 for dur, into cmt every 12 h
.alInside <- function(rec, cmt, dur, tail) {
  if (is.na(dur)) {
    return(rbind(
      .alStep(rec, 0, 12, doSS = 1, linSS = 3, tau = 12, var = 500, cmt = cmt),
      .alStep(rec, 12, 24, cmt = cmt, amt = 500, doSS = 1),
      .alStep(rec, 0, tail, doSS = 1)
    ))
  }
  if (tail == 12) {
    # a lag of whole intervals: the infusion starts at the record, no advance
    return(rbind(
      .alStep(rec, 0, 0, 100, cmt, doSS = 1),
      .alStep(rec, 24, 24 + dur, cmt = cmt, doSS = 1, linSS = 2, tau = 12, var = dur)
    ))
  }
  on <- min(dur, tail)
  rbind(
    .alStep(rec, 0, 0, 100, cmt, doSS = 1),
    .alStep(rec, 0, dur, doSS = 1, linSS = 2, tau = 12, var = dur),
    .alStep(rec, 0, on, if (dur < tail) -100 else 0, cmt, doSS = 1),
    if (dur < tail) .alStep(rec, on, tail, doSS = 1)
  )
}

# the doses that arrive behind the record at 24 h, lag hours late: those of the cycles before it, then its own
.alPushed <- function(cmt, dur, lag) {
  at <- 24 + seq(lag %% 12, lag, by = 12)
  if (is.na(dur)) {
    return(data.frame(time = at, rate = 0, cmt = cmt, amt = 500))
  }
  running <- lag %% 12 + dur > 12 # the infusion of the cycle before is still on at the record
  p <- data.frame(time = c(at, at + dur, if (running) at[1] + dur - 12), rate = 100, cmt = cmt, amt = 0)
  p$rate[-seq_along(at)] <- -100
  p <- p[order(p$time), ]
  p[p$time > 24, ] # the start at the record itself is part of its steady state
}

# ss = 2: the interval up to the record keeps its row, and rxode2 evaluates the model before it adds the amounts
.alAdded <- function(inside) {
  rbind(.alStep(2, 5, 24), inside, .alStep(2, 0, 0, cmt = -2, doSS = 1), .alStep(2, 0, 0, cmt = -2, doSS = 1))
}

.alCase <- function(cmt, dur, lag, carry = FALSE) {
  ev <- data.frame(
    time = c(0, 5, 24, 24, 24.5, 27, 33, 41, 53.5, 64, 80),
    cmt = c(0L, -1L, cmt, rep(-1L, 8)),
    amt = c(300, rep(0, 10)),
    rate = 0
  )
  ss <- .asSs("none", nrow(ev))
  ss[3, ] <- list((if (is.na(dur)) 13L else 12L) + 20L * carry, 12, 0, cmt)
  steps <- .alInside(2, cmt, dur, 12 - lag %% 12)
  if (carry) {
    steps <- .alAdded(steps)
  }
  p <- .alPushed(cmt, dur, lag)
  for (i in seq_len(nrow(p))) {
    rec <- which(ev$time > p$time[i])[1]
    from <- max(ev$time[rec - 1], p$time[seq_len(i - 1)])
    steps <- rbind(steps, .alStep(rec - 1, from, p$time[i], p$rate[i], cmt, p$amt[i]))
  }
  list(ev = ev, ss = ss, steps = steps)
}

.alCheck <- function(nm, dur, carry = FALSE) {
  m <- .asTheta[[nm]]
  for (cmt in 0:m$oral) {
    for (lag in c(0.7, 7, 12, 29.3)) {
      s <- .alCase(cmt, dur, lag, carry)
      info <- paste(nm, "into", cmt, "for", dur, "lag", lag, "added", carry)
      r <- .asFdCheck(m, s$ev, s$ss, info, s$steps)
      rows <- r$tape$rows
      tail <- if (!is.na(dur) && lag %% 12 == 0) 0 else 12 - lag %% 12
      expect_equal(rows[rows[, 5] != 0, 10], tail, info = info)
      # every advance is a row: the intervals add up to the time of the last record, but for that up to the steady
      # state (from 5 to 24 h) when that starts afresh
      expect_equal(sum(rows[, 2]), if (carry) 80 else 80 - 19, info = info)
    }
  }
}

test_that("a lagged steady-state bolus", {
  for (nm in c("P1", "P2", "IV2")) {
    .alCheck(nm, NA)
  }
})

test_that("a lagged steady-state infusion, over before the record or still running there", {
  for (nm in c("P1", "IV2")) {
    for (dur in c(2, 8.5)) {
      .alCheck(nm, dur)
    }
  }
})

test_that("a lagged steady state that is added to the amounts (ss = 2)", {
  for (nm in c("P1", "IV2")) {
    for (dur in c(NA, 2, 8.5)) {
      .alCheck(nm, dur, carry = TRUE)
    }
  }
})

test_that("doses pushed into the interval up to a steady-state record", {
  s <- .alCase(0L, NA, 7)
  for (nm in c("P1", "IV2")) {
    # two of them between the records at 5 and 24 h; the steady state starts afresh, with or without a lag
    more <- rbind(.alStep(2, 5, 9, cmt = 0, amt = 100), .alStep(2, 9, 13, cmt = 0, amt = 100), .alStep(2, 13, 24))
    .asFdCheck(.asTheta[[nm]], s$ev, s$ss, paste(nm, "lagged"), rbind(more, s$steps))
    ss <- s$ss
    ss[3, ] <- list(3L, 12, 500, 0L)
    .asFdCheck(.asTheta[[nm]], s$ev, ss, nm, more)
  }
})

test_that("a lagged steady state that does not end where its tail ends is refused", {
  m <- .asTheta$P1
  s <- .alCase(0L, NA, 7)
  nO <- sum(s$ev$cmt < 0)
  # 1 h too much between the last dose and the record, booked to the amounts only
  s$steps[2, 11] <- 400
  r <- .asRun(m, s$ev, s$ss, 0:2, numeric(nO), numeric(3 * nO), s$steps)
  expect_identical(r$adj$why, 4L)
})

test_that("the tail of a steady state equals the forward lanes, also when it is added to the amounts (ss = 2)", {
  # dt rd rc ss tau tinf amt cmt carry drop[4] more[4] tail
  .row <- function(dt, rd = 0, rc = 0, ss = 0, tau = 0, tinf = 0, amt = 0, cmt = 0, carry = 0, tail = 0) {
    c(dt, rd, rc, ss, tau, tinf, amt, cmt, carry, numeric(8), tail)
  }
  for (ncmt in 1:3) {
    for (oral in 0:1) {
      th <- c(c(2.1, 21, 3.3, 43, 0.9, 61)[seq_len(2 * ncmt)], if (oral) 1.3)
      nL <- length(th)
      for (tail in c(0.4, 5, 12)) {
        for (carry in 0:1) {
          for (ss in list(
            .row(0, ss = 1, tau = 12, amt = 100, cmt = oral, carry = carry, tail = tail),
            .row(0, rd = 10 * oral, rc = 10 * !oral, ss = 2, tau = 12, tinf = 3, carry = carry, tail = tail),
            # overlapping infusions, and a constant one
            .row(0, rc = 10, ss = 2, tau = 12, tinf = 30, carry = carry, tail = tail),
            .row(0, rc = 10, ss = 3, carry = carry, tail = tail)
          )) {
            rec <- rbind(.row(4, amt = 70), ss, .row(3), .row(8, amt = 40, cmt = oral))
            o <- .lcAdjObs(ncmt, oral, 1L, th, seq_len(nL) - 1L, rec, sin(1:4), cos(seq_len(4 * nL)))
            info <- paste(ncmt, oral, "tail", tail, "carry", carry, "ss", ss[4], ss[6])
            expect_null(attr(o, "why"), info = info)
            for (i in 1:3) {
              expect_equal(o[[i]], o[[i + 3]], tolerance = 1e-9, info = info)
            }
          }
        }
      }
    }
  }
})
