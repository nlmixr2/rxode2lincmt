# The public costate-sweep entry (linCmtAdjObs, src/linCmtAdjApi.h) on the tape of a simulated subject, and its check
# against central differences of the solved central amounts.

.asTheta <- list(
  P1 = list(ncmt = 1L, oral = 1L, p = c(2, 10, 0, 0, 0, 0, 1.5)),
  P2 = list(ncmt = 2L, oral = 1L, p = c(4, 40, 8, 80, 0, 0, 1)),
  P3 = list(ncmt = 3L, oral = 1L, p = c(4, 40, 8, 80, 3, 200, 1)),
  P3tie = list(ncmt = 3L, oral = 1L, p = c(4, 40, 8, 80, 3, 30, 1)),
  P1tie = list(ncmt = 1L, oral = 1L, p = c(2, 10, 0, 0, 0, 0, 0.2)),
  IV2 = list(ncmt = 2L, oral = 0L, p = c(4, 40, 8, 80, 0, 0, 0))
)
.asSlots <- function(m) c(m$p[seq_len(2 * m$ncmt)], if (m$oral) m$p[7])

# bolus into the depot (or central), an infusion, a bolus into central, observations away from every kink
.asEv <- function(oral) {
  ev <- data.frame(
    time = c(0, 1, 3, 6, 24, 25, 27, 30, 33, 34, 48, 49, 52, 72, 73),
    cmt = c(0L, -1L, -1L, -1L, 0L, -1L, 0L, -1L, oral, -1L, 0L, -1L, -1L, oral, -1L),
    amt = c(500, 0, 0, 0, 300, 0, 200, 0, 150, 0, 100, 0, 0, 80, 0),
    rate = c(0, 0, 0, 0, 0, 0, 50, 0, 0, 0, 0, 0, 0, 0, 0)
  )
  ev
}
.asSs <- function(kind, n) {
  ss <- data.frame(type = rep(0L, n), tau = 0, var = 0, cmt = 0L)
  if (kind == "bolus") {
    ss[1, ] <- list(3L, 24, 500, 0L)
  }
  if (kind == "inf") {
    ss[1, ] <- list(2L, 24, 5, 0L)
  }
  if (kind == "inf8") {
    ss[1, ] <- list(1L, 24, 5, 0L)
  }
  ss
}
# the record sequence of the tape: dt rd rc ss tau tinf amt cmt, the bolus dose = amounts on entry - previous end
.asRecs <- function(tp, m) {
  rec <- tp$rows[, 2:9, drop = FALSE]
  nA <- m$ncmt + m$oral
  for (k in seq_len(nrow(rec))) {
    if (rec[k, 4] != 0) {
      next
    }
    d <- tp$before[k, ] - (if (k > 1) tp$replay[k - 1, ] else numeric(nA))
    j <- which.max(abs(d))
    if (abs(d[j]) > 1e-9 * max(abs(tp$before[k, j]), 1e-300)) rec[k, 7:8] <- c(d[j], j - 1)
  }
  rec
}
.asRun <- function(m, ev, ss, lane, wH, wA, steps = matrix(0, 0, 11)) {
  adj <- list(th = .asSlots(m), lane = lane, obsRow = which(ev$cmt < 0) - 1L, wH = wH, wA = wA)
  .hsRun(ev, m$p, m$ncmt, m$oral, useB = TRUE, ss = ss, tape = TRUE, adj = adj, steps = steps)
}
# g [lane x obs], H and p from central differences of g: H = d (g wH) / d slot, p = sum_o sum_s wA d g / d slot
.asFdCheck <- function(m, ev, ss, info, steps = matrix(0, 0, 11)) {
  nO <- sum(ev$cmt < 0)
  slotCol <- c(seq_len(2 * m$ncmt), if (m$oral) 7L)
  nL <- length(slotCol)
  lane <- seq_len(nL) - 1L
  wH <- 1 + sin(seq_len(nO)) / 2
  wA <- 1 + cos(seq_len(nO * nL)) / 2
  run <- function(m) .asRun(m, ev, ss, lane, wH, wA, steps)
  central <- function(r) r$state[ev$cmt < 0, 1 + m$oral]
  r <- run(m)
  expect_identical(r$adj$why, 0L, info = info)
  if (nrow(steps) > 0) {
    # an iterated steady state stops a little before its closed form
    expect_lt(max(abs(r$tape$replay - r$tape$tapeAfter)), 1e-9 * max(abs(r$tape$tapeAfter)))
  } else {
    expect_equal(r$tape$replay, r$tape$tapeAfter, tolerance = 1e-13, info = paste(info, "after"))
  }
  for (l in seq_len(nL)) {
    h <- 1e-5 * m$p[slotCol[l]]
    up <- dn <- m
    up$p[slotCol[l]] <- up$p[slotCol[l]] + h
    dn$p[slotCol[l]] <- dn$p[slotCol[l]] - h
    ru <- run(up)
    rd <- run(dn)
    dg <- (ru$adj$g - rd$adj$g) / (2 * h)
    expect_equal(r$adj$g[l, ], (central(ru) - central(rd)) / (2 * h), tolerance = 1e-6, info = paste(info, "g", l))
    expect_equal(r$adj$H[l, ], as.vector(dg %*% wH), tolerance = 1e-6, info = paste(info, "H", l))
    expect_equal(r$adj$p[l], sum(dg * wA), tolerance = 1e-6, info = paste(info, "p", l))
  }
  r
}
