# The public costate-sweep entry (linCmtAdjObs, src/linCmtAdjApi.h) on the tape of a solved subject: equal to the
# second-order forward lanes of the kernel on the record sequence of the tape, and to central differences of the
# solved central amounts.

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
.asRun <- function(m, ev, ss, lane, wH, wA, inits = numeric(0)) {
  adj <- list(th = .asSlots(m), lane = lane, obsRow = which(ev$cmt < 0) - 1L, wH = wH, wA = wA)
  .hsRun(ev, m$p, m$ncmt, m$oral, useB = TRUE, ss = ss, tape = TRUE, adj = adj, inits = inits)
}
# g [lane x obs], H and p from central differences of g: H = d (g wH) / d slot, p = sum_o sum_s wA d g / d slot
.asFdCheck <- function(m, ev, ss, info, inits = numeric(0)) {
  nO <- sum(ev$cmt < 0)
  slotCol <- c(seq_len(2 * m$ncmt), if (m$oral) 7L)
  nL <- length(slotCol)
  lane <- seq_len(nL) - 1L
  wH <- 1 + sin(seq_len(nO)) / 2
  wA <- 1 + cos(seq_len(nO * nL)) / 2
  run <- function(m) .asRun(m, ev, ss, lane, wH, wA, inits)
  central <- function(r) r$state[ev$cmt < 0, 1 + m$oral]
  r <- run(m)
  expect_identical(r$adj$why, 0L, info = info)
  expect_equal(r$tape$replay, r$tape$tapeAfter, tolerance = 1e-13, info = paste(info, "after"))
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

test_that("the entry equals the forward lanes on mixed dosing (bolus, infusion, ss), ties included", {
  for (nm in names(.asTheta)) {
    m <- .asTheta[[nm]]
    ev <- .asEv(m$oral)
    obs <- which(ev$cmt < 0)
    nO <- length(obs)
    for (kind in c("none", "bolus", "inf", "inf8")) {
      ss <- .asSs(kind, nrow(ev))
      ev1 <- ev
      if (kind == "inf8") {
        ev1$rate[1] <- 20
      }
      if (kind == "inf") {
        ev1$rate[1] <- 100
      }
      th <- .asSlots(m)
      for (lane in list(0L, seq_along(th) - 1L)) {
        nL <- length(lane)
        wH <- sin(seq_len(nO))
        wA <- matrix(cos(seq_len(nO * nL)), nL)
        r <- .asRun(m, ev1, ss, lane, wH, wA)
        info <- paste(nm, kind, nL)
        expect_identical(r$adj$why, 0L, info = info)
        rec <- .asRecs(r$tape, m)
        row <- match(obs, r$tape$rows[, 1] + 1L)
        expect_false(anyNA(row), info = info)
        wH1 <- numeric(nrow(rec))
        wA1 <- matrix(0, nL, nrow(rec))
        wH1[row] <- wH
        wA1[, row] <- wA
        ref <- .lcAdjObs(m$ncmt, m$oral, 1L, th, lane, rec, wH1, wA1)
        expect_equal(r$adj$g, t(ref$g0[row, , drop = FALSE]), tolerance = 1e-9, info = info)
        expect_equal(r$adj$H, ref$H0, tolerance = 1e-9, info = info)
        expect_equal(r$adj$p, as.vector(ref$p0), tolerance = 1e-9, info = info)
      }
    }
  }
})

test_that("the entry equals central differences of the solved amounts", {
  for (nm in c("P1", "P2", "P3", "IV2")) {
    m <- .asTheta[[nm]]
    ev <- .asEv(m$oral)
    for (kind in c("none", "bolus", "inf")) {
      ev1 <- ev
      if (kind == "inf") {
        ev1$rate[1] <- 100
      }
      .asFdCheck(m, ev1, .asSs(kind, nrow(ev)), paste(nm, kind))
    }
  }
})

test_that("bad arguments are refused with a reason", {
  m <- .asTheta$P1
  ev <- .asEv(1L)
  ss <- .asSs("none", nrow(ev))
  nO <- sum(ev$cmt < 0)
  # no lane, and lanes outside the model's slots
  for (ln in list(integer(0), -1L, 3L, NA_integer_)) {
    r <- .asRun(m, ev, ss, ln, numeric(nO), numeric(nO * length(ln)))
    expect_identical(r$adj$ok, 0L)
    expect_identical(r$adj$why, 1L)
  }
})

test_that("an observation or a bolus at a steady-state dose's time (central differences)", {
  for (nm in c("P1", "P2", "IV2")) {
    m <- .asTheta[[nm]]
    ev <- data.frame(
      time = c(0, 0, 1, 6, 24, 24, 25, 30),
      cmt = c(0L, -1L, -1L, -1L, 0L, -1L, -1L, -1L),
      amt = c(500, 0, 0, 0, 300, 0, 0, 0),
      rate = 0
    )
    for (at in c(1L, 5L)) {
      ss <- .asSs("none", nrow(ev))
      ss[at, ] <- list(3L, 12, ev$amt[at], 0L)
      r <- .asFdCheck(m, ev, ss, paste(nm, at))
      expect_true((at - 1L) %in% r$tape$rows[, 1])
    }
    ev$cmt[6] <- 0L
    ev$amt[6] <- 200
    .asFdCheck(m, ev, ss, paste(nm, "bolus"))
  }
})

test_that("a carried steady state (rxode2 ss = 2), at the first record and later (central differences)", {
  for (nm in c("P1", "P2", "IV2")) {
    m <- .asTheta[[nm]]
    ev <- data.frame(
      time = c(0, 1, 6, 24, 25, 30),
      cmt = c(0L, -1L, -1L, 0L, -1L, -1L),
      amt = c(500, 0, 0, 300, 0, 0),
      rate = 0
    )
    ini <- c(if (m$oral) 40, 25, numeric(m$ncmt - 1L))
    for (at in c(1L, 4L)) {
      ss <- .asSs("none", nrow(ev))
      ss[at, ] <- list(13L, 12, ev$amt[at], 0L)
      r <- .asFdCheck(m, ev, ss, paste(nm, "bolus", at), inits = ini)
      # the initial amounts are still in the state the steady state was added to
      if (at == 1L) {
        alone <- ss
        alone$type[at] <- 3L
        expect_gt(max(abs(r$state - .asFdCheck(m, ev, alone, paste(nm, "alone"), inits = ini)$state)), 1)
      }
      inf <- ev
      inf$rate[at] <- 100
      ss[at, ] <- list(12L, 12, 3, 0L)
      .asFdCheck(m, inf, ss, paste(nm, "infusion", at), inits = ini)
    }
  }
})
