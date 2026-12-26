# The public costate-sweep entry (linCmtAdjObs, src/linCmtAdjApi.h) on the tape of a solved subject: equal to the
# second-order forward lanes of the kernel on the record sequence of the tape, and to central differences of the
# solved central amounts (helper-adjSweep.R).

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
