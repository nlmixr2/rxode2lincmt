# The public costate-sweep entry (linCmtAdjSweep, src/linCmtAdjApi.h) on the tape of a solved subject: the slot and
# record bars equal the forward lanes of the kernel (.lcAdjEig on the record sequence of the tape) and central
# differences of the solved amounts.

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
.asSeed <- function(ev, nA, nQ, nSet) {
  obs <- which(ev$cmt < 0)
  a <- array(0, c(1 + nQ, nA, length(obs), nSet))
  for (s in seq_len(nSet)) {
    a[seq_len(1 + nQ), seq_len(nA), seq_along(obs), s] <- outer(
      outer(seq_len(1 + nQ), seq_len(nA), function(i, j) sin(0.7 * i + 1.3 * j + 2 * s)),
      0.5 + sin(seq_along(obs)),
      "*"
    )
  }
  a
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
.asRun <- function(m, ev, ss, th, lane, nSet, seed) {
  adj <- list(
    th = th,
    lane = as.integer(lane),
    nSet = as.integer(nSet),
    obsRow = as.integer(which(ev$cmt < 0) - 1L),
    seed = as.double(seed)
  )
  .hsRun(ev, m$p, m$ncmt, m$oral, useB = TRUE, ss = ss, tape = TRUE, adj = adj)
}
.asValue <- function(m, ev, ss, w0) {
  st <- .hsRun(ev, m$p, m$ncmt, m$oral, useB = TRUE, ss = ss)$state
  nA <- m$ncmt + m$oral
  sum(w0 * st[which(ev$cmt < 0), seq_len(nA)])
}

test_that("the entry equals the forward lanes on mixed dosing (bolus, infusion, ss), ties included", {
  for (nm in names(.asTheta)) {
    m <- .asTheta[[nm]]
    nA <- m$ncmt + m$oral
    ev <- .asEv(m$oral)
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
      nTh <- length(th)
      for (lane in list(integer(0), c(0L, 1L), unique(c(0L, 1L, nTh - 1L)))) {
        nQ <- length(lane)
        seed <- .asSeed(ev1, nA, nQ, 2L)
        r <- .asRun(m, ev1, ss, th, lane, 2L, seed)
        expect_identical(r$adj$why, 0L)
        nt <- r$adj$nTape
        expect_equal(r$adj$tapeIdx, r$tape$rows[, 1])
        expect_equal(r$tape$replay, r$tape$tapeAfter, tolerance = 1e-13, info = paste(nm, kind, "after"))
        rec <- .asRecs(r$tape, m)
        sd <- array(0, c(1 + nQ, nA, nt, 2L))
        keep <- r$tape$rows[, 1] + 1L
        obs <- which(ev1$cmt < 0)
        sd[seq_len(dim(sd)[1]), seq_len(dim(sd)[2]), match(obs, keep, 0L), seq_len(dim(sd)[4])] <-
          seed[seq_len(dim(seed)[1]), seq_len(dim(seed)[2]), obs %in% keep, seq_len(dim(seed)[4]), drop = FALSE]
        ref <- .lcAdjEig(m$ncmt, m$oral, 1L, th, lane, rec, 2L, sd)
        info <- paste(nm, kind, nQ)
        expect_equal(r$adj$pbar, ref$pbar, tolerance = 1e-12, info = info)
        expect_equal(r$adj$rbar, ref$rbar, tolerance = 1e-12, info = info)
        expect_equal(r$adj$pbar, ref$ref, tolerance = 1e-9, info = info)
      }
    }
  }
})

test_that("the entry's slot bars equal central differences of the solved amounts", {
  for (nm in c("P1", "P2", "P3", "IV2")) {
    m <- .asTheta[[nm]]
    nA <- m$ncmt + m$oral
    ev <- .asEv(m$oral)
    th <- .asSlots(m)
    slotCol <- c(seq_len(2 * m$ncmt), if (m$oral) 7L)
    for (kind in c("none", "bolus", "inf")) {
      ss <- .asSs(kind, nrow(ev))
      ev1 <- ev
      if (kind == "inf") {
        ev1$rate[1] <- 100
      }
      seed <- .asSeed(ev1, nA, 0L, 1L)
      r <- .asRun(m, ev1, ss, th, integer(0), 1L, seed)
      w0 <- matrix(seed, nA)
      w0 <- t(w0)
      for (l in seq_along(th)) {
        h <- 1e-5 * th[l]
        up <- dn <- m
        up$p[slotCol[l]] <- up$p[slotCol[l]] + h
        dn$p[slotCol[l]] <- dn$p[slotCol[l]] - h
        fd <- (.asValue(up, ev1, ss, w0) - .asValue(dn, ev1, ss, w0)) / (2 * h)
        expect_equal(unname(r$adj$pbar[1, l]), fd, tolerance = 1e-6, info = paste(nm, kind, l))
      }
    }
  }
})

test_that("the entry's dose bars equal central differences of the dose", {
  for (nm in c("P1", "P2", "P3", "IV2")) {
    m <- .asTheta[[nm]]
    nA <- m$ncmt + m$oral
    ev <- .asEv(m$oral)
    ss <- .asSs("none", nrow(ev))
    seed <- .asSeed(ev, nA, 0L, 1L)
    r <- .asRun(m, ev, ss, .asSlots(m), integer(0), 1L, seed)
    w0 <- t(matrix(seed, nA))
    nt <- r$adj$nTape
    for (i in which(ev$cmt >= 0 & ev$rate == 0)) {
      up <- dn <- ev
      h <- 1e-3 * ev$amt[i]
      up$amt[i] <- up$amt[i] + h
      dn$amt[i] <- dn$amt[i] - h
      fd <- (.asValue(m, up, ss, w0) - .asValue(m, dn, ss, w0)) / (2 * h)
      # the dose of record i enters the interval of the next tape row
      k <- which(r$adj$tapeIdx >= i)[1]
      expect_equal(unname(r$adj$rbar[k, 1]), fd, tolerance = 1e-7, info = paste(nm, i))
    }
  }
})

test_that("bad arguments and a missing tape are refused with a reason", {
  m <- .asTheta$P1
  ev <- .asEv(1L)
  ss <- .asSs("none", nrow(ev))
  adj <- list(th = .asSlots(m), lane = integer(0), nSet = 1L, obsRow = -1L, seed = rep(1, 2))
  r <- .hsRun(ev, m$p, m$ncmt, m$oral, useB = TRUE, ss = ss, tape = TRUE, adj = adj)
  expect_identical(r$adj$ok, 0L)
  expect_identical(r$adj$why, 1L)
  # a lane outside the model's slots
  for (ln in c(-1L, 3L, NA_integer_)) {
    adj <- list(th = .asSlots(m), lane = ln, nSet = 1L, obsRow = 2L, seed = rep(1, 4))
    r <- .hsRun(ev, m$p, m$ncmt, m$oral, useB = TRUE, ss = ss, tape = TRUE, adj = adj)
    expect_identical(r$adj$why, 1L, info = ln)
  }
})

# an infusion (rate record, rate off record) between observations, boluses before and after, into cmt
.asEvInf <- function(cmt) {
  data.frame(
    time = c(0, 1, 3, 6, 24, 25, 27, 30, 31.5, 33, 34, 48, 49, 60),
    cmt = c(0L, -1L, -1L, -1L, 0L, -1L, cmt, -1L, cmt, -1L, -1L, 0L, -1L, -1L),
    amt = c(500, 0, 0, 0, 300, 0, 0, 0, 0, 0, 0, 100, 0, 0),
    rate = c(0, 0, 0, 0, 0, 0, 50, 0, -50, 0, 0, 0, 0, 0)
  )
}
# central difference of the solved objective along a change of the event table
.asFd <- function(m, ss, w0, change, h = 1e-5) {
  (.asValue(m, change(h), ss, w0) - .asValue(m, change(-h), ss, w0)) / (2 * h)
}

test_that("the entry's F, lag, rate and duration bars equal central differences (bolus and infusion records)", {
  for (nm in c("P1", "P2", "P3")) {
    m <- .asTheta[[nm]]
    nA <- m$ncmt + m$oral
    th <- .asSlots(m)
    for (cmt in c(0L, 1L)) {
      ev <- .asEvInf(cmt)
      ss <- .asSs("none", nrow(ev))
      seed <- .asSeed(ev, nA, 0L, 1L)
      r <- .asRun(m, ev, ss, th, integer(0), 1L, seed)
      expect_identical(r$adj$why, 0L)
      w0 <- t(matrix(seed, nA))
      rb <- r$adj$rbar
      rows <- r$tape$rows # idx dt rd rc ss tau tinf amt cmt
      info <- paste(nm, cmt)
      # bolus: F (amount scales) and lag (the record moves later)
      for (i in which(ev$cmt >= 0 & ev$rate == 0)) {
        k <- which(r$adj$tapeIdx >= i)[1]
        fF <- .asFd(m, ss, w0, function(h) {
          e <- ev
          e$amt[i] <- e$amt[i] * (1 + h)
          e
        })
        expect_equal(unname(ev$amt[i] * rb[k, 1]), fF, tolerance = 1e-7, info = paste(info, "F", i))
        fL <- .asFd(m, ss, w0, function(h) {
          e <- ev
          e$time[i] <- e$time[i] + h
          e
        })
        expect_equal(unname(rb[k, 2]), fL, tolerance = 1e-7, info = paste(info, "lag", i))
      }
      # infusion: rows with the rate on (rate and stop bars), start of the rate record
      on <- which(rows[, 3] != 0 | rows[, 4] != 0)
      expect_true(length(on) >= 2)
      rate <- 50
      sBar <- rb[on[1], 3]
      eBar <- rb[on[length(on)], 4]
      rBar <- sum(rb[rows[, 4] != 0, 5]) + sum(rb[rows[, 3] != 0, 6])
      iS <- which(ev$rate > 0)
      iE <- which(ev$rate < 0)
      durn <- ev$time[iE] - ev$time[iS]
      shift <- function(idx, h) {
        e <- ev
        e$time[idx] <- e$time[idx] + h
        e
      }
      expect_equal(
        unname(sBar),
        .asFd(m, ss, w0, function(h) shift(iS, h)),
        tolerance = 1e-7,
        info = paste(info, "start")
      )
      # dur with the rate fixed: the stop moves
      expect_equal(
        unname(eBar),
        .asFd(m, ss, w0, function(h) shift(iE, h)),
        tolerance = 1e-7,
        info = paste(info, "stop")
      )
      # lag of the infusion: start and stop move together
      fLag <- .asFd(m, ss, w0, function(h) shift(c(iS, iE), h))
      expect_equal(unname(sBar + eBar), fLag, tolerance = 1e-7, info = paste(info, "lag inf"))
      # modelled rate with the duration fixed
      fR <- .asFd(m, ss, w0, function(h) {
        e <- ev
        e$rate[iS] <- rate + h
        e$rate[iE] <- -(rate + h)
        e
      })
      expect_equal(unname(rBar), fR, tolerance = 1e-7, info = paste(info, "rate"))
      # modelled duration with the amount fixed: rate = amt / dur moves with the stop time
      fD <- .asFd(m, ss, w0, function(h) {
        e <- ev
        e$time[iE] <- e$time[iE] + h
        e$rate[iS] <- rate * durn / (durn + h)
        e$rate[iE] <- -e$rate[iS]
        e
      })
      expect_equal(unname(eBar - rate / durn * rBar), fD, tolerance = 1e-7, info = paste(info, "dur"))
      # F on a rate-given infusion: the amount scales, the rate is fixed, the duration scales
      fF <- .asFd(m, ss, w0, function(h) shift(iE, h * durn))
      expect_equal(unname(durn * eBar), fF, tolerance = 1e-7, info = paste(info, "F inf rate fixed"))
      # F on a duration-given infusion: the rate scales
      fF2 <- .asFd(m, ss, w0, function(h) {
        e <- ev
        e$rate[iS] <- rate * (1 + h)
        e$rate[iE] <- -rate * (1 + h)
        e
      })
      expect_equal(unname(rate * rBar), fF2, tolerance = 1e-7, info = paste(info, "F inf dur fixed"))
      # the gradient equals the forward lanes of the kernel
      for (lane in list(integer(0), c(0L, 1L))) {
        nQ <- length(lane)
        sd1 <- .asSeed(ev, nA, nQ, 2L)
        r1 <- .asRun(m, ev, ss, th, lane, 2L, sd1)
        nt <- r1$adj$nTape
        sd <- array(0, c(1 + nQ, nA, nt, 2L))
        keep <- r1$tape$rows[, 1] + 1L
        obs <- which(ev$cmt < 0)
        sd[seq_len(dim(sd)[1]), seq_len(dim(sd)[2]), match(obs, keep, 0L), seq_len(dim(sd)[4])] <-
          sd1[seq_len(dim(sd1)[1]), seq_len(dim(sd1)[2]), obs %in% keep, seq_len(dim(sd1)[4]), drop = FALSE]
        ref <- .lcAdjEig(m$ncmt, m$oral, 1L, th, lane, .asRecs(r1$tape, m), 2L, sd)
        expect_equal(r1$adj$pbar, ref$pbar, tolerance = 1e-12, info = paste(info, "pbar", nQ))
        expect_equal(r1$adj$rbar, ref$rbar, tolerance = 1e-12, info = paste(info, "rbar", nQ))
      }
    }
  }
})

test_that("an observation at a steady-state dose's time reads the steady state (slot bars equal central differences)", {
  for (nm in c("P1", "P2", "IV2")) {
    m <- .asTheta[[nm]]
    nA <- m$ncmt + m$oral
    th <- .asSlots(m)
    slotCol <- c(seq_len(2 * m$ncmt), if (m$oral) 7L)
    ev <- data.frame(
      time = c(0, 0, 1, 6, 24, 24, 25, 30),
      cmt = c(0L, -1L, -1L, -1L, 0L, -1L, -1L, -1L),
      amt = c(500, 0, 0, 0, 300, 0, 0, 0),
      rate = 0
    )
    for (at in c(1L, 5L)) {
      ss <- .asSs("none", nrow(ev))
      ss[at, ] <- list(3L, 12, ev$amt[at], 0L)
      seed <- .asSeed(ev, nA, 0L, 1L)
      r <- .asRun(m, ev, ss, th, integer(0), 1L, seed)
      expect_identical(r$adj$why, 0L)
      expect_true((at - 1L) %in% r$tape$rows[, 1])
      expect_equal(r$tape$replay, r$tape$tapeAfter, tolerance = 1e-13, info = paste(nm, at, "after"))
      w0 <- t(matrix(seed, nA))
      for (l in seq_along(th)) {
        h <- 1e-5 * th[l]
        up <- dn <- m
        up$p[slotCol[l]] <- up$p[slotCol[l]] + h
        dn$p[slotCol[l]] <- dn$p[slotCol[l]] - h
        fd <- (.asValue(up, ev, ss, w0) - .asValue(dn, ev, ss, w0)) / (2 * h)
        expect_equal(unname(r$adj$pbar[1, l]), fd, tolerance = 1e-6, info = paste(nm, at, l))
      }
    }
  }
})

test_that("a bolus at a steady-state dose's time is served (slot bars equal central differences)", {
  for (nm in c("P2", "IV2")) {
    m <- .asTheta[[nm]]
    nA <- m$ncmt + m$oral
    ev <- data.frame(
      time = c(0, 1, 6, 24, 24, 25, 30),
      cmt = c(0L, -1L, -1L, 0L, 0L, -1L, -1L),
      amt = c(500, 0, 0, 300, 200, 0, 0),
      rate = 0
    )
    ss <- .asSs("none", nrow(ev))
    ss[4, ] <- list(3L, 12, 300, 0L)
    th <- .asSlots(m)
    slotCol <- c(seq_len(2 * m$ncmt), if (m$oral) 7L)
    seed <- .asSeed(ev, nA, 0L, 1L)
    r <- .asRun(m, ev, ss, th, integer(0), 1L, seed)
    expect_identical(r$adj$why, 0L, info = nm)
    w0 <- t(matrix(seed, nA))
    for (l in seq_along(th)) {
      h <- 1e-5 * th[l]
      up <- dn <- m
      up$p[slotCol[l]] <- up$p[slotCol[l]] + h
      dn$p[slotCol[l]] <- dn$p[slotCol[l]] - h
      fd <- (.asValue(up, ev, ss, w0) - .asValue(dn, ev, ss, w0)) / (2 * h)
      expect_equal(unname(r$adj$pbar[1, l]), fd, tolerance = 1e-6, info = paste(nm, l))
    }
  }
})
