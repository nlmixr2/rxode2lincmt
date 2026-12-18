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
  if (kind == "bolus") ss[1, ] <- list(3L, 24, 500, 0L)
  if (kind == "inf") ss[1, ] <- list(2L, 24, 5, 0L)
  if (kind == "inf8") ss[1, ] <- list(1L, 24, 5, 0L)
  ss
}
.asSeed <- function(ev, nA, Q, nSet) {
  obs <- which(ev$cmt < 0)
  a <- array(0, c(1 + Q, nA, length(obs), nSet))
  for (s in seq_len(nSet)) {
    a[,, , s] <- outer(
      outer(seq_len(1 + Q), seq_len(nA), function(i, j) sin(0.7 * i + 1.3 * j + 2 * s)),
      0.5 + sin(seq_along(obs)),
      "*"
    )
  }
  a
}
# the record sequence of the tape: dt rd rc ss tau tinf amt cmt, the bolus dose = amounts on entry - previous end
.asRecs <- function(tp, m) {
  R <- tp$rows[, 2:9, drop = FALSE]
  nA <- m$ncmt + m$oral
  for (k in seq_len(nrow(R))) {
    if (R[k, 4] != 0) next
    d <- tp$before[k, ] - (if (k > 1) tp$replay[k - 1, ] else numeric(nA))
    j <- which.max(abs(d))
    if (abs(d[j]) > 1e-9 * max(abs(tp$before[k, j]), 1e-300)) R[k, 7:8] <- c(d[j], j - 1)
  }
  R
}
.asRun <- function(m, ev, ss, th, lane, nSet, seed) {
  nt <- nrow(ev)
  adj <- list(th = th, lane = as.integer(lane), nSet = as.integer(nSet), obsRow = as.integer(which(ev$cmt < 0) - 1L), seed = as.double(seed))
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
      if (kind == "inf8") ev1$rate[1] <- 20
      if (kind == "inf") ev1$rate[1] <- 100
      th <- .asSlots(m)
      N <- length(th)
      for (lane in list(integer(0), c(0L, 1L), unique(c(0L, 1L, N - 1L)))) {
        Q <- length(lane)
        seed <- .asSeed(ev1, nA, Q, 2L)
        r <- .asRun(m, ev1, ss, th, lane, 2L, seed)
        expect_identical(r$adj$why, 0L)
        nt <- r$adj$nTape
        expect_equal(r$adj$tapeIdx, r$tape$rows[, 1])
        expect_equal(r$tape$replay, r$tape$tapeAfter, tolerance = 1e-13, info = paste(nm, kind, "after"))
        R <- .asRecs(r$tape, m)
        sd <- array(0, c(1 + Q, nA, nt, 2L))
        keep <- r$tape$rows[, 1] + 1L
        obs <- which(ev1$cmt < 0)
        sd[,, match(obs, keep, 0L), ] <- seed[,, obs %in% keep, , drop = FALSE]
        ref <- .lcAdjEig(m$ncmt, m$oral, 1L, th, lane, R, 2L, sd)
        info <- paste(nm, kind, Q)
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
      if (kind == "inf") ev1$rate[1] <- 100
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
})
