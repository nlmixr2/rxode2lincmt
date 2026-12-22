# Eigenbasis adjoint on the PK slots (src/linCmtAdj.h) against the forward lanes of the same kernel
# (second-order jets), central differences of the forward objective, and isolated record changes.

.eaTheta <- list(
  P1 = list(ncmt = 1L, oral = 1L, th = c(2, 10, 1.5), lane = c(0L, 1L, 2L)),
  P2 = list(ncmt = 2L, oral = 1L, th = c(4, 40, 8, 80, 1), lane = c(0L, 1L, 4L)),
  P3 = list(ncmt = 3L, oral = 1L, th = c(4, 40, 8, 80, 3, 200, 1), lane = c(0L, 1L, 6L)),
  IV2 = list(ncmt = 2L, oral = 0L, th = c(4, 40, 8, 80), lane = c(0L, 1L)),
  P3all = list(ncmt = 3L, oral = 1L, th = c(4, 40, 8, 80, 3, 200, 1), lane = 0:6),
  P1ties = list(ncmt = 1L, oral = 1L, th = c(2, 10, 0.2), lane = c(0L, 1L, 2L)),
  P3ka = list(ncmt = 3L, oral = 1L, th = c(4, 40, 8, 80, 3, 200, 0.1), lane = c(0L, 1L, 6L))
)

# records: dt rd rc ss tau tinf amt cmt
.eaRec <- function(sc, oral) {
  ev <- c(0, 1, 3, 6, 24, 25, 27, 30, 48, 49, 52, 72, 73, 76, 96, 97, 100)
  dose <- c(1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0)
  R <- cbind(diff(ev), 0, 0, 0, 24, 0, 500 * dose, 0)
  if (sc == "bolus" && oral) {
    R[c(5, 12), 8] <- 1
  }
  if (sc == "inf") {
    R[5:8, if (oral) 2 else 3] <- 40
    R[10, 3] <- 30
    if (oral) R[10, 2] <- 12
  }
  if (sc == "ss1") {
    R[1, 4:5] <- c(1, 24)
    R[9, c(4, 5, 8)] <- c(1, 12, oral)
  }
  if (sc == "ss2") {
    R[1, c(4, 5, 6, 1, 7)] <- c(2, 24, 2, 1, 0)
    R[1, if (oral) 2 else 3] <- 60
    R[9, c(4, 5, 6, 1, 3, 7)] <- c(2, 24, 3, 1, 20, 0)
    if (oral) R[9, 2] <- 15
  }
  if (sc == "ss3") {
    R[1, c(4, 3, 7)] <- c(3, 20, 0)
    R[12, c(4, 3, 7)] <- c(3, 7, 0)
    if (oral) R[12, 2] <- 5
  }
  R
}
.eaScn <- c("bolus", "inf", "ss1", "ss2", "ss3")

# seeds [set][rec][amount][1 + Q], none on the records that end in an event (kinks of the time bars)
.eaSeed <- function(R, nA, Q, nSet = 2L) {
  nr <- nrow(R)
  ev <- vapply(
    seq_len(nr),
    function(k) {
      k < nr &&
        (R[k + 1, 7] != 0 ||
          R[k + 1, 4] != 0 ||
          ((R[k + 1, 2] + R[k + 1, 3] != 0) != (R[k, 2] + R[k, 3] != 0)))
    },
    logical(1)
  )
  a <- array(0, c(1 + Q, nA, nr, nSet))
  for (s in seq_len(nSet)) {
    for (k in seq_len(nr)) {
      if (ev[k]) {
        next
      }
      a[seq_len(1 + Q), seq_len(nA), k, s] <- outer(seq_len(1 + Q), seq_len(nA), function(i, j) sin(0.7 * i + 1.3 * j + 0.31 * k + 2 * s))
    }
  }
  a
}
.eaRun <- function(m, R, seed, th = m$th, lane = m$lane) {
  .lcAdjEig(m$ncmt, m$oral, 1L, th, lane, R, dim(seed)[4], seed)
}
.eaObj <- function(m, R, seed, th = m$th) .eaRun(m, R, seed, th)$S

test_that("slot bars equal the forward lanes (all amounts seeded, every lane count)", {
  for (nm in names(.eaTheta)) {
    m <- .eaTheta[[nm]]
    nA <- m$ncmt + m$oral
    for (sc in .eaScn) {
      R <- .eaRec(sc, m$oral)
      for (lane in list(integer(0), m$lane[1], m$lane)) {
        seed <- .eaSeed(R, nA, length(lane))
        o <- .eaRun(m, R, seed, lane = lane)
        expect_equal(o$pbar, o$ref, tolerance = 1e-9, info = paste(nm, sc, length(lane)))
      }
    }
  }
})

# k21 == k31 exactly (th 4, 40, 8, 80, 3, 30), and gaps of 1e-8 and 1e-4 (V3 = 30 / (1 + gap)): the eigenvectors
# are cross products of the rows of K - lam, finite and exact at the tie
test_that("slot bars equal the forward lanes at k21 == k31 and next to it", {
  for (gap in c(0, 1e-8, 1e-4)) {
    th <- c(4, 40, 8, 80, 3, 30 / (1 + gap), 1)
    m <- list(ncmt = 3L, oral = 1L, th = th)
    for (sc in .eaScn) {
      R <- .eaRec(sc, 1L)
      for (lane in list(integer(0), 0L, 0:6)) {
        seed <- .eaSeed(R, 4L, length(lane))
        o <- .eaRun(m, R, seed, lane = lane)
        expect_equal(o$pbar, o$ref, tolerance = 1e-10, info = paste(gap, sc, length(lane)))
      }
    }
  }
})

test_that("slot bars equal central differences of the forward objective", {
  for (nm in c("P1", "P2", "P3", "IV2")) {
    m <- .eaTheta[[nm]]
    R <- .eaRec("ss2", m$oral)
    seed <- .eaSeed(R, m$ncmt + m$oral, length(m$lane))
    o <- .eaRun(m, R, seed)
    for (l in seq_along(m$th)) {
      h <- 1e-5 * m$th[l]
      up <- dn <- m$th
      up[l] <- up[l] + h
      dn[l] <- dn[l] - h
      fd <- (.eaObj(m, R, seed, up) - .eaObj(m, R, seed, dn)) / (2 * h)
      expect_equal(unname(o$pbar[, l]), fd, tolerance = 1e-6, info = paste(nm, l))
    }
  }
})

# record bars against isolated changes of the record inputs: S linear in the dose and the rates, shifts of the
# interval between two records for the times (lag of a bolus, of an ss record; infusion start and stop)
test_that("record bars: dose, rates, lag (also with ss), infusion start and stop", {
  for (nm in c("P1", "P2", "P3", "IV2")) {
    m <- .eaTheta[[nm]]
    nA <- m$ncmt + m$oral
    sTot <- function(R, seed) .eaObj(m, R, seed)
    for (sc in c("bolus", "ss1", "ss2", "ss3", "inf")) {
      R <- .eaRec(sc, m$oral)
      seed <- .eaSeed(R, nA, length(m$lane))
      o <- .eaRun(m, R, seed)
      nr <- nrow(R)
      for (k in seq_len(nr)) {
        b <- o$rbar[(seq_len(2) - 1) * nr + k, , drop = FALSE]
        if (R[k, 4] == 0 && R[k, 7] != 0) {
          # dose bar per unit amount, F bar = dose * amt
          R0 <- R
          R0[k, 7] <- 0
          expect_equal(b[, 1] * R[k, 7], sTot(R, seed) - sTot(R0, seed), tolerance = 1e-10)
        }
        if (R[k, 3] != 0 && R[k, 4] == 0) {
          h <- 1e-4 * R[k, 3]
          Ru <- Rd <- R
          Ru[k, 3] <- Ru[k, 3] + h
          Rd[k, 3] <- Rd[k, 3] - h
          expect_equal(b[, 5], (sTot(Ru, seed) - sTot(Rd, seed)) / (2 * h), tolerance = 1e-7)
        }
        if (R[k, 2] != 0 && R[k, 4] == 0) {
          h <- 1e-4 * R[k, 2]
          Ru <- Rd <- R
          Ru[k, 2] <- Ru[k, 2] + h
          Rd[k, 2] <- Rd[k, 2] - h
          expect_equal(b[, 6], (sTot(Ru, seed) - sTot(Rd, seed)) / (2 * h), tolerance = 1e-7)
        }
        if (k > 1 && ((R[k, 4] != 0 && R[k, 4] < 3) || (sc == "bolus" && R[k, 4] == 0 && R[k, 7] != 0))) {
          h <- 1e-4 # lag: the record starts later, the interval before it is longer
          Ru <- Rd <- R
          Ru[k - 1, 1] <- Ru[k - 1, 1] + h
          Ru[k, 1] <- Ru[k, 1] - h
          Rd[k - 1, 1] <- Rd[k - 1, 1] - h
          Rd[k, 1] <- Rd[k, 1] + h
          expect_equal(
            b[, 2],
            (sTot(Ru, seed) - sTot(Rd, seed)) / (2 * h),
            tolerance = 1e-7,
            info = paste(nm, sc, k)
          )
        }
      }
    }
  }
})

test_that("the hook refuses inputs that do not fit the model", {
  m <- .eaTheta$P1
  rec <- .eaRec("bolus", m$oral)
  nA <- m$ncmt + m$oral
  seed <- .eaSeed(rec, nA, length(m$lane))
  expect_error(.lcAdjEig(m$ncmt, m$oral, 1L, c(m$th, 1), m$lane, rec, 2L, seed), "bad model")
  expect_error(.lcAdjEig(m$ncmt, m$oral, 1L, m$th, 0:7, rec, 2L, seed), "bad model")
  expect_error(.lcAdjEig(m$ncmt, m$oral, 1L, m$th, c(0L, NA_integer_), rec, 2L, seed), "lane out of range")
  expect_error(.lcAdjEig(m$ncmt, m$oral, 1L, m$th, c(0L, 3L), rec, 2L, seed), "lane out of range")
  expect_error(.lcAdjEig(m$ncmt, m$oral, 1L, m$th, m$lane, rec, -1L, seed), "bad model")
  expect_error(.lcAdjEig(m$ncmt, m$oral, 1L, m$th, m$lane, rec, 3L, seed), "seed of the wrong length")
})

test_that("the FOCEi contractions of the central amount equal the second-order forward lanes", {
  for (nm in names(.eaTheta)) {
    m <- .eaTheta[[nm]]
    for (sc in .eaScn) {
      rec <- .eaRec(sc, m$oral)
      n <- nrow(rec)
      for (lane in unique(list(m$lane[1], m$lane, seq_along(m$th) - 1L))) {
        o <- .lcAdjObs(m$ncmt, m$oral, 1L, m$th, lane, rec, sin(seq_len(n)), cos(seq_len(n * length(lane))))
        info <- paste(nm, sc, length(lane))
        expect_equal(o$g, o$g0, tolerance = 1e-10, info = info)
        expect_equal(o$H, o$H0, tolerance = 1e-9, info = info)
        expect_equal(o$p, o$p0, tolerance = 1e-9, info = info)
      }
    }
  }
})

# a carried steady state (rxode2 ss = 2, column 9) is added to the amounts the record starts from: the slot bars equal
# the forward lanes, and its lag shifts only the added steady state
test_that("a carried steady state: slot bars and lag bar", {
  for (nm in c("P1", "P2", "P3", "IV2")) {
    m <- .eaTheta[[nm]]
    nA <- m$ncmt + m$oral
    for (sc in c("ss1", "ss2")) {
      rec <- cbind(.eaRec(sc, m$oral), 0)
      rec[9, 9] <- 1
      seed <- .eaSeed(rec, nA, length(m$lane))
      o <- .eaRun(m, rec, seed)
      info <- paste(nm, sc)
      expect_equal(o$pbar, o$ref, tolerance = 1e-9, info = info)
      rec0 <- rec
      rec0[9, 9] <- 0
      expect_false(isTRUE(all.equal(o$S, .eaObj(m, rec0, seed))), info = info)
      nr <- nrow(rec)
      b <- o$rbar[(seq_len(2) - 1) * nr + 9, , drop = FALSE]
      h <- 1e-4
      recU <- recD <- rec
      recU[8, 1] <- recU[8, 1] + h
      recU[9, 1] <- recU[9, 1] - h
      recD[8, 1] <- recD[8, 1] - h
      recD[9, 1] <- recD[9, 1] + h
      expect_equal(b[, 2], (.eaObj(m, recU, seed) - .eaObj(m, recD, seed)) / (2 * h), tolerance = 1e-7, info = info)
    }
  }
})

test_that("the FOCEi contractions follow a carried steady state", {
  for (nm in c("P1", "P2", "P3", "IV2")) {
    m <- .eaTheta[[nm]]
    for (sc in c("ss1", "ss2")) {
      rec <- cbind(.eaRec(sc, m$oral), 0)
      rec[9, 9] <- 1
      n <- nrow(rec)
      o <- .lcAdjObs(m$ncmt, m$oral, 1L, m$th, m$lane, rec, sin(seq_len(n)), cos(seq_len(n * length(m$lane))))
      info <- paste(nm, sc)
      expect_equal(o$g, o$g0, tolerance = 1e-10, info = info)
      expect_equal(o$H, o$H0, tolerance = 1e-9, info = info)
      expect_equal(o$p, o$p0, tolerance = 1e-9, info = info)
    }
  }
})

# rates that are zero, equal or nearly equal: the sweep runs in double-double there (src/linCmtDd.h)
test_that("the FOCEi contractions hold for zero, equal and nearly equal rates", {
  worst <- 0
  cell <- function(ncmt, th, sc) {
    rec <- .eaRec(sc, 1L)
    n <- nrow(rec)
    lane <- seq_along(th) - 1L
    o <- .lcAdjObs(ncmt, 1L, 2L, th, lane, rec, 1 + sin(seq_len(n)) / 2, 1 + cos(seq_len(n * length(lane))) / 2)
    for (i in 1:3) {
      expect_true(all(is.finite(o[[i]])))
      worst <<- max(worst, max(abs(o[[i]] - o[[i + 3]])) / max(abs(o[[i + 3]])))
    }
  }
  # trans 2: k v k12 k21 k13 k31 ka
  for (g in c(0, 1e-14, 1e-10, 1e-7, 1e-5, 1e-3, 1e-2)) {
    for (sc in c("bolus", "inf", "ss1", "ss2")) {
      cell(2L, c(0.3, 20, 0, 0.3 * (1 + g), 1.1), sc)
      cell(2L, c(0.3, 20, 0.3 * g, 0.3, 1.1), sc)
      cell(2L, c(0.3, 20, 0.3 * g, 0.3, 0.3), sc)
      cell(3L, c(0.3, 20, 0.3 * g, 0.3, 0.05, 1.1, 1.5), sc)
      cell(3L, c(0.3, 20, 0.3 * g, 0.3, 0.2 * g, 0.3, 1.5), sc)
    }
  }
  expect_lt(worst, 1e-9)
})

test_that("no exchange with a peripheral compartment gives the model without it", {
  for (sc in .eaScn) {
    rec <- .eaRec(sc, 1L)
    rec[, 8] <- 0
    n <- nrow(rec)
    wH <- sin(seq_len(n))
    wA <- cos(seq_len(3 * n))
    o1 <- .lcAdjObs(1L, 1L, 1L, c(2, 20, 1.1), 0:2, rec, wH, wA)
    o2 <- .lcAdjObs(2L, 1L, 1L, c(2, 20, 0, 40, 1.1), c(0L, 1L, 4L), rec, wH, wA)
    o3 <- .lcAdjObs(3L, 1L, 1L, c(2, 20, 0, 40, 0, 50, 1.1), c(0L, 1L, 6L), rec, wH, wA)
    for (i in 1:3) {
      expect_equal(o2[[i]], o1[[i]], tolerance = 1e-11)
      expect_equal(o3[[i]], o1[[i]], tolerance = 1e-11)
    }
  }
})

test_that("a negative micro constant: the forward lanes, or not finite where the rates are complex", {
  rec <- .eaRec("bolus", 1L)
  n <- nrow(rec)
  run <- function(th) .lcAdjObs(3L, 1L, 2L, th, 0:6, rec, sin(seq_len(n)), cos(seq_len(n * 7)))
  ths <- list(
    c(0.3, 20, -0.02, 1.5, 0.4, 0.2, 1.1),
    c(0.3, 20, 0.4, 1.5, 0.05, -0.01, 1.1), # a growing mode
    c(-0.05, 20, 0.4, 1.5, 0.05, 0.2, 1.1)
  )
  for (th in ths) {
    o <- run(th)
    for (i in 1:3) {
      expect_equal(o[[i]], o[[i + 3]], tolerance = 1e-9)
    }
  }
  expect_false(all(is.finite(run(c(0.3, 20, -0.05, 0.3, 0.05, 1.1, 1.1))$H)))
})
