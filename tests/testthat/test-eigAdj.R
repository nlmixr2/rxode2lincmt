# Eigenbasis adjoint on the PK slots (src/linCmtAdjObs.h) against the forward lanes of the same kernel
# (second-order jets).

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
  rec <- cbind(diff(ev), 0, 0, 0, 24, 0, 500 * dose, 0)
  if (sc == "bolus" && oral) {
    rec[c(5, 12), 8] <- 1
  }
  if (sc == "inf") {
    rec[5:8, if (oral) 2 else 3] <- 40
    rec[10, 3] <- 30
    if (oral) rec[10, 2] <- 12
  }
  if (sc == "ss1") {
    rec[1, 4:5] <- c(1, 24)
    rec[9, c(4, 5, 8)] <- c(1, 12, oral)
  }
  if (sc == "ss2") {
    rec[1, c(4, 5, 6, 1, 7)] <- c(2, 24, 2, 1, 0)
    rec[1, if (oral) 2 else 3] <- 60
    rec[9, c(4, 5, 6, 1, 3, 7)] <- c(2, 24, 3, 1, 20, 0)
    if (oral) rec[9, 2] <- 15
  }
  if (sc == "ss3") {
    rec[1, c(4, 3, 7)] <- c(3, 20, 0)
    rec[12, c(4, 3, 7)] <- c(3, 7, 0)
    if (oral) rec[12, 2] <- 5
  }
  rec
}
.eaScn <- c("bolus", "inf", "ss1", "ss2", "ss3")

test_that("the hook refuses inputs that do not fit the model", {
  m <- .eaTheta$P1
  rec <- .eaRec("bolus", m$oral)
  n <- nrow(rec)
  run <- function(th = m$th, lane = m$lane, wH = numeric(n)) {
    .lcAdjObs(m$ncmt, m$oral, 1L, th, lane, rec, wH, numeric(n * length(lane)))
  }
  expect_error(run(th = c(m$th, 1)), "bad model")
  expect_error(run(lane = 0:7), "bad model")
  expect_error(run(lane = integer(0)), "bad model")
  expect_error(run(lane = c(0L, NA_integer_)), "lane out of range")
  expect_error(run(lane = c(0L, 3L)), "lane out of range")
  expect_error(run(wH = numeric(n - 1)), "wrong length")
})

# k21 == k31 exactly, and gaps of 1e-8 and 1e-4 (V3 = 30 / (1 + gap)): the eigenvectors are cross products of the rows
# of K - lam, finite and exact at the tie
test_that("the FOCEi contractions hold at k21 == k31 and next to it", {
  for (gap in c(0, 1e-8, 1e-4)) {
    th <- c(4, 40, 8, 80, 3, 30 / (1 + gap), 1)
    for (sc in .eaScn) {
      rec <- .eaRec(sc, 1L)
      n <- nrow(rec)
      for (lane in list(0L, 0:6)) {
        o <- .lcAdjObs(3L, 1L, 1L, th, lane, rec, sin(seq_len(n)), cos(seq_len(n * length(lane))))
        for (i in 1:3) {
          expect_equal(o[[i]], o[[i + 3]], tolerance = 1e-9, info = paste(gap, sc, length(lane), i))
        }
      }
    }
  }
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
  # the largest relative difference of the value and the three slots, from cell()
  cell <- function(ncmt, th, sc) {
    rec <- .eaRec(sc, 1L)
    n <- nrow(rec)
    lane <- seq_along(th) - 1L
    o <- .lcAdjObs(ncmt, 1L, 2L, th, lane, rec, 1 + sin(seq_len(n)) / 2, 1 + cos(seq_len(n * length(lane))) / 2)
    res <- 0
    for (i in 1:3) {
      expect_true(all(is.finite(o[[i]])))
      res <- max(res, max(abs(o[[i]] - o[[i + 3]])) / max(abs(o[[i + 3]])))
    }
    res
  }
  worst <- 0
  # trans 2: k v k12 k21 k13 k31 ka
  for (g in c(0, 1e-14, 1e-10, 1e-7, 1e-5, 1e-3, 1e-2)) {
    for (sc in c("bolus", "inf", "ss1", "ss2")) {
      worst <- max(worst, cell(2L, c(0.3, 20, 0, 0.3 * (1 + g), 1.1), sc))
      worst <- max(worst, cell(2L, c(0.3, 20, 0.3 * g, 0.3, 1.1), sc))
      worst <- max(worst, cell(2L, c(0.3, 20, 0.3 * g, 0.3, 0.3), sc))
      worst <- max(worst, cell(3L, c(0.3, 20, 0.3 * g, 0.3, 0.05, 1.1, 1.5), sc))
      worst <- max(worst, cell(3L, c(0.3, 20, 0.3 * g, 0.3, 0.2 * g, 0.3, 1.5), sc))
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

# At exactly q = 0 (or q2 = 0) a steady-state dose finds the peripheral compartment empty, as the forward solve and the
# same model written as ODEs do: the derivative in q is that of an empty compartment, not the limit from above.
test_that("a steady state at q = 0 has the derivatives of an empty peripheral compartment", {
  .ths <- list(
    c(2, 20, 0, 40),
    c(2, 20, 0, 40, 1.5, 70),
    c(2, 20, 1.5, 70, 0, 40),
    c(2, 20, 0, 40, 0, 70)
  )
  for (.th in .ths) {
    for (.oral in 0:1) {
      .t <- c(.th, if (.oral) 1.1)
      for (.sc in c("ss1", "ss2", "ss3")) {
        .rec <- .eaRec(.sc, .oral)
        .n <- nrow(.rec)
        .lane <- seq_along(.t) - 1L
        .o <- .lcAdjObs(
          length(.th) %/% 2L,
          .oral,
          1L,
          .t,
          .lane,
          .rec,
          sin(seq_len(.n)),
          cos(seq_len(.n * length(.lane)))
        )
        .info <- paste(paste(.th, collapse = " "), .oral, .sc)
        for (.i in 1:3) {
          expect_true(all(is.finite(.o[[.i]])), info = .info)
          expect_equal(.o[[.i]], .o[[.i + 3]], tolerance = 1e-9, info = .info)
        }
      }
    }
  }
  # a bolus of 100 every 12 h, by hand: A = 100 exp(-k t) / (1 - exp(-12 k)) with k = (cl + q) / v
  .rec <- cbind(c(1, 5, 5), 0, 0, c(1, 0, 0), 12, 0, c(100, 0, 0), 0)
  .o <- .lcAdjObs(2L, 0L, 1L, c(2, 20, 0, 40), 0:3, .rec, rep(1, 3), rep(1, 12))
  .a <- function(k) 100 * exp(-k * c(1, 6, 11)) / (1 - exp(-12 * k))
  .dk <- .a(0.1) * (-c(1, 6, 11) - 12 * exp(-1.2) / (1 - exp(-1.2)))
  expect_equal(matrix(.o[[1]], 3)[, 3], .dk / 20, tolerance = 1e-10)
})
