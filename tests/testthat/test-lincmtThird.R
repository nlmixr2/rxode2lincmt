# The weighted sums of the concentration to the third order in the slots (src/linCmtThird.h) against the second-order
# forward lanes of the kernel, and the third order against Richardson differences of the second.

.ltTheta <- list(
  P1 = list(ncmt = 1L, oral = 1L, th = c(2, 10, 1.5)),
  P1ties = list(ncmt = 1L, oral = 1L, th = c(2, 10, 0.2)),
  IV1 = list(ncmt = 1L, oral = 0L, th = c(2, 10)),
  P2 = list(ncmt = 2L, oral = 1L, th = c(4, 40, 8, 80, 1)),
  IV2 = list(ncmt = 2L, oral = 0L, th = c(4, 40, 8, 80)),
  P3 = list(ncmt = 3L, oral = 1L, th = c(4, 40, 8, 80, 3, 200, 1)),
  P3ka = list(ncmt = 3L, oral = 1L, th = c(4, 40, 8, 80, 3, 200, 0.1)),
  IV3 = list(ncmt = 3L, oral = 0L, th = c(4, 40, 8, 80, 3, 200))
)

# records: dt rd rc ss tau tinf amt cmt
.ltRec <- function(sc, oral) {
  ev <- c(0, 0.01, 3, 6, 24, 25, 27, 30, 48, 49, 52, 72)
  rec <- cbind(diff(ev), 0, 0, 0, 24, 0, 500 * c(1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0), 0)
  if (sc == "central") {
    rec[5, 8] <- oral
  }
  if (sc == "inf") {
    rec[5:8, if (oral) 2 else 3] <- 40
    rec[10, 3] <- 30
  }
  if (sc == "ss1") {
    rec[1, 4] <- 1
    rec[9, c(4, 5, 8)] <- c(1, 12, oral)
  }
  if (sc == "ss2") {
    rec[1, c(1, 4, 6, 7)] <- c(2, 2, 2, 0)
    rec[1, if (oral) 2 else 3] <- 60
  }
  if (sc == "ss3") {
    rec[1, c(3, 4, 7)] <- c(20, 3, 0)
    if (oral) rec[1, 2] <- 5
  }
  rec
}

# the same with 13 to 17 columns: carry drop[4] more[4] (depot first)
.ltEvents <- c("reset", "replace", "multiply", "off", "peripheral", "ssPeripheral", "superposed", "ties")
.ltRecEv <- function(sc, ncmt, oral) {
  rec <- cbind(.ltRec("inf", oral), matrix(0, 11, 9))
  .drop <- 9 + seq_len(ncmt + oral)
  .last <- ncmt + oral - 1
  if (sc == "reset") {
    rec[5, .drop] <- 1
  } else if (sc == "replace") {
    rec[4, .drop[oral + 1]] <- 1
    rec[4, 7:8] <- c(70, oral)
  } else if (sc == "multiply") {
    rec[4, .drop[oral + 1]] <- 0.4
    rec[7, .drop[ncmt + oral]] <- -0.5
  } else if (sc == "off") {
    rec[7, .drop[ncmt + oral]] <- 1
    rec[4, .drop[1]] <- 1
  } else if (sc == "peripheral") {
    rec[5, 8] <- .last
    rec[7, 13 + .last + 1] <- 80
  } else if (sc == "ssPeripheral") {
    rec[1, c(4, 8)] <- c(1, .last)
  } else if (sc == "superposed") {
    rec[9, c(4, 9)] <- 1
  } else {
    # several events at one time, the last behind the last step
    rec[c(1, 5, 11), 1] <- 0
    rec[11, .drop[oral + 1]] <- 1
    rec[11, 7:8] <- c(5, oral)
  }
  rec
}
.ltCase <- function(sc, m) if (sc %in% .ltEvents) .ltRecEv(sc, m$ncmt, m$oral) else .ltRec(sc, m$oral)
.ltAll <- c("bolus", "central", "inf", "ss1", "ss2", "ss3", .ltEvents)

# the second-order part of the result as a matrix; the third-order part as an array
.ltSym2 <- function(v, n) {
  h <- matrix(0, n, n)
  h[upper.tri(h, TRUE)] <- v[1 + n + seq_len(n * (n + 1) / 2)]
  h + t(h) - diag(diag(h), n)
}
.ltSym3 <- function(v, n) {
  t3 <- array(0, c(n, n, n))
  at <- 1 + n + n * (n + 1) / 2
  for (i in seq_len(n)) {
    for (j in seq_len(i)) {
      for (k in seq_len(j)) {
        at <- at + 1
        p <- rbind(c(i, j, k), c(i, k, j), c(j, i, k), c(j, k, i), c(k, i, j), c(k, j, i))
        t3[p] <- v[at]
      }
    }
  }
  t3
}

test_that("value, first and second derivatives equal the second-order forward lanes", {
  for (nm in names(.ltTheta)) {
    m <- .ltTheta[[nm]]
    n <- length(m$th)
    for (sc in .ltAll) {
      rec <- .ltCase(sc, m)
      nr <- nrow(rec)
      w <- cbind(sin(seq_len(nr)), cos(2 * seq_len(nr)))
      r <- .lcThird(m$ncmt, m$oral, m$th, seq_len(n) - 1L, rec, w)
      v <- m$th[2]
      e <- as.numeric(seq_len(n) == 2)
      for (l in 1:2) {
        o <- .lcAdjObs(m$ncmt, m$oral, 1L, m$th, seq_len(n) - 1L, rec, w[, l], numeric(nr * n))
        # concentration: A over v
        g <- r[1 + seq_len(n), l]
        info <- paste(nm, sc, l)
        expect_equal(
          g * v + r[1, l] * e,
          drop(w[, l] %*% matrix(o$g0, nr, n, byrow = is.null(dim(o$g0)))),
          tolerance = 1e-9,
          info = info
        )
        expect_equal(
          .ltSym2(r[, l], n) * v + outer(g, e) + outer(e, g),
          matrix(o$H0, n, n),
          tolerance = 1e-8,
          info = info
        )
      }
    }
  }
})

test_that("the third derivatives equal differences of the second", {
  for (nm in names(.ltTheta)) {
    m <- .ltTheta[[nm]]
    n <- length(m$th)
    for (sc in .ltAll) {
      rec <- .ltCase(sc, m)
      w <- sin(seq_len(nrow(rec)))
      s2 <- function(th) .ltSym2(.lcThird(m$ncmt, m$oral, th, seq_len(n) - 1L, rec, w), n)
      # in units of each slot, so that the entries compare
      u <- m$th
      t3 <- .ltSym3(.lcThird(m$ncmt, m$oral, m$th, seq_len(n) - 1L, rec, w), n) * outer(outer(u, u), u)
      for (k in seq_len(n)) {
        d <- function(h) {
          p <- replace(u, k, u[k] * (1 + h))
          q <- replace(u, k, u[k] * (1 - h))
          (s2(p) - s2(q)) / (2 * h)
        }
        ref <- (4 * d(1e-3) - d(2e-3)) / 3 * outer(u, u)
        expect_lt(max(abs(matrix(t3, ncol = n)[, k] - c(ref))) / max(abs(t3)), 1e-7, label = paste(nm, sc, k))
      }
    }
  }
})

test_that("a subset of the slots gives the same entries, and coinciding rates are refused", {
  m <- .ltTheta$P3
  rec <- .ltRec("inf", 1L)
  w <- cos(seq_len(nrow(rec)))
  a <- .lcThird(3L, 1L, m$th, 0:6, rec, w)
  b <- .lcThird(3L, 1L, m$th, c(1L, 4L), rec, w)
  expect_equal(.ltSym3(b, 2), .ltSym3(a, 7)[c(2, 5), c(2, 5), c(2, 5)], tolerance = 1e-11)
  expect_error(.lcThird(3L, 0L, c(4, 40, 1e-9, 1e-8, 1e-9, 1e-8), 0:5, rec, w), "refused (6)", fixed = TRUE)
})

# column 18: the turned-off compartments (bit 0 depot, bit 1 central; 4 a steady state found while central is off)
.ltOff <- function(sc, ncmt, oral) {
  rec <- cbind(.ltRec("inf", oral), matrix(0, 11, 10))
  if (sc == "offSteps") {
    rec[4:6, 18] <- 2
    rec[4, 9 + oral + 1] <- 1
    if (oral) {
      rec[8:9, 18] <- 1
      rec[8, 10] <- 1
    }
  } else {
    # steady states into the depot (iv: an infusion into central) with central off, the last one carried
    for (k in c(1, 9)) {
      rec[k, c(2, 3, 4, 5, 6, 7, 8, 18)] <- if (k == 1) {
        c(0, 0, 1, 12, 0, 500, 0, 4)
      } else {
        c(if (oral) 30 else 0, if (oral) 0 else 30, 2, 12, 2, 0, 0, 4)
      }
    }
    rec[2:4, 18] <- 2
    rec[9, 9] <- 1
    rec[10:11, 18] <- 2
  }
  rec
}

test_that("compartments off: third order agrees with the second-order sweep and its differences", {
  for (nm in names(.ltTheta)) {
    m <- .ltTheta[[nm]]
    n <- length(m$th)
    for (sc in c("offSteps", "offSs")) {
      rec <- .ltOff(sc, m$ncmt, m$oral)
      w <- sin(seq_len(nrow(rec)))
      third <- function(th) .lcThird(m$ncmt, m$oral, th, seq_len(n) - 1L, rec, w)
      r <- third(m$th)
      o <- .lcAdjObs(m$ncmt, m$oral, 1L, m$th, seq_len(n) - 1L, rec, w, numeric(nrow(rec) * n))
      v <- m$th[2]
      e <- as.numeric(seq_len(n) == 2)
      g <- r[1 + seq_len(n)]
      info <- paste(nm, sc)
      expect_equal(g * v + r[1] * e, drop(w %*% matrix(o$g, nrow(rec), n)), tolerance = 1e-9, info = info)
      expect_equal(.ltSym2(r, n) * v + outer(g, e) + outer(e, g), matrix(o$H, n, n), tolerance = 1e-8, info = info)
      u <- m$th
      t3 <- .ltSym3(r, n) * outer(outer(u, u), u)
      for (k in seq_len(n)) {
        d <- function(h) {
          p <- replace(u, k, u[k] * (1 + h))
          q <- replace(u, k, u[k] * (1 - h))
          (.ltSym2(third(p), n) - .ltSym2(third(q), n)) / (2 * h)
        }
        ref <- (4 * d(1e-3) - d(2e-3)) / 3 * outer(u, u)
        expect_lt(max(abs(matrix(t3, ncol = n)[, k] - c(ref))) / max(abs(t3)), 1e-7, label = paste(info, k))
      }
    }
  }
})
