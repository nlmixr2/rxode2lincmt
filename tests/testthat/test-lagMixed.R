# The lag reads (which1 = -3, -12, -13, -14) for a regimen that doses a lagged depot and an
# unlagged central compartment: the unlagged doses contribute nothing to d/dL, so every read is
# the lagged doses' own, against Richardson central differences of the kernel with only the
# depot doses shifted by L (and of the reads themselves in theta).

.lmRun <- function(.cs, .p, ncmt, calls, lag = 0) {
  .ev <- .cs$ev
  .ev$time[.cs$dose] <- .ev$time[.cs$dose] + lag
  .hsRun(.ev, .p, ncmt, 1L, useB = TRUE, calls = calls, lagMask = 1L, originMask = 1L, ss = .cs$ss)
}

.lmRich <- function(f, h) {
  .d <- lapply(c(1, 2, 4), function(s) (f(h / s) - f(-h / s)) / (2 * h / s))
  .r1 <- (4 * .d[[2]] - .d[[1]]) / 3
  .r2 <- (4 * .d[[3]] - .d[[2]]) / 3
  (16 * .r2 - .r1) / 15
}

# depot doses at t0 and 12 + t0 (the lag already applied), an unlagged central bolus (or a 2 h
# infusion) at 0.5, so the lagged dose falls before, inside or after it as t0 moves
.lmCase <- function(route, ss, t0 = 0) {
  .t <- c(0.6, 1, 2, 3, 4, 6, 9, 11, 12.9, 14, 16, 20, 24)
  .e <- rbind(
    data.frame(time = c(0, 12) + t0, cmt = 0L, amt = 100, rate = 0),
    if (route == "bolus") {
      data.frame(time = 0.5, cmt = 1L, amt = 60, rate = 0)
    } else {
      data.frame(time = c(0.5, 2.5), cmt = 1L, amt = 0, rate = c(30, -30))
    },
    data.frame(time = .t, cmt = -1L, amt = 0, rate = 0)
  )
  .e <- .e[order(.e$time, -.e$cmt), ]
  rownames(.e) <- NULL
  .s <- data.frame(type = 0L, tau = 0, var = 0, cmt = 0L)[rep(1L, nrow(.e)), ]
  .d <- which(.e$cmt == 0L)
  if (ss) {
    .s$type[.d[1]] <- 3L
    .s$tau[.d[1]] <- 24
    .s$var[.d[1]] <- 100
  }
  list(ev = .e, ss = .s, dose = which(.e$cmt == 0L), obs = which(.e$cmt == -1L))
}

test_that("lag reads of a lagged depot with an unlagged central dose match differences", {
  skip_on_cran()
  for (.ncmt in 1:2) {
    .m <- .ncmt + 1L
    .n <- 2L * .ncmt + 1L
    .col <- c(seq_len(2L * .ncmt), 7L)
    .p <- .hsPar(.ncmt, 1L)
    for (.route in c("bolus", "inf")) {
      for (.ss in c(FALSE, TRUE)) {
        for (.t0 in c(0, 0.3, 0.7)) {
          .c <- .lmCase(.route, .ss, .t0)
          .lab <- sprintf("ncmt %d %s ss %s t0 %g", .ncmt, .route, .ss, .t0)
          .rd <- function(.calls) .lmRun(.c, .p, .ncmt, .calls)$calls[.c$obs, , drop = FALSE]
          .ref <- rbind(cbind(-3L, -3L), cbind(-3L, seq_len(.m) - 1L))
          .new <- rbind(
            cbind(-12L, seq_len(.n) - 1L),
            cbind(-13L, as.vector(outer(seq_len(.m) - 1L, seq_len(.n) - 1L, function(r, k) r * 7L + k))),
            cbind(-14L, c(-3L, seq_len(.m) - 1L))
          )
          .got <- .rd(.new)
          if (.route == "inf" && .ss && .t0 > 0.5) {
            # the steady state resets inside the unlagged infusion: the lag moves what it adds
            expect_true(anyNA(.got), label = .lab)
            next
          }
          .g3 <- .rd(.ref)
          expect_false(anyNA(.got), label = .lab)
          expect_false(anyNA(.g3), label = .lab)
          # -3: the lag derivative of the concentration
          .fv <- .lmRich(function(h) .lmRun(.c, .p, .ncmt, cbind(-1L, -1L), lag = h)$val[.c$obs], 1e-2)
          expect_equal(.g3[, 1], .fv, tolerance = 1e-6, label = paste(.lab, "-3 conc"))
          for (.k in seq_len(.n)) {
            .fd <- .lmRich(
              function(h) {
                .q <- .p
                .q[.col[.k]] <- .q[.col[.k]] + h
                .lmRun(.c, .q, .ncmt, .ref)$calls[.c$obs, , drop = FALSE]
              },
              1e-2 * abs(.p[.col[.k]])
            )
            expect_equal(.got[, .k], .fd[, 1], tolerance = 1e-6, label = paste(.lab, "-12 theta", .k))
            for (.r in seq_len(.m)) {
              expect_equal(
                .got[, .n + (.k - 1L) * .m + .r],
                .fd[, 1L + .r],
                tolerance = 1e-6,
                label = paste(.lab, "-13 row", .r, "theta", .k)
              )
            }
          }
          .fl <- .lmRich(function(h) .lmRun(.c, .p, .ncmt, .ref, lag = h)$calls[.c$obs, , drop = FALSE], 1e-2)
          expect_equal(
            .got[, .n + .m * .n + seq_len(.m + 1L)],
            .fl[, c(1L, 1L + seq_len(.m))],
            tolerance = 1e-6,
            ignore_attr = TRUE,
            label = paste(.lab, "-14")
          )
        }
      }
    }
  }
})

# a regimen of depot (lagged, cmt 0) and central records, observations at `obs`
.lmEv <- function(doses, obs) {
  .e <- rbind(doses, data.frame(time = obs, cmt = -1L, amt = 0, rate = 0))
  .e <- .e[order(.e$time, -.e$cmt), ]
  rownames(.e) <- NULL
  .e
}

# -3, -12, -13 and -14 against Richardson differences, shifting only the depot records by L
.lmCheck <- function(ev, p, ncmt, lab, inits = numeric(0), ss = NULL) {
  .m <- ncmt + 1L
  .n <- 2L * ncmt + 1L
  .col <- c(seq_len(2L * ncmt), 7L)
  .obs <- which(ev$cmt == -1L)
  .dose <- which(ev$cmt == 0L)
  .run <- function(.q, .calls, lag = 0) {
    .e <- ev
    .e$time[.dose] <- .e$time[.dose] + lag
    .hsRun(.e, .q, ncmt, 1L, useB = TRUE, calls = .calls, lagMask = 1L, originMask = 1L, inits = inits, ss = ss)
  }
  .ref <- rbind(cbind(-3L, -3L), cbind(-3L, seq_len(.m) - 1L))
  .new <- rbind(
    cbind(-12L, seq_len(.n) - 1L),
    cbind(-13L, as.vector(outer(seq_len(.m) - 1L, seq_len(.n) - 1L, function(r, k) r * 7L + k))),
    cbind(-14L, c(-3L, seq_len(.m) - 1L))
  )
  .got <- .run(p, .new)$calls[.obs, , drop = FALSE]
  .g3 <- .run(p, .ref)$calls[.obs, , drop = FALSE]
  expect_false(anyNA(.got), label = lab)
  .fv <- .lmRich(function(h) .run(p, cbind(-1L, -1L), lag = h)$val[.obs], 1e-2)
  .ok <- !is.na(.fv)
  expect_equal(.g3[.ok, 1], .fv[.ok], tolerance = 1e-6, label = paste(lab, "-3 conc"))
  for (.k in seq_len(.n)) {
    .fd <- .lmRich(
      function(h) {
        .q <- p
        .q[.col[.k]] <- .q[.col[.k]] + h
        .run(.q, .ref)$calls[.obs, , drop = FALSE]
      },
      1e-2 * abs(p[.col[.k]])
    )
    expect_equal(.got[, .k], .fd[, 1], tolerance = 1e-6, label = paste(lab, "-12 theta", .k))
    for (.r in seq_len(.m)) {
      expect_equal(
        .got[, .n + (.k - 1L) * .m + .r],
        .fd[, 1L + .r],
        tolerance = 1e-6,
        label = paste(lab, "-13 row", .r, "theta", .k)
      )
    }
  }
  .fl <- .lmRich(function(h) .run(p, .ref, lag = h)$calls[.obs, , drop = FALSE], 1e-2)
  expect_equal(
    .got[, .n + .m * .n + seq_len(.m + 1L)],
    .fl[, c(1L, 1L + seq_len(.m))],
    tolerance = 1e-6,
    ignore_attr = TRUE,
    label = paste(lab, "-14")
  )
  invisible(list(g3 = .g3, got = .got, time = ev$time[.obs]))
}

test_that("lag reads of lagged doses beside initial amounts exclude the initial amounts", {
  skip_on_cran()
  for (.ncmt in 1:3) {
    .ev <- .lmEv(
      data.frame(time = c(2, 12), cmt = 0L, amt = 100, rate = 0),
      c(0.5, 1, 3, 6, 13, 20)
    )
    .ini <- c(10, 50, 20, 5)[seq_len(.ncmt + 1L)]
    .r <- .lmCheck(.ev, .hsPar(.ncmt, 1L), .ncmt, sprintf("ncmt %d", .ncmt), inits = .ini)
    # before the first lagged dose nothing depends on the lag
    expect_equal(sum(abs(.r$g3[.r$time < 2, ])), 0)
    expect_equal(sum(abs(.r$got[.r$time < 2, ])), 0)
  }
})

test_that("lag reads of a lagged depot infusion with an unlagged central bolus match differences", {
  skip_on_cran()
  for (.ncmt in 1:2) {
    .ev <- .lmEv(
      rbind(
        data.frame(time = c(1, 5), cmt = 0L, amt = 0, rate = c(50, -50)),
        data.frame(time = 3, cmt = 1L, amt = 60, rate = 0)
      ),
      c(0.5, 2, 3.5, 4, 6, 8, 12)
    )
    .lmCheck(.ev, .hsPar(.ncmt, 1L), .ncmt, sprintf("ncmt %d", .ncmt))
  }
})

# rxode2 stops running infusions at an ss = 1 reset; the host simulator keeps them, which is the
# guard this checks
test_that("a steady-state reset into central inside a running lagged infusion makes the lag reads NA", {
  .ev <- .lmEv(
    rbind(
      data.frame(time = c(1, 5), cmt = 0L, amt = 0, rate = c(50, -50)),
      data.frame(time = 3, cmt = 1L, amt = 100, rate = 0)
    ),
    c(0.5, 2, 3.5, 4, 6, 8)
  )
  .ss <- data.frame(type = 0L, tau = 0, var = 0, cmt = 0L)[rep(1L, nrow(.ev)), ]
  .b <- which(.ev$cmt == 1L)
  .ss[.b, ] <- data.frame(type = 3L, tau = 12, var = 100, cmt = 1L)
  .obs <- which(.ev$cmt == -1L)
  .calls <- rbind(cbind(-3L, -3L), cbind(-12L, 0L), cbind(-13L, 7L), cbind(-14L, -3L))
  .got <- .hsRun(
    .ev,
    .hsPar(1L, 1L),
    1L,
    1L,
    useB = TRUE,
    calls = .calls,
    lagMask = 1L,
    originMask = 1L,
    ss = .ss
  )$calls[.obs, , drop = FALSE]
  .after <- .ev$time[.obs] > 3
  expect_true(all(is.na(.got[.after, ])))
  expect_false(anyNA(.got[!.after, ]))
})

test_that("lag reads after a lagged steady state follow the ndiff mask", {
  for (.ncmt in 1:2) {
    .c <- .lmCase("bolus", TRUE)
    .n <- 2L * .ncmt + 1L
    .calls <- rbind(cbind(-3L, -3L), cbind(-12L, seq_len(.n) - 1L), cbind(-13L, c(7L, 7L + .n - 1L)), cbind(-14L, -3L))
    .rd <- function(.nd) {
      .hsRun(
        .c$ev,
        .hsPar(.ncmt, 1L),
        .ncmt,
        1L,
        useB = TRUE,
        ndiff = .nd,
        calls = .calls,
        lagMask = 1L,
        originMask = 1L,
        ss = .c$ss
      )$calls[.c$obs, , drop = FALSE]
    }
    .full <- .rd(127L)
    expect_false(anyNA(.full))
    # ka only: the p1 .. slots of -12 / -13 are NA, every other read is the full mask's
    .ka <- .rd(1L)
    .masked <- c(1L + seq_len(.n - 1L), .n + 2L)
    expect_true(all(is.na(.ka[, .masked])))
    expect_equal(.ka[, -.masked], .full[, -.masked], tolerance = 1e-12)
  }
})

test_that("lag reads at a record the solve did not advance use the rate in force", {
  for (.oral in 0:1) {
    .ev <- data.frame(
      time = c(1, 2, 3, 3, 4, 5),
      cmt = c(0L, -1L, -1L, -1L, -1L, 0L),
      amt = 0,
      rate = c(50, 0, 0, 0, 0, -50)
    )
    .calls <- rbind(cbind(-3L, -3L), cbind(-3L, 0L), cbind(-12L, 1L), cbind(-14L, -3L))
    .r <- .hsRun(.ev, .hsPar(1L, .oral), 1L, .oral, useB = TRUE, calls = .calls, lagMask = 1L, originMask = 1L)$calls
    expect_false(anyNA(.r[2:5, ]))
    expect_equal(.r[4, ], .r[3, ], label = paste("oral", .oral))
  }
})
