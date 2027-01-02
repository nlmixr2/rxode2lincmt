# linCmtAdjObs with estimated f(), alag(), rate() and dur() (src/linCmtAdjDose.h): the first derivatives against central
# differences of the amounts, H and p against central differences of the first derivatives, over a record sequence whose
# times, amounts and rates are functions of the lanes.

# edge: slots next to 0 (an exchange that vanishes), differenced to one side
.dcase <- function(ncmt, oral, rec, kinds, val, seedNo = 1, .th = .dth(ncmt, oral), trans = 1, edge = integer(0)) {
  .ns <- length(.th)
  .lane <- c(seq_len(.ns) - 1, 7 + kinds)
  .obs <- c(0.4, 1.1, 2.3, 3.6, 4.4, 5.3, 6.1, 7.7, 9.6, 10.4, 12.7, 14.6, 16.1, 19)
  .run <- function(x, wH = NULL, wA = NULL) {
    .v <- val
    .v[cbind(kinds %/% 4 + 1, kinds %% 4 + 1)] <- x[-seq_len(.ns)]
    .s <- .dseq(rec, .v, .obs)
    .n <- length(.s$dt)
    .h <- numeric(.n)
    .a <- matrix(0, length(.lane), .n)
    if (!is.null(wH)) {
      .h[.s$obs] <- wH
      .a[, .s$obs] <- wA
    }
    .o <- .lcAdjObsDose(ncmt, oral, trans, x[seq_len(.ns)], .lane, x, .s$ev, .s$dt, .h, .a)
    .o$g <- .o$g[.s$obs, , drop = FALSE]
    .o$y <- .o$y[1, .s$obs]
    .o
  }
  .x <- c(.th, val[cbind(kinds %/% 4 + 1, kinds %% 4 + 1)])
  set.seed(seedNo)
  .no <- length(.obs)
  .m <- length(.x)
  .wH <- rnorm(.no)
  .wA <- matrix(rnorm(.no * .m), .m)
  .o <- .run(.x, .wH, .wA)
  .g <- matrix(0, .no, .m)
  .hess <- matrix(0, .m, .m)
  .p <- numeric(.m)
  for (.i in seq_len(.m)) {
    # points and weights of a difference of the fourth order
    .edge <- .i %in% edge
    .at <- if (.edge) 0:4 else c(-2, -1, 1, 2)
    .w <- if (.edge) c(-25, 48, -36, 16, -3) / 12 else c(1, -8, 8, -1) / 12
    .h <- if (.edge) 2e-4 else 1e-3 * .x[.i]
    .u <- lapply(.at, function(k) .run(.x + replace(numeric(.m), .i, k * .h)))
    .sum <- function(what) Reduce(`+`, Map(function(u, w) u[[what]] * w, .u, .w)) / .h
    .g[, .i] <- .sum("y")
    .dg <- .sum("g")
    .hess[, .i] <- colSums(.wH * .dg)
    .p[.i] <- sum(t(.wA) * .dg)
  }
  .rel <- function(a, b) max(abs(a - b)) / max(abs(b))
  c(g = .rel(.o$g, .g), H = .rel(.o$H, .hess), p = .rel(.o$p, .p), sym = .rel(.o$H, t(.o$H)))
}

test_that("estimated f(), alag(), rate() and dur(): derivatives equal central differences", {
  .worst <- NULL
  for (.oral in 0:1) {
    for (.ncmt in 1:3) {
      .s <- .dscen(.oral)
      for (.n in names(.s)) {
        .k <- if (.n %in% c("both", "offFeed")) {
          0:7
        } else if (startsWith(.n, "depot")) {
          0:3
        } else {
          4 * .oral + 0:3
        }
        .r <- .dcase(.ncmt, .oral, .s[[.n]], .k, .dval)
        expect_lt(max(.r), 1e-8, label = paste(.ncmt, .oral, .n, paste(names(.r), signif(.r, 2), collapse = " ")))
      }
    }
  }
})

# Rates meet where an exchange vanishes: the sweep runs in double-double there (src/linCmtDd.h), the jumps of the dosing
# records included.
test_that("estimated f(), alag(), rate() and dur() hold for zero, equal and nearly equal rates", {
  # trans 2: k v k12 k21 k13 k31 ka
  .th <- function(g) {
    list(
      list(2, c(0.3, 20, 0, 0.3 * (1 + g)), 3),
      list(2, c(0.3, 20, 0.3 * g, 0.3), 3),
      list(3, c(0.3, 20, 0.3 * g, 0.3, 0.05, 1.1), 3),
      list(3, c(0.3, 20, 0.3 * g, 0.3, 0.2 * g, 0.3), c(3, 5))
    )
  }
  for (.g in c(0, 1e-14, 1e-10, 1e-7, 1e-5, 1e-3)) {
    for (.t in .th(.g)) {
      for (.oral in 0:1) {
        .s <- .dscen(.oral)
        for (.n in c("central modelRate", "central mult", if (.oral) c("depot modelDur", "depot fixedRate"))) {
          .k <- if (startsWith(.n, "depot")) 0:3 else 4 * .oral + 0:3
          .r <- .dcase(
            .t[[1]],
            .oral,
            .s[[.n]],
            .k,
            .dval,
            .th = c(.t[[2]], if (.oral) 1.3),
            trans = 2,
            edge = .t[[3]]
          )
          expect_lt(max(.r), 1e-7, label = paste(.g, .t[[1]], .oral, .n, paste(signif(.r, 2), collapse = " ")))
        }
      }
    }
  }
})

test_that("estimated f(), alag(), rate() and dur() hold for negative micro constants with real rates", {
  .ths <- list(
    list(2, c(0.3, 20, -0.02, 1.5)),
    list(2, c(-0.05, 20, 0.4, 1.5)), # a growing mode
    list(3, c(0.3, 20, -0.02, 1.5, 0.4, 0.2)),
    list(3, c(0.3, 20, 0.4, 1.5, 0.05, -0.01)), # a growing mode
    list(3, c(-0.05, 20, 0.4, 1.5, 0.05, 0.2))
  )
  for (.t in .ths) {
    for (.oral in 0:1) {
      .s <- .dscen(.oral)
      for (.n in c("central modelRate", "central mult", if (.oral) c("depot modelDur", "depot fixedRate"))) {
        .k <- if (startsWith(.n, "depot")) 0:3 else 4 * .oral + 0:3
        .r <- .dcase(.t[[1]], .oral, .s[[.n]], .k, .dval, .th = c(.t[[2]], if (.oral) 1.3), trans = 2)
        expect_lt(max(.r), 1e-8, label = paste(.t[[1]], .oral, .n, paste(signif(.r, 2), collapse = " ")))
      }
    }
  }
})
