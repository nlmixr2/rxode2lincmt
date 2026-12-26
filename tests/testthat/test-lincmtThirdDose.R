# linCmtThird with estimated f(), alag(), rate() and dur() as lanes: the sums and their first and second derivatives
# against linCmtAdjObs, every order against central differences of the order below, over record sequences whose times,
# amounts and rates are functions of the lanes (helper-adjObsDose.R).

.tcase <- function(ncmt, oral, rec, kinds, val) {
  .th <- .dth(ncmt, oral)
  .ns <- length(.th)
  .lane <- c(seq_len(.ns) - 1, 7 + kinds)
  .obs <- c(0.4, 1.1, 2.3, 3.6, 4.4, 5.3, 6.1, 7.7, 9.6, 10.4, 12.7, 14.6, 16.1, 19)
  set.seed(1)
  .w <- rnorm(length(.obs))
  .nl <- length(.lane)
  .n2 <- 1 + .nl
  .n3 <- .n2 + .nl * (.nl + 1) / 2
  .run <- function(x) {
    .v <- val
    .v[cbind(kinds %/% 4 + 1, kinds %% 4 + 1)] <- x[-seq_len(.ns)]
    .s <- .dseq(rec, .v, .obs)
    .h <- numeric(length(.s$dt))
    .h[.s$obs] <- .w
    .r <- .lcThirdDose(ncmt, oral, x[seq_len(.ns)], .lane, x, .s$ev, .s$dt, .h)
    attr(.r, "y") <- .lcAdjObsDose(
      ncmt,
      oral,
      1,
      x[seq_len(.ns)],
      .lane,
      x,
      .s$ev,
      .s$dt,
      .h,
      matrix(0, .nl, length(.h))
    )
    attr(.r, "w") <- .h
    .r
  }
  .x <- c(.th, val[cbind(kinds %/% 4 + 1, kinds %% 4 + 1)])
  .o <- .run(.x)
  # one sum per observation, to the second order
  .s <- .dseq(rec, val, .obs)
  .one <- .lcThirdDose(ncmt, oral, .th, .lane, .x, .s$ev, .s$dt, diag(length(.s$dt))[, .s$obs], 2L)
  .rel <- function(a, b) max(abs(a - b)) / max(abs(b))
  .d <- vapply(
    seq_len(.nl),
    function(.i) {
      .h <- 1e-3 * .x[.i]
      .u <- lapply(c(-2, -1, 1, 2), function(k) as.vector(.run(.x + replace(numeric(.nl), .i, k * .h))))
      Reduce(`+`, Map(`*`, .u, c(1, -8, 8, -1) / 12)) / .h
    },
    numeric(length(.o))
  )
  # the pairs and triples, in the order of the result
  .ix2 <- do.call(rbind, lapply(seq_len(.nl), function(i) cbind(i, seq_len(i))))
  .ix3 <- do.call(rbind, lapply(seq_len(nrow(.ix2)), function(p) cbind(p, seq_len(.ix2[p, 2]))))
  .y <- attr(.o, "y")
  # A = v C, so d2A/ds dr = v C_sr + C_s [r = v] + C_r [s = v]
  .c1 <- .o[1 + seq_len(.nl)]
  .c2 <- matrix(0, .nl, .nl)
  .c2[.ix2] <- .o[.n2 + seq_len(nrow(.ix2))]
  .c2[.ix2[, 2:1]] <- .o[.n2 + seq_len(nrow(.ix2))]
  .a2 <- .th[2] * .c2
  .a2[2, ] <- .a2[2, ] + .c1
  .a2[, 2] <- .a2[, 2] + .c1
  c(
    value = .rel(.o[1], sum(attr(.o, "w") * .y$y) / .th[2]),
    single = .rel(.one %*% .w, .o[seq_len(nrow(.one))]),
    first = .rel(.c1, .d[1, ]),
    second = .rel(.o[.n2 + seq_len(nrow(.ix2))], .d[cbind(1 + .ix2[, 1], .ix2[, 2])]),
    sweep = .rel(.a2, .y$H),
    third = .rel(.o[.n3 + seq_len(nrow(.ix3))], .d[cbind(.n2 + .ix3[, 1], .ix3[, 2])])
  )
}

test_that("the third order with estimated f(), alag(), rate() and dur() equals central differences", {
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
        .r <- .tcase(.ncmt, .oral, .s[[.n]], .k, .dval)
        expect_lt(max(.r), 1e-7, label = paste(.ncmt, .oral, .n, paste(names(.r), signif(.r, 2), collapse = " ")))
      }
    }
  }
})

test_that("a dose into or a multiply of a peripheral compartment with estimated parameters", {
  for (.oral in 0:1) {
    for (.ncmt in 2:3) {
      .c <- .oral + 1
      .k <- 4 * .c + 0:1
      .val <- rbind(.dval, .dval[1, ])
      for (.rec in list(
        list(.drec(0, "bolus", .oral, 100), .drec(3, "bolus", .c, 40)),
        list(.drec(0, "bolus", .oral, 100), .drec(3, "mult", .c, 0.6))
      )) {
        .r <- .tcase(.ncmt, .oral, .rec, .k, .val)
        expect_lt(max(.r), 1e-7, label = paste(.ncmt, .oral, .rec[[2]]$type, paste(signif(.r, 2), collapse = " ")))
      }
    }
  }
})
