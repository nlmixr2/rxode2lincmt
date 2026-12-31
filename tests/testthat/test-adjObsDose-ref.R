# linCmtAdjObs with estimated f(), alag(), rate() and dur() against 50-digit references of the amounts with their first
# and second derivatives in the slots and the dose lanes (fixtures/dose_lanes_ref.txt, made by
# fixtures/dose_lanes_ref.py, which simulates the records one by one and has no jump rule): the close-rate grid of the
# slot lanes (zero, equal and nearly equal rates, both sides of the switch to double-double), ka next to a rate, and
# rates far apart.

.dlNum <- function(s) as.numeric(strsplit(s, ",", fixed = TRUE)[[1]])

.dlRef <- function() {
  .l <- strsplit(readLines(test_path("fixtures", "dose_lanes_ref.txt")), ";", fixed = TRUE)
  .kind <- vapply(.l, `[[`, "", 1L)
  .seqs <- list()
  for (.s in .l[.kind == "seq"]) {
    .rec <- lapply(strsplit(strsplit(.s[4], "|", fixed = TRUE)[[1]], ",", fixed = TRUE), function(r) {
      .drec(as.numeric(r[1]), r[2], as.integer(r[3]), as.numeric(r[4]), as.numeric(r[5]))
    })
    .seqs[[.s[2]]] <- list(obs = .dlNum(.s[3]), rec = .rec)
  }
  .val <- do.call(rbind, lapply(.l[[which(.kind == "val")]][-1], .dlNum))
  list(seqs = .seqs, val = .val, cases = .l[!(.kind %in% c("seq", "val")) & !startsWith(.kind, "#")])
}

# the sweep of one case next to its reference; the weights are those of the generator
.dlCase <- function(cs, ref) {
  .h <- strsplit(cs[1], ",", fixed = TRUE)[[1]]
  .ncmt <- as.integer(.h[1])
  .oral <- as.integer(.h[2])
  .seq <- ref$seqs[[.h[4]]]
  .into <- as.integer(.h[5])
  .x <- .dlNum(cs[2])
  .lane <- .dlNum(cs[3])
  .ns <- 2 * .ncmt + .oral
  .m <- length(.lane)
  .no <- length(.seq$obs)
  .val <- ref$val[seq_len(1 + .oral), , drop = FALSE]
  .dose <- .lane[-seq_len(.ns)] - 7
  .val[cbind(.dose %/% 4 + 1, .dose %% 4 + 1)] <- .x[-seq_len(.ns)]
  .rec <- lapply(.seq$rec, function(r) replace(r, "cmt", if (r$cmt < 0) .into else r$cmt))
  .s <- .dseq(.rec, .val, .seq$obs)
  .o <- seq_len(.no) - 1
  .wH <- numeric(length(.s$dt))
  .wH[.s$obs] <- 1 + (.o %% 3) / 4
  .wA <- matrix(0, .m, length(.s$dt))
  .wA[, .s$obs] <- outer(seq_len(.m) - 1, .o, function(s, o) 1 + ((o + 2 * s) %% 5) / 8)
  .r <- .lcAdjObsDose(.ncmt, .oral, as.integer(.h[3]), .x[seq_len(.ns)], .lane, .x, .s$ev, .s$dt, .wH, .wA)
  .H <- matrix(0, .m, .m)
  .H[lower.tri(.H, diag = TRUE)] <- .dlNum(cs[6])
  .H <- .H + t(.H) - diag(diag(.H), .m)
  list(
    got = list(y = .r$y[1, .s$obs], g = .r$g[.s$obs, , drop = FALSE], H = .r$H, p = as.vector(.r$p)),
    ref = list(y = .dlNum(cs[4]), g = matrix(.dlNum(cs[5]), .no, byrow = TRUE), H = .H, p = .dlNum(cs[7])),
    ns = .ns,
    id = paste(cs[1], paste(signif(.x[seq_len(.ns)], 17), collapse = " "))
  )
}

# Worst error of each lane (column), relative to the largest entry of its reference column: a dose lane by that alone (a
# column that is 0 in the reference, by the largest entry of all).  A slot's column is floored at 1 % of the largest
# entry: the derivative by an exchange constant next to 0 is itself next to 0, and the sweep raises the smaller constant
# of a pair to 1e-14 of the larger (src/linCmtDd.h).
.dlColErr <- function(got, ref, ns) {
  .top <- apply(abs(ref), 2, max)
  .slot <- seq_along(.top) <= ns
  .top[.slot] <- pmax(.top[.slot], 1e-2 * max(.top))
  .top[.top == 0] <- max(.top)
  .e <- apply(abs(got - ref), 2, max) / .top
  .e[!is.finite(.e)] <- Inf
  max(.e)
}

test_that("estimated f(), alag(), rate() and dur(): derivatives match the high-precision references", {
  .ref <- .dlRef()
  expect_gt(length(.ref$cases), 70L)
  .tol <- c(y = 1e-13, g = 1e-12, H = 1e-12, p = 1e-12)
  for (.cs in .ref$cases) {
    .r <- .dlCase(.cs, .ref)
    .e <- c(
      y = max(abs(.r$got$y - .r$ref$y)) / max(abs(.r$ref$y)),
      g = .dlColErr(.r$got$g, .r$ref$g, .r$ns),
      H = .dlColErr(.r$got$H, .r$ref$H, .r$ns),
      p = max(abs(.r$got$p - .r$ref$p) / max(abs(.r$ref$p)))
    )
    expect_identical(names(.e)[!(.e <= .tol)], character(0), info = paste(.r$id, paste(signif(.e, 2), collapse = " ")))
  }
})
