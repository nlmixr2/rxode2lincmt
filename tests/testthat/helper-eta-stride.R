# Fixtures for test-eta-stride.R: the eta-space carry's sentinel calls and a
# closed-form one compartment reference with finite-difference derivatives.

# Per-record calls: the strides (each a -39), dCL/dV (and with z dF/deta of
# the central compartment c = m - 1) first and second order sets, the pair
# selection sel (a list of c(a, b), each a -40), the
# advance, then the dC and d2C reads and, with amounts, the d(amount) and
# d2(amount) reads of every compartment.
.etaCalls <- function(
  nDir,
  strides,
  cl,
  v,
  w,
  u,
  z = NULL,
  m = 1L,
  amounts = FALSE,
  sel = NULL
) {
  .n <- length(cl)
  .acc <- new.env()
  .acc$k <- list()
  .acc$val <- list()
  .add <- function(w1, w2, val = rep(NA_real_, .n)) {
    .acc$k[[length(.acc$k) + 1L]] <- c(w1, w2)
    .acc$val[[length(.acc$val) + 1L]] <- val
    length(.acc$k)
  }
  for (.s in strides) {
    .add(-39L, .s)
  }
  .e <- if (length(strides) == 0L) 16L else strides[length(strides)]
  .dir <- seq_len(nDir) - 1L
  .pairs <- list()
  for (.a in .dir) {
    for (.b in .a:(nDir - 1L)) {
      .pairs[[length(.pairs) + 1L]] <- c(.a, .b)
    }
  }
  .c <- m - 1L
  for (.a in .dir) {
    .add(-30L, 0L * .e + .a, cl * w[.a + 1L])
    .add(-30L, 1L * .e + .a, rep(v * u[.a + 1L], .n))
    if (!is.null(z)) .add(-37L, .c * .e + .a, rep(z[.a + 1L], .n))
  }
  for (.p in .pairs) {
    .ww <- w[.p[1] + 1L] * w[.p[2] + 1L]
    .uu <- u[.p[1] + 1L] * u[.p[2] + 1L]
    .add(-31L, (0L * .e + .p[1]) * .e + .p[2], cl * .ww)
    .add(-31L, (1L * .e + .p[1]) * .e + .p[2], rep(v * .uu, .n))
    if (!is.null(z)) {
      .zz <- z[.p[1] + 1L] * z[.p[2] + 1L]
      .add(-38L, (.c * .e + .p[1]) * .e + .p[2], rep(.zz, .n))
    }
  }
  for (.p in sel) {
    .add(-40L, .p[1] * .e + .p[2])
  }
  .add(-32L, 0L)
  .read1 <- vapply(.dir, function(a) .add(-33L, a), integer(1))
  .read2 <- vapply(.pairs, function(p) .add(-34L, p[1] * .e + p[2]), integer(1))
  .amt1 <- .amt2 <- NULL
  if (amounts) {
    .amt1 <- lapply(seq_len(m) - 1L, function(r) {
      vapply(.dir, function(a) .add(-35L, r * .e + a), integer(1))
    })
    .amt2 <- lapply(seq_len(m) - 1L, function(r) {
      vapply(
        .pairs,
        function(p) .add(-36L, (r * .e + p[1]) * .e + p[2]),
        integer(1)
      )
    })
  }
  list(
    calls = do.call(rbind, .acc$k),
    callVal = do.call(cbind, .acc$val),
    read1 = .read1,
    read2 = .read2,
    amt1 = .amt1,
    amt2 = .amt2,
    pairs = lapply(.pairs, function(p) p + 1L)
  )
}

# CL(d) = cl * exp(w . d), V(d) = v * exp(u . d), record i's interval under
# record i's clearance; with ka a depot (compartment 0) and F(d) = exp(z . d)
# on central boluses.  Returns the concentration before each record's dose
# followed by the amounts after it (record-major).
.etaRef <- function(d, ev, cl, v, w, u, ka = NULL, z = NULL) {
  .v <- v * exp(sum(u * d))
  .f <- if (is.null(z)) 1 else exp(sum(z * d))
  .oral <- !is.null(ka)
  .ad <- 0
  .ac <- 0
  .n <- nrow(ev)
  .c <- numeric(.n)
  .amt <- matrix(0, .n, 1L + .oral)
  for (.i in seq_len(.n)) {
    if (.i > 1) {
      .k <- cl[.i] * exp(sum(w * d)) / .v
      .dt <- ev$time[.i] - ev$time[.i - 1]
      .ek <- exp(-.k * .dt)
      if (.oral) {
        .eka <- exp(-ka * .dt)
        .ac <- .ac * .ek + ka * .ad / (ka - .k) * (.ek - .eka)
        .ad <- .ad * .eka
      } else {
        .ac <- .ac * .ek
      }
    }
    .c[.i] <- .ac / .v
    if (.oral && ev$cmt[.i] == 0L) {
      .ad <- .ad + ev$amt[.i]
    } else if (ev$cmt[.i] >= 0L) {
      .ac <- .ac + .f * ev$amt[.i]
    }
    .amt[.i, ] <- if (.oral) c(.ad, .ac) else .ac
  }
  c(.c, as.vector(t(.amt)))
}

.etaGrad <- function(f, nDir, h = 1e-5) {
  vapply(
    seq_len(nDir),
    function(a) {
      .e <- replace(numeric(nDir), a, h)
      (f(.e) - f(-.e)) / (2 * h)
    },
    numeric(length(f(numeric(nDir))))
  )
}

.etaHess <- function(f, nDir, pairs, h = 1e-3) {
  vapply(
    pairs,
    function(ab) {
      .ea <- replace(numeric(nDir), ab[1], h)
      .eb <- replace(numeric(nDir), ab[2], h)
      (f(.ea + .eb) - f(.ea - .eb) - f(-.ea + .eb) + f(-.ea - .eb)) / (4 * h^2)
    },
    numeric(length(f(numeric(nDir))))
  )
}

.etaEv <- data.frame(
  time = c(0, 1, 2, 4, 6, 8),
  cmt = c(0L, -1L, -1L, 0L, -1L, -1L),
  amt = c(100, 0, 0, 50, 0, 0),
  rate = 0
)
.etaCl <- c(2, 2, 2.5, 2.5, 3, 3)
.etaV <- 10

.etaRun <- function(nDir, strides, w, u, sel = NULL) {
  .c <- .etaCalls(nDir, strides, .etaCl, .etaV, w, u, sel = sel)
  .th <- cbind(.etaCl, .etaV, 0, 0, 0, 0, 0)
  .r <- .hsRun(
    .etaEv,
    .th,
    1L,
    0L,
    useB = TRUE,
    calls = .c$calls,
    callVal = .c$callVal
  )
  list(r = .r, c = .c)
}
