# The derivatives with respect to one compartment's lag (which1 = -9) and
# bioavailability (which1 = -10, F times the derivative) against differences of
# the solution with the dose records moved.

.omRun <- function(ev, theta, ncmt, oral0, q) {
  .hsRun(
    ev,
    theta,
    ncmt,
    oral0,
    useB = TRUE,
    calls = cbind(c(-9L, -10L), as.integer(q * 8L + 7L)),
    originMask = bitwShiftL(1L, ncmt + oral0) - 1L
  )
}
.omDiff <- function(move, theta, ncmt, oral0, h = 1e-4) {
  .u <- .hsRun(move(h), theta, ncmt, oral0)$lhs
  .d <- .hsRun(move(-h), theta, ncmt, oral0)$lhs
  (.u - .d) / (2 * h)
}
.omObs <- c(1, 3, 6, 9, 14, 20)
.omEv <- function(time, cmt, amt = 0, rate = 0) {
  .o <- length(.omObs)
  .e <- data.frame(
    time = c(time, .omObs),
    cmt = c(rep_len(cmt, length(time)), rep(-1L, .o)),
    amt = c(rep_len(amt, length(time)), rep(0, .o)),
    rate = c(rep_len(rate, length(time)), rep(0, .o))
  )
  .e[order(.e$time), ]
}
.omShapes <- expand.grid(ncmt = 1:3, oral0 = 0:1)

test_that("which1 = -9 is the lag derivative when the parameters change with time", {
  for (.s in seq_len(nrow(.omShapes))) {
    .n <- .omShapes$ncmt[.s]
    .o <- .omShapes$oral0[.s]
    # a bolus, then an infusion from 7.5 to 10.5, all into compartment 0
    .move <- function(h) .omEv(c(0.4, 7.5, 10.5) + h, 0L, c(100, 0, 0), c(0, 12, -12))
    .p <- .hsPar(.n, .o)
    # the parameters change at observations only, which do not move
    .k <- cumsum(c(TRUE, .move(0)$cmt[-9] < 0))
    .th <- matrix(rep(.p, each = 9), 9, 7) * (1 + 0.3 * sin(.k))
    .b <- .omRun(.move(0), .th, .n, .o, 0L)
    .fd <- .omDiff(.move, .th, .n, .o)
    .w <- .move(0)$cmt < 0
    expect_equal(.b$calls[.w, 1], .fd[.w], tolerance = 1e-6)
  }
})

test_that("which1 = -10 follows f() moving the end of a fixed-rate infusion", {
  for (.s in seq_len(nrow(.omShapes))) {
    .n <- .omShapes$ncmt[.s]
    .o <- .omShapes$oral0[.s]
    # F = 1 + h scales a bolus and the length of a 3 h infusion of rate 12
    .move <- function(h) .omEv(c(0.4, 7.5, 7.5 + 3 * (1 + h)), 0L, c(100 * (1 + h), 0, 0), c(0, 12, -12))
    .p <- .hsPar(.n, .o)
    .b <- .omRun(.move(0), .p, .n, .o, 0L)
    .fd <- .omDiff(.move, .p, .n, .o)
    .w <- .move(0)$cmt < 0
    expect_equal(.b$calls[.w, 2], .fd[.w], tolerance = 1e-6)
  }
})

test_that("which1 = -10 is right when one of two running fixed-rate infusions stops", {
  .move <- function(h) .omEv(c(0, 2, 5 + 5 * h, 7 + 5 * h), 0L, 0, c(12, 12, -12, -12))
  .p <- .hsPar(1L, 0L)
  .b <- .omRun(.move(0), .p, 1L, 0L, 0L)
  # f() scales both lengths
  .move <- function(h) .omEv(c(0, 2, 5 * (1 + h), 2 + 5 * (1 + h)), 0L, 0, c(12, 12, -12, -12))
  .fd <- .omDiff(.move, .p, 1L, 0L)
  .w <- .move(0)$cmt < 0
  expect_equal(.b$calls[.w, 2], .fd[.w], tolerance = 1e-6)
})

test_that("which1 = -10 starts over at a reset that ends a fixed-rate infusion", {
  for (.s in seq_len(nrow(.omShapes))) {
    .n <- .omShapes$ncmt[.s]
    .o <- .omShapes$oral0[.s]
    # a reset at 5, while the infusion from 2 runs; then a bolus and an infusion
    .move <- function(h) {
      .e <- .omEv(c(2, 5.5, 7.5, 7.5 + 3 * (1 + h)), 0L, c(0, 100 * (1 + h), 0, 0), c(8, 0, 12, -12))
      .e <- rbind(.e, data.frame(time = 5, cmt = -3L, amt = 0, rate = 0))
      .e[order(.e$time), ]
    }
    .p <- .hsPar(.n, .o)
    .b <- .omRun(.move(0), .p, .n, .o, 0L)
    .fd <- .omDiff(.move, .p, .n, .o)
    .w <- .move(0)$cmt == -1 & .move(0)$time > 5
    expect_equal(.b$calls[.w, 2], .fd[.w], tolerance = 1e-6)
  }
})

test_that("which1 = -10 drops the infusions a steady state or a reset ends", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  .l <- function(w1, w2) sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, 0, 0, 0, 0, 0)", w1, w2)
  .m <- .rx("rxode2")(paste(
    c("fc=f1", paste0("cp=", .l(-1, -1)), paste0("b=", .l(-10, 7)), "f(central)=fc"),
    collapse = "\n"
  ))
  .p <- c(cl = 1.3, v = 8, f1 = 0.9)
  .dose <- function(time, amt, rate = 0, dur = 0, evid = 1, ss = 0, ii = 0) {
    data.frame(time = time, amt = amt, rate = rate, dur = dur, evid = evid, cmt = 1, ss = ss, ii = ii)
  }
  .obs <- .dose(c(3, 6.5, 9, 12, 20, 26), 0, evid = 0)
  .run <- function(p, e) .drRun(.m, p, e)
  .check <- function(e, na) {
    .e <- rbind(e, .obs)
    .e <- .e[order(.e$time), ]
    .r <- .run(.p, .e)
    .r <- .r[.r$time %in% .obs$time, ]
    .d <- lapply(c(1, -1), function(s) .run(replace(.p, "f1", 0.9 * (1 + s * 1e-4)), .e))
    .d <- lapply(.d, function(x) x[x$time %in% .obs$time, ])
    .fd <- (.d[[1]]$cp - .d[[2]]$cp) / 2e-4
    .ok <- !is.na(.r$b)
    expect_true(all(.ok[!na]))
    expect_equal(.r$b[.ok], .fd[.ok], tolerance = 1e-6)
  }
  .t <- .obs$time
  # the first of two running infusions stops
  .check(rbind(.dose(2, 80, rate = 8), .dose(5, 48, rate = 6)), .t > 10)
  # a running infusion ended by a steady-state bolus, by a steady-state infusion of a given length, and by a reset
  .check(rbind(.dose(2, 80, rate = 8), .dose(5, 40, ss = 1, ii = 8)), .t > 5)
  .check(rbind(.dose(2, 80, rate = 8), .dose(5, 40, dur = 2, ss = 1, ii = 8)), .t > 5)
  .check(rbind(.dose(2, 80, rate = 8), .dose(5, 0, evid = 3), .dose(7, 60)), rep(FALSE, 6))
  .check(rbind(.dose(2, 80, rate = 8), .dose(5, 0, evid = 3), .dose(7, 60, rate = 12)), .t > 7)
})

test_that("which1 = -10 follows a modeled rate(), also past the stop of one that was ended", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  .l <- function(w1, w2) sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, 0, 0, 0, 0, 0)", w1, w2)
  .m <- .rx("rxode2")(paste(
    c("fc=f1", paste0("cp=", .l(-1, -1)), paste0("b=", .l(-10, 7)), "f(central)=fc", "rate(central)=rr"),
    collapse = "\n"
  ))
  .p <- c(cl = 1.3, v = 8, f1 = 0.9, rr = 6)
  # the modeled infusion from 1 would stop at 16, while the one from 14 (to 17) runs
  .dose <- data.frame(time = c(1, 14), amt = c(100, 60), rate = c(-1, 18), evid = 1, ss = 0, ii = 0)
  .ss <- data.frame(time = 9, amt = 40, rate = 0, evid = 1, ss = 1, ii = 8)
  .obs <- data.frame(time = c(3, 8, 11, 15, 15.5, 18, 25), amt = 0, rate = 0, evid = 0, ss = 0, ii = 0)
  for (.alone in c(FALSE, TRUE)) {
    .e <- if (.alone) rbind(.dose[1, ], .obs) else rbind(.dose, .ss, .obs)
    .e <- .e[order(.e$time), ]
    .r <- lapply(c(0, 1, -1), function(s) {
      .x <- .drRun(.m, replace(.p, "f1", 0.9 * (1 + s * 1e-4)), cbind(.e, cmt = 1))
      .x[.x$time %in% .obs$time, ]
    })
    .fd <- (.r[[2]]$cp - .r[[3]]$cp) / 2e-4
    .ok <- !is.na(.r[[1]]$b)
    expect_true(all(.ok[.alone | .obs$time < 16]))
    expect_equal(.r[[1]]$b[.ok], .fd[.ok], tolerance = 1e-6)
  }
})

test_that("a lagged replace that a reset overtakes is no wrong number", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  .l <- function(w1, w2) sprintf("linCmtB(rx__PTR__, t, 0, 1, 1, %d, %d, 1, cl, v, 0, 0, 0, 0, ka)", w1, w2)
  .m <- .rx("rxode2")(paste(
    c(
      "fc=f1",
      "lc=l1",
      paste0("cp=", .l(-1, -1)),
      paste0("b=", .l(-10, 15)),
      "f(central)=fc",
      "alag(central)=lc"
    ),
    collapse = "\n"
  ))
  .p <- c(cl = 1.3, v = 8, ka = 0.7, f1 = 0.9, l1 = 6)
  .obs <- c(7, 9, 12, 17, 20)
  for (.reset in c(TRUE, FALSE)) {
    # the replace of central acts at 10, unless the reset at 8 cancels it; the depot dose is in central then
    .e <- data.frame(
      time = c(0, 4, if (.reset) 8, 8.5, .obs),
      amt = c(100, 50, if (.reset) 0, 70, 0 * .obs),
      evid = c(1, 5, if (.reset) 3, 1, 0 * .obs),
      cmt = c("central", "central", if (.reset) "central", "depot", rep("central", 5))
    )
    .e <- .e[order(.e$time), ]
    .r <- lapply(c(0, 1, -1), function(s) {
      .x <- .drRun(.m, replace(.p, "f1", 0.9 * (1 + s * 1e-4)), .e)
      .x[.x$time %in% .obs, ]
    })
    .fd <- (.r[[2]]$cp - .r[[3]]$cp) / 2e-4
    .ok <- !is.na(.r[[1]]$b)
    expect_true(all(.ok[.obs < 10]))
    expect_equal(.r[[1]]$b[.ok], .fd[.ok], tolerance = 1e-6)
  }
})
