# linCmtAdjObs with estimated f(), alag(), rate() and dur() (src/linCmtAdjDose.h): the first derivatives against central
# differences of the amounts, H and p against central differences of the first derivatives, over a record sequence whose
# times, amounts and rates are functions of the lanes.

# types of lck::DoseRec
.dtype <- c(
  bolus = 0,
  replace = 1,
  mult = 2,
  off = 3,
  reset = 4,
  fixedRate = 5,
  fixedDur = 6,
  modelRate = 7,
  modelDur = 8,
  stop = 9
)

# rec: list(time, type, cmt, amt, len) in the order of the table (len: an infusion's length in the table); val: 4 values
# (f, alag, rate, dur) per compartment; obs: observation times.  list(ev, dt, obs: the steps that end in an observation)
.dseq <- function(rec, val, obs) {
  .r <- list()
  for (.x in rec) {
    .v <- if (.x$type %in% c("reset", "off")) c(1, 0, 0, 0) else val[.x$cmt + 1, ]
    .t <- .x$time + .v[2]
    .rate <- switch(.x$type, modelRate = .v[3], modelDur = .v[1] * .x$amt / .v[4], 0)
    .len <- switch(
      .x$type,
      fixedRate = .v[1] * .x$len,
      fixedDur = .x$len,
      modelRate = .v[1] * .x$amt / .v[3],
      modelDur = .v[4],
      NA
    )
    .r <- c(.r, list(c(.t, .dtype[[.x$type]], .x$cmt, .x$amt, .rate, length(.r), NA)))
    if (!is.na(.len)) .r <- c(.r, list(c(.t + .len, 9, .x$cmt, 0, 0, length(.r), length(.r) - 1)))
  }
  .r <- do.call(rbind, .r)
  .r <- .r[order(.r[, 1]), , drop = FALSE]
  .on <- ifelse(is.na(.r[, 7]), -1, match(.r[, 7], .r[, 6]) - 1)
  .tm <- sort(unique(c(0, .r[, 1], obs)))
  .at <- match(.r[, 1], .tm) # the step behind the event's time
  .keep <- .at < length(.tm)
  list(
    ev = cbind(.at - 1, .r[, 2:5], .on)[.keep, , drop = FALSE],
    dt = diff(.tm),
    obs = match(obs, .tm) - 1
  )
}

# the slots of trans 1
.dth <- function(ncmt, oral) c(c(2.1, 21, 3.3, 43, 0.9, 61)[seq_len(2 * ncmt)], if (oral) 1.3)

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

.dval <- rbind(c(0.7, 0.35, 21, 1.7), c(0.8, 0.25, 17, 2.1), c(0.9, 0.15, 13, 1.3))
.drec <- function(time, type, cmt, amt, len = NA) list(time = time, type = type, cmt = cmt, amt = amt, len = len)
.dscen <- function(oral) {
  .c <- oral
  .one <- function(cmt) {
    list(
      bolus = list(.drec(0, "bolus", cmt, 100), .drec(6, "bolus", cmt, 60)),
      fixedRate = list(.drec(0, "bolus", cmt, 50), .drec(3, "fixedRate", cmt, 15, 3)),
      fixedDur = list(.drec(1, "fixedDur", cmt, 15, 2), .drec(2, "fixedDur", cmt, 9, 4)),
      modelRate = list(.drec(0, "modelRate", cmt, 60), .drec(1.5, "modelRate", cmt, 80)),
      modelDur = list(.drec(0, "modelDur", cmt, 60), .drec(1, "modelDur", cmt, 80)),
      replace = list(.drec(0, "bolus", cmt, 100), .drec(4.5, "replace", cmt, 30)),
      mult = list(.drec(0, "bolus", cmt, 100), .drec(2, "modelRate", cmt, 80), .drec(4.5, "mult", cmt, 0.6)),
      reset = list(.drec(1, "modelDur", cmt, 60), .drec(2.2, "reset", 0, 0), .drec(3, "bolus", cmt, 50)),
      off = list(.drec(1, "modelRate", cmt, 60), .drec(2.2, "off", cmt, 0), .drec(5, "fixedRate", cmt, 11, 2))
    )
  }
  .r <- one <- .one(.c)
  names(.r) <- paste0("central ", names(one))
  if (oral) {
    .d <- .one(0)
    names(.d) <- paste0("depot ", names(.d))
    .r <- c(.r, .d)
    .r$both <- c(.d[["depot modelDur"]], .d[["depot bolus"]], one$modelRate, one$fixedRate)
    # the depot and the peripherals go on while central is turned off
    .r$offFeed <- list(.d[["depot bolus"]][[1]], .drec(2.2, "off", 1, 0), .drec(5, "bolus", 1, 60))
  }
  .r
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
