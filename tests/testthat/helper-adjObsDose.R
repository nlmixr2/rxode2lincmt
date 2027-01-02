# Record sequences with estimated f(), alag(), rate() and dur() for test-adjObsDose.R and test-lincmtThirdDose.R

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

# a comma-separated field of the reference fixtures
.dlNum <- function(s) as.numeric(strsplit(s, ",", fixed = TRUE)[[1]])

# Worst error of each lane (column), relative to the largest entry of its reference column; a column that is 0
# throughout (to 1e-30 of the largest entry) is scaled by the largest entry of all.  floored: the columns held to
# 1 % of the largest entry at least, the exchange constants of the k, k12, k21 parameterization: a derivative by one
# of them next to 0 is itself next to 0, and the sweep raises the smaller of a pair to 1e-14 of the larger
# (src/linCmtDd.h).
.dlColErr <- function(got, ref, floored) {
  .top <- apply(abs(ref), 2, max)
  .top[floored] <- pmax(.top[floored], 1e-2 * max(.top))
  .top[.top <= 1e-30 * max(.top)] <- max(.top)
  .e <- apply(abs(got - ref), 2, max) / .top
  .e[!is.finite(.e)] <- Inf
  max(.e)
}

# the columns .dlColErr() floors
.dlFloored <- function(trans, ncmt) if (trans == 2 && ncmt > 1) seq(3, 2 * ncmt) else integer(0)
