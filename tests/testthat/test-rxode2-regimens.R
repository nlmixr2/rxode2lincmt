# The dose-time read of a lagged compartment (which1 = -9, what nlmixr2est takes
# for an eta on alag()) and the Hessian (-21), through rxode2's own event
# handling: random regimens with ties, steady states, infusions, additional doses
# and a covariate on clearance, half of the subjects with data that start after
# time 0 (rxode2 then adds a record of its own).  A read is right or NA.

.rrCall <- function(w1, w2, oral) {
  .ka <- if (oral) "ka" else "0"
  sprintf("linCmtB(rx__PTR__, t, 2, 1, %d, %d, %d, 1, cl*WT, v, 0, 0, 0, 0, %s)", oral, w1, w2, .ka)
}

.rrOne <- function(id, cmts) {
  .t <- sort(sample(0:20, sample(1:4, 1)))
  .dose <- lapply(.t, function(t) {
    .cm <- sample(cmts, 1)
    .ss <- as.integer(runif(1) < 0.4)
    .add <- if (.ss == 0L && runif(1) < 0.25) 2L else 0L
    .rate <- if (.cm == "central" && runif(1) < 0.4) sample(c(20, 40), 1) else 0
    .ii <- if (.ss) {
      sample(c(6, 8, 12), 1)
    } else if (.add) {
      5
    } else {
      0
    }
    data.frame(time = t, evid = 1, amt = sample(c(20, 50), 1), rate = .rate, ss = .ss, ii = .ii, addl = .add, cmt = .cm)
  })
  .obs <- c(sample(seq(0, 26, 0.5), 6), rep(sample(.t, 1), 2))
  .ev <- rbind(
    do.call(rbind, .dose),
    data.frame(time = .obs, evid = 0, amt = 0, rate = 0, ss = 0, ii = 0, addl = 0, cmt = "central")
  )
  .ev <- .ev[order(.ev$time, sample(nrow(.ev))), ]
  .ev$time <- .ev$time - min(.ev$time) + if (id %% 2) 4 else 0
  .ev$WT <- if (id %% 3) 1 else sample(c(1, 1, 1.4, 2), nrow(.ev), TRUE)
  cbind(id = id, .ev)
}

test_that("the dose-time and Hessian reads of random regimens are right or NA", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  set.seed(58)
  .p <- c(cl = 0.4, v = 3, ka = 1.2, tl = 0.4137)
  .d5 <- function(f, h) (-f(2 * h) + 8 * f(h) - 8 * f(-h) + f(-2 * h)) / (12 * h)
  for (.oral in 0:1) {
    .lagged <- if (.oral) "depot" else "central"
    .m <- rxode2::rxode2(paste(
      c(
        paste0("cp <- ", .rrCall(-1, -1, .oral)),
        paste0("g <- ", .rrCall(-2, 0, .oral)),
        paste0("h <- ", .rrCall(-21, 0, .oral)),
        paste0("d9 <- ", .rrCall(-9, 7, .oral)),
        sprintf("alag(%s) <- tl", .lagged)
      ),
      collapse = "\n"
    ))
    .ev <- do.call(rbind, lapply(1:60, .rrOne, cmts = unique(c(.lagged, "central"))))
    .run <- function(n = "tl", d = 0) {
      .q <- .p
      .q[n] <- .q[n] + d
      as.data.frame(rxode2::rxSolve(.m, .q, .ev, returnType = "data.frame", addDosing = FALSE))
    }
    .r <- .run()
    .fd <- cbind(
      .d5(function(d) .run("tl", d)$cp, 1e-3),
      .d5(function(d) .run("tl", d)$cp, 5e-4),
      .d5(function(d) .run("cl", d)$g, 1e-3)
    )
    # not where the difference steps over a kink
    .ok <- abs(.fd[, 1] - .fd[, 2]) < 1e-6 * (1e-2 + abs(.fd[, 1]))
    expect_gt(mean(.ok), 0.8)
    expect_false(anyNA(.r$d9))
    expect_lt(max(abs(.r$d9 - .fd[, 1])[.ok] / (1e-2 + abs(.fd[.ok, 1]))), 1e-5)
    # an rxode2 that does not number its solves: NA after ss = 2
    .ss2 <- if ("doseSens" %in% .linCmtCapabilities()) NULL else unique(.ev$id[.ev$ss == 2])
    .const <- .r$id %% 3 != 0 & !.r$id %in% .ss2
    expect_false(anyNA(.r$h[.const]))
    expect_lt(max(abs(.r$h - .fd[, 3])[.const] / (1e-2 + abs(.fd[.const, 3]))), 1e-5)
  }
})
