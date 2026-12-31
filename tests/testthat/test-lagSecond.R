# Reads that differentiate the dose-time read (which1 = -3, d/dL = -dA/dt for one delay shared by
# every dose) once more, against central differences (Richardson) of that read:
#   -12, k          d2 conc / dL dtheta_k   = d/dtheta_k of (-3, -3)
#   -13, row*7 + k  d2 A_row / dL dtheta_k  = d/dtheta_k of (-3, row)
#   -14, -3 / row   d2 conc / dL2, d2 A_row / dL2 = d/dL of (-3, -3) / (-3, row)
# theta slots are the kernel's (p1, v1, p2, p3, p4, p5, ka).

.lsRun <- function(.cs, .p, ncmt, calls, lag = 0) {
  .ev <- .cs$ev
  .ev$time[.cs$dose] <- .ev$time[.cs$dose] + lag
  .hsRun(.ev, .p, ncmt, 1L, useB = TRUE, calls = calls, lagMask = 1L, ss = .cs$ss)$calls
}

# Richardson extrapolation of a central difference in `x` of f (three halvings)
.lsRich <- function(f, h) {
  .d <- lapply(c(1, 2, 4), function(s) (f(h / s) - f(-h / s)) / (2 * h / s))
  .r1 <- (4 * .d[[2]] - .d[[1]]) / 3
  .r2 <- (4 * .d[[3]] - .d[[2]]) / 3
  (16 * .r2 - .r1) / 15
}

.lsCases <- function() {
  .many <- .hsEv(1L)
  .one <- .many[!(.many$time == 12 & .many$cmt == 0L), ]
  rownames(.one) <- NULL
  .ss <- .hsSsCase(3L, 1L)
  .z <- function(.e) data.frame(type = 0L, tau = 0, var = 0, cmt = 0L)[rep(1L, nrow(.e)), ]
  list(
    single = list(ev = .one, ss = .z(.one), dose = which(.one$amt > 0)),
    multiple = list(ev = .many, ss = .z(.many), dose = which(.many$amt > 0)),
    ss = list(ev = .ss$ev, ss = .ss$ss, dose = 1L)
  )
}

test_that("second-order lag reads match differences of the dose-time read", {
  skip_on_cran()
  .cs <- .lsCases()
  for (.ncmt in 1:2) {
    .m <- .ncmt + 1L
    .n <- 2L * .ncmt + 1L
    .col <- c(seq_len(2L * .ncmt), 7L)
    .p <- .hsPar(.ncmt, 1L)
    for (.nm in names(.cs)) {
      .c <- .cs[[.nm]]
      .obs <- which(.c$ev$cmt == -1L & .c$ev$amt == 0 & seq_len(nrow(.c$ev)) > 1L)
      .lab <- sprintf("ncmt %d %s", .ncmt, .nm)
      .ref <- rbind(cbind(-3L, -3L), cbind(-3L, seq_len(.m) - 1L))
      .rd <- function(.calls) .lsRun(.c, .p, .ncmt, .calls)[.obs, , drop = FALSE]
      # the new reads: (-12, k), (-13, row*7 + k), (-14, -3 / row)
      .new <- rbind(
        cbind(-12L, seq_len(.n) - 1L),
        cbind(-13L, as.vector(outer(seq_len(.m) - 1L, seq_len(.n) - 1L, function(r, k) r * 7L + k))),
        cbind(-14L, c(-3L, seq_len(.m) - 1L))
      )
      .got <- .rd(.new)
      expect_false(anyNA(.got), label = .lab)
      # theta directions
      for (.k in seq_len(.n)) {
        .fd <- .lsRich(
          function(h) {
            .q <- .p
            .q[.col[.k]] <- .q[.col[.k]] + h
            .lsRun(.c, .q, .ncmt, .ref)[.obs, , drop = FALSE]
          },
          1e-2 * abs(.p[.col[.k]])
        )
        expect_equal(.got[, .k], .fd[, 1], tolerance = 1e-8, label = paste(.lab, "conc, theta", .k))
        for (.r in seq_len(.m)) {
          expect_equal(
            .got[, .n + (.k - 1L) * .m + .r],
            .fd[, 1L + .r],
            tolerance = 1e-8,
            label = paste(.lab, "row", .r, "theta", .k)
          )
        }
      }
      # the delay itself
      .fl <- .lsRich(function(h) .lsRun(.c, .p, .ncmt, .ref, lag = h)[.obs, , drop = FALSE], 1e-2)
      .cl <- .got[, .n + .m * .n + seq_len(.m + 1L)]
      expect_equal(
        .cl,
        .fl[, c(1L, 1L + seq_len(.m))],
        tolerance = 1e-8,
        ignore_attr = TRUE,
        label = paste(.lab, "L,L")
      )
    }
  }
})

test_that("second-order lag reads follow the lag mask like the dose-time read", {
  .cs <- .lsCases()$multiple
  .calls <- rbind(c(-12L, 0L), c(-13L, 1L), c(-14L, -3L), c(-14L, 0L))
  .zero <- .hsRun(.cs$ev, .hsPar(1L, 1L), 1L, 1L, useB = TRUE, calls = .calls, lagMask = 2L, ss = .cs$ss)$calls
  expect_true(all(.zero == 0))
  # out of range which2
  .bad <- rbind(c(-12L, 9L), c(-13L, 99L), c(-14L, 9L))
  expect_true(all(is.na(
    .hsRun(.cs$ev, .hsPar(1L, 1L), 1L, 1L, useB = TRUE, calls = .bad, lagMask = 1L, ss = .cs$ss)$calls
  )))
})

test_that("the rate probe of an added steady state at the first record leaves the Hessian", {
  .ev <- data.frame(time = c(0, 1, 2), cmt = c(0L, -1L, 0L), amt = 0, rate = c(10, 0, -10))
  .p <- .hsPar(1L, 0L)
  .run <- function(type) {
    .ss <- data.frame(type = c(type, 0L, 0L), tau = c(12, 0, 0), var = c(2, 0, 0), cmt = 0L)
    .calls <- cbind(-21L, c(0L, 1L, 7L, 8L))
    .hsRun(.ev, .p, 1L, 0L, useB = TRUE, ndiff = 255L, calls = .calls, ss = .ss)$calls
  }
  # nothing was there before the first record: ss = 2 adds to zero, so it is ss = 1
  expect_equal(.run(12L), .run(2L))
})

test_that("an extra advance's step names a compartment of the model", {
  .ev <- data.frame(time = c(0, 1), cmt = c(0L, -1L), amt = c(100, 0), rate = 0)
  for (.cmt in c(-2, 1)) {
    .steps <- matrix(c(0, 0, 0, 0, 0, 0, 0, 0, 1, .cmt, 0), 1)
    expect_error(.hsRun(.ev, .hsPar(1L, 0L), 1L, 0L, steps = .steps), "step 1 out of range")
  }
})
