# The value steps themselves (double, no derivatives), with and without the cache of the value rows, against
# 90-digit references (fixtures/value_steps_ref.txt, made by fixtures/value_steps_ref.py): short and long
# steps, both sides of the limits between the series, the formulas over the gaps of the rates and the table,
# rates far slower than the step, depot and central infusions, steady states.

.vsCases <- function() {
  .l <- readLines(test_path("fixtures", "value_steps_ref.txt"))
  .num <- function(s) as.numeric(strsplit(s, ",", fixed = TRUE)[[1]])
  lapply(.l, function(l) {
    f <- strsplit(l, ";", fixed = TRUE)[[1]]
    s <- as.integer(.num(f[1]))
    list(
      ncmt = s[1],
      oral = s[2],
      kind = s[3],
      k = .num(f[2]),
      time = .num(f[3]),
      y0 = .num(f[4]),
      rate = .num(f[5]),
      ref = .num(f[6])
    )
  })
}

# amounts without the cache (and, for a step, with it); steady states first, then the step after them
.vsRun <- function(cs) {
  .p <- c(cs$k[1], 1, cs$k[2:6])
  .d <- function(y, dt, type) {
    linCmtModelDouble(
      dt,
      .p[1],
      .p[2],
      .p[3],
      .p[4],
      .p[5],
      .p[6],
      .p[7],
      y,
      cs$rate,
      cs$ncmt,
      cs$oral,
      2L,
      FALSE,
      type,
      cs$time[2],
      cs$time[3],
      if (type == 3L) 100 else 0,
      0L,
      0L,
      3L,
      0.001
    )$Alast
  }
  .dt <- cs$time[1]
  if (cs$kind == 0L) {
    .c <- .linCmtValueCacheCheck(.dt, matrix(.p, 1L), cs$ncmt, cs$oral, 2L, cs$y0, cs$rate)
    return(list(.d(cs$y0, .dt, 0L), as.vector(.c$cached)))
  }
  .y <- .d(cs$y0, 0, cs$kind)
  if (.dt > 0) {
    cs$rate <- 0 * cs$rate
    .y <- .d(.y, .dt, 0L)
  }
  list(.y)
}

test_that("value steps match the high-precision references, with and without the cache", {
  .cs <- .vsCases()
  expect_gt(length(.cs), 400L)
  .err <- vapply(
    .cs,
    function(cs) {
      .s <- pmax(abs(cs$ref), 1e-290)
      max(vapply(.vsRun(cs), function(x) max(abs(x - cs$ref) / .s), 0))
    },
    0
  )
  .err[!is.finite(.err)] <- Inf
  expect_identical(which(.err > 1e-13), integer(0))
})

test_that("a repeated step, a changed step and changed parameters reuse only what still holds", {
  .cs <- Filter(function(cs) cs$kind == 0L && cs$time[1] > 0, .vsCases())
  expect_gt(length(.cs), 200L)
  .bad <- vapply(
    .cs,
    function(cs) {
      .p <- c(cs$k[1], 1, cs$k[2:6])
      .q <- .p * c(1.5, 1, 1.5, 1.5, 1.5, 1.5, 1.5)
      .dt <- cs$time[1]
      .r <- .linCmtValueCacheCheck(
        c(.dt, .dt, 2 * .dt, .dt, .dt, .dt),
        rbind(.p, .p, .p, .p, .q, .p),
        cs$ncmt,
        cs$oral,
        2L,
        cs$y0,
        cs$rate
      )
      !identical(.r$cached, .r$direct)
    },
    TRUE
  )
  expect_identical(which(.bad), integer(0))
})

test_that("the series kept per parameter set is the one a single step builds, whatever the steps before it", {
  # irregular times: every step is new, and the longer ones need more terms than those before them
  .dt <- c(0.011, 0.9, 0.0003, 0.17, 1.3, 0.05, 2.1, 0.4, 3.7, 0.0021, 0.73)
  .k <- c(0.1, 1, 0.075, 0.05, 0.025, 0.01)
  for (.ncmt in 1:3) {
    for (.ka in c(0, 1, 40)) {
      .oral <- as.integer(.ka > 0)
      .p <- c(.k, .ka)
      .p[3:7][c(.ncmt < 2, .ncmt < 2, .ncmt < 3, .ncmt < 3, FALSE)] <- 0
      .par <- matrix(rep(.p, each = length(.dt)), length(.dt))
      .y0 <- c(100, 30, 20, 10)[seq_len(.ncmt + .oral)]
      for (.rate in list(0, 25)) {
        .r0 <- c(rep(.rate, .oral), .rate)
        .r <- .linCmtValueCacheCheck(
          .dt,
          .par,
          .ncmt,
          .oral,
          2L,
          .y0,
          .r0
        )
        expect_identical(.r$cached, .r$direct)
        expect_true(all(is.finite(.r$cached)))
        .r <- .linCmtValueCacheCheck(-0.0, .par[1, , drop = FALSE], .ncmt, .oral, 2L, .y0, .r0)
        expect_equal(as.vector(.r$cached), .y0, tolerance = 1e-15)
      }
    }
  }
})
