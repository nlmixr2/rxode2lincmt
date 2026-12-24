# Rows after a dose in the confluence bands (a short step, ka close to the
# elimination rate), through the solve loop (.hsRun, sensType 32 -- the window
# + tail row Jacobian), against 80-digit references of the central
# concentration and its parameter derivatives (fixtures/band_taylor_ref.txt,
# made by fixtures/band_taylor_ref.py): 1-3 compartments, with and without a
# depot, bolus and infusion, steps 1e-12 to 0.1, ka/k10 gaps 0 to 0.1.

.bandRefCases <- function() {
  .l <- readLines(test_path("fixtures", "band_taylor_ref.txt"))
  .l <- .l[nzchar(trimws(.l))]
  .num <- function(s) as.numeric(strsplit(s, ",", fixed = TRUE)[[1]])
  lapply(.l, function(l) {
    f <- strsplit(l, ";", fixed = TRUE)[[1]]
    list(
      shape = as.integer(.num(f[1])),
      theta = .num(f[2]),
      t1 = as.numeric(f[3]),
      t2 = as.numeric(f[4]),
      val = c(as.numeric(f[5]), as.numeric(f[7])),
      grad = rbind(.num(f[6]), .num(f[8]))
    )
  })
}

.bandRefRun <- function(cs) {
  .ncmt <- cs$shape[1]
  .oral0 <- cs$shape[2]
  .ev <- if (cs$shape[3] == 1L) {
    data.frame(time = 0, cmt = .oral0, amt = 0, rate = 50)
  } else {
    data.frame(time = 0, cmt = 0L, amt = 100, rate = 0)
  }
  .ev <- rbind(
    .ev,
    data.frame(time = c(cs$t1, cs$t2), cmt = -1L, amt = 0, rate = 0)
  )
  .hsRun(
    .ev,
    cs$theta,
    .ncmt,
    .oral0,
    useB = TRUE,
    sensType = 32L,
    calls = .hsJgCalls(.ncmt, .oral0)
  )
}

# worst error of a case: values relative, derivatives relative to the
# column's largest entry of the two rows
.bandRefErr <- function(cs) {
  .r <- .bandRefRun(cs)
  .v <- .r$lhs[2:3]
  .g <- .r$calls[2:3, , drop = FALSE]
  c(
    value = max(abs(.v - cs$val) / abs(cs$val)),
    grad = max(abs(.g - cs$grad) / rep(pmax(apply(abs(cs$grad), 2, max), 1e-300), each = 2))
  )
}

test_that("band rows after a dose match the high-precision references", {
  .cs <- .bandRefCases()
  expect_gt(length(.cs), 200L)
  .e <- vapply(.cs, .bandRefErr, numeric(2))
  expect_lt(max(.e["value", ]), 1e-12)
  expect_lt(max(.e["grad", ]), 1e-8)
})
