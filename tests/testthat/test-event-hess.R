# An observation at the time of a dose into the central compartment: the
# concentration Hessian (which1 = -21) is of the amounts after the dose.

test_that("the concentration Hessian at a dose's time follows the dose", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  .d2v <- function(oral) {
    .call <- function(w1, w2) {
      sprintf(
        "linCmtB(rx__PTR__, t, 2, 1, %d, %d, %d, 1, cl, v, 0, 0, 0, 0, %s)",
        oral,
        w1,
        w2,
        if (oral) "ka" else "0"
      )
    }
    # v is parameter 1 of 2 (3 with a depot); -21 packs k*7 + l
    rxode2::rxode2(paste(
      c(
        "cl <- exp(1)",
        "v <- v0",
        if (oral) "ka <- 1.1",
        paste0("cp <- ", .call(-1, -1)),
        paste0("h <- ", .call(-21, 8))
      ),
      collapse = "\n"
    ))
  }
  for (oral in 0:1) {
    m <- .d2v(oral)
    for (evid in list(c(1, 1, 0, 0), c(1, 0, 1, 0), c(1, 1, 1, 0))) {
      ev <- data.frame(
        time = c(0, 6, 6, 6, 9),
        evid = c(evid, 0),
        amt = c(100, 80, 80, 0, 0) * c(evid, 0),
        cmt = 1 + oral
      )
      .solve <- function(v) {
        as.data.frame(rxode2::rxSolve(m, c(v0 = v), ev, returnType = "data.frame", addDosing = FALSE))
      }
      d <- 0.02
      .fd <- function(d) (.solve(20 + d)$cp - 2 * .solve(20)$cp + .solve(20 - d)$cp) / d^2
      expect_equal(
        .solve(20)$h,
        (4 * .fd(d) - .fd(2 * d)) / 3,
        tolerance = 1e-6,
        info = paste(oral, paste(evid, collapse = " "))
      )
    }
  }
})
