# linCmtB()'s reads by each compartment's own lag on a real solve: -9 against
# differences of the same model written as ODEs, -17 and -18 against differences
# of -9.  Beside a d/dt() rxode2 iterates the steady state.

.ltsModel <- function(beside) {
  .l <- function(w1, w2) sprintf("linCmtB(rx__PTR__, t, 0, 2, 1, %d, %d, 1, cl, v, q, vp, 0, 0, ka)", w1, w2)
  paste(
    c(
      "lg1=lag1",
      "lg2=lag2",
      paste0("cp=", .l(-1, -1)),
      paste0("g=", .l(-2, 0)),
      paste0("d", 0:1, "=", c(.l(-9, 7), .l(-9, 15))),
      paste0("h", 0:1, "=", c(.l(-18, 7), .l(-18, 15))),
      paste0("m", 0:1, "=", c(.l(-17, 49), .l(-17, 105))),
      "alag(depot)=lg1",
      "alag(central)=lg2",
      beside
    ),
    collapse = "\n"
  )
}

test_that("own-lag reads follow steady states, iterated ones included", {
  .twSkip()
  .ode <- rxode2::rxode2(
    "
    d/dt(depot) = -ka*depot
    d/dt(central) = ka*depot - (cl/v + q/v)*central + q/vp*periph
    d/dt(periph) = q/v*central - q/vp*periph
    alag(depot) = lag1
    alag(central) = lag2
    cp = central/v
  "
  )
  .p <- c(cl = 2, v = 20, q = 3, vp = 40, ka = 1.1, lag1 = 0.4, lag2 = 0.7)
  .dose <- function(time, amt, cmt, ss = 0, ii = 0) {
    data.frame(time = time, amt = amt, evid = 1, cmt = cmt, ss = ss, ii = ii)
  }
  .obs <- data.frame(time = c(0.2, 0.9, 2, 5, 6.5, 13, 23), amt = 0, evid = 0, cmt = "central", ss = 0, ii = 0)
  .events <- list(
    rbind(.dose(0, 100, "depot", 1, 12), .dose(3, 60, "central"), .obs),
    rbind(.dose(0, 60, "central", 1, 12), .dose(3, 100, "depot"), .obs)
  )
  .run <- function(m, p, e) {
    .r <- .drRun(m, p, e, ssAtol = 1e-12, ssRtol = 1e-12, maxSS = 10000, maxsteps = 100000)
    .r[.r$time %in% .obs$time, ]
  }
  .fd <- function(m, e, par, col, h) {
    (.run(m, replace(.p, par, .p[[par]] + h), e)[[col]] - .run(m, replace(.p, par, .p[[par]] - h), e)[[col]]) / (2 * h)
  }
  for (.beside in list(NULL, "d/dt(eff)=cp-eff")) {
    .m <- rxode2::rxode2(.ltsModel(.beside))
    for (.e in .events) {
      .got <- .run(.m, .p, .e)
      for (.q in 0:1) {
        .lag <- c("lag1", "lag2")[.q + 1]
        .d <- paste0("d", .q)
        expect_equal(.got[[.d]], .fd(.ode, .e, .lag, "cp", 1e-4), tolerance = 1e-5, label = .d)
        expect_equal(.got[[paste0("h", .q)]], .fd(.m, .e, .lag, .d, 1e-4), tolerance = 1e-5, label = paste("-18", .q))
        expect_equal(.got[[paste0("m", .q)]], .fd(.m, .e, "cl", .d, 1e-3), tolerance = 1e-5, label = paste("-17", .q))
      }
    }
  }
})
