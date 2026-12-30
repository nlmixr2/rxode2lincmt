# The derivative by f() (linCmtB() which1 = -16) of infusions at f() = 0, where they have no length (a fixed or modeled
# rate) or no rate (a fixed or modeled duration).  Against one-sided differences of the same model written as ODEs:
# f() cannot be negative.

.fzLin <- function(w1, w2, oral, p = "0,0,0,0") {
  sprintf("linCmtB(rx__PTR__, t, 0, 1, %d, %d, %d, 1, cl, v, %s, %s)", oral, w1, w2, p, c("0.0", "ka")[oral + 1L])
}

# f() of the dosed compartment (block index 0) as directions tF (all doses) and bF (those with WT = 1)
.fzModels <- function(oral, extra) {
  cmt <- c("central", "depot")[oral + 1L]
  dose <- c(sprintf("f(%s)=tF+bF*WT+f1*(1-WT)", cmt), sprintf(extra, cmt))
  weight <- function(kind, dir, der) {
    sprintf("w%d%d=%s", kind, dir, .fzLin(-37, -1 - (kind * 16 + dir), oral, paste0(der, ",0,0,0")))
  }
  # every modeled dose parameter gives its weights
  other <- vapply(which(c("alag", "rate", "dur") %in% sub("\\(.*", "", extra)), weight, "", dir = 0, der = "0")
  read <- function(dir, out) .fzLin(-16, (16 + dir) * 8 + out, oral)
  dep <- if (oral) c("d/dt(depot)=-ka*depot", "ka*depot") else c("", "")
  list(
    lin = .rx("rxode2")(paste(
      c(
        dose,
        weight(0, 0, "1"),
        weight(0, 1, "WT"),
        other,
        paste0("cp=", .fzLin(-1, -1, oral)),
        paste0("s1=", read(0, 7)),
        paste0("s2=", read(1, 7))
      ),
      collapse = "\n"
    )),
    ode = .rx("rxode2")(paste(
      c(dep[1L], paste0("d/dt(central)=", dep[2L], "-cl/v*central"), "cp=central/v", dose),
      collapse = "\n"
    ))
  )
}

.fzP <- c(cl = 0.4, v = 3, ka = 0.7, tF = 0, bF = 0, f1 = 0, lagV = 0.6, rateV = 25, durV = 3)

.fzExpect <- function(m, p, e, info) {
  z <- .drRun(m$lin, p, e)
  base <- .drRun(m$ode, p, e)$cp
  expect_equal(z$cp, base, tolerance = 1e-6, info = info)
  h <- 1e-4
  for (i in 1:2) {
    at <- function(d) .drRun(m$ode, replace(p, c("tF", "bF")[i], d), e)$cp
    fd <- (4 * at(h) - at(2 * h) - 3 * base) / (2 * h)
    expect_equal(z[[paste0("s", i)]], fd, tolerance = 1e-5, info = paste(info, c("tF", "bF")[i]))
  }
}

# doses of 100: WT = 1 at the first and the third.  `kind`: how the infusion is given
.fzEvents <- function(kind, cmt, ss = 0, reset = FALSE) {
  dose <- data.frame(time = c(0, 6, 26), evid = 1, amt = 100, ii = 0, ss = 0, WT = c(1, 0, 1))
  dose$ss[3L] <- ss
  dose$ii[3L] <- if (ss > 0) 12 else 0
  obs <- data.frame(time = c(0.3, 1.7, 4.1, 5.9, 6.9, 9.1, 14, 25, 27.1, 29, 33, 45), evid = 0, amt = 0, ii = 0, ss = 0)
  obs$WT <- ifelse(obs$time < 6 | obs$time > 26, 1, 0)
  e <- rbind(dose, obs)
  dosed <- e$evid == 1
  e$rate <- 0
  e$dur <- 0
  if (kind == "dur") {
    e$dur[dosed] <- 3
  } else {
    e$rate[dosed] <- c(rate = 25, modelRate = -1, modelDur = -2)[[kind]]
  }
  if (reset) {
    e <- rbind(e, data.frame(time = 8, evid = 3, amt = 0, ii = 0, ss = 0, WT = 0, rate = 0, dur = 0))
  }
  e$cmt <- cmt
  e[order(e$time, -e$evid), ]
}

.fzSkip <- function() {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not("doseDirs" %in% .linCmtCapabilities(), "needs an rxode2 with the weighted dose reads")
  skip_if(any(tail(.rxode2lincmtHostInfo()$offsets, 2L) < 0L), "needs an rxode2 that sends the records' times")
}

# does rxode2 give nothing for a steady-state infusion of a fixed rate at f() = 0 (nlmixr2/rxode2#2899)?
.fzSsRate <- function() {
  m <- .rx("rxode2")("d/dt(central)=-cl/v*central\nf(central)=tF")
  max(abs(.drRun(m, .fzP, .fzEvents("rate", "central", 1))$central)) < 1e-6
}

.fzKinds <- list(rate = character(0), dur = character(0), modelRate = "rate(%s)=rateV", modelDur = "dur(%s)=durV")

for (kind in names(.fzKinds)) {
  test_that(paste("the derivative by f() at f() = 0:", kind), {
    .fzSkip()
    steady <- if (kind != "rate" || .fzSsRate()) 0:2 else 0
    for (oral in 0:1) {
      cmt <- c("central", "depot")[oral + 1L]
      for (lag in c(FALSE, TRUE)) {
        m <- .fzModels(oral, c(.fzKinds[[kind]], if (lag) "alag(%s)=lagV"))
        # f() is 0 at every dose, or at those with WT = 1 only
        for (f1 in c(0, 0.6)) {
          p <- replace(.fzP, "f1", f1)
          for (ss in steady) {
            .fzExpect(m, p, .fzEvents(kind, cmt, ss), paste(cmt, "lag", lag, "f1", f1, "ss", ss))
          }
          .fzExpect(m, p, .fzEvents(kind, cmt, reset = TRUE), paste(cmt, "lag", lag, "f1", f1, "reset"))
        }
      }
    }
  })
}

test_that("the derivative by log f() is 0 at f() = 0", {
  .fzSkip()
  m <- .rx("rxode2")(paste(
    c("f(central)=tF", paste0("cp=", .fzLin(-1, -1, 0)), paste0("s=", .fzLin(-16, 7, 0))),
    collapse = "\n"
  ))
  for (kind in c("rate", "dur")) {
    for (ss in if (kind != "rate" || .fzSsRate()) 0:2 else 0) {
      expect_equal(.drRun(m, .fzP, .fzEvents(kind, "central", ss))$s, rep(0, 12), info = paste(kind, "ss", ss))
    }
  }
})

test_that("an rxode2 that does not send the records' times: NA for an infusion given by its rate, no other", {
  .fzSkip()
  off <- .rxode2lincmtHostInfo()$offsets
  # rxode2 registers again when it is loaded only, so the offsets stay as they are set here
  on.exit(.rxode2lincmtIniHost(list(off)))
  .rxode2lincmtIniHost(list(replace(off, length(off) - 0:1, -1L)))
  m <- .fzModels(0, character(0))
  z <- .drRun(m$lin, .fzP, .fzEvents("rate", "central"))
  expect_true(identical(z$s1, rep(NA_real_, 12)))
  expect_equal(z$cp, rep(0, 12))
  .fzExpect(m, .fzP, .fzEvents("dur", "central"), "dur")
})

test_that("a row at the time of the dose has the dose's part, at steady state or not", {
  .fzSkip()
  m <- .fzModels(0, .fzKinds$modelRate)
  e <- rbind(
    data.frame(time = 0, evid = 1, amt = 100, rate = -1, ss = 0, ii = 0, cmt = "central", WT = 1),
    data.frame(time = c(0, 1), evid = 0, amt = 0, rate = 0, ss = 0, ii = 0, cmt = "central", WT = 1)
  )
  k <- .fzP[["cl"]] / .fzP[["v"]]
  one <- 100 / .fzP[["v"]]
  expect_equal(.drRun(m$lin, .fzP, e)$s1, one * exp(-k * 0:1))
  e$ss[1L] <- 1
  e$ii[1L] <- 12
  expect_equal(.drRun(m$lin, .fzP, e)$s1, one * exp(-k * 0:1) / (1 - exp(-k * 12)))
})
