# A dose parameter whose derivative differs between the doses: each record gives d(parameter)/d(direction) with
# linCmtB(which1 = -37) and a negative which2 ((4*c + kind) * 16 + direction, kind 0 f(), 1 alag(), 2 rate(),
# 3 dur()), read back with which1 = -16.  Against finite differences of the same model written as an ODE.

.dirsLin <- function(par, der, cmd) {
  lin <- function(w1, w2, p) {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, %s, 0.0)", w1, w2, p)
  }
  st <- vapply(
    seq_along(der),
    function(z) {
      slot <- par * 16 + z - 1
      sprintf("w%d=%s", z, lin(-37, -1 - slot, paste0(der[z], ",0,0,0")))
    },
    ""
  )
  s <- vapply(seq_along(der), function(z) sprintf("s%d=%s", z, lin(-16, (16 + z - 1) * 8 + 7, "0,0,0,0")), "")
  # the weights come before the linCmt() call
  paste(c(cmd, st, paste0("cp=", lin(-1, -1, "0,0,0,0")), s), collapse = "\n")
}

# largest relative difference of the reads from the central differences of the ODE model in drv; NA: a read is NA
.dirsCompare <- function(linMod, odeMod, drv, p, e) {
  run <- function(m, p) {
    suppressWarnings(as.data.frame(.rx("rxSolve")(
      m,
      p[intersect(names(p), m$params)],
      e,
      returnType = "data.frame",
      cores = 1L,
      addDosing = FALSE,
      atol = 1e-12,
      rtol = 1e-12
    )))
  }
  z <- run(linMod, p)
  expect_equal(z$cp, run(odeMod, p)$cp, tolerance = 1e-8)
  vapply(
    seq_along(drv),
    function(i) {
      h <- 1e-5
      f <- function(d) {
        q <- p
        q[drv[i]] <- q[drv[i]] + d
        run(odeMod, q)$cp
      }
      fd <- (f(h) - f(-h)) / (2 * h)
      max(abs(z[[paste0("s", i)]] - fd)) / max(abs(fd), 1e-2 * max(z$cp))
    },
    0
  )
}

.dirsEvents <- function(rate, wtTimes, wt) {
  dose <- data.frame(time = c(0, 6), evid = 1, amt = 100, rate = rate)
  obs <- data.frame(time = c(0.2, 0.9, 1.7, 2.9, 4.2, 5.3, 6.9, 9.1, 12), evid = 0, amt = 0, rate = 0)
  e <- rbind(dose, obs)
  e <- e[order(e$time), ]
  e$cmt <- "central"
  e$WT <- wt[findInterval(e$time, wtTimes) + 1L]
  e$occ <- ifelse(e$time < 6, 1, 2)
  e
}

.dirsOde <- function(cmd) paste(c("d/dt(central)=-cl/v*central", "cp=central/v", cmd), collapse = "\n")

test_that("alag() that differs between the doses: exact, also with a covariate step inside the lag window", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not("doseDirs" %in% .linCmtCapabilities(), "needs an rxode2 with the weighted dose reads")
  lag <- "exp(e1*(occ==1) + e2*(occ==2) + bl*WT)"
  cmd <- paste0("alag(central)=", lag)
  linMod <- .rx("rxode2")(.dirsLin(1, paste0(lag, c("*(occ==1)", "*(occ==2)", "*WT")), cmd))
  odeMod <- .rx("rxode2")(.dirsOde(cmd))
  p <- c(cl = 0.4, v = 3, e1 = -0.7, e2 = -0.4, bl = 0.25)
  er <- .dirsCompare(linMod, odeMod, c("e1", "e2", "bl"), p, .dirsEvents(0, 6, c(0.3, 0.8)))
  expect_true(all(er < 1e-5))
  skip_if_not("doseCov" %in% .linCmtCapabilities(), "needs an rxode2 that gives the weights where it reads")
  # the dose lands where WT is another one than at its record, which alag() was read with (#86)
  er <- .dirsCompare(linMod, odeMod, c("e1", "e2", "bl"), p, .dirsEvents(0, 0.1, c(0.3, 0.8)))
  expect_true(all(er < 1e-5))
})

test_that("modeled dur(): a data record of the running infusion with another derivative", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not("doseDirs" %in% .linCmtCapabilities(), "needs an rxode2 with the weighted dose reads")
  dur <- "exp(tdur) + ad*WT"
  cmd <- paste0("dur(central)=", dur)
  linMod <- .rx("rxode2")(.dirsLin(3, c("exp(tdur)", "WT"), cmd))
  odeMod <- .rx("rxode2")(.dirsOde(cmd))
  p <- c(cl = 0.4, v = 3, tdur = 0.7, ad = 0)
  # WT changes between the infusions (they last 2 h)
  er <- .dirsCompare(linMod, odeMod, c("tdur", "ad"), p, .dirsEvents(-2, 6, c(0.3, 0.8)))
  expect_true(all(er < 1e-5))
  # and during the first one: with ad = 0 the two dur() are equal, d dur / d ad is not
  z <- .dirsCompare(linMod, odeMod, c("tdur", "ad"), p, .dirsEvents(-2, 1, c(0.3, 0.8)))
  # an rxode2 that gives the weights of its rows alone: not known
  .cov <- "doseCov" %in% .linCmtCapabilities()
  expect_true(if (.cov) all(z < 1e-5) else all(is.na(z)))
  # and with another value there
  z <- .dirsCompare(linMod, odeMod, c("tdur", "ad"), replace(p, "ad", 0.5), .dirsEvents(-2, 1, c(0.3, 0.8)))
  expect_true(if (.cov) all(z < 1e-5) else all(is.na(z)))
})

test_that("alag() at a fixed infusion whose stop reads another covariate than its start", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not("doseCov" %in% .linCmtCapabilities(), "needs an rxode2 that gives the weights where it reads")
  cmd <- "alag(central)=exp(-0.7+bl*WT)"
  m <- .rx("rxode2")(.dirsLin(1, "exp(-0.7+bl*WT)*WT", cmd))
  p <- c(cl = 0.4, v = 3, bl = 0.25)
  # 75 at 50 per hour: the stop's record is at 1.5, it acts at about 2.1
  for (wt in list(c(0.8, 0.8, 0.8, 0.3), c(0.8, 0.5, 0.1, -0.7), c(0.8, 0.5, 0.8, 0.8))) {
    e <- data.frame(time = c(0, 1, 1.7, 3), evid = c(1, 0, 0, 0), amt = c(75, 0, 0, 0), rate = c(50, 0, 0, 0), WT = wt)
    e$cmt <- "central"
    expect_lt(.dirsCompare(m, .rx("rxode2")(.dirsOde(cmd)), "bl", p, e), 1e-5)
  }
})

test_that("a steady-state infusion whose stop has another covariate than its start: right or NA", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not("doseDirs" %in% .linCmtCapabilities(), "needs an rxode2 with the weighted dose reads")
  cmd <- "alag(central)=exp(e1+0.5*WT)"
  m <- .dirsLin(1, "exp(e1+0.5*WT)", cmd)
  # with a weight beside a call that solves, rxode2 gives none where it reads alag()
  .both <- sub("cp=", "cp=0*linCmtB(rx__PTR__, t, 0, 1, 0, -37, -18, 1, cl, v, 0, 0, 0, 0, 0.0)+", m, fixed = TRUE)
  e <- data.frame(time = c(1, 1, 1.2, 6, 9), evid = c(1, 0, 0, 0, 0), amt = c(20, 0, 0, 0, 0), rate = c(20, 0, 0, 0, 0))
  e[c("ss", "ii", "cmt", "WT")] <- list(c(1, 0, 0, 0, 0), c(12, 0, 0, 0, 0), "central", c(0.4, 0.4, 0.7, 0.7, 0.7))
  for (x in c(m, .both)) {
    z <- .dirsCompare(.rx("rxode2")(x), .rx("rxode2")(.dirsOde(cmd)), "e1", c(cl = 0.4, v = 3, e1 = -0.7), e)
    expect_true(all(is.na(z) | z < 1e-5))
  }
})
