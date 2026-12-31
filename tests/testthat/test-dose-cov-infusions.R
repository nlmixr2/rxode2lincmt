# Modeled infusions that a data record gives another rate() or dur() while they run

test_that("random modeled infusions are followed through the records that read rate() or dur() again", {
  .covSkip()
  set.seed(86)
  for (dots in list(
    list(),
    list(covsInterpolation = "nocb"),
    list(nonmem = TRUE),
    list(rateAtDoseTime = TRUE, durAtDoseTime = TRUE)
  )) {
    expect_equal(do.call(.covNa, c(list(.covRandom(-1), 0:2), dots)), 0)
    expect_equal(do.call(.covNa, c(list(.covRandom(-2), c(0, 1, 3)), dots)), 0)
  }
})

test_that("the reads without directions follow an infusion that is read again", {
  .covSkip()
  set.seed(87)
  # d/d log f(), d/d alag(), d/d log rate() and d/d log dur(): of the t in exp(t + b*WT), but of an added t for alag()
  for (kind in 2:3) {
    kinds <- c(0:1, kind)
    par <- c("exp(t0+b0*WT)", "exp(b1*WT)+t1", sprintf("exp(t%d+b%d*WT)", kind, kind))
    cmd <- sprintf("%s(central)=%s", .covKinds[kinds + 1L], par)
    call <- function(w1, w2) sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, 0, 0, 0, 0, 0.0)", w1, w2)
    s <- sprintf("s%d=%s", seq_along(kinds), call(-16, kinds * 8 + 7))
    lm <- .rx("rxode2")(paste(c(cmd, paste0("cp=", call(-1, -1)), s), collapse = "\n"))
    om <- .rx("rxode2")(.covOde(cmd))
    p <- replace(.covPar, "t1", 0.2)
    e <- .covRandom(1 - kind)
    e[c("ss", "ii")] <- 0
    z <- .drRun(lm, p, e, addDosing = FALSE)
    cp <- function(n, d) .drRun(om, replace(p, n, p[[n]] + d), e, addDosing = FALSE)$cp
    expect_equal(z$cp, cp("cl", 0), tolerance = 1e-7)
    for (i in seq_along(kinds)) {
      n <- paste0("t", kinds[i])
      fd <- vapply(c(1e-4, 3e-5), function(h) (cp(n, h) - cp(n, -h)) / (2 * h), z$cp)
      ok <- abs(fd[, 1] - fd[, 2]) < 1e-5 * (0.1 + abs(fd[, 1]))
      expect_false(anyNA(z[[paste0("s", i)]]))
      expect_lt(max(abs(z[[paste0("s", i)]] - fd[, 2])[ok] / (0.1 + abs(fd[ok, 2]))), 1e-4)
    }
  }
})

test_that("an infusion that ends as the next one starts is not read again there", {
  .covSkip()
  for (kind in 2:3) {
    # the length of the first infusion is the time between the doses, 12 or (to rounding) 0.2
    for (len in c(12, 0.2)) {
      e <- data.frame(id = 1, time = c(0.1, 0.1 + len, len * (1:8) / 3.7 + 0.1), evid = c(1, 1, rep(0, 8)), amt = 0)
      e$amt[1:2] <- 50
      e$rate <- c(1 - kind, 1 - kind, rep(0, 8))
      e$cmt <- "central"
      e$WT <- c(0.5, rep(2, 9))
      e <- e[order(e$time), ]
      e$WT[e$time < 0.1 + len] <- 0.5
      p <- replace(.covPar, c("t2", "b2", "t3", "b3"), c(log(50 / len), 0, log(len), 0))
      expect_equal(.covNa(e, kind, par = p), 0)
    }
  }
})

test_that("a rate() or dur() read again where its weight is not given is NA, not wrong", {
  .covSkip()
  for (kind in 2:3) {
    cmd <- sprintf("%s(central)=exp(t%d+b%d*WT)", .covKinds[kind + 1L], kind, kind)
    m <- strsplit(.covLin(c(1, kind), paste0("alag(central)=exp(t1+b1*WT)\n", cmd)), "\n")[[1]]
    i <- grep("^w[34]=", m)
    m[i] <- sprintf("if (WT>0.5) {\n%s\n}", m[i])
    e <- data.frame(id = 1, time = c(0, 1, 4, 6, 8, 12), evid = c(1, rep(0, 5)), amt = c(100, rep(0, 5)))
    e$rate <- c(1 - kind, rep(0, 5))
    e[c("cmt", "WT")] <- list("central", c(1, 1, 0.4, 0.4, 0.4, 0.4))
    # the value is the same at every record, its derivative by b is not
    p <- replace(.covPar, c("t2", "b2", "t3", "b3"), c(log(10), 0, log(10), 0))
    z <- .drRun(.rx("rxode2")(paste(m, collapse = "\n")), p, e, addDosing = FALSE)
    expect_true(all(is.na(z$s4[z$time >= 6])))
  }
})

test_that("a rate() of the next record whose weight is of the rows alone is NA, not wrong", {
  .covSkip()
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, %s, 0, 0, 0, 0.0)", w1, w2, v)
  }
  # the weight shares its line with a call that solves, so rate() does not run it
  m <- .rx("rxode2")(paste(
    c(
      "rate(central)=exp(t2+b2*WT)",
      paste0("cp=", call(-37, -33, "exp(t2+b2*WT)*WT"), "*0+", call(-1, -1)),
      paste0("s1=", call(-16, 135))
    ),
    collapse = "\n"
  ))
  e <- data.frame(time = c(0, 1, 3, 5, 7, 9), evid = c(1, rep(0, 5)), amt = c(100, rep(0, 5)), rate = c(-1, rep(0, 5)))
  e$WT <- c(0, 0, 0, 1, 1, 0.5)
  z <- .drRun(m, c(cl = 0.4, v = 3, t2 = log(8), b2 = 0.6), e, addDosing = FALSE, nonmem = TRUE)
  expect_true(all(is.na(z$s1[z$time >= 5])))
})

test_that("the record from which a steady-state infusion cannot be followed still has its own row", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0, 1, 2, 3), evid = c(1, 0, 0, 0), amt = c(60, 0, 0, 0), rate = c(-1, 0, 0, 0))
  e[c("ss", "ii", "cmt")] <- list(c(1, 0, 0, 0), c(12, 0, 0, 0), "central")
  e$WT <- c(1, 1, 0.5, 0.5)
  expect_equal(.covNa(e, 2L), 1 / 3)
})

test_that("a reset ends an infusion that cannot be followed", {
  .covSkip()
  # it runs until 4.4
  e <- data.frame(id = 1, time = c(0, 1, 2, 3, 3.5, 5), evid = c(1, 0, 0, 3, 1, 0), amt = c(120, 0, 0, 0, 60, 0))
  e[c("rate", "ss", "ii")] <- list(c(-1, 0, 0, 0, -1, 0), c(1, 0, 0, 0, 0, 0), c(12, 0, 0, 0, 0, 0))
  e$cmt <- "central"
  e$WT <- c(1, 1, 0.5, 0.5, 0.5, 0.5)
  expect_equal(.covNa(e, 2L), 0)
})

test_that("records of one time are one re-read of a steady-state infusion", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0, 1, 1, 1.5, 6), evid = c(1, 0, 0, 0, 0), amt = c(60, 0, 0, 0, 0))
  e[c("ss", "ii", "cmt")] <- list(c(1, 0, 0, 0, 0), c(12, 0, 0, 0, 0), "central")
  e$WT <- c(1, 0.5, 1, 1, 1)
  for (kind in 2:3) {
    e$rate <- c(1 - kind, 0, 0, 0, 0)
    expect_equal(.covNa(e, kind), 0)
  }
})
