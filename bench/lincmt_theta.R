# lincmt_theta.R -- instructions of linCmtA() per record at irregular times,
# with one theta or with a new theta on every row (rxode2lincmt#102), for
# comparing builds of this package.  Needs valgrind, not rxode2: the records
# are solved on the package's host simulator.
#
#   for b in old new; do
#     R_LIBS=<lib of $b> BUILD=$b Rscript bench/lincmt_theta.R
#   done
#
# The counts do not depend on the load of the machine, so the cells of a build
# run at the same time (CORES, default 4), and so can builds.  CELLS is a
# regular expression that selects cells: "new$" by default, "." for all of them;
# N is the number of records.
#
# Builds from #53 on make one linCmtA() call more per record (the simulator's
# calc_lhs() pass).  To compare with an older build, set `sim.lhsInSolve` to
# false in linCmtHostSim() (src/lcHostSim.cpp) of the newer one.
#
# So counted, before #57 (one kernel for all models) and before #102, with a new
# theta on every row (gcc 14, -O2, N = 3000):
#
#                 before #57   before #102
#   1-iv-new             836          1397
#   1-oral-new          1005          1762
#   1-infusion-new       842          1429
#   2-iv-new             917          1840
#   2-oral-new          1047          2341
#   2-infusion-new       934          2047
#   3-iv-new            1770          5020
#   3-oral-new          1943          5696
#   3-infusion-new      1826          5489
.n <- as.integer(Sys.getenv("N", "3000"))

.cells <- expand.grid(input = c("iv", "oral", "infusion"), ncmt = 1:3, theta = c("one", "new"))
.cells$cell <- paste(.cells$ncmt, .cells$input, .cells$theta, sep = "-")

# one solve of a cell; the only calls of linCmtA() in the process
.solve <- function(cell) {
  .c <- .cells[.cells$cell == cell, ]
  .oral <- as.integer(.c$input == "oral")
  .inf <- .c$input == "infusion"
  set.seed(92)
  .t <- cumsum(c(0, rexp(.n - 1L, 1 / 1.2)))
  .p <- c(4, 30, 8, 60, 3, 200, 1.2)
  .p[c(FALSE, FALSE, .c$ncmt < 2, .c$ncmt < 2, .c$ncmt < 3, .c$ncmt < 3, !.oral)] <- 0
  .theta <- matrix(rep(.p, each = .n), .n)
  if (.c$theta == "new") {
    .theta <- .theta * exp(matrix(rnorm(7 * .n, 0, 0.2), .n))
  }
  .dose <- if (.inf) seq_len(.n) == 1L else seq_len(.n) %% 20L == 1L
  .zero <- integer(.n)
  .args <- list(
    t = .t,
    doseCmt = ifelse(.dose, 0L, -1L),
    doseAmt = if (.inf) numeric(.n) else 100 * .dose,
    doseRate = if (.inf) 10 * .dose else numeric(.n),
    theta = .theta,
    ncmt = .c$ncmt,
    oral0 = .oral,
    trans = 1L,
    useB = FALSE,
    sensType = 3L,
    ndiff = 127L,
    sensPhi = -1L,
    calls = matrix(0L, 0, 2),
    callVal = matrix(0, 0, 0),
    linH = rep(1e-4, 7),
    ss = .zero,
    ssTau = as.double(.zero),
    ssVar = as.double(.zero),
    ssCmt = .zero,
    lagMask = 0L,
    originMask = 0L,
    hPar = -1L,
    hStep = 0,
    forwardMax = 2L,
    inits = numeric(0),
    opInits = numeric(0),
    hostIni = TRUE
  )
  .sim <- utils::getFromNamespace(".linCmtHostSim", "rxode2lincmt")
  .r <- do.call(.sim, .args[names(formals(.sim))])
  stopifnot(all(is.finite(.r$lhs)))
}

# instructions per record of a cell, counted by callgrind in a process of its own
.count <- function(cell, script) {
  .out <- tempfile("cg")
  .log <- paste0(.out, ".log")
  .tool <- paste0("valgrind --tool=callgrind --toggle-collect=linCmtA --callgrind-out-file=", .out)
  .status <- system2(
    file.path(R.home("bin"), "R"),
    c("-d", shQuote(.tool), "--vanilla", "-s", "-f", shQuote(script)),
    stdout = .log,
    stderr = .log,
    env = paste0("CELL=", cell)
  )
  if (.status != 0L) {
    stop(cell, ": ", paste(utils::tail(readLines(.log), 5), collapse = "\n"))
  }
  .l <- grep("^(totals|summary):", readLines(.out), value = TRUE)
  as.numeric(strsplit(.l[1], " +")[[1]][2]) / .n
}

.run <- function() {
  .script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
  .cell <- grep(Sys.getenv("CELLS", "new$"), .cells$cell, value = TRUE)
  .value <- parallel::mclapply(
    .cell,
    .count,
    script = .script,
    mc.cores = as.integer(Sys.getenv("CORES", "4")),
    mc.preschedule = FALSE
  )
  .bad <- vapply(.value, inherits, TRUE, "try-error")
  if (any(.bad)) {
    stop(.value[[which(.bad)[1]]])
  }
  .d <- data.frame(cell = .cell, build = Sys.getenv("BUILD", "build"), value = round(unlist(.value)))
  print(.d, row.names = FALSE)
  .file <- Sys.getenv("OUT", "")
  if (nzchar(.file)) {
    utils::write.csv(.d, .file, row.names = FALSE)
  }
}

if (nzchar(Sys.getenv("CELL"))) {
  .solve(Sys.getenv("CELL"))
} else {
  .run()
}
