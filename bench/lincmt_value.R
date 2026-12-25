# lincmt_value.R -- cost of linCmt() solves without sensitivities (the value
# rows of linCmtA()) for steady-state and depot-infusion records
# (rxode2lincmt#93), for comparing builds of this package.
#
# Wall time: run the builds in turn, several rounds, one process at a time.
#   for r in 1 2 3 4 5; do for b in old new; do
#     R_LIBS=<lib of $b> BUILD=$b OUT=wall-$b-$r.csv Rscript bench/lincmt_value.R
#   done; done
#
# Instructions of linCmtA() and what it calls (needs valgrind; the counts do
# not depend on the load, so builds can run at the same time):
#   R_LIBS=<lib of $b> BUILD=$b MODE=count CGOUT=$PWD/cg-$b \
#     OUT=count-$b.csv R -d "valgrind --tool=callgrind \
#     --toggle-collect=linCmtA --callgrind-out-file=$PWD/cg-$b" \
#     --vanilla -f bench/lincmt_value.R
#
# Ratios to one build (minimum over the rounds: load only adds time):
#   MODE=compare BASE=old Rscript bench/lincmt_value.R wall-*.csv
#
# CELLS is a regular expression that selects cells, as "^depInf"; NSUB, NOBS
# and REPS set the size of a run.
.mode <- Sys.getenv("MODE", "time")

# regimen: compartment dosed, infusion duration (0: bolus), steady state,
# dosing interval; the observations are 0.5 h apart on average
.regimens <- list(
  bolus = list(cmt = "central", dur = 0, ss = 0L, ii = 12),
  depInf = list(cmt = "depot", dur = 6, ss = 0L, ii = 12),
  ssBolus = list(cmt = "central", dur = 0, ss = 1L, ii = 2),
  ssOral = list(cmt = "depot", dur = 0, ss = 1L, ii = 2),
  ssInf = list(cmt = "central", dur = 1, ss = 1L, ii = 2),
  ssDepInf = list(cmt = "depot", dur = 1, ss = 1L, ii = 2)
)

.events <- function(reg, nObs, uniform) {
  .end <- nObs / 2
  .obs <- if (uniform) seq_len(nObs) / 2 else sort(runif(nObs, 0, .end))
  .dose <- seq(0, .end - reg$ii, by = reg$ii)
  .ev <- rbind(
    data.frame(
      time = .dose,
      amt = 100,
      rate = if (reg$dur > 0) 100 / reg$dur else 0,
      evid = 1L,
      ss = reg$ss,
      ii = reg$ss * reg$ii,
      cmt = reg$cmt
    ),
    data.frame(time = .obs, amt = 0, rate = 0, evid = 0L, ss = 0L, ii = 0, cmt = "central")
  )
  .ev[order(.ev$time, -.ev$evid), ]
}

.model <- function(ncmt, oral) {
  .p <- c("cl <- 4*exp(e1)", "v <- 30*exp(e2)", "q <- 8", "vp <- 60", "q2 <- 3", "vp2 <- 200")
  .p <- c(.p[seq_len(2L * ncmt)], if (oral) "ka <- 1.2")
  rxode2::rxode2(paste(c(.p, "cp <- linCmt()"), collapse = "\n"))
}

.wall <- function(f) {
  .t <- Sys.time()
  f()
  as.numeric(Sys.time() - .t, units = "secs")
}

# counts since the last dump, from callgrind's dump of this process
.count <- function(prefix) {
  .control <- function(arg) {
    stopifnot(system2("callgrind_control", c(arg, Sys.getpid()), stdout = FALSE) == 0L)
  }
  .files <- function() Sys.glob(paste0(prefix, ".*"))
  list(
    zero = function() .control("-z"),
    read = function() {
      .old <- .files()
      .control("-d")
      .new <- setdiff(.files(), .old)
      stopifnot(length(.new) == 1L)
      .l <- grep("^(totals|summary):", readLines(.new), value = TRUE)
      as.numeric(strsplit(.l[1], " +")[[1]][2])
    }
  )
}

.run <- function() {
  rxode2::setRxThreads(1L)
  .counting <- .mode == "count"
  .nSub <- as.integer(Sys.getenv("NSUB", if (.counting) "5" else "200"))
  .nObs <- as.integer(Sys.getenv("NOBS", if (.counting) "200" else "1000"))
  .reps <- as.integer(Sys.getenv("REPS", "5"))
  .cells <- expand.grid(times = c("uniform", "irregular"), ncmt = 1:3, regimen = names(.regimens))
  .nm <- paste(.cells$regimen, .cells$ncmt, .cells$times, sep = "-")
  .keep <- grepl(Sys.getenv("CELLS", "."), .nm)
  .cells <- .cells[.keep, ]
  .cells$cell <- .nm[.keep]
  .cg <- if (.counting) .count(Sys.getenv("CGOUT"))
  .value <- function(i) {
    .c <- .cells[i, ]
    .reg <- .regimens[[as.character(.c$regimen)]]
    set.seed(93)
    .ev <- .events(.reg, .nObs, .c$times == "uniform")
    .par <- data.frame(e1 = rnorm(.nSub, 0, 0.3), e2 = rnorm(.nSub, 0, 0.3))
    .m <- .model(.c$ncmt, .reg$cmt == "depot")
    .solve <- function() rxode2::rxSolve(.m, .par, .ev, returnType = "data.frame", addDosing = FALSE)
    .s <- .solve()
    stopifnot(all(is.finite(.s$cp)))
    if (!.counting) {
      return(min(replicate(.reps, .wall(.solve))))
    }
    .cg$zero()
    .solve()
    .cg$read() / (.nSub * nrow(.ev))
  }
  .cells$value <- vapply(seq_len(nrow(.cells)), .value, 0)
  .cells$build <- Sys.getenv("BUILD", "build")
  utils::write.csv(.cells[c("cell", "build", "value")], Sys.getenv("OUT", "value.csv"), row.names = FALSE)
}

# per cell, the minimum over the files of a build, as the ratio to BASE
.compare <- function(files) {
  .d <- do.call(rbind, lapply(files, utils::read.csv))
  .t <- tapply(.d$value, list(factor(.d$cell, unique(.d$cell)), .d$build), min)
  .base <- Sys.getenv("BASE", colnames(.t)[1])
  print(round(cbind(.t[, .base, drop = FALSE], .t[, colnames(.t) != .base, drop = FALSE] / .t[, .base]), 3))
}

if (.mode == "compare") {
  .compare(commandArgs(TRUE))
} else {
  .run()
}
