# lincmt_value.R -- time linCmt() solves without sensitivities with several
# rxode2lincmt builds, and compare their concentrations (rxode2lincmt#94).
#
#   Rscript bench/lincmt_value.R name1=lib1 name2=lib2 ... [rounds=5]
#
# Each lib holds one rxode2lincmt build; rxode2 and the other dependencies come
# from the usual library path.  Each library runs in its own process, in turn,
# every round.  Times are one thread; a ratio below 1 is faster.

.args <- commandArgs(trailingOnly = TRUE)

.cells <- expand.grid(
  ncmt = 2:3,
  times = c("uniform", "irregular"),
  nSub = c(400L, 40L),
  stringsAsFactors = FALSE
)
.cells$nObs <- ifelse(.cells$nSub == 400L, 1000L, 100L)
# solves per timing, so that every cell takes a measurable time
.cells$nSolve <- ifelse(.cells$nSub == 400L, 3L, 300L)

.model <- function(ncmt) {
  paste(
    c(
      "ka <- 1.2",
      "cl <- 4*exp(e1)",
      "v <- 30*exp(e2)",
      "q <- 8",
      "vp <- 60",
      if (ncmt == 3) c("q2 <- 3", "vp2 <- 200"),
      "cp <- linCmt()"
    ),
    collapse = "\n"
  )
}

.events <- function(nSub, nObs, times) {
  do.call(
    rbind,
    lapply(seq_len(nSub), function(id) {
      .obs <- if (times == "uniform") {
        seq_len(nObs) * 0.25
      } else {
        sort(stats::runif(nObs, 0, nObs * 0.25))
      }
      .dose <- seq(0, nObs * 0.25 - 1, by = 24)
      .d <- data.frame(
        id = id,
        time = c(.dose, .obs),
        amt = c(rep(100, length(.dose)), rep(0, nObs)),
        evid = c(rep(1, length(.dose)), rep(0, nObs))
      )
      .d[order(.d$time, -.d$evid), ]
    })
  )
}

.worker <- function(out) {
  suppressMessages(library(rxode2))
  setRxThreads(1L)
  .res <- lapply(seq_len(nrow(.cells)), function(i) {
    .c <- .cells[i, ]
    set.seed(94)
    .ev <- .events(.c$nSub, .c$nObs, .c$times)
    .par <- data.frame(
      e1 = stats::rnorm(.c$nSub, 0, 0.3),
      e2 = stats::rnorm(.c$nSub, 0, 0.3)
    )
    .m <- rxode2(.model(.c$ncmt))
    .solve <- function() {
      rxSolve(.m, .par, .ev, cores = 1L, addDosing = FALSE)
    }
    .cp <- .solve()$cp
    gc()
    .t <- vapply(
      1:5,
      function(r) {
        system.time(
          for (j in seq_len(.c$nSolve)) {
            .solve()
          }
        )[["elapsed"]]
      },
      0
    )
    list(time = stats::median(.t), cp = .cp)
  })
  saveRDS(
    list(res = .res, path = getNamespaceInfo("rxode2lincmt", "path")),
    out
  )
}

.main <- function(args) {
  .rounds <- 5L
  .isRounds <- startsWith(args, "rounds=")
  if (any(.isRounds)) {
    .rounds <- as.integer(sub("rounds=", "", args[.isRounds]))
  }
  .libs <- args[!.isRounds]
  .names <- sub("=.*", "", .libs)
  .libs <- normalizePath(sub("^[^=]*=", "", .libs), winslash = "/")
  names(.libs) <- .names
  .script <- sub(
    "^--file=",
    "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)
  )
  .base <- .libPaths()
  .runs <- list()
  for (.round in seq_len(.rounds)) {
    # alternate the order so that drift in the machine's speed cancels
    .order <- if (.round %% 2L) .names else rev(.names)
    for (.n in .order) {
      .out <- tempfile(fileext = ".rds")
      Sys.setenv(
        R_LIBS = paste(c(.libs[[.n]], .base), collapse = .Platform$path.sep),
        LINCMT_BENCH_OUT = .out
      )
      .status <- system2(
        file.path(R.home("bin"), "Rscript"),
        shQuote(.script)
      )
      stopifnot(.status == 0L)
      .r <- readRDS(.out)
      stopifnot(
        normalizePath(dirname(.r$path), winslash = "/") == .libs[[.n]]
      )
      .runs[[.n]][[.round]] <- .r$res
      cat("round", .round, .n, "done\n")
    }
  }

  .time <- function(n, i) {
    vapply(.runs[[n]], function(r) r[[i]]$time, 0)
  }
  .last <- .names[length(.names)]
  cat("\n", R.version.string, " ", R.version$platform, "\n\n", sep = "")
  cat("Median over rounds of the paired wall time ratios of", .last, "\n\n")
  .tab <- .cells[c("ncmt", "times", "nSub", "nObs")]
  for (.n in .names[-length(.names)]) {
    .tab[[paste0("vs_", .n)]] <- vapply(
      seq_len(nrow(.cells)),
      function(i) {
        round(stats::median(.time(.last, i) / .time(.n, i)), 2)
      },
      0
    )
  }
  .tab$seconds <- vapply(
    seq_len(nrow(.cells)),
    function(i) stats::median(.time(.last, i)),
    0
  )
  print(.tab, row.names = FALSE)
  cat("\nLargest relative concentration difference from", .last, "\n\n")
  for (.n in .names[-length(.names)]) {
    .d <- max(vapply(
      seq_len(nrow(.cells)),
      function(i) {
        .a <- .runs[[.n]][[1L]][[i]]$cp
        .b <- .runs[[.last]][[1L]][[i]]$cp
        stopifnot(length(.a) == length(.b), all(is.finite(.b)))
        max(abs(.a - .b) / pmax(abs(.b), 1e-290))
      },
      0
    ))
    cat(.n, format(.d, digits = 3), "\n")
  }
}

if (nzchar(Sys.getenv("LINCMT_BENCH_OUT"))) {
  .worker(Sys.getenv("LINCMT_BENCH_OUT"))
} else {
  .main(.args)
}
