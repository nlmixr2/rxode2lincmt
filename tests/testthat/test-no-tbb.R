# Loading TBB (RcppParallel's library) is what CRAN's gcc-UBSAN check reports,
# so neither loading this package nor reverse-mode AD may load it.  Two tests:
#
# - a fresh R process loads the package and makes a reverse-mode call, and at
#   each step RcppParallel is not loaded and libtbb is not mapped;
# - the test process, which other tests may have polluted, checks that the call
#   adds neither, and skips when either was there before it.

# The arguments of a reverse-mode linCmtModelDouble() call (three compartments
# with a depot), given the length of its carried amounts
.noTbbCallArgs <- function(nAlast) {
  .a <- numeric(nAlast)
  .a[1:4] <- c(50, 20, 5, 2)
  list(0.7, 1.0, 20, 2.0, 40, 0.5, 60, 1.1, .a, rep(0, 4), 3L, 1L, 1L, TRUE, 0L, 0, 0, 0, 0L, 0L, 31L, 0.001)
}

.noTbbMapped <- function() any(grepl("libtbb", readLines("/proc/self/maps"), fixed = TRUE))

test_that("a fresh process neither loads this package nor makes a reverse-mode call with TBB", {
  skip_if_not(file.exists("/proc/self/maps"), "/proc/self/maps is not available")
  .rscript <- file.path(R.home("bin"), "Rscript")
  skip_if_not(file.exists(.rscript), "Rscript is not available")
  # Under load_all() the fresh process loads the same source tree with pkgload
  # (no recompiling), not the installed copy
  .ns <- asNamespace("rxode2lincmt")
  if (exists(".__DEVTOOLS__", envir = .ns, inherits = FALSE)) {
    .load <- "invisible(pkgload::load_all(argv[[1L]], compile = FALSE, helpers = FALSE, quiet = TRUE))"
    .where <- getNamespaceInfo(.ns, "path")
  } else {
    .load <- "invisible(loadNamespace('rxode2lincmt', lib.loc = argv[[1L]]))"
    .where <- dirname(find.package("rxode2lincmt"))
  }
  .args <- tempfile(fileext = ".rds")
  .script <- tempfile(fileext = ".R")
  saveRDS(.noTbbCallArgs(.lcNalast(3L, 1L, TRUE)), .args)
  writeLines(
    c(
      "argv <- commandArgs(TRUE)",
      "stage <- function(what) {",
      "  maps <- readLines('/proc/self/maps')",
      "  ns <- 'RcppParallel' %in% loadedNamespaces()",
      "  tbb <- any(grepl('libtbb', maps, fixed = TRUE))",
      "  cat(sprintf('%s ns=%s tbb=%s\\n', what, ns, tbb))",
      "}",
      "stage('start')",
      .load,
      "stage('loaded')",
      "r <- do.call(rxode2lincmt::linCmtModelDouble, readRDS(argv[[2L]]))",
      "stopifnot(all(is.finite(r$J)))",
      "stage('called')"
    ),
    .script
  )
  .out <- suppressWarnings(system2(
    .rscript,
    c("--vanilla", .script, .where, .args),
    stdout = TRUE,
    stderr = TRUE,
    env = paste0("R_LIBS=", paste(.libPaths(), collapse = .Platform$path.sep))
  ))
  .info <- paste(.out, collapse = "\n")
  expect_null(attr(.out, "status"), info = .info)
  # Only the stage lines: stderr (e.g. a deferred warning) is merged into .out
  expect_identical(
    grep("^(start|loaded|called) ns=", .out, value = TRUE),
    c("start ns=FALSE tbb=FALSE", "loaded ns=FALSE tbb=FALSE", "called ns=FALSE tbb=FALSE"),
    info = .info
  )
})

test_that("reverse-mode gradients add neither RcppParallel nor libtbb to this process", {
  skip_if_not(file.exists("/proc/self/maps"), "/proc/self/maps is not available")
  .nsBefore <- "RcppParallel" %in% loadedNamespaces()
  .mapBefore <- .noTbbMapped()
  skip_if(
    .nsBefore || .mapBefore,
    "RcppParallel or libtbb was already in this process before the call, so the call cannot be shown to add it"
  )
  .r <- do.call(linCmtModelDouble, .noTbbCallArgs(.lcNalast(3L, 1L, TRUE)))
  expect_true(all(is.finite(.r$J)))
  expect_false("RcppParallel" %in% loadedNamespaces())
  expect_false(.noTbbMapped())
})
