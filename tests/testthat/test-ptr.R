test_that("the lincmt pointer table keeps its released order", {
  .p <- .rxode2lincmtPtr()
  .frozen <- c(
    "linCmtA",
    "linCmtB",
    "ensureLinCmtA",
    "ensureLinCmtB",
    "linCmtBindFree",
    "linCmtScaleInitPar",
    "linCmtScaleInitN",
    "linCmtZeroJac",
    "linCmtFreeInd"
  )
  expect_gte(length(.p), length(.frozen))
  expect_identical(names(.p)[seq_along(.frozen)], .frozen)
  expect_true(all(vapply(.p, typeof, character(1)) == "externalptr"))
  expect_true(all(.Call(`_rxode2lincmt_ptrNonNull`)))
})

test_that("the capability level is one integer and keeps its released value", {
  .cap <- .rxode2lincmtCapability()
  expect_type(.cap, "integer")
  expect_length(.cap, 1L)
  # rxode2 refuses a build below the level it needs (RXLC_CAPABILITY_NEEDED in
  # rxode2's src/rxode2lincmtLink.h).  Raising this is a deliberate act: add a
  # row for the new level to the table in rxode2lincmtPtrs.h and move rxode2's
  # needed level with it; never lower it.
  expect_identical(.cap, 1L)
})

test_that("the capability level is the header's, with a row for every level", {
  .hdr <- system.file("include", "rxode2lincmtPtrs.h", package = "rxode2lincmt")
  expect_true(nzchar(.hdr))
  .txt <- readLines(.hdr, warn = FALSE)
  .def <- sub(
    "^#define RXLC_CAPABILITY[[:space:]]+([0-9]+).*$",
    "\\1",
    grep("^#define RXLC_CAPABILITY ", .txt, value = TRUE)
  )
  expect_identical(.def, as.character(.rxode2lincmtCapability()))
  # the table under the "level  what a consumer may rely on" heading, to the
  # end of the comment: "      1    per-origin ..."
  .head <- grep("^[[:space:]]+level[[:space:]]+what a consumer may rely on", .txt)
  expect_length(.head, 1L)
  .after <- .txt[-seq_len(.head)]
  .end <- grep("*/", .after, fixed = TRUE)
  expect_gte(length(.end), 1L)
  .table <- .after[seq_len(.end[1L] - 1L)]
  .rows <- sub(
    "^[[:space:]]+([0-9]+)[[:space:]]{2,}.*$",
    "\\1",
    grep("^[[:space:]]+[0-9]+[[:space:]]{2,}[^ ]", .table, value = TRUE)
  )
  # levels 1 to the exported one, each once; 0 is a build without the function
  expect_identical(.rows, as.character(seq_len(.rxode2lincmtCapability())))
})
