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

test_that("the pointer table carries the layout version", {
  # rxode2's generated code reads the first member of the individual's linCmtBind; a consumer
  # checks the version where it needs that layout, never at load (rxode2lincmtPtrs.h)
  .v <- attr(.rxode2lincmtPtr(), "layoutVersion")
  expect_type(.v, "integer")
  expect_length(.v, 1L)
  expect_gte(.v, 1L)
})

test_that("the removed memo switch of an older rxode2 gives a readable error", {
  expect_error(.linCmtDeltaMemo(1L), "update 'rxode2'")
})
