test_that("the host field list keeps its released order", {
  .frozen <- c(
    "rx_subjects",
    "rx_op",
    "rx_ndiff",
    "rx_sensType",
    "rx_linCmtScale",
    "rx_linCmtSensPhi",
    "rx_linCmtSuspect",
    "rx_linCmtForwardMax",
    "op_neq",
    "op_inits",
    "op_numLin",
    "op_linOffset",
    "op_linCmtLagMask",
    "op_linCmtOriginMask",
    "ind_cmt",
    "ind_doSS",
    "ind_idose",
    "ind_idx",
    "ind_InfusionRate",
    "ind_ix",
    "ind_ndoses",
    "ind__rxFlag",
    "ind_solvedIdx",
    "ind_tout",
    "ind_tprior",
    "ind_neqOverride",
    "ind_solve",
    "ind_evid",
    "ind_extraDoseEvid",
    "ind_dose",
    "ind_extraDoseDose",
    "ind_linCmtSave",
    "ind_linCmtAlast",
    "ind_linSS",
    "ind_linSSbolusCmt",
    "ind_linSStau",
    "ind_linSSvar",
    "ind_linH",
    "ind_linCmtHparIndex",
    "ind_linCmtH",
    "ind_linCmtHV",
    "ind_linCmtRateHist",
    "ind_linCmtRateHistCap",
    "ind_linCmtRateHistW",
    "ind_linCmtCarryT",
    "ind_linCmtCarryTlast",
    "ind_linCmtCarryPrevTheta",
    "ind_linCmtCarryVarying",
    "ind_linCmtBind",
    "ind_linCmtOrigin",
    "ind_linCmtOriginSeeded",
    "ind_linCmtOriginOut",
    "ind_linCmtOriginOutSeeded",
    "ind_linCmtOriginIdx",
    "ind_linCmtOriginSS",
    "ind_linCmtOriginHist",
    "ind_linCmtOriginHistCap",
    "ind_linCmtOriginHistW",
    "ind_on",
    "ind_all_times",
    "ind_extraDoseTime"
  )
  .nm <- .rxode2lincmtHostFieldNames()
  # exactly the released 0.1.0 list: a row appended after a release breaks
  # compiling the released rxode2 against this header (#37)
  expect_identical(.nm, .frozen)
  expect_length(.rxode2lincmtHostInfo()$offsets, 3L + length(.nm))
})

test_that("before registration every offset is unset and no host function is bound", {
  skip_if("rxode2" %in% loadedNamespaces())
  .info <- .rxode2lincmtHostInfo()
  expect_true(all(.info$offsets == -1L))
  expect_named(.info$fns, c("getTime", "rxThreadSlot", "getRxSolve"))
  expect_false(any(.info$fns))
  # without rxode2's carry accessors the carry is the fixed array
  expect_identical(.linCmtCarryMaxPairs(), 8L)
  expect_error(
    .linCmtCarryLiveTest(0L, 1, 0, matrix(1, 1, 7), 1L, 0L, 1L, -5L, 0L),
    "not linked"
  )
})

test_that("rxode2's thread-slot accessor is read from its pointer table only when the table has it", {
  .set <- function(p) .Call(`_rxode2lincmt_iniRxode2Ptrs`, p)
  .has <- function() .Call(`_rxode2lincmt_hasIndSolveThread`)
  .before <- if ("rxode2" %in% loadedNamespaces()) {
    get(".rxode2ptrs", envir = asNamespace("rxode2"))()
  } else {
    NULL
  }
  on.exit(.set(.before))
  # no rxode2, or one whose table predates slot 117 (rxode2 5.1.8 has 117 slots)
  .set(NULL)
  expect_false(.has())
  .ptr <- .rxode2lincmtPtr()[[1]]
  .set(rep(list(.ptr), 117L))
  expect_false(.has())
  # an rxode2 that appended it
  .set(rep(list(.ptr), 118L))
  expect_true(.has())
  .set(NULL)
  expect_false(.has())
})

test_that("rxode2's carry accessors are bound only when its pointer table has all three (#37)", {
  .set <- function(p) .Call(`_rxode2lincmt_iniRxode2Ptrs`, p)
  .has <- function() .Call(`_rxode2lincmt_hasCarryAccessors`)
  .before <- if ("rxode2" %in% loadedNamespaces()) {
    get(".rxode2ptrs", envir = asNamespace("rxode2"))()
  } else {
    NULL
  }
  on.exit(.set(.before))
  .ptr <- .rxode2lincmtPtr()[[1]]
  .set(NULL)
  expect_false(.has())
  # slots 118-120; any of them missing keeps the fixed array
  for (.n in 118:120) {
    .set(rep(list(.ptr), .n))
    expect_false(.has())
  }
  # each of slots 118-120 (R indices 119-121) missing alone
  for (.i in 119:121) {
    .p <- rep(list(.ptr), 121L)
    .p[.i] <- list(NULL)
    .set(.p)
    expect_false(.has())
    expect_identical(.linCmtCarryMaxPairs(), 8L)
  }
  .set(rep(list(.ptr), 121L))
  expect_true(.has())
  expect_identical(.linCmtCarryMaxPairs(), .Machine$integer.max)
  .set(NULL)
  expect_false(.has())
  expect_identical(.linCmtCarryMaxPairs(), 8L)
})

test_that("rxode2's initial-amounts accessor is bound only when its pointer table has slot 121 (#26)", {
  .set <- function(p) .Call(`_rxode2lincmt_iniRxode2Ptrs`, p)
  .has <- function() .Call(`_rxode2lincmt_hasLinCmtIni`)
  .before <- if ("rxode2" %in% loadedNamespaces()) {
    get(".rxode2ptrs", envir = asNamespace("rxode2"))()
  } else {
    NULL
  }
  on.exit(.set(.before))
  .ptr <- .rxode2lincmtPtr()[[1]]
  .set(NULL)
  expect_false(.has())
  .set(rep(list(.ptr), 121L))
  expect_false(.has())
  .p <- rep(list(.ptr), 122L)
  .p[122L] <- list(NULL)
  .set(.p)
  expect_false(.has())
  .set(rep(list(.ptr), 122L))
  expect_true(.has())
  .set(NULL)
  expect_false(.has())
})
