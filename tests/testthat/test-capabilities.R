test_that("the kernel reports the capabilities hosts gate on", {
  expect_true(all(
    c("etaOrder1", "sameTimeObs", "adjSteadyState", "adjSteadyStateLag", "adjEvents", "adjApplied") %in%
      .linCmtCapabilities()
  ))
  # the capability named etaOrder1 is the first-order selector, which the stride query sits next to
  expect_true(is.function(.linCmtEtaDirMax))
})
