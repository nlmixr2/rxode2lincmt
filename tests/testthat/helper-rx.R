# An exported function of rxode2, looked up by name: `rxode2::` in a test makes R CMD check --as-cran warn about an
# undeclared package, and this package cannot suggest rxode2 (a cycle).  Skip first where rxode2 is not installed.
.rx <- function(name) getExportedValue("rxode2", name)
