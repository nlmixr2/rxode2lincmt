#' What the installed rxode2lincmt kernel supports, for hosts that cannot tell from its entry points
#'
#' * `"compOff"`: a turned-off depot or central compartment is held empty, in the solve and every derivative
#'   (listed only with an rxode2 that was built to tell which compartments are off).
#' * `"doseSens"`: `linCmtB(which1 = -16)` gives the sensitivity to every modeled `alag()` and to the logarithm of
#'   every modeled `f()`, `rate()` and `dur()` of a linear compartment (listed only with an rxode2 that tells the
#'   `f()` and the interval of a dosing record and numbers the solves).
#' * `"doseDirs"`: the same when the derivative of a dose parameter differs between the doses (a covariate or an
#'   occasion on `alag()`, an additive term).  On each record `linCmtB(which1 = -37)` with `which2 = -1 - ((4 * c +
#'   kind) * 16 + a)` gives, as the value, d parameter / d direction `a` (`kind` 0 `f()`, 1 `alag()`, 2 `rate()`,
#'   3 `dur()` of linear compartment `c`); `which1 = -16` with `which2 = (16 + a) * 8 + out` then reads direction
#'   `a`.  At most 16 directions; every modeled dose parameter has to be given.
#' * `"doseCov"`: these directions also where a covariate changes between a dosing record and the arrival or the stop
#'   of its dose (listed only with an rxode2 that gives the derivatives where it reads the dose parameters).
#'
#' @return character vector of capability names
#' @examples
#' .linCmtCapabilities()
#' @export
#' @keywords internal
.linCmtCapabilities <- function() {
  c(
    if (.Call(`_rxode2lincmt_hasIndOn`)) "compOff",
    c("doseSens", "doseDirs", "doseCov")[seq_len(.Call(`_rxode2lincmt_hasDoseRec`))]
  )
}
