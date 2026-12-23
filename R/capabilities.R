#' What the installed rxode2lincmt kernel supports, for hosts that cannot tell from its entry points
#'
#' * `"doseSens"`: `linCmtB(which1 = -16)` gives the sensitivity to every modeled `alag()` and to the logarithm of
#'   every modeled `f()`, `rate()` and `dur()` of a linear compartment (listed only with an rxode2 that tells the
#'   `f()` and the interval of a dosing record).
#'
#' @return character vector of capability names
#' @examples
#' .linCmtCapabilities()
#' @export
#' @keywords internal
.linCmtCapabilities <- function() {
  if (.Call(`_rxode2lincmt_hasDoseRec`)) "doseSens" else character(0)
}
