#' What the installed rxode2lincmt kernel supports, for hosts that cannot tell from its entry points
#'
#' The costate-sweep entry points exist since the first version of the sweep; later fixes change what a host may
#' ask of them without adding an entry point.  A host that needs one of them asks here.
#'
#' * `"etaOrder1"`: the direction carry takes the first-order selector (`which1 = -29`): the model declares it reads
#'   no second-order carry value, so a first-order pass is run.
#' * `"sameTimeObs"`: an observation at the time of a dose record (or at an infusion stop), with no tape row of its
#'   own, is seeded on the last row at or before it.
#' * `"adjSteadyState"`: the adjoint tape has rows for closed-form steady-state doses (`ss = 1`, `ss = 2`).
#' * `"adjSteadyStateLag"`: ... also for one whose dose follows after a fixed lag (`alag()` on an `ss` record).
#' * `"adjEvents"`: the adjoint tape and sweep take reset, replace and multiply records and doses into any
#'   compartment.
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
  c(
    "etaOrder1",
    "sameTimeObs",
    "adjSteadyState",
    "adjSteadyStateLag",
    "adjEvents",
    if (.Call(`_rxode2lincmt_hasDoseRec`)) "doseSens"
  )
}
