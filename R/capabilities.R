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
#' * `"adjSteadyStateDose"`: ... also beside an estimated `f()`, `alag()`, `rate()` or `dur()`.
#' * `"adjEvents"`: the adjoint tape and sweep take reset, replace and multiply records and doses into any
#'   compartment.
#' * `"adjApplied"`: the sweep scales a record by the `f()` the solve applied, multiply records included (the first
#'   kernels with `"adjEvents"` applied a multiply record without it, so the gradient was silently wrong).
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
    "adjSteadyStateDose",
    "adjEvents",
    "adjApplied",
    if (.Call(`_rxode2lincmt_hasIndOn`)) "compOff",
    c("doseSens", "doseDirs")[seq_len(.Call(`_rxode2lincmt_hasDoseRec`))]
  )
}
