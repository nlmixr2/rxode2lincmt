#' External pointers to the linear compartment entry points
#'
#' rxode2 reads this list from its `.onLoad()` and calls the linear
#' compartment kernels through it; see `inst/include/rxode2lincmtPtrs.h` for
#' the consumer contract.  The list is append-only and its order is fixed.
#'
#' @return named list of external pointers
#' @export
#' @keywords internal
#' @examples
#' names(.rxode2lincmtPtr())
.rxode2lincmtPtr <- function() {
  .Call(`_rxode2lincmt_ptr`)
}

#' Register the host table from rxode2
#'
#' rxode2 calls this from its `.onLoad()` with the struct offsets and host
#' functions described in `inst/include/rxode2lincmtHost.h`.  Nothing is
#' validated; values are copied with bounds limits only.  It also reads
#' rxode2's own pointer table (`rxode2::.rxode2ptrs()`) for the accessors
#' rxode2 appended there after this host table was fixed; an rxode2 without
#' them leaves linCmt on its fallbacks.
#'
#' @param host list built by rxode2 (offsets followed by external pointers)
#' @return `NULL`, invisibly
#' @export
#' @keywords internal
.rxode2lincmtIniHost <- function(host) {
  .Call(`_rxode2lincmt_iniHost`, host)
  .ptrs <- tryCatch(
    get(".rxode2ptrs", envir = asNamespace("rxode2"))(),
    error = function(e) NULL
  )
  invisible(.Call(`_rxode2lincmt_iniRxode2Ptrs`, .ptrs))
}

#' Inspect the registered host table
#'
#' Test hook: the struct offsets currently held (-1 before registration) and
#' whether each host function has been bound.
#'
#' @return list with `offsets` (integer) and `fns` (named logical)
#' @export
#' @keywords internal
#' @examples
#' .rxode2lincmtHostInfo()$fns
.rxode2lincmtHostInfo <- function() {
  .Call(`_rxode2lincmt_hostInfo`)
}

#' Host table field names
#'
#' Test hook: the `struct_field` names of the offset table in wire order.
#'
#' @return character vector
#' @export
#' @keywords internal
#' @examples
#' head(.rxode2lincmtHostFieldNames())
.rxode2lincmtHostFieldNames <- function() {
  .Call(`_rxode2lincmt_hostFieldNames`)
}

#' Removed: the memo of exponentials that 'rxode2' could switch
#'
#' An 'rxode2' made for the earlier kernels still exports
#' `linCmtDeltaMemo()`, which calls this.  The kernel has no such memo.
#'
#' @param on ignored
#' @return none, called for its error
#' @keywords internal
#' @export
.linCmtDeltaMemo <- function(on = -1L) {
  stop(
    "linCmtDeltaMemo() has no effect with this 'rxode2lincmt': the memo is gone; update 'rxode2'",
    call. = FALSE
  )
}
