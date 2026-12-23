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

#' What this build offers rxode2
#'
#' An integer that rises whenever rxode2 starts to rely on something an older
#' rxode2lincmt lacks (the per-origin initial amounts, for instance); see
#' `inst/include/rxode2lincmtPtrs.h` for what each level adds.  rxode2 records
#' it when it links to this package and refuses to solve a `linCmt()` model
#' with a lower level than it needs, naming the rxode2lincmt version to install.
#' A build that predates the number has no such function, which rxode2 reads as
#' level 0.
#'
#' @return a single integer
#' @export
#' @keywords internal
#' @examples
#' .rxode2lincmtCapability()
.rxode2lincmtCapability <- function() {
  .Call(`_rxode2lincmt_capability`)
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
