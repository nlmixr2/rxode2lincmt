# Helpers for the capability tests (test-ptr.R, test-host.R)

# The define and the levels of the table in rxode2lincmtPtrs.h: the rows under
# the "level  what a consumer may rely on" heading, to the end of the comment
.capabilityHeader <- function() {
  .hdr <- system.file("include", "rxode2lincmtPtrs.h", package = "rxode2lincmt")
  testthat::expect_true(nzchar(.hdr))
  .txt <- readLines(.hdr, warn = FALSE)
  .def <- sub(
    "^#define RXLC_CAPABILITY[[:space:]]+([0-9]+).*$",
    "\\1",
    grep("^#define RXLC_CAPABILITY ", .txt, value = TRUE)
  )
  .head <- grep("^[[:space:]]+level[[:space:]]+what a consumer may rely on", .txt)
  testthat::expect_length(.head, 1L)
  .after <- .txt[-seq_len(.head)]
  .end <- grep("*/", .after, fixed = TRUE)
  testthat::expect_gte(length(.end), 1L)
  .table <- .after[seq_len(.end[1L] - 1L)]
  # a row's number ends within the "level" column; a wrapped description line
  # that starts with a number is indented past it
  .levelEnd <- regexpr("level", .txt[.head], fixed = TRUE) + 4L
  .rows <- grep("^[[:space:]]+[0-9]+[[:space:]]{2,}[^ ]", .table, value = TRUE)
  .num <- regmatches(.rows, regexpr("^[[:space:]]+[0-9]+", .rows))
  .rows <- sub("^[[:space:]]+", "", .num[nchar(.num) <= .levelEnd])
  list(define = .def, levels = as.integer(.rows))
}

# The slots of rxode2's pointer table that the receiver asks for, from a run on
# an empty table; the accessors it held are put back
.rxode2PtrSlotsAsked <- function() {
  .set <- function(p) .Call(`_rxode2lincmt_iniRxode2Ptrs`, p)
  .before <- if ("rxode2" %in% loadedNamespaces()) {
    get(".rxode2ptrs", envir = asNamespace("rxode2"))()
  } else {
    NULL
  }
  on.exit(.set(.before))
  .set(NULL)
  .Call(`_rxode2lincmt_rxode2PtrSlotsAsked`)
}

# The text of the C function `name` in `code`, comments removed, braces matched
# from its first `{`
.cFunctionBody <- function(code, name) {
  code <- gsub("(?s)/\\*.*?\\*/", "", code, perl = TRUE)
  code <- gsub("//[^\n]*", "", code, perl = TRUE)
  .start <- regexpr(paste0("\\b", name, "\\([^)]*\\)[[:space:]]*\\{"), code)
  testthat::expect_gt(.start, 0L)
  .chars <- strsplit(substring(code, .start), "")[[1L]]
  .depth <- 0L
  for (.i in seq_along(.chars)) {
    if (.chars[.i] == "{") {
      .depth <- .depth + 1L
    } else if (.chars[.i] == "}") {
      .depth <- .depth - 1L
      if (.depth == 0L) {
        return(paste(.chars[seq_len(.i)], collapse = ""))
      }
    }
  }
  testthat::fail(paste("no closing brace for", name))
  ""
}
