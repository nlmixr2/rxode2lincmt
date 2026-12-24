# Removed: the memo of exponentials that 'rxode2' could switch

An 'rxode2' made for the earlier kernels still exports
`linCmtDeltaMemo()`, which calls this. The kernel has no such memo.

## Usage

``` r
.linCmtDeltaMemo(on = -1L)
```

## Arguments

- on:

  ignored

## Value

none, called for its error
