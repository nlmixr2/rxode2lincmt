# Register the host table from rxode2

rxode2 calls this from its `.onLoad()` with the struct offsets and host
functions described in `inst/include/rxode2lincmtHost.h`. Nothing is
validated; values are copied with bounds limits only. It also reads
rxode2's own pointer table (`rxode2::.rxode2ptrs()`) for the accessors
rxode2 appended there after this host table was fixed; an rxode2 without
them leaves linCmt on its fallbacks.

## Usage

``` r
.rxode2lincmtIniHost(host)
```

## Arguments

- host:

  list built by rxode2 (offsets followed by external pointers)

## Value

`NULL`, invisibly
