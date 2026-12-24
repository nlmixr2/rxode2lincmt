# Read (and optionally reset) the linCmt() row counters

Read (and optionally reset) the linCmt() row counters

## Usage

``` r
.linCmtSeqStats(reset = FALSE)
```

## Arguments

- reset:

  logical; when TRUE zero the counters after reading

## Value

named integer vector: seqFullRows (gradient rows through the kernel),
valueCompute (value executions that solved the row), valueRestore (value
executions that restored an already-solved row), memoHit (value
executions short-circuited by the last-row memo), valueLite
(already-solved value re-executions served by the thin fx-plus-scaling
path with the Jacobian restore skipped), dualRows (gradient rows that
took one multi-direction pass)
