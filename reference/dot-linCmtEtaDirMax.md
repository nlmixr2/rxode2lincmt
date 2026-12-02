# Most directions the eta-space carry (`linCmtB(which1 = -30 .. -39)`) takes

A model with more than 16 directions sets its stride with
`which1 = -39`; an rxode2lincmt without this function has only the fixed
stride of 16.

## Usage

``` r
.linCmtEtaDirMax()
```

## Value

integer, the largest stride `which1 = -39` accepts
