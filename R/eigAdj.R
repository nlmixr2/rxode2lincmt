# Test hook of the FOCEi contractions (src/linCmtAdjObs.h), one observation of the central amount per record: g, H and p
# of the two runs, then the same from the second-order forward lanes (g0, H0, p0).  wH: [rec]; wA: [lane][rec]
.lcAdjObs <- function(ncmt, oral, trans, th, lane, rec, wH, wA) {
  .r <- .Call(
    `_rxode2lincmt_lcAdjObs`,
    as.integer(ncmt),
    as.integer(oral),
    as.integer(trans),
    as.double(th),
    as.integer(lane),
    matrix(as.double(rec), nrow = NROW(rec)),
    as.double(wH),
    as.double(wA)
  )
  stats::setNames(.r, c("g", "H", "p", "g0", "H0", "p0"))
}

# Test hook of the weighted sums to the third order (src/linCmtThird.h), one observation of the concentration
# per record, w: [rec][sum]; returns [value, first, second (i >= j), third (i >= j >= k)][sum]
.lcThird <- function(ncmt, oral, th, lane, rec, w) {
  .Call(
    `_rxode2lincmt_lcThird`,
    as.integer(ncmt),
    as.integer(oral),
    as.double(th),
    as.integer(lane),
    matrix(as.double(rec), nrow = NROW(rec)),
    matrix(as.double(w), nrow = NROW(rec))
  )
}

# Test hook of the FOCEi contractions with estimated dose parameters (src/linCmtAdjDose.h): lane >= 7 is
# 7 + 4 * cmt + kind (0 f, 1 alag, 2 rate, 3 dur) with the value in val; ev: matrix with the columns at type
# cmt amt rate on; dt: [step]
.lcAdjObsDose <- function(ncmt, oral, trans, th, lane, val, ev, dt, wH, wA) {
  .r <- .Call(
    `_rxode2lincmt_lcAdjObsDose`,
    as.integer(ncmt),
    as.integer(oral),
    as.integer(trans),
    as.double(th),
    as.integer(lane),
    as.double(val),
    matrix(as.double(ev), nrow = NROW(ev)),
    as.double(dt),
    as.double(wH),
    as.double(wA)
  )
  stats::setNames(.r, c("g", "H", "p", "y"))
}

# The same for linCmtThird (src/linCmtThird.h), w: [step, sum].  Per sum the value, then the derivatives [i],
# [i >= j] and (order 3) [i >= j >= k] in the lanes; NULL when refused
.lcThirdDose <- function(ncmt, oral, th, lane, val, ev, dt, w, order = 3L) {
  .Call(
    `_rxode2lincmt_lcThirdDose`,
    as.integer(ncmt),
    as.integer(oral),
    as.double(th),
    as.integer(lane),
    as.double(val),
    matrix(as.double(ev), nrow = NROW(ev)),
    as.double(dt),
    matrix(as.double(w), ncol = NCOL(w)),
    as.integer(order)
  )
}
