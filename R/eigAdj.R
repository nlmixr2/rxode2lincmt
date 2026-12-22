# Test hook of the eigenbasis adjoint (src/linCmtAdj.h): the slot bars of nSet seed sets against the forward lanes.
# th: the slots in the theta layout (p1 v1 [p2 p3 [p4 p5]] [ka]); lane: 0-based theta indices of the slots that
# carry an eta; rec: matrix with the columns dt rd rc ss tau tinf amt cmt [carry]; seed: [set][rec][amount][1 + lane]
.lcAdjEig <- function(ncmt, oral, trans, th, lane, rec, nSet, seed) {
  .r <- .Call(
    `_rxode2lincmt_lcAdjEig`,
    as.integer(ncmt),
    as.integer(oral),
    as.integer(trans),
    as.double(th),
    as.integer(lane),
    matrix(as.double(rec), nrow = NROW(rec)),
    as.integer(nSet),
    as.double(seed)
  )
  stats::setNames(.r, c("pbar", "rbar", "ref", "S"))
}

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
