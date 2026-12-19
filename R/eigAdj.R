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
    matrix(as.double(rec), ncol = 8),
    as.integer(nSet),
    as.double(seed)
  )
  stats::setNames(.r, c("pbar", "rbar", "ref", "S"))
}
