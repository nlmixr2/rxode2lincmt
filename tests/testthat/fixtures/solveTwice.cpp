// No Rcpp::depends(rxode2): its plugin loads RcppParallel and with it TBB (test-no-tbb.R); .twSkip() gives the path
#include <Rcpp.h>
#include <R_ext/Rdynload.h>
#include <rxode2parse.h>
#include <rxode2ptr.h>
extern "C" { iniRxode2ptr }
using namespace Rcpp;
// [[Rcpp::export]]
SEXP lcTwiceIni(SEXP p) { return iniRxodePtrs0(p); }
// Subject 0 of the solve set up by rxSolve_(setupOnly = 1), solved once per row of `par` (the values of the parameters
// `where`), as a fit does: per solve the records (evid, time, outputs).
// [[Rcpp::export]]
List lcTwiceSolve(CharacterVector trans, NumericMatrix par, IntegerVector where, int nlhs) {
  const char *lib = CHAR(STRING_ELT(trans, 0));
  auto fn = [&](int i) { return R_GetCCallable(lib, CHAR(STRING_ELT(trans, i))); };
  t_dydt dydt = (t_dydt)fn(3); t_calc_lhs lhsf = (t_calc_lhs)fn(5); t_update_inis inis = (t_update_inis)fn(8);
  t_dydt_lsoda_dum lso = (t_dydt_lsoda_dum)fn(9); t_jdum_lsoda jl = (t_jdum_lsoda)fn(10);
  t_dydt_liblsoda lls = (t_dydt_liblsoda)fn(13);
  int jt = strcmp(CHAR(STRING_ELT(trans, 1)), "fulluser") == 0 ? 1 : 2;
  rx_solve *rx = getRxSolve_();
  rx_solving_options *op = getSolvingOptions(rx);
  rx_solving_options_ind *ind = getSolvingOptionsInd(rx, 0);
  const int n = getIndNallTimes(ind);
  List out(par.nrow());
  for (int k = 0; k < par.nrow(); ++k) {
    for (int i = 0; i < where.size(); ++i) setIndParPtr(ind, where[i], par(k, i));
    setIndSolve(ind, -1);
    iniSubjectE(0, 1, ind, op, rx, inis);
    ind_solve(rx, 0, lls, lso, jl, dydt, inis, jt);
    iniSubjectE(0, 1, ind, op, rx, inis);
    NumericMatrix z(getIndNallTimes(ind), nlhs + 2);
    for (int j = 0; j < getIndNallTimes(ind); ++j) {
      setIndIdx(ind, j);
      const int r = getIndIx(ind, j);
      const double t = getTime(r, ind);
      lhsf(0, t, getOpIndSolve(op, ind, j), getIndLhs(ind));
      z(j, 0) = getIndEvid(ind, r); z(j, 1) = t;
      for (int c = 0; c < nlhs; ++c) z(j, c + 2) = getIndLhs(ind)[c];
    }
    out[k] = z;
  }
  return out;
}
