// Arms rxode2's hook and runs linCmtAdjObs on the tape of every solved subject (test-adjObsHost.R)
#include <Rcpp.h>
#include <rxode2ptr.h>
extern "C" {
iniRxode2ptr
}
// the struct of src/linCmtAdjApi.h; the layout is compared before the first call
typedef struct {
  int ncmt, oral, trans;
  const double *th;
  int nLane;
  const int *lane;
  int nObs;
  const int *obsRow;
  int (*seed)(void *ctx, const double *g, double *wH, double *wA);
  void *ctx;
  double *H;
  double *p;
  int why;
  const double *laneVal;
} linCmtAdjObsArgs;
typedef struct {
  int ncmt, oral, trans;
  const double *th;
  int nLane;
  const int *lane;
  int nObs;
  const int *obsRow;
  int nW;
  const double *w;
  double *out;
  int why;
  const double *laneVal;
  int order;
} linCmtThirdArgs;
typedef int (*third_f)(rx_solving_options_ind *, linCmtThirdArgs *);
typedef int (*obs_f)(rx_solving_options_ind *, linCmtAdjObsArgs *);
static obs_f obs = NULL;
static std::vector<double> th, val, g, H, p;
static std::vector<int> lane;
static int why = -1, ncmt = 1, oral = 0;
static int seed(void *ctx, const double *gIn, double *wH, double *wA) {
  const int nObs = *(int*)ctx;
  g.assign(gIn, gIn + (size_t)nObs * lane.size());
  for (int o = 0; o < nObs; ++o) wH[o] = 1.0;
  for (size_t i = 0; i < g.size(); ++i) wA[i] = 0.0;
  return 1;
}
static int cb(rx_solving_options_ind *ind, int id, void *ctx) {
  std::vector<int> row;
  for (int at = 0; at < getIndNallTimes(ind); ++at)
    if (getIndEvid(ind, getIndIx(ind, at)) == 0) row.push_back(at);
  int nObs = (int)row.size();
  const int m = (int)lane.size();
  H.assign(m * m, NA_REAL); p.assign(m, NA_REAL);
  linCmtAdjObsArgs a = linCmtAdjObsArgs();
  a.ncmt = ncmt; a.oral = oral; a.trans = 1; a.th = th.data(); a.nLane = m; a.lane = lane.data();
  a.laneVal = val.data(); a.nObs = nObs; a.obsRow = row.data();
  a.seed = seed; a.ctx = &nObs; a.H = H.data(); a.p = p.data();
  obs(ind, &a);
  why = a.why;
  return 0;
}
// [[Rcpp::export]]
void adjHostArm(SEXP ptrs, int ncmt_, int oral_, std::vector<double> th_, std::vector<int> lane_,
                std::vector<double> val_) {
  iniRxodePtrs0(ptrs);
  obs = (obs_f) R_GetCCallable("rxode2lincmt", "linCmtAdjObs");
  ncmt = ncmt_; oral = oral_; th = th_; lane = lane_; val = val_; why = -1;
  rxode2LinCmtAdjArm(cb, NULL);
}
// [[Rcpp::export]]
Rcpp::List adjHostDisarm() {
  rxode2LinCmtAdjArm(NULL, NULL);
  return Rcpp::List::create(Rcpp::_["why"] = why, Rcpp::_["g"] = g, Rcpp::_["H"] = H);
}
// linCmtThird() for the sum of the concentrations over the observations, all orders
static third_f third = NULL;
static std::vector<double> sums;
static int cb3(rx_solving_options_ind *ind, int id, void *ctx) {
  std::vector<int> row;
  for (int at = 0; at < getIndNallTimes(ind); ++at)
    if (getIndEvid(ind, getIndIx(ind, at)) == 0) row.push_back(at);
  const int m = (int)lane.size();
  const std::vector<double> w(row.size(), 1.0);
  sums.assign(1 + m + m * (m + 1) / 2 + m * (m + 1) * (m + 2) / 6, NA_REAL);
  linCmtThirdArgs a = linCmtThirdArgs();
  a.ncmt = ncmt; a.oral = oral; a.trans = 1; a.th = th.data(); a.nLane = m; a.lane = lane.data();
  a.laneVal = val.data(); a.nObs = (int)row.size(); a.obsRow = row.data();
  a.nW = 1; a.w = w.data(); a.out = sums.data(); a.order = 3;
  third(ind, &a);
  why = a.why;
  // the second order alone gives the same numbers
  std::vector<double> two(1 + m + m * (m + 1) / 2);
  a.order = 2; a.out = two.data();
  third(ind, &a);
  if (a.why != why) why = -2;
  for (size_t i = 0; why == 0 && i < two.size(); ++i)
    if (std::fabs(two[i] - sums[i]) > 1e-10 * (std::fabs(sums[i]) + 1e-6)) why = -3;
  return 0;
}
// [[Rcpp::export]]
void thirdHostArm(SEXP ptrs, int ncmt_, int oral_, std::vector<double> th_, std::vector<int> lane_,
                  std::vector<double> val_) {
  iniRxodePtrs0(ptrs);
  third = (third_f) R_GetCCallable("rxode2lincmt", "linCmtThird");
  ncmt = ncmt_; oral = oral_; th = th_; lane = lane_; val = val_; why = -1;
  rxode2LinCmtAdjArm(cb3, NULL);
}
// the layout number of the entry, and the one of the struct above
// [[Rcpp::export]]
std::vector<int> thirdHostLayout() {
  typedef int (*layout_f)(void);
  return {((layout_f) R_GetCCallable("rxode2lincmt", "linCmtThirdLayout"))(), 2000 + (int)sizeof(linCmtThirdArgs)};
}
// [[Rcpp::export]]
Rcpp::List thirdHostDisarm() {
  rxode2LinCmtAdjArm(NULL, NULL);
  return Rcpp::List::create(Rcpp::_["why"] = why, Rcpp::_["S"] = sums);
}
