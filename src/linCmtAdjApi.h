#ifndef __LINCMTADJAPI_H__
#define __LINCMTADJAPI_H__
/* The public entry of the costate sweep of one subject (registered with R_RegisterCCallable as "linCmtAdjSweep",
 * next to "linCmtAdjTape" and "linCmtAdjTapeRows").  Plain C: rxode2 declares the same struct.
 *
 * The sweep reads the subject's tape (linCmtAdjTape(ind, 1) before the solve), rebuilds the record sequence of the
 * eigenbasis kernel from it (the bolus dose entering each interval is the tape's amounts on entry minus the
 * amounts the previous row ended with) and sweeps nSet seed sets backwards.  Per set it returns the derivative of
 *   S = sum_o sum_a [ w_oa y_oa + sum_e w_oae d y_oa / d slot(lane e) ]
 * (y_oa: amount a after the tape row of observation o) with respect to
 *   pbar [set][slot]: every PK slot (theta layout p1 v1 [p2 p3 [p4 p5]] [ka]), the lanes included,
 *   rbar [set][tape row][7] (tapeIdx: the record of each tape row): the inputs of each row: dose entering the
 *     row's interval (per unit amount), lag,
 *     infusion start, infusion stop, central rate rc, depot rate rd (both 0 on a row with no rate on),
 *     steady-state stop time.
 * The slots are one set for the whole subject (no time-varying PK parameters).  Refused (why 4): a depot
 * steady-state infusion next to a central rate. */
#ifdef __cplusplus
extern "C" {
#endif
typedef struct {
  int ncmt, oral, trans;   /* model: compartments, depot (0/1), linCmt trans */
  const double *th;        /* slots, theta layout, 2 * ncmt + oral values */
  int nLane;               /* tangent lanes: slots that carry an eta (0..7) */
  const int *lane;         /* slot index of each lane (0-based, theta layout) */
  int nSet, nObs;          /* seed sets, observations */
  const int *obsRow;       /* record index (ind idx) of each observation; repeats add; a record that is not on the
                              tape (never solved: the first record only restores) has nothing to seed and is skipped */
  const double *seed;      /* [set][obs][amount][1 + nLane]: weight on the amount (depot first when oral), then on
                              its sensitivity along each lane */
  double *pbar;            /* out, nSet * (2 * ncmt + oral) */
  double *rbar;            /* out, nSet * nTape * 7, or NULL */
  int *tapeIdx;            /* out, nTape record indices of the tape rows (rbar rows), or NULL */
  int nTape;               /* out: tape rows used (set also when the call is refused) */
  int why;                 /* 0 ok; 1 bad arguments; 2 a row with a dose in more than one compartment; 3 no tape;
                              4 an event or dose the sweep does not follow */
} linCmtAdjArgs;

/* The FOCEi contractions of one subject ("linCmtAdjObs"), over the same tape: the central amount's
 * slot derivatives g go to the caller's seed(), which fills the weights, and one backward sweep gives
 *   H[s][r] = sum_o wH[o] d2A(o)/ds dr   and   p[r] = sum_o sum_s wA[o][s] d2A(o)/ds dr   (s, r: lanes). */
typedef struct {
  int ncmt, oral, trans;
  const double *th;
  int nLane;               /* 1..7 */
  const int *lane;
  int nObs;
  const int *obsRow;       /* in record order */
  /* g [obs][nLane] in; wH [obs] and wA [obs][nLane] out (zero on entry); 0 stops the call (why 5) */
  int (*seed)(void *ctx, const double *g, double *wH, double *wA);
  void *ctx;
  double *H;               /* out, nLane * nLane */
  double *p;               /* out, nLane */
  int why;                 /* as in linCmtAdjArgs; 6: the dosing records do not give the amounts of the solve */
  /* Lanes >= 7 are dose parameters: 7 + 4 * compartment (depot first) + 0 f(), 1 alag(), 2 rate(), 3 dur(), behind the
   * slots; laneVal [nLane]: their values (slots: not read).  Not read without such a lane. */
  const double *laneVal;
} linCmtAdjObsArgs;
/* What a caller of "linCmtAdjObs" compares, before its first call, with the value of the entry "linCmtAdjObsLayout"
 * (int (void)): the struct is declared on both sides.  Raise the version when a field changes its meaning or place.
 * The tape rows have no public layout: a caller reads their number only. */
#define LINCMT_ADJ_OBS_VERSION 1
#define LINCMT_ADJ_OBS_LAYOUT (LINCMT_ADJ_OBS_VERSION * 1000 + (int)sizeof(linCmtAdjObsArgs))
#ifdef __cplusplus
}
#endif
#endif
