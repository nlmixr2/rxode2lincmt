#ifndef __LINCMTADJAPI_H__
#define __LINCMTADJAPI_H__
#ifdef __cplusplus
extern "C" {
#endif
/* The FOCEi contractions of one subject (registered with R_RegisterCCallable as "linCmtAdjObs", next
 * to "linCmtAdjTape" and "linCmtAdjTapeRows").  Plain C: the caller declares the same struct.  The sweep reads the
 * subject's tape (linCmtAdjTape(ind, 1) before the solve); the bolus dose entering an interval is the tape's amounts on
 * entry minus the amounts the previous row ended with.  The slots are one set for the whole subject.  The central
 * amount's slot derivatives g go to the caller's seed(), which fills the weights, and one backward sweep gives
 *   H[s][r] = sum_o wH[o] d2A(o)/ds dr   and   p[r] = sum_o sum_s wA[o][s] d2A(o)/ds dr   (s, r: lanes). */
typedef struct {
  int ncmt, oral, trans;   /* model: compartments, depot (0/1), linCmt trans */
  const double *th;        /* slots, theta layout, 2 * ncmt + oral values */
  int nLane;               /* slots that carry an eta (1..7) */
  const int *lane;         /* slot index of each lane (0-based, theta layout) */
  int nObs;
  const int *obsRow;       /* in record order */
  /* g [obs][nLane] in; wH [obs] and wA [obs][nLane] out (zero on entry); 0 stops the call (why 5) */
  int (*seed)(void *ctx, const double *g, double *wH, double *wA);
  void *ctx;
  double *H;               /* out, nLane * nLane */
  double *p;               /* out, nLane */
  /* The initial amounts (cmt(0), also after a reset) are constants here: a caller whose cmt(0) depends on an
   * estimated parameter does not get that part of the derivative and must not use this entry (nlmixr2est does not). */
  int why;                 /* 0 ok; 1 bad arguments; 2 a dose in more than one compartment; 3 no tape; 4 an event or
                              dose the sweep does not follow (a steady-state dose with a lag, or one that rxode2
                              iterates without a closed form);
                              5 seed(); 6 the dosing records do not give the amounts of the solve.
                              4 also: complex rates (no real eigenbasis) and any result that would not be finite */
  /* Lanes >= 7 are dose parameters: 7 + 4 * compartment (depot first) + 0 f(), 1 alag(), 2 rate(), 3 dur(), behind the
   * slots; laneVal [nLane]: their values (slots: not read).  Not read without such a lane. */
  const double *laneVal;
} linCmtAdjObsArgs;
/* What a caller of "linCmtAdjObs" compares, before its first call, with the value of the entry "linCmtAdjObsLayout"
 * (int (void)): the struct is declared on both sides.  Raise the version when a field changes its meaning or place.
 * The tape rows have no public layout: a caller reads their number only. */
#define LINCMT_ADJ_OBS_VERSION 2  // 2: laneVal, the dose lanes
#define LINCMT_ADJ_OBS_LAYOUT (LINCMT_ADJ_OBS_VERSION * 1000 + (int)sizeof(linCmtAdjObsArgs))
#ifdef __cplusplus
}
#endif
#endif
