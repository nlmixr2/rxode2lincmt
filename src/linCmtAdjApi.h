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
                              dose the sweep does not follow (a steady state that stopped before it was one, or one
                              beside a dose parameter);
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
/* Weighted sums of the concentration of one subject, S_l = sum_o w[l][o] C(o), and their derivatives in the lanes'
 * slots (and dose parameters) to the third order ("linCmtThird"), over the same tape: out[l] holds the value, the first
 * derivatives [i], the second [i >= j] and the third [i >= j >= k], 1 + N + N(N+1)/2 + N(N+1)(N+2)/6 numbers,
 * N = nLane. */
typedef struct {
  int ncmt, oral, trans;   /* trans 1 only */
  const double *th;
  int nLane;               /* 1..7 */
  const int *lane;
  int nObs;
  const int *obsRow;       /* in record order */
  int nW;
  const double *w;         /* [l][obs] */
  double *out;             /* [l][.] */
  int why;                 /* 0 ok; 1 bad arguments (also a lane twice); 3 no tape; 4 an event or dose the run does not
                              follow; 6 the dosing records do not give the amounts of the solve (looked at with dose
                              lanes only: th must be that of the whole solve), or no series here: two rates of the
                              disposition, or one of them and k21 or k31 with peripheral amounts in use, within 1 % of
                              each other; a rate that is complex or not above 0; a dur() of 0 among the lanes; an
                              estimated f() of 0 on a fixed rate or a modeled dur() (4 for these at a steady state);
                              a result that is not finite;
                              7 an observation with a weight at the time (to rounding) of a dose, a start or a stop that
                              moves with a dose lane: the derivatives jump there, and which side the record order takes
                              is not that of a model of ODEs */
  /* dose parameters as lanes behind the slots, as in linCmtAdjObsArgs; at most 15 lanes with them */
  const double *laneVal;
  int order;               /* 3, or 2: out has no third derivatives (sums of single observations are then cheap) */
} linCmtThirdArgs;
/* as LINCMT_ADJ_OBS_LAYOUT, for "linCmtThird" (entry "linCmtThirdLayout") */
#define LINCMT_THIRD_VERSION 2  // 2: laneVal, the dose lanes; order
#define LINCMT_THIRD_LAYOUT (LINCMT_THIRD_VERSION * 1000 + (int)sizeof(linCmtThirdArgs))
#ifdef __cplusplus
}
#endif
#endif
