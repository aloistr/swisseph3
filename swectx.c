/*
  swectx.c	Example of the context API (since 3.01.00), chapter 20 of the
		programmer's manual: the Moon for an observer in Zurich
		(tropical) and one in Delhi (sidereal, Lahiri), each with its
		own context. Programs without contexts need no change.

  Build: make swectx
*/
#include <stdio.h>
#include "swephexp.h"
int main(void)
{
  double tjd_ut, xz[6], xd[6];
  char serr[AS_MAXCH];
  int day;
  swe_ctx *zurich = swe_ctx_new();
  swe_ctx *delhi = swe_ctx_new();
  if (zurich == NULL || delhi == NULL)
    return 1;
  swe_ctx_set_ephe_path(zurich, NULL);
  swe_ctx_set_topo(zurich, 8.55, 47.37, 400);
  swe_ctx_set_ephe_path(delhi, NULL);
  swe_ctx_set_topo(delhi, 77.21, 28.61, 216);
  swe_ctx_set_sid_mode(delhi, SE_SIDM_LAHIRI, 0, 0);
  for (day = 1; day <= 3; day++) {
    tjd_ut = swe_julday(2027, 1, day, 0, SE_GREG_CAL);
    if (swe_ctx_calc_ut(zurich, tjd_ut, SE_MOON, SEFLG_SPEED | SEFLG_TOPOCTR, xz, serr) < 0)
      printf("error: %s\n", serr);
    if (swe_ctx_calc_ut(delhi, tjd_ut, SE_MOON, SEFLG_SPEED | SEFLG_TOPOCTR | SEFLG_SIDEREAL, xd, serr) < 0)
      printf("error: %s\n", serr);
    printf("%d Jan 2027: Zurich %11.7f, Delhi %11.7f\n", day, xz[0], xd[0]);
  }
  swe_ctx_free(zurich);
  swe_ctx_free(delhi);
  return 0;
}
