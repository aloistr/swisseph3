/* ut_swephlib.c - unit tests: frames, precession, nutation, coordinate
 * transformations of swephlib.c (Claude, 13-dec-2026) */
#include "utest.h"
/* a position vector with speed, not on an axis */
static const double xin[6] = { 0.6, -0.7, 0.38, 0.0012, 0.0021, -0.0007 };
static void copy6(double *x, const double *y)
{
  memcpy(x, y, 6 * sizeof(double));
}
void ut_group_swephlib_frames(swe_ctx *ctx)
{
  int i, k;
  char s[128];
  double x[6], y[6], v[6], nutlo[2], dpre, deps, eps;
  static const int32 flags[3] = { 0, SEFLG_JPLHOR, SEFLG_JPLHOR_APPROX };
  for (i = 0; i < UT_NDATES; i++) {
    double t = ut_dates[i];
    for (k = 0; k < 3; k++) {
      snprintf(s, sizeof(s), "epsiln t=%.1f f=%d", t, flags[k]);
      ut_d(s, swi_epsiln(ctx, t, flags[k]));
      /* SEFLG_JPLHOR needs the dpsi/deps file of a JPL ephemeris; without it
       * plaus_iflag() (sweph.c) removes the flag, so it is not tested here */
      if (flags[k] != SEFLG_JPLHOR) {
        snprintf(s, sizeof(s), "nutation t=%.1f f=%d", t, flags[k]);
        swi_nutation(ctx, t, flags[k], nutlo);
        ut_v(s, nutlo, 2);
      }
      copy6(x, xin);
      swi_precess(ctx, x, t, flags[k], J2000_TO_J);
      snprintf(s, sizeof(s), "precess J2000->J t=%.1f f=%d", t, flags[k]);
      ut_v(s, x, 3);
      swi_precess(ctx, x, t, flags[k], J_TO_J2000);
      snprintf(s, sizeof(s), "precess back t=%.1f f=%d", t, flags[k]);
      ut_v(s, x, 3);
      copy6(x, xin);
      swi_bias(ctx, x, t, flags[k], FALSE);
      snprintf(s, sizeof(s), "bias t=%.1f f=%d", t, flags[k]);
      ut_v(s, x, 6);
      swi_bias(ctx, x, t, flags[k], TRUE);
      snprintf(s, sizeof(s), "bias back t=%.1f f=%d", t, flags[k]);
      ut_v(s, x, 6);
    }
    swi_ldp_peps(t, &dpre, &deps);
    snprintf(s, sizeof(s), "ldp_peps dpre t=%.1f", t);
    ut_d(s, dpre);
    snprintf(s, sizeof(s), "ldp_peps deps t=%.1f", t);
    ut_d(s, deps);
    copy6(x, xin);
    swi_FK4_FK5(x, t);
    snprintf(s, sizeof(s), "FK4_FK5 t=%.1f", t);
    ut_v(s, x, 6);
  }
  for (k = 0; k < 2; k++) {
    copy6(x, xin);
    swi_icrs2fk5(x, k == 0 ? 0 : SEFLG_SPEED, FALSE);
    snprintf(s, sizeof(s), "icrs2fk5 f=%d", k);
    /* without SEFLG_SPEED, swi_icrs2fk5() copies 3 uninitialised speed
     * values into x[3..5] (finding 13-dec-26): only positions */
    ut_v(s, x, k == 0 ? 3 : 6);
    swi_icrs2fk5(x, k == 0 ? 0 : SEFLG_SPEED, TRUE);
    snprintf(s, sizeof(s), "icrs2fk5 back f=%d", k);
    ut_v(s, x, k == 0 ? 3 : 6);
  }
  /* coordinate transformations (on a copy: the functions take no const) */
  copy6(v, xin);
  for (i = 0; i < 4; i++) {
    eps = (i * 13.7 - 9.1) * DEGTORAD;
    swi_coortrf(v, x, eps);
    snprintf(s, sizeof(s), "coortrf eps=%d", i);
    ut_v(s, x, 3);
    swi_coortrf2(v, x, sin(eps), cos(eps));
    snprintf(s, sizeof(s), "coortrf2 eps=%d", i);
    ut_v(s, x, 3);
  }
  swi_cartpol(v, y);
  ut_v("cartpol", y, 3);
  swi_polcart(y, x);
  ut_v("polcart", x, 3);
  swi_cartpol_sp(v, y);
  ut_v("cartpol_sp", y, 6);
  swi_polcart_sp(y, x);
  ut_v("polcart_sp", x, 6);
  swi_cross_prod(v, v + 3, x);
  ut_v("cross_prod", x, 3);
  ut_d("dot_prod_unit", swi_dot_prod_unit(v, v + 3));
  for (i = -3; i <= 3; i++) {
    snprintf(s, sizeof(s), "mod2PI %d", i);
    ut_d(s, swi_mod2PI(i * 4.1));
  }
}
