/* ut_swecl.c - unit tests: eclipse and occultation searches, rise, set
 * and transits of swecl.c (Claude, 13-dec-2026) */
#include "utest.h"
#include <time.h>
#include <stdlib.h>
/* with the environment variable UT_TIMING set: time per search to stderr */
static double now(void)
{
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + ts.tv_nsec * 1e-9;
}
static void timing(const char *what, double t0)
{
  if (getenv("UT_TIMING") != NULL)
    fprintf(stderr, "%8.3f s  %s\n", now() - t0, what);
}
static const double starts[4] = { 2086302.5, 2378496.5, 2451545.0, 2460676.5 };
/* writable: lun_eclipse_how_body() writes geopos[0] = geopos[0] (swecl.c) */
static double places[4][3] = {
  { 8.55, 47.38, 400 }, { 31.24, 30.04, 23 }, { 151.21, -33.87, 40 }, { -149.9, 61.22, 30 }
};
static void print_ret(const char *pre, long rc, const char *serr, const double *tret, int ntret, const double *attr, int nattr)
{
  char s[200];
  snprintf(s, sizeof(s), "%s rc", pre);
  ut_i(s, rc);
  if (serr != NULL && *serr != '\0') {
    snprintf(s, sizeof(s), "%s serr", pre);
    ut_s(s, serr);
  }
  if (tret != NULL) {
    snprintf(s, sizeof(s), "%s tret", pre);
    ut_v(s, tret, ntret);
  }
  if (attr != NULL) {
    snprintf(s, sizeof(s), "%s attr", pre);
    ut_v(s, attr, nattr);
  }
}
void ut_group_swecl_eclipse(swe_ctx *ctx)
{
  int is, it, ib, ip, ipl;
  long rc;
  char s[200], serr[AS_MAXCH], star[AS_MAXCH];
  double tret[10], attr[20], geopos[10];
  static const int32 soltypes[7] = { 0, SE_ECL_TOTAL, SE_ECL_ANNULAR, SE_ECL_PARTIAL, SE_ECL_ANNULAR_TOTAL, SE_ECL_CENTRAL, SE_ECL_NONCENTRAL };
  static const int32 luntypes[4] = { 0, SE_ECL_TOTAL, SE_ECL_PARTIAL, SE_ECL_PENUMBRAL };
  static const int32 occpl[4] = { SE_VENUS, SE_MARS, SE_JUPITER, SE_SATURN };
  static const char *occstars[3] = { "Regulus", "Aldebaran", "Spica" };
  for (is = 0; is < 4; is++) {
    for (ib = 0; ib < 2; ib++) {
      /* solar eclipses, global, by type; where and how at the maximum */
      for (it = 0; it < 7; it++) {
        memset(tret, 0, sizeof(tret));
        *serr = '\0';
        rc = swe_ctx_sol_eclipse_when_glob(ctx, starts[is], SEFLG_SWIEPH, soltypes[it], tret, ib, serr);
        snprintf(s, sizeof(s), "sol_glob t=%.1f type=%d back=%d", starts[is], soltypes[it], ib);
        print_ret(s, rc, serr, tret, 10, NULL, 0);
        if (rc > 0 && it < 2) {
          memset(geopos, 0, sizeof(geopos));
          memset(attr, 0, sizeof(attr));
          rc = swe_ctx_sol_eclipse_where(ctx, tret[0], SEFLG_SWIEPH, geopos, attr, serr);
          snprintf(s, sizeof(s), "sol_where t=%.1f type=%d back=%d", starts[is], soltypes[it], ib);
          print_ret(s, rc, serr, geopos, 2, attr, 11);
          memset(attr, 0, sizeof(attr));
          rc = swe_ctx_sol_eclipse_how(ctx, tret[0], SEFLG_SWIEPH, places[0], attr, serr);
          snprintf(s, sizeof(s), "sol_how t=%.1f type=%d back=%d", starts[is], soltypes[it], ib);
          print_ret(s, rc, serr, NULL, 0, attr, 11);
        }
      }
      /* solar eclipses, local */
      for (ip = 0; ip < 4; ip++) {
        memset(tret, 0, sizeof(tret));
        memset(attr, 0, sizeof(attr));
        *serr = '\0';
        rc = swe_ctx_sol_eclipse_when_loc(ctx, starts[is], SEFLG_SWIEPH, places[ip], tret, attr, ib, serr);
        snprintf(s, sizeof(s), "sol_loc t=%.1f place=%d back=%d", starts[is], ip, ib);
        print_ret(s, rc, serr, tret, 7, attr, 11);
      }
      /* lunar eclipses, global by type; how; local */
      for (it = 0; it < 4; it++) {
        memset(tret, 0, sizeof(tret));
        *serr = '\0';
        rc = swe_ctx_lun_eclipse_when(ctx, starts[is], SEFLG_SWIEPH, luntypes[it], tret, ib, serr);
        snprintf(s, sizeof(s), "lun_glob t=%.1f type=%d back=%d", starts[is], luntypes[it], ib);
        print_ret(s, rc, serr, tret, 8, NULL, 0);
        if (rc > 0 && it == 0) {
          memset(attr, 0, sizeof(attr));
          rc = swe_ctx_lun_eclipse_how(ctx, tret[0], SEFLG_SWIEPH, places[0], attr, serr);
          snprintf(s, sizeof(s), "lun_how t=%.1f back=%d", starts[is], ib);
          print_ret(s, rc, serr, NULL, 0, attr, 11);
        }
      }
      for (ip = 0; ip < 4; ip += 2) {
        memset(tret, 0, sizeof(tret));
        memset(attr, 0, sizeof(attr));
        *serr = '\0';
        rc = swe_ctx_lun_eclipse_when_loc(ctx, starts[is], SEFLG_SWIEPH, places[ip], tret, attr, ib, serr);
        snprintf(s, sizeof(s), "lun_loc t=%.1f place=%d back=%d", starts[is], ip, ib);
        print_ret(s, rc, serr, tret, 10, attr, 11);
      }
    }
    /* occultations by the Moon (forward), planets and stars */
    for (ipl = 0; ipl < 7; ipl++) {
      int pl = (ipl < 4) ? occpl[ipl] : 0;
      char *sn = NULL;
      int32 one;
      if (ipl >= 4) {
        strcpy(star, occstars[ipl - 4]);
        sn = star;
      }
      for (one = 0; one <= SE_ECL_ONE_TRY; one += SE_ECL_ONE_TRY) {
        memset(tret, 0, sizeof(tret));
        *serr = '\0';
        double t0 = now();
        /* SE_ECL_ONE_TRY belongs into backward (swecl.c), not into ifltype as the
         * manual 8.x says; in ifltype it is an impossible type: search to the
         * end of the ephemeris (finding 13-dec-26) */
        rc = swe_ctx_lun_occult_when_glob(ctx, starts[is], pl, sn, SEFLG_SWIEPH, 0, tret, one, serr);
        snprintf(s, sizeof(s), "occ_glob t=%.1f body=%d one_try=%d", starts[is], ipl, one != 0);
        timing(s, t0);
        print_ret(s, rc, serr, tret, 10, NULL, 0);
        if (rc > 0 && one == 0) {
          memset(geopos, 0, sizeof(geopos));
          memset(attr, 0, sizeof(attr));
          rc = swe_ctx_lun_occult_where(ctx, tret[0], pl, sn, SEFLG_SWIEPH, geopos, attr, serr);
          snprintf(s, sizeof(s), "occ_where t=%.1f body=%d", starts[is], ipl);
          print_ret(s, rc, serr, geopos, 2, attr, 8);
        }
      }
      if (is >= 2) {
        memset(tret, 0, sizeof(tret));
        memset(attr, 0, sizeof(attr));
        *serr = '\0';
        double t0 = now();
        rc = swe_ctx_lun_occult_when_loc(ctx, starts[is], pl, sn, SEFLG_SWIEPH, places[0], tret, attr, 0, serr);
        snprintf(s, sizeof(s), "occ_loc t=%.1f body=%d", starts[is], ipl);
        timing(s, t0);
        print_ret(s, rc, serr, tret, 7, attr, 8);
      }
    }
  }
}
void ut_group_swecl_rise(swe_ctx *ctx)
{
  int ib, ip, ir, iv, ih;
  long rc;
  char s[200], serr[AS_MAXCH], star[AS_MAXCH];
  double tret[10], geo[3];
  static const int32 bodies[8] = { SE_SUN, SE_MOON, SE_MERCURY, SE_VENUS, SE_MARS, SE_JUPITER, -1, -2 };
  static const char *stars[2] = { "Sirius", "Aldebaran" };
  static const double lats[7] = { 0, 47.38, 60.2, 66.0, 70.1, -35.3, 78.2 };
  static const int32 rsmi[4] = { SE_CALC_RISE, SE_CALC_SET, SE_CALC_MTRANSIT, SE_CALC_ITRANSIT };
  static const int32 variants[6] = { 0, SE_BIT_DISC_BOTTOM, SE_BIT_NO_REFRACTION, SE_BIT_FIXED_DISC_SIZE, SE_BIT_FORCE_SLOW_METHOD, SE_BIT_DISC_CENTER | SE_BIT_NO_REFRACTION };
  static const double horhgt[3] = { -1.0, 0.5, 2.0 };
  double tjd = 2460676.5 + 3.3;
  for (ib = 0; ib < 8; ib++) {
    int32 ipl = bodies[ib] >= 0 ? bodies[ib] : 0;
    for (ip = 0; ip < 7; ip++) {
      geo[0] = 8.55 + ip * 17.3;
      geo[1] = lats[ip];
      geo[2] = 100 * ip;
      for (ir = 0; ir < 4; ir++) {
        for (iv = 0; iv < 6; iv++) {
          if (ir >= 2 && iv > 0)
            continue;
          char *sn = NULL;
          if (bodies[ib] < 0) {
            strcpy(star, stars[-bodies[ib] - 1]);
            sn = star;
          }
          memset(tret, 0, sizeof(tret));
          *serr = '\0';
          rc = swe_ctx_rise_trans(ctx, tjd, ipl, sn, SEFLG_SWIEPH, rsmi[ir] | variants[iv], geo, 1013.25, 15, tret, serr);
          snprintf(s, sizeof(s), "rise body=%d lat=%.2f rsmi=%d var=%d", ib, lats[ip], rsmi[ir], variants[iv]);
          print_ret(s, rc, serr, tret, 1, NULL, 0);
        }
        if (ir < 2) {
          for (ih = 0; ih < 3; ih++) {
            char *sn = NULL;
            if (bodies[ib] < 0) {
              strcpy(star, stars[-bodies[ib] - 1]);
              sn = star;
            }
            memset(tret, 0, sizeof(tret));
            *serr = '\0';
            rc = swe_ctx_rise_trans_true_hor(ctx, tjd, ipl, sn, SEFLG_SWIEPH, rsmi[ir], geo, 1013.25, 15, horhgt[ih], tret, serr);
            snprintf(s, sizeof(s), "true_hor body=%d lat=%.2f rsmi=%d hor=%.1f", ib, lats[ip], rsmi[ir], horhgt[ih]);
            print_ret(s, rc, serr, tret, 1, NULL, 0);
          }
        }
      }
      /* civil twilight, Sun only */
      if (ib == 0) {
        for (ir = 0; ir < 2; ir++) {
          memset(tret, 0, sizeof(tret));
          *serr = '\0';
          rc = swe_ctx_rise_trans(ctx, tjd, SE_SUN, NULL, SEFLG_SWIEPH, rsmi[ir] | SE_BIT_CIVIL_TWILIGHT, geo, 1013.25, 15, tret, serr);
          snprintf(s, sizeof(s), "twilight lat=%.2f rsmi=%d", lats[ip], rsmi[ir]);
          print_ret(s, rc, serr, tret, 1, NULL, 0);
        }
      }
    }
  }
}
