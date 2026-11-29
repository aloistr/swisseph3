#include "testsuite_facade.h"

TESTSUITE(23,"Contacts of eclipses and occultations, eclipse types")

// Added 2026-11-27. Self-checks of contact times, as time offsets in seconds.
// 23.1 lunar eclipses: at the contacts, the magnitudes of swe_lun_eclipse_how()
// are 0 (penumbral, partial) or 1 (total); the magnitude is extrapolated
// linearly from 2 points inside the phase, 30 s apart.
// 23.2, 23.3 local solar eclipses and occultations of stars: at the contacts
// the distance between the topocentric centres is r_sun + r_moon (1st, 4th
// contact) or |r_sun - 0.99916 r_moon| (2nd, 3rd contact), with the radii of
// swecl.c (diameters 1392000 km and 3476.3 km; the factor 0.99916 for the
// 2nd and 3rd contact as in eclipse_when_loc(), occult_when_loc()); a star has
// radius 0 (and SE gives its 1st contact = 2nd, 4th = 3rd). Only contacts that
// are flagged visible.
// 23.4 eclipse types: the type returned is one of the types wanted.
// 23.5 places near the transition annular/total: the 2nd and 3rd contacts of
// swe_sol_eclipse_when_loc() mixed the full and the reduced lunar radius until
// 20220d9 (durations -2.3 s instead of 3 s); now plausible (checked).
// 23.6 the same in swe_lun_occult_when_loc() near the limit of an occultation
// (fixed in 20220d9).
// 23.7 moonrise and moonset of swe_lun_eclipse_when_loc() are those of the
// lower limb (not said in the function description).
// 23.8 swe_sol_eclipse_when_loc() left tret[5], tret[6] untouched if there was
// no sunrise or sunset during the eclipse (fixed in 5e23d60; checked).
// Tolerances in tolerances.c (suite 23).

#define AU_M 149597870700.0

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_topo(0, 0, 0);
  }

static double lun_magn(double tjd_ut, int k) {
  double attr[20];
  swe_lun_eclipse_how(tjd_ut, SEFLG_SWIEPH, NULL, attr, serr);
  return attr[k];
}

// time (s, relative to t) at which attr[k] reaches target, extrapolated from
// t + dir * 30 s and t + dir * 60 s (inside the phase)
static double lun_contact_dsec(double t, int k, int dir, double target) {
  double d = 30.0 / 86400, t1 = t + dir * d, t2 = t + dir * 2 * d;
  double a1 = lun_magn(t1, k), a2 = lun_magn(t2, k);
  double t0 = t1 + (target - a1) / ((a2 - a1) / (t2 - t1));
  return (t0 - t) * 86400;
}

static double *g_geopos;
static const char *g_star;   // NULL: the Sun
static double g_fac;         // factor of the lunar radius
static int g_inner;          // 2nd, 3rd contact

// distance of the topocentric centres minus the contact distance (degrees)
static double contact_f(double t) {
  double xb[6], xm[6];
  swe_set_topo(g_geopos[0], g_geopos[1], g_geopos[2]);
  int iflag = SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_TOPOCTR | SEFLG_XYZ;
  if (g_star != NULL) {
    char s[AS_MAXCH];
    strcpy(s, g_star);
    swe_fixstar_ut(s, t, iflag, xb, serr);
  } else {
    swe_calc_ut(t, SE_SUN, iflag, xb, serr);
  }
  swe_calc_ut(t, SE_MOON, iflag, xm, serr);
  double db = sqrt(xb[0] * xb[0] + xb[1] * xb[1] + xb[2] * xb[2]);
  double dm = sqrt(xm[0] * xm[0] + xm[1] * xm[1] + xm[2] * xm[2]);
  double d = acos((xb[0] * xm[0] + xb[1] * xm[1] + xb[2] * xm[2]) / db / dm) * RADTODEG;
  double rb = (g_star != NULL) ? 0 : asin(1392000000.0 / 2 / AU_M / db) * RADTODEG;
  double rm = asin(3476300.0 / 2 / AU_M / dm) * RADTODEG * g_fac;
  return g_inner ? d - fabs(rb - rm) : d - (rb + rm);
}

// time (s, relative to t) of the zero of contact_f near t
static double contact_dsec(double t, int inner) {
  double h = 1.0 / 86400;
  g_inner = inner;
  g_fac = inner ? 0.99916 : 1;
  double f0 = contact_f(t), fp = contact_f(t + h), fm = contact_f(t - h);
  return -f0 / ((fp - fm) / (2 * h)) * 86400;
}

TESTCASE(1,"swe_lun_eclipse_when( ): contacts = magnitude 0 or 1 of swe_lun_eclipse_how( )") {
  double tret[10];
  int rc = swe_lun_eclipse_when(GET_D(jd), SEFLG_SWIEPH, GET_I(ifltype), tret, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_DD(tret, 8);
  if (rc <= 0) return;
  double lc_dsec;
  // penumbral phase: penumbral magnitude 0
  lc_dsec = lun_contact_dsec(tret[6], 1, 1, 0);
  CHECK_EQUALS_D(lc_dsec, 0.0);
  lc_dsec = lun_contact_dsec(tret[7], 1, -1, 0);
  CHECK_EQUALS_D(lc_dsec, 0.0);
  // partial phase: umbral magnitude 0
  if (tret[2] > 0) {
    lc_dsec = lun_contact_dsec(tret[2], 0, 1, 0);
    CHECK_EQUALS_D(lc_dsec, 0.0);
    lc_dsec = lun_contact_dsec(tret[3], 0, -1, 0);
    CHECK_EQUALS_D(lc_dsec, 0.0);
  }
  // totality: umbral magnitude 1
  if (tret[4] > 0) {
    lc_dsec = lun_contact_dsec(tret[4], 0, 1, 1);
    CHECK_EQUALS_D(lc_dsec, 0.0);
    lc_dsec = lun_contact_dsec(tret[5], 0, -1, 1);
    CHECK_EQUALS_D(lc_dsec, 0.0);
  }
  }

TESTCASE(2,"swe_sol_eclipse_when_loc( ): visible contacts, distance of the centres") {
  double geopos[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  double tret[10], attr[20];
  int rc = swe_sol_eclipse_when_loc(GET_D(jd), SEFLG_SWIEPH, geopos, tret, attr, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_DD(tret, 5);
  if (rc <= 0) return;
  g_geopos = geopos;
  g_star = NULL;
  double ct_dsec;
  if (rc & SE_ECL_1ST_VISIBLE) { ct_dsec = contact_dsec(tret[1], 0); CHECK_EQUALS_D(ct_dsec, 0.0); }
  if (rc & SE_ECL_2ND_VISIBLE) { ct_dsec = contact_dsec(tret[2], 1); CHECK_EQUALS_D(ct_dsec, 0.0); }
  if (rc & SE_ECL_3RD_VISIBLE) { ct_dsec = contact_dsec(tret[3], 1); CHECK_EQUALS_D(ct_dsec, 0.0); }
  if (rc & SE_ECL_4TH_VISIBLE) { ct_dsec = contact_dsec(tret[4], 0); CHECK_EQUALS_D(ct_dsec, 0.0); }
  }

TESTCASE(3,"swe_lun_occult_when_loc( ) of stars: visible contacts, distance of the centres") {
  double geopos[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  char star[AS_MAXCH], star1[AS_MAXCH];
  double tret[10], attr[20];
  GET_S(star);
  strcpy(star1, star);
  int rc = swe_lun_occult_when_loc(GET_D(jd), 0, star1, SEFLG_SWIEPH, geopos, tret, attr, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_DD(tret, 5);
  if (rc <= 0) return;
  g_geopos = geopos;
  g_star = star;
  // a star is a point: SE gives the 1st contact = 2nd, 4th = 3rd, all with the
  // radius of the 2nd and 3rd contact (0.99916 r_moon)
  double ct_dsec;
  if (rc & SE_ECL_1ST_VISIBLE) { ct_dsec = contact_dsec(tret[1], 1); CHECK_EQUALS_D(ct_dsec, 0.0); }
  if (rc & SE_ECL_2ND_VISIBLE) { ct_dsec = contact_dsec(tret[2], 1); CHECK_EQUALS_D(ct_dsec, 0.0); }
  if (rc & SE_ECL_3RD_VISIBLE) { ct_dsec = contact_dsec(tret[3], 1); CHECK_EQUALS_D(ct_dsec, 0.0); }
  if (rc & SE_ECL_4TH_VISIBLE) { ct_dsec = contact_dsec(tret[4], 1); CHECK_EQUALS_D(ct_dsec, 0.0); }
  }

TESTCASE(4,"swe_sol_eclipse_when_glob( ), swe_lun_eclipse_when( ): the type found is one of the types wanted") {
  double tret[10];
  int ifltype = GET_I(ifltype), lunar = GET_I(lunar);
  int rc = lunar ? swe_lun_eclipse_when(GET_D(jd), SEFLG_SWIEPH, ifltype, tret, 0, serr)
                 : swe_sol_eclipse_when_glob(GET_D(jd), SEFLG_SWIEPH, ifltype, tret, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret[0]);
  if (rc <= 0) return;
  int types = SE_ECL_TOTAL | SE_ECL_ANNULAR | SE_ECL_PARTIAL | SE_ECL_ANNULAR_TOTAL | SE_ECL_PENUMBRAL;
  int type_ok = (ifltype == 0) || ((rc & types & ifltype) != 0);
  CHECK_EQUALS_I(type_ok, 1);
  // central or non-central, if wanted explicitly (solar eclipses)
  if (!lunar && (ifltype & (SE_ECL_CENTRAL | SE_ECL_NONCENTRAL))) {
    int central_ok = (rc & (SE_ECL_CENTRAL | SE_ECL_NONCENTRAL) & ifltype) != 0;
    CHECK_EQUALS_I(central_ok, 1);
  }
  }

// places near the transition between annular and total eclipse, from
// swe_sol_eclipse_where() along the central lines of 1948-05-09, 2146-03-12,
// 2191-04-23 (NASA: annular, SE: hybrid, setest.md 47), with the Delta T of
// NASA's catalogs: start JD (UT), Delta T (s), longitude, latitude
static const struct { double jd, dt, lon, lat; } near_hybrid[] = {
  { 2432680.0,  28,  124.61, 34.72 }, { 2432680.0,  28,  131.18, 39.79 }, { 2432680.0,  28,  138.93, 44.36 },
  { 2432680.0,  28,  124.58, 34.69 }, { 2432680.0,  28,  131.15, 39.76 },
  { 2504940.5, 318,  -70.68, 21.12 }, { 2504940.5, 318,  -65.06, 24.38 }, { 2504940.5, 318,  -65.07, 24.37 },
  { 2521418.5, 420, -119.30, 56.93 }, { 2521418.5, 420, -123.82, 51.69 },
};

TESTCASE(5,"swe_sol_eclipse_when_loc( ) near the annular/total transition: 2nd and 3rd contact") {
  int idx = GET_I(idx);
  double g[3] = { near_hybrid[idx].lon, near_hybrid[idx].lat, 0 }, tl[10], attr[20];
  swe_set_delta_t_userdef(near_hybrid[idx].dt / 86400);
  int rc = swe_sol_eclipse_when_loc(near_hybrid[idx].jd, SEFLG_SWIEPH, g, tl, attr, 0, serr);
  swe_set_delta_t_userdef(SE_DELTAT_AUTOMATIC);
  CHECK_I(rc);
  int has23 = (tl[2] > 0 && tl[3] > 0);
  double dur23_s = has23 ? (tl[3] - tl[2]) * 86400 : 0;
  // until 20220d9 dc[1] with the full lunar radius, dc[0], dc[2] with 0.99916:
  // durations of -2.3 s, 0.002 s (expected 3 s)
  int dur23_plausible = !has23 || (dur23_s >= 0 && dur23_s < 60);
  CHECK_I(has23);
  CHECK_D(dur23_s);
  CHECK_EQUALS_I(dur23_plausible, 1);
  }

TESTCASE(6,"swe_lun_occult_when_loc( ) near the limit of an occultation of Venus: 2nd and 3rd contact") {
  // 2023-03-24, maximum at 59.270 E 9.634 N (swe_lun_occult_where()); places
  // on this meridian across the southern limit (-13.054 total, -13.056 partial)
  double g[3] = { 59.270, -13.030 - 0.002 * GET_I(idx), 0 }, tl[10], attr[20];
  int rc = swe_lun_occult_when_loc(2460027.93884 - 0.3, SE_VENUS, NULL, SEFLG_SWIEPH, g, tl, attr, 0, serr);
  CHECK_I(rc);
  int has23 = (tl[2] > 0 && tl[3] > 0);
  double dur23_s = has23 ? (tl[3] - tl[2]) * 86400 : 0;
  // until 20220d9 mixed lunar radii as in 23.5: durations of -46 to -268 s
  int dur23_plausible = !has23 || (dur23_s >= 0 && dur23_s < 7200);
  CHECK_I(has23);
  CHECK_D(dur23_s);
  CHECK_EQUALS_I(dur23_plausible, 1);
  }

// places where the Moon sets or rises during the lunar eclipse of 2025-03-14
static const double lun_rise_places[6][2] = { { -10, 40 }, { 0, 51.5 }, { 20, 0 }, { -150, 20 }, { 150, -30 }, { 170, -45 } };

TESTCASE(7,"swe_lun_eclipse_when_loc( ): moonrise, moonset (tret[8], tret[9]) = lower limb (SE_BIT_DISC_BOTTOM)") {
  // documented as "time of moonrise/moonset"; the code uses the lower limb (the
  // whole disc above the horizon, swephprg3.md history), 2 - 3 min from the
  // default rising and setting (upper limb)
  int idx = GET_I(idx);
  double geo[3] = { lun_rise_places[idx][0], lun_rise_places[idx][1], 0 }, tret[10], attr[20], tr = 0;
  int rc = swe_lun_eclipse_when_loc(2460748.0, SEFLG_SWIEPH, geo, tret, attr, 0, serr);
  CHECK_I(rc);
  double t = tret[8] > 0 ? tret[8] : tret[9];
  int rsmi = tret[8] > 0 ? SE_CALC_RISE : SE_CALC_SET;
  swe_rise_trans(t - 0.5, SE_MOON, NULL, SEFLG_SWIEPH, rsmi | SE_BIT_DISC_BOTTOM, geo, 0, 0, &tr, serr);
  double lunrise_bottom_s = (t - tr) * 86400;
  swe_rise_trans(t - 0.5, SE_MOON, NULL, SEFLG_SWIEPH, rsmi, geo, 0, 0, &tr, serr);
  double lunrise_upper_s = (t - tr) * 86400;
  CHECK_EQUALS_D(lunrise_bottom_s, 0.0);
  CHECK_D(lunrise_upper_s);
  }

TESTCASE(8,"swe_sol_eclipse_when_loc( ): tret[5], tret[6] (sunrise, sunset during the eclipse) set to 0 if none") {
  // until 5e23d60 they were left as the caller had them (garbage, or the values
  // of an earlier call)
  static const double places[2][3] = { { -9, 53, 0 }, { 8.55, 47.37, 400 } };
  double geo[3] = { places[GET_I(idx)][0], places[GET_I(idx)][1], places[GET_I(idx)][2] }, tret[10], attr[20];
  for (int k = 0; k < 10; k++) tret[k] = 12345.0;
  int rc = swe_sol_eclipse_when_loc(2460408.5, SEFLG_SWIEPH, geo, tret, attr, 0, serr);
  CHECK_I(rc);
  int tret56_untouched = (tret[5] == 12345.0) + (tret[6] == 12345.0);
  CHECK_EQUALS_I(tret56_untouched, 0);
  }

END_TESTSUITE
