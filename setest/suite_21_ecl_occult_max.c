#include "testsuite_facade.h"

TESTSUITE(21,"Maxima of solar eclipses and lunar occultations")

// Added 2026-11-26. Self-checks of the time of maximum, as a time offset in
// seconds (from a parabola through 3 points 0.0005 day apart):
// global: the shadow axis (body - Moon) passes closest to the Earth's centre
// (NASA's definition of "greatest eclipse", eclipse.gsfc.nasa.gov/SEcat5/SEcatkey.html);
// local: least topocentric distance between the body and the Moon, only if
// the maximum is visible (otherwise tret[0] is the moment when the body
// touches the horizon, swephprg3.md). Tolerances in tolerances.c (suite 21).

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

// geocentric or topocentric cartesian position of a planet or a star (star: name, else NULL)
static void body_xyz(double tjd_ut, int ipl, const char *star, int topo, double *x) {
  int iflag = SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_XYZ | (topo ? SEFLG_TOPOCTR : 0);
  if (star != NULL) {
    char s[AS_MAXCH];
    strcpy(s, star);
    swe_fixstar_ut(s, tjd_ut, iflag, x, serr);
    // stars: a direction; put them far away
    double r = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    for (int k = 0; k < 3; k++) x[k] *= 1e6 / r;
  } else {
    swe_calc_ut(tjd_ut, ipl, iflag, x, serr);
  }
}

static int g_ipl;
static const char *g_star;
static double *g_geopos;

// distance of the Earth's centre from the line body - Moon (AU)
static double axis_dist(double tjd_ut) {
  double xb[6], xm[6], d[3], c[3];
  body_xyz(tjd_ut, g_ipl, g_star, 0, xb);
  body_xyz(tjd_ut, SE_MOON, NULL, 0, xm);
  for (int k = 0; k < 3; k++) d[k] = xb[k] - xm[k];
  c[0] = xm[1] * d[2] - xm[2] * d[1];
  c[1] = xm[2] * d[0] - xm[0] * d[2];
  c[2] = xm[0] * d[1] - xm[1] * d[0];
  return sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]) / sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
}

// topocentric angular distance body - Moon (degrees)
static double topo_dist(double tjd_ut) {
  double xb[6], xm[6];
  swe_set_topo(g_geopos[0], g_geopos[1], g_geopos[2]);
  body_xyz(tjd_ut, g_ipl, g_star, 1, xb);
  body_xyz(tjd_ut, SE_MOON, NULL, 1, xm);
  double c = (xb[0] * xm[0] + xb[1] * xm[1] + xb[2] * xm[2])
           / sqrt(xb[0] * xb[0] + xb[1] * xb[1] + xb[2] * xb[2])
           / sqrt(xm[0] * xm[0] + xm[1] * xm[1] + xm[2] * xm[2]);
  return acos(c) * RADTODEG;
}

// time of the minimum of f near t, relative to t, in seconds
static double min_offset_sec(double (*f)(double), double t) {
  double h = 0.0005, s0 = f(t - h), s1 = f(t), s2 = f(t + h);
  return -(s2 - s0) / (2 * h) / ((s2 - 2 * s1 + s0) / (h * h)) * 86400;
}

static const char *star_or_null(const char *star) {
  return (strcmp(star, "none") == 0) ? NULL : star;
}

TESTCASE(1,"swe_sol_eclipse_when_glob( ): maximum = shadow axis closest to the centre of the Earth") {
  double tret[10];
  int rc = swe_sol_eclipse_when_glob(GET_D(jd), SEFLG_SWIEPH, GET_I(ifltype), tret, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret[0]);
  if (rc <= 0) return;
  g_ipl = SE_SUN;
  g_star = NULL;
  double se_dsec = min_offset_sec(axis_dist, tret[0]);
  double zero = 0;
  CHECK_EQUALS_D(se_dsec, zero);
  }

TESTCASE(2,"swe_sol_eclipse_when_loc( ): visible maximum = least topocentric distance Sun - Moon") {
  double geopos[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  double tret[10], attr[20];
  int rc = swe_sol_eclipse_when_loc(GET_D(jd), SEFLG_SWIEPH, geopos, tret, attr, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret[0]);
  if (rc <= 0 || !(rc & SE_ECL_MAX_VISIBLE)) return;
  g_ipl = SE_SUN;
  g_star = NULL;
  g_geopos = geopos;
  double sl_dsec = min_offset_sec(topo_dist, tret[0]);
  double zero = 0;
  CHECK_EQUALS_D(sl_dsec, zero);
  }

TESTCASE(3,"swe_lun_occult_when_glob( ): maximum = shadow axis closest to the centre of the Earth") {
  char star[AS_MAXCH], star1[AS_MAXCH];
  double tret[10];
  int ipl = GET_I(ipl);
  GET_S(star);
  const char *st = star_or_null(star);
  if (st != NULL) strcpy(star1, st);
  int rc = swe_lun_occult_when_glob(GET_D(jd), ipl, st ? star1 : NULL, SEFLG_SWIEPH, 0, tret, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret[0]);
  if (rc <= 0) return;
  g_ipl = ipl;
  g_star = st;
  double oc_dsec = min_offset_sec(axis_dist, tret[0]);
  double zero = 0;
  CHECK_EQUALS_D(oc_dsec, zero);
  }

TESTCASE(4,"swe_lun_occult_when_loc( ): visible maximum = least topocentric distance body - Moon") {
  double geopos[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  char star[AS_MAXCH], star1[AS_MAXCH];
  double tret[10], attr[20];
  int ipl = GET_I(ipl);
  GET_S(star);
  const char *st = star_or_null(star);
  if (st != NULL) strcpy(star1, st);
  int rc = swe_lun_occult_when_loc(GET_D(jd), ipl, st ? star1 : NULL, SEFLG_SWIEPH, geopos, tret, attr, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret[0]);
  if (rc <= 0 || !(rc & SE_ECL_MAX_VISIBLE)) return;
  g_ipl = ipl;
  g_star = st;
  g_geopos = geopos;
  double ol_dsec = min_offset_sec(topo_dist, tret[0]);
  double zero = 0;
  CHECK_EQUALS_D(ol_dsec, zero);
  }

END_TESTSUITE
