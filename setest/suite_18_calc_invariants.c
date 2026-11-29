#include "testsuite_facade.h"

TESTSUITE(18,"Invariants of swe_calc( ): relations between flags")

// Added 2026-11-26. Self-checks: relations that must hold whatever the
// expected values in t.exp are, so that they also catch an error that
// was already present when t.exp was made. Tolerances in tolerances.c
// (suite 18); the measured maxima over all iterations are in setest.md.

static double xx[6];
static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  swe_close();
  swe_set_ephe_path(NULL);
  }

TESTCASE(1,"speed = numerical derivative of the position (4 points, 1/256 day)") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  int iflag = GET_I(iflag) | SEFLG_SPEED;
  // 4-point derivative with h = 1/256 day; the dates of the fixture are on
  // whole or half days, so that t +- h and t +- 2h are exact in double (until
  // 27-nov-2026 a central difference over 0.001 day: the rounding of the JD
  // to 4.7e-10 day gave errors of 2.3e-7 of the speed, e.g. 3e-6 deg/day for
  // the Moon). Not smaller: the apparent Moon jumps by up to 0.3 mas where
  // the JD t - light-time is rounded (setest.md), which a step of 1/4096 day
  // turns into 2e-4 deg/day.
  double xm2[6], xm1[6], xp1[6], xp2[6], h = 1.0 / 256;
  int rc = swe_calc(jd, ipl, iflag, xx, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_DD(xx,6);
  // outside the range of the body (e.g. interpolated apsides after 3003): only the error is checked
  if (rc < 0) return;
  swe_calc(jd - 2 * h, ipl, iflag, xm2, serr);
  swe_calc(jd - h, ipl, iflag, xm1, serr);
  swe_calc(jd + h, ipl, iflag, xp1, serr);
  swe_calc(jd + 2 * h, ipl, iflag, xp2, serr);
  double nspd_ang_lon = (8 * swe_difdeg2n(xp1[0], xm1[0]) - swe_difdeg2n(xp2[0], xm2[0])) / (12 * h);
  double nspd_ang_lat = (8 * (xp1[1] - xm1[1]) - (xp2[1] - xm2[1])) / (12 * h);
  // distance speed relative to the distance (per day), because its error grows with the distance
  double nspd_distrel = (8 * (xp1[2] - xm1[2]) - (xp2[2] - xm2[2])) / (12 * h) / xx[2];
  CHECK_EQUALS_D(nspd_ang_lon, xx[3]);
  CHECK_EQUALS_D(nspd_ang_lat, xx[4]);
  CHECK_EQUALS_D(nspd_distrel, xx[5] / xx[2]);
  }

TESTCASE(2,"SEFLG_XYZ = polar position converted to cartesian, SEFLG_RADIANS = degrees converted") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  int iflag = GET_I(iflag) | SEFLG_SPEED;
  double xc[6], xr[6];
  int rc = swe_calc(jd, ipl, iflag, xx, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  swe_calc(jd, ipl, iflag | SEFLG_XYZ, xc, serr);
  double l = xx[0] * DEGTORAD, b = xx[1] * DEGTORAD, r = xx[2];
  double dl = xx[3] * DEGTORAD, db = xx[4] * DEGTORAD, dr = xx[5];
  double xyz[6];
  xyz[0] = r * cos(b) * cos(l);
  xyz[1] = r * cos(b) * sin(l);
  xyz[2] = r * sin(b);
  xyz[3] = dr * cos(b) * cos(l) - r * sin(b) * db * cos(l) - r * cos(b) * sin(l) * dl;
  xyz[4] = dr * cos(b) * sin(l) - r * sin(b) * db * sin(l) + r * cos(b) * cos(l) * dl;
  xyz[5] = dr * sin(b) + r * cos(b) * db;
  CHECK_EQUALS_DD(xyz, 6, xc);
  swe_calc(jd, ipl, iflag | SEFLG_RADIANS, xr, serr);
  double xrad[6] = { xx[0] * DEGTORAD, xx[1] * DEGTORAD, xx[2], xx[3] * DEGTORAD, xx[4] * DEGTORAD, xx[5] };
  CHECK_EQUALS_DD(xrad, 6, xr);
  }

TESTCASE(3,"SEFLG_EQUATORIAL = ecliptic position rotated by the obliquity (swe_cotrans_sp)") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  double xe[6], xnut[6], xequ[6];
  // of date: true obliquity; speeds are not compared, because the equator
  // of date moves (nutation), which the rotation by a fixed obliquity ignores
  int rc = swe_calc(jd, ipl, SEFLG_SPEED, xx, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  swe_calc(jd, ipl, SEFLG_SPEED | SEFLG_EQUATORIAL, xe, serr);
  swe_calc(jd, SE_ECL_NUT, 0, xnut, serr);
  // true obliquity = mean obliquity + nutation in obliquity
  double eps_true = xnut[1] + xnut[3];
  CHECK_EQUALS_D(eps_true, xnut[0]);
  swe_cotrans_sp(xx, xequ, -xnut[0]);
  double xequ_ra = swe_degnorm(xequ[0]) + swe_difdeg2n(xe[0], swe_degnorm(xequ[0]));
  // right ascension compared via the difference, because of 0/360 degrees
  CHECK_EQUALS_D(xequ_ra, xe[0]);
  CHECK_EQUALS_D(xequ[1], xe[1]);
  // J2000, no nutation: fixed obliquity of J2000, here speeds are compared too
  double xj[6], xje[6], xjequ[6];
  swe_calc(jd, ipl, SEFLG_SPEED | SEFLG_J2000 | SEFLG_NONUT, xj, serr);
  swe_calc(jd, ipl, SEFLG_SPEED | SEFLG_J2000 | SEFLG_NONUT | SEFLG_EQUATORIAL, xje, serr);
  swe_calc(2451545.0, SE_ECL_NUT, 0, xnut, serr);
  swe_cotrans_sp(xj, xjequ, -xnut[1]);
  double xjequ_ra = swe_degnorm(xjequ[0]) + swe_difdeg2n(xje[0], swe_degnorm(xjequ[0]));
  CHECK_EQUALS_D(xjequ_ra, xje[0]);
  CHECK_EQUALS_D(xjequ[1], xje[1]);
  CHECK_EQUALS_D(xjequ[3], xje[3]);
  CHECK_EQUALS_D(xjequ[4], xje[4]);
  }

TESTCASE(4,"heliocentric Earth = - geocentric Sun, barycentric = barycentric Sun + heliocentric") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  // geometric positions (no light-time), J2000, cartesian
  int fl = SEFLG_SPEED | SEFLG_XYZ | SEFLG_J2000 | SEFLG_NONUT | SEFLG_TRUEPOS;
  double xs[6], xh[6], xb[6];
  int rc = swe_calc(jd, ipl, fl | SEFLG_BARYCTR, xb, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  swe_calc(jd, SE_SUN, fl | SEFLG_BARYCTR, xs, serr);
  swe_calc(jd, ipl, fl | SEFLG_HELCTR, xh, serr);
  double xbary[6];
  for (int i = 0; i < 6; i++) xbary[i] = xs[i] + xh[i];
  CHECK_EQUALS_DD(xbary, 6, xb);
  if (ipl == SE_EARTH) {
    swe_calc(jd, SE_SUN, fl, xs, serr);
    double xearth[6];
    for (int i = 0; i < 6; i++) xearth[i] = -xs[i];
    CHECK_EQUALS_DD(xearth, 6, xh);
  }
  }

TESTCASE(5,"sidereal longitude = tropical longitude - ayanamsa, same latitude") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  int iflag = GET_I(iflag) | SEFLG_SPEED;
  double xs[6], daya;
  swe_set_sid_mode(GET_I(sid_mode), 0, 0);
  int rc = swe_calc(jd, ipl, iflag, xx, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  swe_calc(jd, ipl, iflag | SEFLG_SIDEREAL, xs, serr);
  swe_get_ayanamsa_ex(jd, iflag, &daya, serr);
  double xsid_lon = swe_degnorm(xx[0] - daya);
  xsid_lon = xs[0] + swe_difdeg2n(xsid_lon, xs[0]);
  CHECK_EQUALS_D(xsid_lon, xs[0]);
  double xsid_lat = xx[1];
  CHECK_EQUALS_D(xsid_lat, xs[1]);
  }

END_TESTSUITE
