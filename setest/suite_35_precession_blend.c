#include "testsuite_facade.h"

TESTSUITE(35,"Precession: blend of Vondrak 2011 and Owen 1990, speeds in the ecliptic of date")

// Added 2026-11-27. The default precession model SEMOD_PREC_VONDRAK_OWEN
// (swephlib.c, swi_precess(), swi_epsiln()) uses Vondrak 2011 from J0000
// (JD 1721059.5) to J4000 (JD 3182029.5), Owen 1990 before J0000 - 200 years
// and after J4000 + 200 years, and a linear blend in between. 35.1 checks
// that obliquity and precession have no jump at the four boundaries and
// records the change of the obliquity rate. 35.2 compares the speeds in the
// ecliptic of date (geometric, without nutation) with the 4-point
// derivative of the positions (h = 1/64 day, exact steps), and in the J2000
// frame as a control. swi_precess_speed() adds the Vondrak rate of the
// precession in longitude also where the positions use Owen or the blend,
// and ignores the motion of the ecliptic (setest.md).

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

static double mean_obliquity(double jd) {
  double x[6];
  swe_calc(jd, SE_ECL_NUT, 0, x, serr);
  return x[1];
}

// precession in longitude of the Sun: ecliptic of date minus J2000 frame
static double prec_lon(double jd) {
  double x[6], y[6];
  swe_calc(jd, SE_SUN, SEFLG_NONUT | SEFLG_TRUEPOS, x, serr);
  swe_calc(jd, SE_SUN, SEFLG_NONUT | SEFLG_TRUEPOS | SEFLG_J2000, y, serr);
  return swe_difdeg2n(x[0], y[0]);
}

static double sun_lat_date(double jd) {
  double x[6];
  swe_calc(jd, SE_SUN, SEFLG_NONUT | SEFLG_TRUEPOS, x, serr);
  return x[1];
}

TESTCASE(1,"blend boundaries: no jump of obliquity and precession, change of the obliquity rate") {
  // the model changes just after tb; jump = difference across tb +- e minus the advance at the mean rate
  double tb = GET_D(jd), e = 1e-5;
  double s = (mean_obliquity(tb + 1) - mean_obliquity(tb - 1)) / 2;
  double obl_jump = mean_obliquity(tb + e) - mean_obliquity(tb - e) - 2 * e * s;
  CHECK_EQUALS_D(obl_jump, 0.0);
  s = (prec_lon(tb + 1) - prec_lon(tb - 1)) / 2;
  double prec_jump = prec_lon(tb + e) - prec_lon(tb - e) - 2 * e * s;
  CHECK_EQUALS_D(prec_jump, 0.0);
  s = (sun_lat_date(tb + 1) - sun_lat_date(tb - 1)) / 2;
  double lat_jump = sun_lat_date(tb + e) - sun_lat_date(tb - e) - 2 * e * s;
  CHECK_EQUALS_D(lat_jump, 0.0);
  // linear blend: the rate changes at the boundaries (deg/day)
  double obl_kink = (mean_obliquity(tb + 1) - mean_obliquity(tb)) - (mean_obliquity(tb) - mean_obliquity(tb - 1));
  CHECK_D(obl_kink);
  CHECK_EQUALS_D(obl_kink, 0.0);
  }

TESTCASE(2,"speeds in the ecliptic of date and J2000, geometric without nutation = derivative of the positions") {
  double jd = GET_D(jd), h = 1.0 / 64;
  int ipl = GET_I(ipl), j2000 = GET_I(j2000);
  int iflag = SEFLG_SPEED | SEFLG_NONUT | SEFLG_TRUEPOS | (j2000 ? SEFLG_J2000 : 0);
  double x[5][6];
  int rc = 0;
  for (int k = -2; k <= 2; k++) {
    int r = swe_calc(jd + k * h, ipl, iflag, x[k + 2], serr);
    if (k == 0) rc = r;
  }
  CHECK_I(rc);
  CHECK_S(serr);
  if (rc < 0) return;
  double dlon = (8 * swe_difdeg2n(x[3][0], x[1][0]) - swe_difdeg2n(x[4][0], x[0][0])) / (12 * h);
  double dlat = (8 * (x[3][1] - x[1][1]) - (x[4][1] - x[0][1])) / (12 * h);
  if (j2000) {
    double dlon_j2000 = dlon, dlat_j2000 = dlat;
    CHECK_EQUALS_D(dlon_j2000, x[2][3]);
    CHECK_EQUALS_D(dlat_j2000, x[2][4]);
  } else {
    double dlon_date = dlon, dlat_date = dlat;
    CHECK_EQUALS_D(dlon_date, x[2][3]);
    CHECK_EQUALS_D(dlat_date, x[2][4]);
  }
  }

TESTCASE(3,"cartesian speeds (SEFLG_XYZ) of date, heliocentric geometric = derivative of the positions, AU/day") {
  double jd = GET_D(jd), h = 1.0 / 64;
  int ipl = GET_I(ipl);
  int iflag = SEFLG_SPEED | SEFLG_XYZ | SEFLG_HELCTR | SEFLG_TRUEPOS;
  double x[5][6];
  for (int k = -2; k <= 2; k++)
    swe_calc(jd + k * h, ipl, iflag, x[k + 2], serr);
  double dvmax_au = 0;
  for (int i = 0; i < 3; i++) {
    double d = (8 * (x[3][i] - x[1][i]) - (x[4][i] - x[0][i])) / (12 * h) - x[2][i + 3];
    if (fabs(d) > dvmax_au) dvmax_au = fabs(d);
  }
  CHECK_D(dvmax_au);
  CHECK_EQUALS_D(dvmax_au, 0.0);
  }

END_TESTSUITE
