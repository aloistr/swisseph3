#include "testsuite_facade.h"

TESTSUITE(36,"Interpolated nutation: swe_set_interpolate_nut( )")

// Added 2026-11-27. With swe_set_interpolate_nut(TRUE) swi_nutation()
// (swephlib.c) interpolates nutation quadratically through t - 1, t, t + 1
// day, where t is the date of the call that left the previous interval;
// the code comment says "maximum error is about 3 mas". 36.1 scans 5000
// dates (step 0.137 day) once with and once without interpolation and
// compares nutation and the Moon. 36.2: with interpolation, the result at a
// date depends on the previous call. 36.3: after swe_set_interpolate_nut(FALSE)
// the results are again identical to the exact ones.

static char serr[255];
#define NSCAN 5000

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_interpolate_nut(FALSE);
  }

TESTCASE(1,"interpolated vs exact nutation and Moon, 5000 dates") {
  static double ipsi[NSCAN], ieps[NSCAN], ilon[NSCAN], ispd[NSCAN];
  double jd0 = GET_D(jd), x[6];
  double dpsi_err_mas = 0, deps_err_mas = 0, moon_lon_err_mas = 0, moon_spd_err_mas = 0;
  swe_set_interpolate_nut(TRUE);
  for (int n = 0; n < NSCAN; n++) {
    double t = jd0 + n * 0.137;
    swe_calc(t, SE_ECL_NUT, 0, x, serr);
    ipsi[n] = x[2]; ieps[n] = x[3];
    swe_calc(t, SE_MOON, SEFLG_SPEED, x, serr);
    ilon[n] = x[0]; ispd[n] = x[3];
  }
  swe_set_interpolate_nut(FALSE);
  for (int n = 0; n < NSCAN; n++) {
    double t = jd0 + n * 0.137, d;
    swe_calc(t, SE_ECL_NUT, 0, x, serr);
    d = fabs(ipsi[n] - x[2]) * 3600000;
    if (d > dpsi_err_mas) dpsi_err_mas = d;
    d = fabs(ieps[n] - x[3]) * 3600000;
    if (d > deps_err_mas) deps_err_mas = d;
    swe_calc(t, SE_MOON, SEFLG_SPEED, x, serr);
    d = fabs(swe_difdeg2n(ilon[n], x[0])) * 3600000;
    if (d > moon_lon_err_mas) moon_lon_err_mas = d;
    d = fabs(ispd[n] - x[3]) * 3600000;
    if (d > moon_spd_err_mas) moon_spd_err_mas = d;
  }
  CHECK_EQUALS_D(dpsi_err_mas, 0.0);
  CHECK_EQUALS_D(deps_err_mas, 0.0);
  CHECK_EQUALS_D(moon_lon_err_mas, 0.0);
  CHECK_EQUALS_D(moon_spd_err_mas, 0.0);
  }

TESTCASE(2,"with interpolation the result depends on the previous call") {
  double jd = GET_D(jd), x[6];
  swe_set_interpolate_nut(TRUE);
  swe_calc(jd - 0.9, SE_ECL_NUT, 0, x, serr);
  swe_calc(jd, SE_ECL_NUT, 0, x, serr);
  double dpsi_after_earlier = x[2];
  swe_set_interpolate_nut(FALSE);
  swe_set_interpolate_nut(TRUE);
  swe_calc(jd + 0.9, SE_ECL_NUT, 0, x, serr);
  swe_calc(jd, SE_ECL_NUT, 0, x, serr);
  double dpsi_history_mas = (dpsi_after_earlier - x[2]) * 3600000;
  CHECK_D(dpsi_history_mas);
  CHECK_EQUALS_D(dpsi_history_mas, 0.0);
  }

TESTCASE(3,"after swe_set_interpolate_nut(FALSE) the results are exact again") {
  double jd = GET_D(jd), x0[6], x1[6];
  swe_calc(jd, SE_MOON, SEFLG_SPEED, x0, serr);
  swe_set_interpolate_nut(TRUE);
  swe_calc(jd - 0.5, SE_MOON, SEFLG_SPEED, x1, serr);
  swe_calc(jd, SE_MOON, SEFLG_SPEED, x1, serr);
  swe_set_interpolate_nut(FALSE);
  swe_calc(jd, SE_MOON, SEFLG_SPEED, x1, serr);
  double lon_reset = x1[0], spd_reset = x1[3];
  CHECK_EQUALS_D(lon_reset, x0[0]);
  CHECK_EQUALS_D(spd_reset, x0[3]);
  }

END_TESTSUITE
