#include "testsuite_facade.h"

TESTSUITE(34,"Sidereal time: seams of the long-term model, dependence on Delta T")

// Added 2026-11-27. Before 1 Jan 1850 and after 1 Jan 2050 swe_sidtime0()
// uses sidtime_long_term() minus a constant offset (SIDT_LTERM_OFS0, OFS1 in
// swephlib.c), between these dates the IERS expression. 34.1 measures the
// jump of sidereal time at these two dates; 34.2 the change of sidereal time
// when Delta T is larger by 100 s; 34.3 scans the daily steps of mean
// sidereal time from 1800 to 2100. Findings in setest.md; tested patch
// /udn/test3x/setest_fixes/sidtime_offsets.diff.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_delta_t_userdef(SE_DELTAT_AUTOMATIC);
  }

// difference of two sidereal times in seconds of time, -12h ... 12h
static double sid_diff_s(double a, double b) {
  double d = a - b;
  while (d > 12) d -= 24;
  while (d < -12) d += 24;
  return d * 3600;
}

TESTCASE(1,"jump of sidereal time at the model seams 1850 and 2050") {
  double tb = GET_D(jd), e = 1e-5;
  // mean sidereal day: 1.00273790935 sidereal days per solar day
  double advance_s = e * 86400 * 1.00273790935;
  double sidt_jump_s = sid_diff_s(swe_sidtime(tb + e / 2), swe_sidtime(tb - e / 2)) - advance_s;
  // the value is recorded (default precision); the check against 0 has the tolerance of tolerances.c
  double sidt_jump_value = sidt_jump_s;
  CHECK_D(sidt_jump_value);
  CHECK_EQUALS_D(sidt_jump_s, 0.0);
  double sidt_mean_jump_s = sid_diff_s(swe_sidtime0(tb + e / 2, 23.44, 0), swe_sidtime0(tb - e / 2, 23.44, 0)) - advance_s;
  CHECK_EQUALS_D(sidt_mean_jump_s, sidt_jump_s);
  }

TESTCASE(2,"change of sidereal time when Delta T is larger by 100 s") {
  double jd = GET_D(jd), dt = swe_deltat(jd);
  int lterm = GET_I(lterm);
  swe_set_delta_t_userdef(dt);
  double s0 = swe_sidtime(jd);
  swe_set_delta_t_userdef(dt + 100.0 / 86400);
  double s1 = swe_sidtime(jd);
  double dsidt_s = sid_diff_s(s1, s0);
  if (lterm) {
    // sidtime_long_term(): mean Sun at TT, 100 s of the Earth's mean motion
    double dsidt_lterm_s = dsidt_s;
    CHECK_EQUALS_D(dsidt_lterm_s, 0.27379);
  } else {
    // IERS expression: only precession and nutation depend on TT
    double dsidt_iers_s = dsidt_s;
    CHECK_EQUALS_D(dsidt_iers_s, 0.0);
  }
  }

TESTCASE(3,"daily steps of mean sidereal time 1800 - 2100: largest deviation from the neighbour steps") {
  double t0 = 2378496.5, t1 = 2488069.5;
  double vp = swe_sidtime0(t0, 23.44, 0), d1 = 0, d2 = 0, lastt = -1e10;
  double maxdev_s = 0, maxdev_jd = 0;
  int n = 0, nplaces = 0;
  for (double t = t0 + 1; t <= t1; t += 1, n++) {
    double v = swe_sidtime0(t, 23.44, 0), d = sid_diff_s(v, vp);
    if (n >= 2) {
      // deviation of the step from t - 2 to t - 1 from the mean of its neighbours
      double j = d1 - 0.5 * (d2 + d);
      if (fabs(j) > 1e-4) {
        if (t - lastt > 3) nplaces++;
        lastt = t;
      }
      if (fabs(j) > fabs(maxdev_s)) {
        maxdev_s = j;
        maxdev_jd = t - 1;
      }
    }
    d2 = d1; d1 = d; vp = v;
  }
  CHECK_I(nplaces);
  CHECK_D(maxdev_s);
  CHECK_D(maxdev_jd);
  }

END_TESTSUITE
