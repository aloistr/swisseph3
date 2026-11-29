#include "testsuite_facade.h"

TESTSUITE(38,"Compressed ephemeris: jumps of positions at the boundaries of the 600-year files")

// Added 2026-11-27. The SE3 planet files cover 600 years each; the file is
// chosen by the date (segfix), it changes on 1 Jan of the years k * 600
// (Julian calendar before 1600, Gregorian from 1600, sweph.c
// gen_filename_range()). Jump = geometric geocentric J2000 position at tb
// minus the position at tb - 1e-7 day, corrected for the motion (speeds), in
// mas. Files built in one run join without jump; the two files rebuilt
// singly on 22-nov-2026 (seplm132.se3, seplm42.se3) give jumps at -12600 and
// -4200 (setest.md). Depends on the installed files (like suite 32).
// 38.2 reads every body in steps of 1000 days over the whole range and
// counts read errors (none; a scan in steps of 1 and 5 days found none).

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TESTCASE(1,"position jump at the file boundary") {
  int year = GET_I(year), ipl = GET_I(ipl);
  double tb = swe_julday(year, 1, 1, 0, year >= 1600), e = 1e-7, a[6], b[6], d[3];
  int fl = SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_XYZ | SEFLG_TRUEPOS | SEFLG_J2000 | SEFLG_ICRS;
  int rc = swe_calc(tb, ipl, fl, a, serr);
  int rc_before = swe_calc(tb - e, ipl, fl, b, serr);
  CHECK_I(rc);
  CHECK_I(rc_before);
  if (rc < 0 || rc_before < 0) return;
  double r = sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
  for (int i = 0; i < 3; i++)
    d[i] = a[i] - b[i] - e * (a[i + 3] + b[i + 3]) / 2;
  double jump_mas = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) / r * RADTODEG * 3600000;
  CHECK_D(jump_mas);
  if (ipl == SE_MOON) {
    double jump_moon_mas = jump_mas;
    CHECK_EQUALS_D(jump_moon_mas, 0.0);
  } else if (ipl >= SE_CHIRON && ipl <= SE_VESTA) {
    double jump_ast_mas = jump_mas;
    CHECK_EQUALS_D(jump_ast_mas, 0.0);
  } else {
    double jump_planet_mas = jump_mas;
    CHECK_EQUALS_D(jump_planet_mas, 0.0);
  }
  }

TESTCASE(2,"integrity: every body read in steps of 1000 days over the whole range, read errors") {
  // range errors ("not available", outside the files) are not counted; a
  // scan in steps of 1 day (Moon) and 5 days (others) on 27-nov-2026 found none
  int ipl = GET_I(ipl), n = 0, se3_read_errors = 0;
  double x[6];
  for (double t = -3026605.4; t < 7929133.5; t += 1000, n++) {
    *serr = '\0';
    int rc = swe_calc(t, ipl, SEFLG_SWIEPH | SEFLG_BARYCTR | SEFLG_TRUEPOS | SEFLG_XYZ | SEFLG_J2000, x, serr);
    if ((rc < 0 || *serr != '\0') && strstr(serr, "not available") == NULL && strstr(serr, "limit") == NULL)
      se3_read_errors++;
  }
  CHECK_I(n);
  CHECK_EQUALS_I(se3_read_errors, 0);
  }

END_TESTSUITE
