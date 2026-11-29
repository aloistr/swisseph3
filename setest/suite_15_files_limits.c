#include "testsuite_facade.h"

TESTSUITE(15,"Ephemeris files, file overlaps, time limits, version")

// Added 2026-11-26. Critical cases of the SE3 ephemeris files sepl*.se3:
// - which file is used at a date (swe_get_current_file_data)
// - neighbouring files overlap by some days (e.g. sepl_12 ends at
//   JD 2378515.1, sepl_18 begins at JD 2378496.5); in the overlap the result
//   must not depend on the file opened before (history, see segfix 79d3553)
// - time limits of the asteroids in the sepl files and of the files
// - error messages beyond the limits

static double xx[6];
static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_close();
  swe_set_ephe_path(NULL);
  }

TESTCASE(1,"swe_get_current_file_data( ) - planet file used at a date") {
  double jd = GET_D(jd);
  double tfstart = 0, tfend = 0;
  int denum = 0;
  char fname[AS_MAXCH];
  int rc = swe_calc(jd, SE_SUN, 0, xx, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  const char *fn = swe_get_current_file_data(0, &tfstart, &tfend, &denum);
  // file name without directory, so that the test does not depend on the ephemeris path
  const char *p = (fn == NULL) ? "" : strrchr(fn, '/');
  strcpy(fname, (fn == NULL) ? "" : (p == NULL ? fn : p + 1));
  CHECK_S(fname);
  CHECK_D(tfstart);
  CHECK_D(tfend);
  CHECK_I(denum);
  }

TESTCASE(2,"file overlap: same result after a date in the earlier or in the later file") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  double x1[6];
  // first a date in the earlier file, then jd
  swe_calc(GET_D(jd_before), ipl, SEFLG_SPEED, x1, serr);
  int rc = swe_calc(jd, ipl, SEFLG_SPEED, xx, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_DD(xx,6);
  for (int i = 0; i < 6; i++) x1[i] = xx[i];
  // then a date in the later file, then jd again
  swe_calc(GET_D(jd_after), ipl, SEFLG_SPEED, xx, serr);
  swe_calc(jd, ipl, SEFLG_SPEED, xx, serr);
  CHECK_EQUALS_D(xx[0], x1[0]);
  CHECK_EQUALS_D(xx[1], x1[1]);
  CHECK_EQUALS_D(xx[2], x1[2]);
  CHECK_EQUALS_D(xx[3], x1[3]);
  CHECK_EQUALS_D(xx[4], x1[4]);
  CHECK_EQUALS_D(xx[5], x1[5]);
  }

TESTCASE(3,"time limits of bodies and files, error messages") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  int rc = swe_calc(jd, ipl, 0, xx, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  if (rc >= 0) {
    CHECK_DD(xx,3);
  }
  }

TESTCASE(4,"swe_version( ), swe_get_denum( ), swe_get_library_path( )") {
  char sver[AS_MAXCH], spath[AS_MAXCH];
  swe_calc(2451545.0, SE_SUN, 0, xx, serr);
  swe_version(sver);
  CHECK_S(sver);
  int denum = swe_get_denum();
  CHECK_I(denum);
  *spath = '\0';
  swe_get_library_path(spath);
  int pathlen_ok = (strlen(spath) > 0);
  CHECK_I(pathlen_ok);
  }

TESTCASE(5,"no history after swe_close( ): true node, osc. apogee, topocentric speeds across the file boundary -4800") {
  // Added 2026-11-29 after the report of James (groups.io #13627): a file
  // opened by an evaluation within a day of the swe_calc( ) date but not at
  // it (lunar_osc_elem( ) at tjd - NODE_CALC_INTV, topocentric speeds at
  // tjd -+ 0.0001) got tnom1 = 0; before JD 0 the results then depended on
  // the call history (true node 19.9 mas, apogee 25.5 mas here). Stepped
  // in 0.7 days over 400 days on both sides of -4800 after one swe_close( ),
  // compared with swe_close( ) before each call: bit-identical.
  static const int body[4] = { SE_TRUE_NODE, SE_OSCU_APOG, SE_MOON, SE_SUN };
  int idx = GET_I(idx), ipl = body[idx];
  int fl = SEFLG_SWIEPH | SEFLG_SPEED | (idx >= 2 ? SEFLG_TOPOCTR : 0);
  double jd0 = swe_julday(-4800, 1, 1, 0, SE_GREG_CAL), x1[6], x2[6];
  static double hist[1200][6];
  int n = 0, ndiff = 0;
  swe_close();
  swe_set_ephe_path(NULL);
  swe_set_topo(8.55, 47.37, 400);
  for (double jd = jd0 - 400; jd <= jd0 + 400 && n < 1200; jd += 0.7, n++) {
    swe_calc(jd, ipl, fl, x1, serr);
    memcpy(hist[n], x1, sizeof(x1));
  }
  n = 0;
  for (double jd = jd0 - 400; jd <= jd0 + 400 && n < 1200; jd += 0.7, n++) {
    swe_close();
    swe_set_ephe_path(NULL);
    swe_set_topo(8.55, 47.37, 400);
    swe_calc(jd, ipl, fl, x2, serr);
    if (memcmp(hist[n], x2, sizeof(x2)) != 0) ndiff++;
  }
  swe_set_topo(0, 0, 0);
  int history_diffs = ndiff;
  CHECK_I(n);
  CHECK_EQUALS_I(history_diffs, 0);
  }

END_TESTSUITE
