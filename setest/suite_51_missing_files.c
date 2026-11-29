#include "testsuite_facade.h"

TESTSUITE(51,"Missing files and invalid star names")

// Added 2026-11-28, suggested by the tests of pyswisseph and php-sweph
// (setest always ran with the right ephemeris path). 51.1: with a wrong
// ephemeris path SE3 uses its built-in data (sepl_12.se3, sepl_18.se3)
// from 1200 to 2400 CE; there the results must be bit-identical to those
// from the files; outside, swe_calc() returns ERR and names the missing
// file (swephprg3.md 2.1). 51.2: a missing asteroid file and a missing JPL
// file give ERR with the file name (no fallback to the compressed
// ephemeris). 51.3: unknown, over-long and empty star names give ERR, the
// star string of the caller stays unchanged. 51.4: the documented rule for the beginning of a name (swe_fixstar() vs
// swe_fixstar2() with a trailing %).

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_ephe_path(NULL);
  swe_set_jpl_file("de441.eph");
  }

TESTCASE(1,"wrong ephemeris path: built-in data 1200 - 2400 CE, else ERR with the file name") {
  static const int year[5] = { 1199, 1200, 2000, 2399, 2400 };
  static const int body[4] = { SE_SUN, SE_MOON, SE_MARS, SE_CERES };
  int y = year[GET_I(idx)];
  double jd = swe_julday(y, 6, 1, 0, SE_GREG_CAL), x0[6], x1[6];
  int in_builtin = (y >= 1200 && y < 2400), nok = 0, nident = 0, nerr_file = 0;
  for (int b = 0; b < 4; b++) {
    char serr1[256] = "";
    swe_set_ephe_path(NULL);
    swe_calc(jd, body[b], SEFLG_SWIEPH | SEFLG_SPEED, x0, serr);
    swe_set_ephe_path("/nonexistent");
    int rc = swe_calc(jd, body[b], SEFLG_SWIEPH | SEFLG_SPEED, x1, serr1);
    if (rc >= 0) {
      nok++;
      if (memcmp(x0, x1, sizeof(x0)) == 0) nident++;
    } else if (strstr(serr1, ".se3' not found in PATH") != NULL) {
      nerr_file++;
    }
  }
  swe_set_ephe_path(NULL);
  int builtin_ok = in_builtin ? (nok == 4 && nident == 4) : (nok == 0 && nerr_file == 4);
  CHECK_I(nok);
  CHECK_EQUALS_I(builtin_ok, 1);
  }

TESTCASE(2,"missing asteroid file, missing JPL file: ERR with the file name") {
  int idx = GET_I(idx), rc;
  double x[6];
  char serr1[256] = "";
  if (idx == 0) {
    swe_set_ephe_path("/nonexistent");
    rc = swe_calc(2451545.0, SE_AST_OFFSET + 433, SEFLG_SWIEPH, x, serr1);
    swe_set_ephe_path(NULL);
  } else {
    swe_set_jpl_file("nonexistent.eph");
    rc = swe_calc(2451545.0, SE_SUN, SEFLG_JPLEPH, x, serr1);
    swe_set_jpl_file("de441.eph");
  }
  const char *fname = (idx == 0) ? "se00433s.se1" : "nonexistent.eph";
  int missing_file_err = (rc == ERR && strstr(serr1, fname) != NULL && strstr(serr1, "not found") != NULL);
  CHECK_EQUALS_I(missing_file_err, 1);
  }

TESTCASE(3,"unknown, over-long and empty star names: ERR, star string unchanged") {
  static const char *name[3] = { "xyz7", "12345678901234567890123456789012345678901234567890123456789", "" };
  int idx = GET_I(idx);
  char star[SE_MAX_STNAME * 2], star_old[SE_MAX_STNAME * 2], serr1[256] = "", serr2[256] = "";
  double x[6], mag;
  strcpy(star, name[idx]);
  strcpy(star_old, star);
  int rc2 = swe_fixstar2(star, 2451545.0, SEFLG_SWIEPH, x, serr1);
  int unchanged2 = (strcmp(star, star_old) == 0);
  strcpy(star, name[idx]);
  int rc1 = swe_fixstar(star, 2451545.0, SEFLG_SWIEPH, x, serr2);
  int unchanged1 = (strcmp(star, star_old) == 0);
  strcpy(star, name[idx]);
  int rcm = swe_fixstar2_mag(star, &mag, serr1);
  int star_name_err = (rc2 == ERR && rc1 == ERR && rcm == ERR && unchanged1 && unchanged2);
  CHECK_EQUALS_I(star_name_err, 1);
  }

TESTCASE(4,"beginning of a name: swe_fixstar( ) finds it, swe_fixstar2( ) only with a trailing %") {
  // documented (swephprg3.md, swe_fixstar2()): "The search string must match
  // the complete star name ... add the wildcard character %"
  static const char *pfx[2] = { "Barnard", "aldeb" };
  int idx = GET_I(idx);
  char s1[SE_MAX_STNAME * 2], s2[SE_MAX_STNAME * 2], s3[SE_MAX_STNAME * 2];
  double x1[6], x2[6], x3[6];
  strcpy(s1, pfx[idx]);
  strcpy(s2, pfx[idx]);
  sprintf(s3, "%s%%", pfx[idx]);
  int rc1 = swe_fixstar(s1, 2451545.0, SEFLG_SWIEPH, x1, serr);
  int rc2 = swe_fixstar2(s2, 2451545.0, SEFLG_SWIEPH, x2, serr);
  int rc3 = swe_fixstar2(s3, 2451545.0, SEFLG_SWIEPH, x3, serr);
  int prefix_rule = (rc1 >= 0 && rc2 == ERR && rc3 >= 0 && strcmp(s1, s3) == 0 && memcmp(x1, x3, sizeof(x1)) == 0);
  CHECK_EQUALS_I(prefix_rule, 1);
  }

END_TESTSUITE
