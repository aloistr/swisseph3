#include "testsuite_facade.h"

TESTSUITE(27,"Invalid input: error codes and messages, no crash")

// Added 2026-11-27. The library must return an error (or a documented
// fallback) for invalid input, and must not crash, also with serr = NULL.
// Error messages that contain the ephemeris path are checked only for
// being present (has_serr), so that t.exp does not depend on the path.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  }

TESTCASE(1,"swe_calc( ) with invalid or unusual body numbers, also with serr = NULL") {
  int ipl = GET_I(ipl);
  double x[6];
  int rc = swe_calc(2451545.0, ipl, SEFLG_SWIEPH, x, serr);
  CHECK_I(rc);
  int has_serr = (*serr != '\0');
  CHECK_I(has_serr);
  char name[AS_MAXCH];
  swe_get_planet_name(ipl, name);
  CHECK_S(name);
  int rc_null = swe_calc(2451545.0, ipl, SEFLG_SWIEPH, x, NULL);
  CHECK_EQUALS_I(rc_null, rc);
  }

TESTCASE(2,"swe_houses( ) with unknown house systems (fallback Placidus) and invalid latitudes") {
  int ihsy = GET_I(ihsy);
  double geolat = GET_D(geolat);
  double c[37], a[10], cp[37], ap[10];
  int rc = swe_houses(2451545.0, geolat, 8.55, ihsy, c, a);
  CHECK_I(rc);
  if (rc == OK) {
    char hname[AS_MAXCH];
    strcpy(hname, swe_house_name(ihsy));
    CHECK_S(hname);
    // an unknown letter gives the Placidus cusps (and the name Placidus); cusps
    // 2 and 11, because cusp 1 is the ascendant in every quadrant system;
    // lowercase letters are the uppercase systems (except 'i')
    if (strcmp(hname, "Placidus") == 0) {
      swe_houses(2451545.0, geolat, 8.55, 'P', cp, ap);
      double hp_cusp2 = c[2], hp_cusp11 = c[11];
      CHECK_EQUALS_D(hp_cusp2, cp[2]);
      CHECK_EQUALS_D(hp_cusp11, cp[11]);
    }
  }
  }

TESTCASE(3,"swe_calc( ) with dates outside the ephemeris and NaN") {
  double jd = GET_D(jd);
  double x[6];
  int rc = swe_calc(jd, SE_SUN, SEFLG_SWIEPH, x, serr);
  CHECK_I(rc);
  int has_serr = (*serr != '\0');
  CHECK_I(has_serr);
  }

TESTCASE(4,"swe_calc( ) with JD = NaN") {
  double x[6];
  int rc = swe_calc(NAN, SE_SUN, SEFLG_SWIEPH, x, serr);
  CHECK_I(rc);
  int has_serr = (*serr != '\0');
  CHECK_I(has_serr);
  double c[13], a[10];
  int rc_houses = swe_houses(NAN, 47.38, 8.55, 'P', c, a);
  CHECK_I(rc_houses);
  }

TESTCASE(5,"invalid sidereal mode: the ayanamsa of the default Fagan/Bradley") {
  double jd = GET_D(jd), daya, dfb;
  swe_set_sid_mode(GET_I(sid_mode), 0, 0);
  int rc = swe_get_ayanamsa_ex(jd, SEFLG_SWIEPH, &daya, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  swe_get_ayanamsa_ex(jd, SEFLG_SWIEPH, &dfb, serr);
  double inv_aya = daya;
  CHECK_EQUALS_D(inv_aya, dfb);
  }

TESTCASE(6,"swe_rise_trans( ) without rising, swe_julday( ) and swe_date_conversion( ) with invalid dates") {
  double geopos[3] = { 8.55, 80, 0 }, tret;
  int rc = swe_rise_trans(2451715.0, SE_SUN, NULL, SEFLG_SWIEPH, SE_CALC_RISE, geopos, 0, 0, &tret, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  // swe_julday() does not check: month 13 of 2000 = January 2001
  double jd13 = swe_julday(2000, 13, 1, 0, SE_GREG_CAL);
  double jd_next = swe_julday(2001, 1, 1, 0, SE_GREG_CAL);
  CHECK_EQUALS_D(jd13, jd_next);
  double tjd;
  int rc_month = swe_date_conversion(2000, 13, 1, 0, 'g', &tjd);
  CHECK_I(rc_month);
  int rc_day = swe_date_conversion(2001, 2, 29, 0, 'g', &tjd);
  CHECK_I(rc_day);
  int rc_cal = swe_date_conversion(2000, 1, 1, 0, 'x', &tjd);
  CHECK_I(rc_cal);
  }

END_TESTSUITE
