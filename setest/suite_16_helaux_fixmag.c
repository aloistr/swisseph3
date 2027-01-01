#include "testsuite_facade.h"

TESTSUITE(16,"Fixed star magnitudes, lapse rate, heliacal helper functions")

// Added 2026-11-26.
// swe_set_lapse_rate() sets a static variable in swecl.c that swe_close()
// does not reset; TEARDOWN sets it back to the default 0.0065 K/m
// (SE_LAPSE_RATE, defined only in the internal sweph.h).

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_lapse_rate(0.0065);
  }

TESTCASE(1,"swe_fixstar2_mag( ), swe_fixstar_mag( )") {
  char star[AS_MAXCH], sname[AS_MAXCH], star1[AS_MAXCH];
  double mag = 0, mag1 = 0;
  GET_S(star);
  strcpy(sname, star);
  strcpy(star1, star);
  // the function returns the full star name in its first argument
  int rc = swe_fixstar2_mag(sname, &mag, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_S(sname);
  CHECK_D(mag);
  // the old function must give the same magnitude
  int rc1 = swe_fixstar_mag(star1, &mag1, serr);
  CHECK_EQUALS_I(rc1, rc);
  CHECK_EQUALS_D(mag1, mag);
  }

TESTCASE(2,"swe_set_lapse_rate( ) - sunrise with the dip of the horizon (horhgt -100)") {
  // the lapse rate enters only the dip of the horizon: here swe_rise_trans_true_hor()
  // with horhgt -100; swe_azalt() only below the dip
  double geopos[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  double tret = 0;
  swe_set_lapse_rate(GET_D(lapse_rate));
  int rc = swe_rise_trans_true_hor(GET_D(jd), SE_SUN, NULL, SEFLG_SWIEPH, SE_CALC_RISE, geopos, 1013.25, 15, -100, &tret, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret);
  }

TESTCASE(3,"swe_heliacal_angle( )") {
  double dgeo[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  double datm[4] = { 1013.25, 15, 40, 0 };
  double dobs[6] = { 36, 1, 0, 0, 0, 0 };
  double xxdret[3];
  int rc = swe_heliacal_angle(GET_D(jd), dgeo, datm, dobs, 0, GET_D(mag),
                              GET_D(azi_obj), GET_D(azi_sun), GET_D(azi_moon), GET_D(alt_moon), xxdret, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_DD(xxdret,3);
  }

TESTCASE(4,"swe_topo_arcus_visionis( )") {
  double dgeo[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  double datm[4] = { 1013.25, 15, 40, 0 };
  double dobs[6] = { 36, 1, 0, 0, 0, 0 };
  double tav = 0;
  int rc = swe_topo_arcus_visionis(GET_D(jd), dgeo, datm, dobs, 0, GET_D(mag),
                                   GET_D(azi_obj), GET_D(alt_obj), GET_D(azi_sun), GET_D(azi_moon), GET_D(alt_moon), &tav, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tav);
  }

END_TESTSUITE
