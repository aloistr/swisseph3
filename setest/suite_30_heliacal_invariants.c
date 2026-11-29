#include "testsuite_facade.h"

TESTSUITE(30,"Invariants of heliacal events")

// Added 2026-11-27. swe_heliacal_ut() returns the start, optimum and end of
// visibility (dret[0..2], swephprg3.md). Checks: the three times are in
// order; at them the Sun is below the horizon and the object above it
// (apparent altitudes); in the morning events (1 heliacal rising, 4 morning
// last) the Sun rises from start to end, in the evening events (2, 3) it
// sinks; with SE_HELFLAG_NO_DETAILS the date lies in the visibility window.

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

// apparent altitude of a planet or star (star: name, ipl ignored)
static double app_alt(double tjd_ut, int ipl, const char *star, double *geo) {
  double x[6], xaz[3];
  char s[AS_MAXCH];
  if (star != NULL) {
    strcpy(s, star);
    swe_fixstar_ut(s, tjd_ut, SEFLG_SWIEPH | SEFLG_EQUATORIAL, x, serr);
  } else {
    swe_calc_ut(tjd_ut, ipl, SEFLG_SWIEPH | SEFLG_EQUATORIAL, x, serr);
  }
  swe_azalt(tjd_ut, SE_EQU2HOR, geo, 1013.25, 15, x, xaz);
  return xaz[2];
}

TESTCASE(1,"swe_heliacal_ut( ): order of the times, Sun below and object above the horizon") {
  double geo[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  double datm[4] = { 1013.25, 15, 40, 0 };
  double dobs[6] = { 36, 1, 0, 0, 0, 0 };
  double dret[50], dret2[50];
  char obj[AS_MAXCH], name[AS_MAXCH];
  int event = GET_I(event), ipl = GET_I(ipl), is_star = GET_I(is_star);
  // each key is read once: a second GET of a multi-valued key disturbs the iteration
  double jd = GET_D(jd);
  GET_S(obj);
  strcpy(name, obj);
  int rc = swe_heliacal_ut(jd, geo, datm, dobs, name, event, SEFLG_SWIEPH, dret, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_DD(dret, 3);
  if (rc < 0) return;
  int hel_ordered = (dret[0] <= dret[1] && dret[1] <= dret[2]);
  CHECK_EQUALS_I(hel_ordered, 1);
  const char *star = is_star ? obj : NULL;
  double asun[3], aobj[3];
  for (int k = 0; k < 3; k++) {
    asun[k] = app_alt(dret[k], SE_SUN, NULL, geo);
    aobj[k] = app_alt(dret[k], ipl, star, geo);
  }
  int sun_below = (asun[0] < 0 && asun[1] < 0 && asun[2] < 0);
  int obj_above = (aobj[0] > 0 && aobj[1] > 0 && aobj[2] > 0);
  CHECK_EQUALS_I(sun_below, 1);
  CHECK_EQUALS_I(obj_above, 1);
  int morning = (event == SE_HELIACAL_RISING || event == SE_MORNING_LAST);
  int sun_direction = morning ? (asun[2] > asun[0]) : (asun[2] < asun[0]);
  CHECK_EQUALS_I(sun_direction, 1);
  // the date without details lies in the visibility window (1e-4 day margin)
  strcpy(name, obj);
  swe_heliacal_ut(jd, geo, datm, dobs, name, event, SEFLG_SWIEPH | SE_HELFLAG_NO_DETAILS, dret2, serr);
  int nodetails_inside = (dret2[0] >= dret[0] - 1e-4 && dret2[0] <= dret[2] + 1e-4);
  CHECK_EQUALS_I(nodetails_inside, 1);
  }

END_TESTSUITE
