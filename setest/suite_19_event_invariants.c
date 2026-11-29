#include "testsuite_facade.h"

TESTSUITE(19,"Invariants of rise/transit, house positions, phenomena, calendar")

// Added 2026-11-26. Self-checks: the result of a function, put into another
// function, must give back the defining condition. Tolerances in
// tolerances.c (suite 19); measured maxima in setest.md.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_topo(0, 0, 0);
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  }

// true topocentric altitude of the body's centre at tjd_ut (degrees)
static double topo_alt(double tjd_ut, int ipl, double *geopos) {
  double x[6], xaz[3];
  swe_set_topo(geopos[0], geopos[1], geopos[2]);
  swe_calc_ut(tjd_ut, ipl, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_TOPOCTR, x, serr);
  swe_azalt(tjd_ut, SE_EQU2HOR, geopos, 0, 0, x, xaz);
  return xaz[1];
}

// topocentric hour angle of the body at tjd_ut (degrees, -180 .. 180)
static double topo_hour_angle(double tjd_ut, int ipl, double *geopos) {
  double x[6];
  swe_set_topo(geopos[0], geopos[1], geopos[2]);
  swe_calc_ut(tjd_ut, ipl, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_TOPOCTR, x, serr);
  return swe_difdeg2n(swe_sidtime(tjd_ut) * 15 + geopos[0], x[0]);
}

TESTCASE(1,"swe_rise_trans( ) rise and set of the centre without refraction: altitude 0") {
  double geopos[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  int ipl = GET_I(ipl);
  double tret = 0;
  int rc = swe_rise_trans(GET_D(jd), ipl, NULL, SEFLG_SWIEPH, GET_I(rsmi) | SE_BIT_DISC_CENTER | SE_BIT_NO_REFRACTION,
                          geopos, 1013.25, 15, &tret, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret);
  if (rc != OK) return;
  // altitude converted into a time difference with the rate of change over 1 second
  double alt = topo_alt(tret, ipl, geopos);
  double rate = topo_alt(tret + 1.0 / 86400.0, ipl, geopos) - alt;
  double zero = 0;
  if (ipl == SE_MOON) {
    double rs_dsec_moon = -alt / rate;
    CHECK_EQUALS_D(rs_dsec_moon, zero);
  } else {
    double rs_dsec = -alt / rate;
    CHECK_EQUALS_D(rs_dsec, zero);
  }
  }

TESTCASE(2,"swe_rise_trans( ) upper and lower transit: hour angle 0 or 180 degrees") {
  double geopos[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  int ipl = GET_I(ipl);
  int rsmi = GET_I(rsmi);
  double tret = 0;
  int rc = swe_rise_trans(GET_D(jd), ipl, NULL, SEFLG_SWIEPH, rsmi, geopos, 1013.25, 15, &tret, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret);
  if (rc != OK) return;
  double ha = topo_hour_angle(tret, ipl, geopos);
  if (rsmi == SE_CALC_ITRANSIT) ha = swe_difdeg2n(ha, 180);
  // hour angle in seconds of time (sidereal rate 360.9856 degrees per day)
  double zero = 0;
  if (ipl == SE_MOON) {
    double tr_dsec_moon = ha / 360.9856 * 86400;
    CHECK_EQUALS_D(tr_dsec_moon, zero);
  } else {
    double tr_dsec = ha / 360.9856 * 86400;
    CHECK_EQUALS_D(tr_dsec, zero);
  }
  }

TESTCASE(3,"swe_house_pos( ) of the cusps of swe_houses_armc( ) = house number") {
  double armc = GET_D(armc), geolat = GET_D(geolat), eps = 23.4392911;
  int ihsy = GET_I(ihsy);
  double cusps[37], ascmc[10];
  int rc = swe_houses_armc(armc, geolat, eps, ihsy, cusps, ascmc);
  CHECK_I(rc);
  if (rc != OK) return;
  int n = (ihsy == 'G') ? 36 : 12;
  for (int i = 1; i <= n; i++) {
    double xpin[2] = { cusps[i], 0 };
    double hp_cusp = swe_house_pos(armc, geolat, eps, ihsy, xpin, serr);
    double house = i;
    // house position i may come back as n + i or i - n at the start of house 1
    if (hp_cusp - house > n / 2.0) hp_cusp -= n;
    if (house - hp_cusp > n / 2.0) hp_cusp += n;
    CHECK_EQUALS_D(hp_cusp, house);
  }
  }

TESTCASE(4,"swe_pheno( ): phase = (1 + cos(phase angle)) / 2, elongation = angle Sun - body") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  double attr[20], xs[6], xp[6];
  int rc = swe_pheno(jd, ipl, SEFLG_SWIEPH, attr, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  if (rc < 0) return;
  double ph_phase = (1 + cos(attr[0] * DEGTORAD)) / 2;
  CHECK_EQUALS_D(ph_phase, attr[1]);
  swe_calc(jd, SE_SUN, SEFLG_SWIEPH | SEFLG_XYZ, xs, serr);
  swe_calc(jd, ipl, SEFLG_SWIEPH | SEFLG_XYZ, xp, serr);
  double c = (xs[0] * xp[0] + xs[1] * xp[1] + xs[2] * xp[2])
           / sqrt(xs[0] * xs[0] + xs[1] * xs[1] + xs[2] * xs[2])
           / sqrt(xp[0] * xp[0] + xp[1] * xp[1] + xp[2] * xp[2]);
  double ph_elong = acos(c) * RADTODEG;
  CHECK_EQUALS_D(ph_elong, attr[2]);
  }

TESTCASE(5,"swe_julday(swe_revjul( )) = jd, swe_get_ayanamsa_ut(jd) = swe_get_ayanamsa(jd + Delta T)") {
  double jd = GET_D(jd);
  int y, m, d;
  double h;
  for (int g = SE_JUL_CAL; g <= SE_GREG_CAL; g++) {
    swe_revjul(jd, g, &y, &m, &d, &h);
    double cal_jd = swe_julday(y, m, d, h, g);
    CHECK_EQUALS_D(cal_jd, jd);
  }
  swe_set_sid_mode(GET_I(sid_mode), 0, 0);
  double aya_ut = swe_get_ayanamsa_ut(jd);
  double aya_et = swe_get_ayanamsa(jd + swe_deltat(jd));
  CHECK_EQUALS_D(aya_ut, aya_et);
  }

TESTCASE(6,"swe_rise_trans( ) transits of fixed stars: hour angle 0 or 180 degrees") {
  double geopos[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  int rsmi = GET_I(rsmi);
  char star[AS_MAXCH], star1[AS_MAXCH];
  double tret = 0, x[6];
  GET_S(star);
  strcpy(star1, star);
  int rc = swe_rise_trans(GET_D(jd), 0, star1, SEFLG_SWIEPH, rsmi, geopos, 1013.25, 15, &tret, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret);
  if (rc != OK) return;
  swe_set_topo(geopos[0], geopos[1], geopos[2]);
  strcpy(star1, star);
  swe_fixstar_ut(star1, tret, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_TOPOCTR, x, serr);
  double ha = swe_difdeg2n(swe_sidtime(tret) * 15 + geopos[0], x[0]);
  if (rsmi == SE_CALC_ITRANSIT) ha = swe_difdeg2n(ha, 180);
  double zero = 0;
  double tr_dsec = ha / 360.9856 * 86400;
  CHECK_EQUALS_D(tr_dsec, zero);
  }

END_TESTSUITE
