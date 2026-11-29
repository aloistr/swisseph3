#include "testsuite_facade.h"

TESTSUITE(20,"Invariants of orbital elements, houses, Gauquelin sectors, eclipses")

// Added 2026-11-26. Self-checks between functions; tolerances in
// tolerances.c (suite 20); measured maxima in setest.md.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TESTCASE(1,"swe_get_orbital_elements( ): relations between the elements, swe_orbit_max_min_true_distance( )") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  double d[50];
  int rc = swe_get_orbital_elements(jd, ipl, SEFLG_SWIEPH, d, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  if (rc < 0) return;
  double a = d[0], e = d[1], E = d[8] * DEGTORAD;
  // perihelion and aphelion distance
  double orb_q = a * (1 - e), orb_Q = a * (1 + e);
  CHECK_EQUALS_D(orb_q, d[15]);
  CHECK_EQUALS_D(orb_Q, d[16]);
  // longitude of perihelion = node + argument of perihelion, mean longitude = perihelion + mean anomaly
  double orb_peri = d[5] + swe_difdeg2n(d[3] + d[4], d[5]);
  CHECK_EQUALS_D(orb_peri, d[5]);
  double orb_lm = d[9] + swe_difdeg2n(d[5] + d[6], d[9]);
  CHECK_EQUALS_D(orb_lm, d[9]);
  // Kepler's equation, and the true anomaly from the eccentric anomaly
  double orb_m0 = d[6] + swe_difdeg2n((E - e * sin(E)) * RADTODEG, d[6]);
  CHECK_EQUALS_D(orb_m0, d[6]);
  double orb_n0 = d[7] + swe_difdeg2n(2 * atan(sqrt((1 + e) / (1 - e)) * tan(E / 2)) * RADTODEG, d[7]);
  CHECK_EQUALS_D(orb_n0, d[7]);
  // current distance between the minimum and the maximum distance
  double dmax, dmin, dtrue;
  swe_orbit_max_min_true_distance(jd, ipl, SEFLG_SWIEPH, &dmax, &dmin, &dtrue, serr);
  int orb_dist_in_range = (dmin <= dtrue && dtrue <= dmax);
  CHECK_EQUALS_I(orb_dist_in_range, 1);
  }

TESTCASE(2,"swe_houses_ex( ) = swe_houses_armc( ) with ARMC from swe_sidtime( ) and the true obliquity") {
  double jd = GET_D(jd), geolat = GET_D(geolat), geolon = GET_D(geolon);
  int ihsy = GET_I(ihsy);
  double c1[37], a1[10], c2[37], a2[10], xnut[6];
  int rc = swe_houses_ex(jd, 0, geolat, geolon, ihsy, c1, a1);
  CHECK_I(rc);
  swe_calc(jd + swe_deltat(jd), SE_ECL_NUT, 0, xnut, serr);
  double hs_armc = swe_degnorm(swe_sidtime(jd) * 15 + geolon);
  CHECK_EQUALS_D(hs_armc, a1[2]);
  swe_houses_armc(hs_armc, geolat, xnut[0], ihsy, c2, a2);
  int n = (ihsy == 'G') ? 36 : 12;
  for (int i = 1; i <= n; i++) {
    double hs_cusp = c1[i] + swe_difdeg2n(c2[i], c1[i]);
    CHECK_EQUALS_D(hs_cusp, c1[i]);
  }
  for (int i = 0; i < 8; i++) {
    double hs_ascmc = a1[i] + swe_difdeg2n(a2[i], a1[i]);
    CHECK_EQUALS_D(hs_ascmc, a1[i]);
  }
  }

TESTCASE(3,"swe_gauquelin_sector( ) method 0 = swe_house_pos( ) with house system G") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  double geopos[3] = { GET_D(geolon), GET_D(geolat), 0 };
  double dgsect, x[6], xnut[6];
  int rc = swe_gauquelin_sector(jd, ipl, NULL, SEFLG_SWIEPH, 0, geopos, 0, 0, &dgsect, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(dgsect);
  double te = jd + swe_deltat(jd);
  swe_calc(te, ipl, SEFLG_SWIEPH, x, serr);
  swe_calc(te, SE_ECL_NUT, 0, xnut, serr);
  double armc = swe_degnorm(swe_sidtime(jd) * 15 + geopos[0]);
  double gq_sector = swe_house_pos(armc, geopos[1], xnut[0], 'G', x, serr);
  CHECK_EQUALS_D(gq_sector, dgsect);
  }

// angular distance between the Moon and the antisolar point, geocentric apparent (degrees)
static double moon_antisun(double tjd_ut) {
  double xm[6], xs[6];
  swe_calc_ut(tjd_ut, SE_MOON, SEFLG_SWIEPH | SEFLG_EQUATORIAL, xm, serr);
  swe_calc_ut(tjd_ut, SE_SUN, SEFLG_SWIEPH | SEFLG_EQUATORIAL, xs, serr);
  double ra = (xs[0] + 180) * DEGTORAD, de = -xs[1] * DEGTORAD;
  double c = sin(xm[1] * DEGTORAD) * sin(de) + cos(xm[1] * DEGTORAD) * cos(de) * cos(xm[0] * DEGTORAD - ra);
  return acos(c) * RADTODEG;
}

TESTCASE(4,"swe_lun_eclipse_when( ): maximum = least distance Moon - antisolar point; swe_lun_eclipse_how( ) at the maximum") {
  double tret[10], attr[20];
  int rc = swe_lun_eclipse_when(GET_D(jd), SEFLG_SWIEPH, GET_I(ifltype), tret, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret[0]);
  if (rc <= 0) return;
  // time of the least distance from a parabola through 3 points, 0.001 day apart, in seconds
  double h = 0.001, s0 = moon_antisun(tret[0] - h), s1 = moon_antisun(tret[0]), s2 = moon_antisun(tret[0] + h);
  double le_dsec = -(s2 - s0) / (2 * h) / ((s2 - 2 * s1 + s0) / (h * h)) * 86400;
  double zero = 0;
  CHECK_EQUALS_D(le_dsec, zero);
  // the attributes at the maximum are those of swe_lun_eclipse_how()
  int rc2 = swe_lun_eclipse_how(tret[0], SEFLG_SWIEPH, NULL, attr, serr);
  CHECK_EQUALS_I(rc2, rc);
  }

TESTCASE(5,"swe_sol_eclipse_how( ) at the place of the maximum = swe_sol_eclipse_where( )") {
  double tret[10], attr[20], attr2[20], geo[10];
  int rc = swe_sol_eclipse_when_glob(GET_D(jd), SEFLG_SWIEPH, GET_I(ifltype), tret, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(tret[0]);
  if (rc <= 0) return;
  int rcw = swe_sol_eclipse_where(tret[0], SEFLG_SWIEPH, geo, attr, serr);
  CHECK_I(rcw);
  double geopos[3] = { geo[0], geo[1], 0 };
  swe_sol_eclipse_how(tret[0], SEFLG_SWIEPH, geopos, attr2, serr);
  double se_attr[3] = { attr2[0], attr2[1], attr2[2] };
  CHECK_EQUALS_DD(se_attr, 3, attr);
  }

END_TESTSUITE
