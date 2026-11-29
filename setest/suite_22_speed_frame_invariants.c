#include "testsuite_facade.h"

TESTSUITE(22,"Invariants of house and node speeds, ayanamsa, sidereal houses, Gauquelin sectors, planetocentric positions")

// Added 2026-11-27. Self-checks between functions; tolerances in tolerances.c
// (suite 22); measured maxima in setest.md.
// Numerical derivatives: 4-point formula with h = 1/4096 day (with 1/1024 the
// fast cusps at latitude 60, 1800 deg/day, had 7e-4 deg/day error); the dates of
// the fixture are on whole or half days, so that t +- h and t +- 2h are exact
// in double (a JD near 2.45e6 has a resolution of 4.7e-10 day; with a step
// of 1e-5 day this alone gives an error of 0.003 deg/day in the house speeds).

static char serr[255];
static const double h4 = 1.0 / 4096;

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  }

// derivative from f(t - 2h), f(t - h), f(t + h), f(t + 2h); angles in degrees
static double deriv4_deg(double fm2, double fm1, double fp1, double fp2) {
  return (8 * swe_difdeg2n(fp1, fm1) - swe_difdeg2n(fp2, fm2)) / (12 * h4);
}

static double deriv4(double fm2, double fm1, double fp1, double fp2) {
  return (8 * (fp1 - fm1) - (fp2 - fm2)) / (12 * h4);
}

TESTCASE(1,"swe_houses_ex2( ): speeds of cusps and ascmc = derivative of the positions") {
  double jd = GET_D(jd), geolat = GET_D(geolat), geolon = GET_D(geolon);
  int ihsy = GET_I(ihsy);
  double c[5][37], a[5][10], cs[5][37], as[5][10];
  int rc = swe_houses_ex2(jd, 0, geolat, geolon, ihsy, c[2], a[2], cs[2], as[2], serr);
  CHECK_I(rc);
  CHECK_S(serr);
  for (int k = -2; k <= 2; k++) {
    if (k == 0) continue;
    swe_houses_ex2(jd + k * h4, 0, geolat, geolon, ihsy, c[k + 2], a[k + 2], cs[k + 2], as[k + 2], serr);
  }
  int n = (ihsy == 'G') ? 36 : 12;
  for (int i = 1; i <= n; i++) {
    double hsp_cusp = deriv4_deg(c[0][i], c[1][i], c[3][i], c[4][i]);
    if (ihsy == 'I') {
      // Sunshine: up to 0.33 deg/day; its speeds hold the solar declination
      // fixed (comment in swehouse.c; setest.md)
      double hsp_cusp_sunshine = hsp_cusp;
      CHECK_EQUALS_D(hsp_cusp_sunshine, cs[2][i]);
    } else {
      CHECK_EQUALS_D(hsp_cusp, cs[2][i]);
    }
  }
  for (int i = 0; i < 8; i++) {
    double hsp_ascmc = deriv4_deg(a[0][i], a[1][i], a[3][i], a[4][i]);
    CHECK_EQUALS_D(hsp_ascmc, as[2][i]);
  }
  }

TESTCASE(2,"swe_nod_aps( ): speeds = derivative of the positions (not the mean apsides, setest.md)") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl), iflag = GET_I(iflag) | SEFLG_SPEED, method = GET_I(method);
  double x[5][4][6];
  int rc = swe_nod_aps(jd, ipl, iflag, method, x[2][0], x[2][1], x[2][2], x[2][3], serr);
  CHECK_I(rc);
  CHECK_S(serr);
  if (rc < 0) return;
  for (int k = -2; k <= 2; k++) {
    if (k == 0) continue;
    swe_nod_aps(jd + k * h4, ipl, iflag, method, x[k + 2][0], x[k + 2][1], x[k + 2][2], x[k + 2][3], serr);
  }
  // the mean apsides (points 2, 3 with SE_NODBIT_MEAN) have a wrong latitude speed (setest.md)
  int npoints = (method & SE_NODBIT_MEAN) ? 2 : 4;
  for (int q = 0; q < npoints; q++) {
    double nsp_lon = deriv4_deg(x[0][q][0], x[1][q][0], x[3][q][0], x[4][q][0]);
    double nsp_lat = deriv4(x[0][q][1], x[1][q][1], x[3][q][1], x[4][q][1]);
    double nsp_distrel = deriv4(x[0][q][2], x[1][q][2], x[3][q][2], x[4][q][2]) / x[2][q][2];
    CHECK_EQUALS_D(nsp_lon, x[2][q][3]);
    CHECK_EQUALS_D(nsp_lat, x[2][q][4]);
    CHECK_EQUALS_D(nsp_distrel, x[2][q][5] / x[2][q][2]);
  }
  // heliocentric osculating nodes, geometric, lie in the ecliptic of date (not
  // the Moon: its orbit is around the Earth; with light-time up to 3e-6 deg,
  // setest.md)
  if ((iflag & SEFLG_HELCTR) && (iflag & SEFLG_TRUEPOS) && (method & SE_NODBIT_OSCU) && ipl != SE_MOON) {
    double zero = 0;
    double node_lat = x[2][0][1];
    CHECK_EQUALS_D(node_lat, zero);
    node_lat = x[2][1][1];
    CHECK_EQUALS_D(node_lat, zero);
  }
  }

TESTCASE(3,"swe_get_ayanamsa_ex( ) with nutation - without = nutation in longitude") {
  double jd = GET_D(jd), daya, dayan, xnut[6];
  swe_set_sid_mode(GET_I(sid_mode), 0, 0);
  int rc = swe_get_ayanamsa_ex(jd, SEFLG_SWIEPH, &daya, serr);
  CHECK_I(rc);
  CHECK_D(daya);
  swe_get_ayanamsa_ex(jd, SEFLG_SWIEPH | SEFLG_NONUT, &dayan, serr);
  swe_calc(jd, SE_ECL_NUT, 0, xnut, serr);
  double aya_nut = daya - dayan;
  CHECK_EQUALS_D(aya_nut, xnut[2]);
  }

TESTCASE(4,"swe_houses_ex( ) sidereal = tropical - ayanamsa (not W, N: defined in the sidereal zodiac)") {
  double jd = GET_D(jd), geolat = GET_D(geolat), geolon = GET_D(geolon);
  int ihsy = GET_I(ihsy);
  double ct[37], at[10], cs[37], as[10], daya;
  swe_set_sid_mode(GET_I(sid_mode), 0, 0);
  int rc = swe_houses_ex(jd, 0, geolat, geolon, ihsy, ct, at);
  CHECK_I(rc);
  swe_houses_ex(jd, SEFLG_SIDEREAL, geolat, geolon, ihsy, cs, as);
  swe_get_ayanamsa_ex_ut(jd, SEFLG_SWIEPH, &daya, serr);
  int n = (ihsy == 'G') ? 36 : 12;
  for (int i = 1; i <= n; i++) {
    double sid_cusp = cs[i] + swe_difdeg2n(ct[i] - daya, cs[i]);
    CHECK_EQUALS_D(sid_cusp, cs[i]);
  }
  for (int i = 0; i < 2; i++) {
    double sid_ascmc = as[i] + swe_difdeg2n(at[i] - daya, as[i]);
    CHECK_EQUALS_D(sid_ascmc, as[i]);
  }
  }

TESTCASE(5,"swe_gauquelin_sector( ) methods 2 - 5: linear in time between rising and setting") {
  double geopos[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  int ipl = GET_I(ipl), imeth = GET_I(imeth);
  // the rise flags of the method (swecl.c, swe_gauquelin_sector)
  int rsmi = 0;
  if (imeth == 2 || imeth == 4) rsmi |= SE_BIT_NO_REFRACTION;
  if (imeth == 2 || imeth == 3) rsmi |= SE_BIT_DISC_CENTER;
  double trise, tset, trise2, dgsect;
  int rc = swe_rise_trans(GET_D(jd), ipl, NULL, SEFLG_SWIEPH, SE_CALC_RISE | rsmi, geopos, 0, 0, &trise, serr);
  CHECK_I(rc);
  if (rc != OK) return;
  swe_rise_trans(trise, ipl, NULL, SEFLG_SWIEPH, SE_CALC_SET | rsmi, geopos, 0, 0, &tset, serr);
  swe_rise_trans(tset, ipl, NULL, SEFLG_SWIEPH, SE_CALC_RISE | rsmi, geopos, 0, 0, &trise2, serr);
  for (int q = 1; q <= 3; q++) {
    double f = q / 4.0;
    swe_gauquelin_sector(trise + f * (tset - trise), ipl, NULL, SEFLG_SWIEPH, imeth, geopos, 0, 0, &dgsect, serr);
    double gq_above = 1 + 18 * f;
    CHECK_EQUALS_D(dgsect, gq_above);
    swe_gauquelin_sector(tset + f * (trise2 - tset), ipl, NULL, SEFLG_SWIEPH, imeth, geopos, 0, 0, &dgsect, serr);
    double gq_below = 19 + 18 * f;
    CHECK_EQUALS_D(dgsect, gq_below);
  }
  }

TESTCASE(6,"swe_calc_pctr( ) with the Earth as centre = geocentric swe_calc( )") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl), iflag = GET_I(iflag) | SEFLG_SPEED;
  double xp[6], xg[6];
  int rc = swe_calc_pctr(jd, ipl, SE_EARTH, iflag, xp, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  swe_calc(jd, ipl, iflag, xg, serr);
  double pc_lon = xg[0] + swe_difdeg2n(xp[0], xg[0]);
  double pc_lat = xp[1];
  double pc_distrel = xp[2] / xg[2];
  double one = 1;
  if ((iflag & SEFLG_TRUEPOS) && (iflag & (SEFLG_NONUT | SEFLG_J2000))) {
    // geometric, without nutation: exact
    CHECK_EQUALS_D(pc_lon, xg[0]);
    CHECK_EQUALS_D(pc_lat, xg[1]);
  } else {
    // with nutation up to 0.3 mas (TRUEPOS); apparent up to 1 mas (setest.md)
    double pc_lon_nut = pc_lon, pc_lat_nut = pc_lat;
    CHECK_EQUALS_D(pc_lon_nut, xg[0]);
    CHECK_EQUALS_D(pc_lat_nut, xg[1]);
  }
  CHECK_EQUALS_D(pc_distrel, one);
  }

END_TESTSUITE
