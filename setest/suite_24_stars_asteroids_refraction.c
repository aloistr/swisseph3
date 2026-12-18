#include "testsuite_facade.h"

TESTSUITE(24,"Invariants of fixed stars, asteroid numbers, refraction")

// Added 2026-11-27. Self-checks between functions; tolerances in
// tolerances.c (suite 24); measured maxima in setest.md.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TESTCASE(1,"fixed star by name = by Bayer designation; swe_fixstar2( ) = swe_fixstar( ); _ut = ET + Delta T") {
  double jd = GET_D(jd);
  int iflag = GET_I(iflag);
  char star[AS_MAXCH], bayer[AS_MAXCH], s1[AS_MAXCH], s2[AS_MAXCH];
  double x1[6], x2[6], x3[6], x4[6], x5[6];
  GET_S(star);
  GET_S(bayer);
  strcpy(s1, star);
  int rc = swe_fixstar(s1, jd, iflag, x1, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_S(s1);
  strcpy(s2, bayer);
  swe_fixstar(s2, jd, iflag, x2, serr);
  CHECK_EQUALS_S(s2, s1);
  CHECK_EQUALS_DD(x2, 6, x1);
  strcpy(s2, star);
  swe_fixstar2(s2, jd, iflag, x3, serr);
  CHECK_EQUALS_DD(x3, 6, x1);
  strcpy(s2, star);
  swe_fixstar_ut(s2, jd, iflag, x4, serr);
  strcpy(s2, star);
  swe_fixstar(s2, jd + swe_deltat_ex(jd, iflag, serr), iflag, x5, serr);
  CHECK_EQUALS_DD(x4, 6, x5);
  }

TESTCASE(2,"fixed star speeds = derivative of the positions (4 points, 1/256 day)") {
  double jd = GET_D(jd), h = 1.0 / 256;
  int iflag = GET_I(iflag) | SEFLG_SPEED;
  char star[AS_MAXCH], s1[AS_MAXCH];
  double x[5][6];
  GET_S(star);
  int rc = 0;
  for (int k = -2; k <= 2; k++) {
    strcpy(s1, star);
    int r = swe_fixstar(s1, jd + k * h, iflag, x[k + 2], serr);
    if (k == 0) rc = r;
  }
  CHECK_I(rc);
  CHECK_S(serr);
  double ssp_lon = (8 * swe_difdeg2n(x[3][0], x[1][0]) - swe_difdeg2n(x[4][0], x[0][0])) / (12 * h);
  double ssp_lat = (8 * (x[3][1] - x[1][1]) - (x[4][1] - x[0][1])) / (12 * h);
  CHECK_EQUALS_D(ssp_lon, x[2][3]);
  CHECK_EQUALS_D(ssp_lat, x[2][4]);
  }

TESTCASE(3,"main asteroids: SE_CERES etc. = SE_AST_OFFSET + number") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl), astno = GET_I(astno);
  double x1[6], x2[6];
  int rc = swe_calc(jd, ipl, SEFLG_SWIEPH | SEFLG_SPEED, x1, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  swe_calc(jd, SE_AST_OFFSET + astno, SEFLG_SWIEPH | SEFLG_SPEED, x2, serr);
  if (ipl == SE_CHIRON) {
    // different files: sepl*.se3 and ast2/se02060.se1 (setest.md)
    double ast_lon_files = x2[0] + swe_difdeg2n(x1[0], x2[0]), ast_lat_files = x1[1];
    CHECK_EQUALS_D(ast_lon_files, x2[0]);
    CHECK_EQUALS_D(ast_lat_files, x2[1]);
  } else if (ipl == SE_PHOLUS) {
    // different files: sepl*.se3 and ast5/se05145.se1, whose orbit is newer
    // than the one of the planet files (setest.md, 17-dec-2026)
    double pholus_lon_files = x2[0] + swe_difdeg2n(x1[0], x2[0]), pholus_lat_files = x1[1];
    CHECK_EQUALS_D(pholus_lon_files, x2[0]);
    CHECK_EQUALS_D(pholus_lat_files, x2[1]);
  } else {
    CHECK_EQUALS_DD(x1, 6, x2);
  }
  }

TESTCASE(4,"refraction: round trips, sign, swe_refrac( ) and swe_refrac_extended( )") {
  double alt = GET_D(alt), geoalt = GET_D(geoalt), dret[4];
  // swe_refrac_extended(): true -> apparent -> true
  double app = swe_refrac_extended(alt, geoalt, 1013.25, 15, 0.0065, SE_TRUE_TO_APP, dret);
  double rx_back = swe_refrac_extended(app, geoalt, 1013.25, 15, 0.0065, SE_APP_TO_TRUE, dret);
  CHECK_EQUALS_D(rx_back, alt);
  if (geoalt == 0 && alt > 0) {
    // swe_refrac(): true -> apparent -> true (two separate approximation formulas)
    double app0 = swe_refrac(alt, 1013.25, 15, SE_TRUE_TO_APP);
    double r_back = swe_refrac(app0, 1013.25, 15, SE_APP_TO_TRUE);
    CHECK_EQUALS_D(r_back, alt);
    // refraction is not negative: the true altitude is not above the apparent one
    double r_true = swe_refrac(alt, 1013.25, 15, SE_APP_TO_TRUE);
    double r_neg = (r_true > alt) ? r_true - alt : 0;
    CHECK_EQUALS_D(r_neg, 0.0);
    // swe_refrac() and swe_refrac_extended() at sea level
    double r_vs_ext = swe_refrac(alt, 1013.25, 15, SE_TRUE_TO_APP);
    CHECK_EQUALS_D(r_vs_ext, app);
  }
  }

// Added 2026-11-27. The test star of the IAU SOFA tests (ERFA t_erfa_c.c:
// rc 2.71, dc 0.174 rad, proper motion 1e-5, 5e-6 rad/yr, parallax 0.1",
// rv 55 km/s) at TDB 2456165.5 + 0.401182685; the star is read from
// data/stars/sefstars.txt, put before the normal ephemeris path (does not
// work if the environment variable SE_EPHE_PATH is set: it has priority).
// place 0: astrometric (SEFLG_J2000 | SEFLG_ICRS | SEFLG_NOABERR |
// SEFLG_NOGDEFL) vs eraAtcc13; place 1: apparent, IAU 2006 / 2000A,
// vs eraAtci13 (RA = ri - eo, atci13.c Note 5). star_sofa_*_mas (recorded):
// 0.032 / 0.017 mas: SOFA applies the Roemer effect to the proper motion
// (pmpx.c: dt = pmt + p.pob * AULTY), SE does not (0.03 mas for 2.3"/yr).
// star_roemer_*_mas: SE plus that term vs SOFA (astrometric 0.0001 mas,
// apparent 0.0024 mas; SOFA's Earth ephemeris: up to 0.005 mas, Note 4).
TESTCASE(5,"IAU SOFA test star: astrometric and apparent place, mas") {
  int place = GET_I(place);
  char star[AS_MAXCH], path[AS_MAXCH * 2];
  double x[6], pob[6];
  double tjd = 2456165.5 + 0.401182685, rc = 2.71, dc = 0.174, pr = 1e-5, pd = 5e-6;
  static const double ref[2][2] = { { 2.710126504531372384, 0.1740632537628350152 },
    { 2.710121572968696744 - -0.002900618712657375647, 0.1729371367219539137 } };
  int fl = SEFLG_SWIEPH | SEFLG_EQUATORIAL;
  if (place == 0) fl |= SEFLG_J2000 | SEFLG_ICRS | SEFLG_NOABERR | SEFLG_NOGDEFL;
  // the star list is freed only by swe_close()
  swe_close();
  // ";" separates paths on all systems (sweodef.h PATH_SEPARATOR)
  sprintf(path, "data/stars;%s", SE_EPHE_PATH);
  swe_set_ephe_path(path);
  swe_set_astro_models("6,8,8,3,3,0,0,4", SEFLG_SWIEPH);
  strcpy(star, "SOFAtest");
  int rc_star = swe_fixstar2(star, tjd, fl, x, serr);
  CHECK_I(rc_star);
  CHECK_S(star);
  double cd = cos(ref[place][1]);
  double star_sofa_ra_mas = swe_difdeg2n(x[0], ref[place][0] * RADTODEG) * cd * 3600000;
  CHECK_D(star_sofa_ra_mas);
  double star_sofa_de_mas = (x[1] - ref[place][1] * RADTODEG) * 3600000;
  CHECK_D(star_sofa_de_mas);
  // Roemer term of ERFA pmpx.c with the Earth's barycentric position
  swe_calc(tjd, SE_EARTH, SEFLG_SWIEPH | SEFLG_BARYCTR | SEFLG_J2000 | SEFLG_ICRS | SEFLG_EQUATORIAL | SEFLG_XYZ | SEFLG_TRUEPOS, pob, serr);
  double p[3] = { cos(rc) * cos(dc), sin(rc) * cos(dc), sin(dc) };
  double dt = (p[0] * pob[0] + p[1] * pob[1] + p[2] * pob[2]) * 499.004783836 / 86400.0 / 365.25;
  double pm[3] = { -pr * p[1] - pd * p[2] * cos(rc), pr * p[0] - pd * p[2] * sin(rc), pd * cos(dc) };
  double era[3] = { -sin(rc), cos(rc), 0 }, ede[3] = { -sin(dc) * cos(rc), -sin(dc) * sin(rc), cos(dc) };
  double sra = (pm[0] * era[0] + pm[1] * era[1] + pm[2] * era[2]) * dt * RADTODEG * 3600000;
  double sde = (pm[0] * ede[0] + pm[1] * ede[1] + pm[2] * ede[2]) * dt * RADTODEG * 3600000;
  double star_roemer_ra_mas = star_sofa_ra_mas + sra;
  CHECK_EQUALS_D(star_roemer_ra_mas, 0.0);
  double star_roemer_de_mas = star_sofa_de_mas + sde;
  CHECK_EQUALS_D(star_roemer_de_mas, 0.0);
  // back to the normal star file for the following tests
  swe_close();
  swe_set_ephe_path(NULL);
  }

// Added 2026-11-27. Some stars are built into sweph.c (get_builtin_star(),
// for the star-based ayanamsas) and have priority over sefstars.txt for
// certain names. The same star by a name that reaches the star file must
// give the same position (astrometric, J2000, ICRS). Until e127a60 the
// built-in galactic centre ",SgrA*" (used by the ayanamshas SE_SIDM_GALCENT_*)
// had the numbers of sefstars.txt but epoch 2000 (FK5) instead of ICRS:
// 34 mas.
static const char *builtin_pair[5][2] = {
  { "Spica", "Citra" },                 // alVir
  { ",zePsc", ",zePsc" },               // Revati: no other name in sefstars.txt; not compared
  { ",deCnc", "Asellus Australis" },
  { ",laSco", "Shaula" },
  { ",SgrA*", "Galactic Center" },
};

TESTCASE(6,"built-in stars = the same stars from sefstars.txt, mas") {
  int idx = GET_I(idx);
  char s1[AS_MAXCH], s2[AS_MAXCH];
  double x1[6], x2[6], jd = GET_D(jd);
  int fl = SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_J2000 | SEFLG_ICRS | SEFLG_NOABERR | SEFLG_NOGDEFL;
  if (idx == 1) return;
  strcpy(s1, builtin_pair[idx][0]);
  strcpy(s2, builtin_pair[idx][1]);
  int rc1 = swe_fixstar2(s1, jd, fl, x1, serr);
  CHECK_I(rc1);
  int rc2 = swe_fixstar2(s2, jd, fl, x2, serr);
  CHECK_I(rc2);
  double d = sqrt(pow(swe_difdeg2n(x1[0], x2[0]) * cos(x2[1] * DEGTORAD), 2) + pow(x1[1] - x2[1], 2)) * 3600000;
  double builtin_mas = d;
  CHECK_EQUALS_D(builtin_mas, 0.0);
  }

// Added 2026-11-27. Names that have several records of different data in
// sefstars.txt. Until 27-nov-2026 swe_fixstar2() found a name with qsort()
// and bsearch(), and among equal keys C leaves the order and the element
// found unspecified; swe_fixstar() takes the first record of the file, so
// the two functions returned different stars, e.g. for Algedi (alpha 2 /
// alpha 1 Cap). FIXED 27-nov-2026: swe_fixstar2() returns the first record
// of the file, too (fixstar_equal_keys.diff, also in SE2), and the two
// wrong records ("Virgo Cluster" stale NED position, "Proxima Centauri"
// with the data of alpha Centauri) are commented out in /home/ephe
// (sefstars_duplicates.diff, installed with the SE2 library 17:34).
// Recorded: the returned name and RA, Dec (J2000, ICRS, astrometric);
// checked: swe_fixstar() returns the same record.
static const char *dup_name[9] = { "Virgo Cluster", "Proxima Centauri", "Menkar", "Algedi", "Kuma",
  "Ukdah", "Tabit", "Jabhat al Akrab", "Mabsuthat" };

TESTCASE(7,"star names with several records: the record found, the same with swe_fixstar") {
  int idx = GET_I(idx);
  char s[AS_MAXCH], s_old[AS_MAXCH];
  double x[6], x_old[6];
  int fl = SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_J2000 | SEFLG_ICRS | SEFLG_NOABERR | SEFLG_NOGDEFL;
  strcpy(s, dup_name[idx]);
  int rc = swe_fixstar2(s, 2451545.0, fl, x, serr);
  CHECK_I(rc);
  CHECK_S(s);
  double dup_ra = x[0], dup_de = x[1];
  CHECK_D(dup_ra);
  CHECK_D(dup_de);
  strcpy(s_old, dup_name[idx]);
  swe_fixstar(s_old, 2451545.0, fl, x_old, serr);
  CHECK_EQUALS_S(s_old, s);
  double dup_old_ra = x_old[0], dup_old_de = x_old[1];
  CHECK_EQUALS_D(dup_old_ra, dup_ra);
  CHECK_EQUALS_D(dup_old_de, dup_de);
  }

// 24.8 (added 2026-11-30): distance speed of fixed stars. Aberration and
// light deflection turn the direction and keep the distance, so xx[5] must
// be the derivative of the distance and the same without them, in other
// frames and with swe_fixstar2(). Until se3work 8d76f00 it came from
// numerical differences of positions as long as the star's distance:
// rounding noise up to 100 % (Polaris). Full names: swe_fixstar2() needs
// the complete name or '%', swe_fixstar() does not accept '%'.
static const char *rsp_star[6] = { "Sirius", "Aldebaran", "Spica", "Polaris", "Rigel", "Barnard's star" };
static const int rsp_flag[6] = { SEFLG_NOABERR, SEFLG_NOGDEFL, SEFLG_TRUEPOS, SEFLG_J2000, SEFLG_ICRS, SEFLG_NONUT };

TESTCASE(8,"fixed star distance speed = derivative of the distance (4 points, 0.5 day); the same with other flags and swe_fixstar2( )") {
  int idx = GET_I(idx);
  double jd = GET_D(jd), h = 0.5;
  int iflag = GET_I(iflag) | SEFLG_SPEED;
  char s[AS_MAXCH];
  double x[6], xd[5][6], y[6], rsp_flags[6], rsp_ref[6];
  if (iflag & SEFLG_TOPOCTR)
    swe_set_topo(8.55, 47.37, 400);
  strcpy(s, rsp_star[idx]);
  int rc = swe_fixstar(s, jd, iflag, x, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_S(s);
  double rsp_xx5 = x[5];
  CHECK_D(rsp_xx5);
  // topocentric: the distance changes with the rotation of the Earth within
  // a day, no derivative with 0.5 day steps
  if (!(iflag & SEFLG_TOPOCTR)) {
    for (int k = -2; k <= 2; k++) {
      strcpy(s, rsp_star[idx]);
      swe_fixstar(s, jd + k * h, iflag, xd[k + 2], serr);
    }
    double rsp_deriv = (8 * (xd[3][2] - xd[1][2]) - (xd[4][2] - xd[0][2])) / (12 * h);
    CHECK_EQUALS_D(rsp_deriv, x[5]);
  }
  for (int k = 0; k < 6; k++) {
    strcpy(s, rsp_star[idx]);
    swe_fixstar(s, jd, iflag | rsp_flag[k], y, serr);
    rsp_flags[k] = y[5];
    rsp_ref[k] = x[5];
  }
  CHECK_EQUALS_DD(rsp_flags, 6, rsp_ref);
  strcpy(s, rsp_star[idx]);
  swe_fixstar2(s, jd, iflag, y, serr);
  double rsp_api2 = y[5];
  CHECK_EQUALS_D(rsp_api2, x[5]);
  }

END_TESTSUITE
