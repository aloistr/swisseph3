#include "testsuite_facade.h"

TESTSUITE(49,"Apparent speeds vs JPL Horizons")

// Added 2026-11-27. JPL Horizons API, observer tables, geocentric, TT,
// quantities 45 (apparent RA/Dec in the ICRF, deg) and 46 (their rates,
// dRA*cosD and dDEC/dt, arcsec/hour); answers in /udn/test3x/horizons/cache/
// rates_q45_46_*.txt, rows made by /udn/test3x/horizons/mk_rate_rows.pl.
// SE: apparent, SEFLG_EQUATORIAL | SEFLG_J2000 | SEFLG_ICRS | SEFLG_SPEED.
// Horizons defines quantity 46 (footer of its answer) as "The angular rate of
// change in the targets' ICRF inertial reference-frame apparent RA and DEC,
// with light-time, gravitational light deflection, and stellar aberrations."
// 49.2: SE's speed equals the derivative of Horizons' positions (central
// difference over t -+ 1 min) within 7e-5 arcsec/hour for the Sun, Mercury,
// Mars and Jupiter and 0.006 for the Moon (the same with SEFLG_JPLEPH and
// de441.eph: the Moon's speed is the velocity of the light-time corrected
// state, without the factor 1 - d(dt)/dt, unlike the geocentric planets;
// convention question; tested patch moon_lt_speed.diff,
// /udn/test3x/setest_fixes, 0.00003; setest.md). Horizons' rate differs from the
// derivative of its own positions by 2e-5 (Sun), up to 0.022 (planets) and
// 0.15 arcsec/hour (Moon), recorded. 49.1: therefore only the Sun is checked
// against quantity 46; the Moon and the planets are recorded.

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

static const int fl49 = SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_SPEED | SEFLG_J2000 | SEFLG_ICRS;

// body, JD (TT), RA, Dec (deg), dRA*cosD, dDEC/dt (arcsec/hour)
struct hrow { int ipl; double jd, ra, de, dra, dde; };

// 6 bodies at 5 dates 2000 - 2025 (Jupiter, Saturn: system barycentres)
static const struct hrow hrate[] = {
#include "data/horizons_rates.inc"
};

// 5 bodies at t - 1 min, t, t + 1 min
static const struct hrow hrate1[] = {
#include "data/horizons_rates_1min.inc"
};

// topocentric Moon (Horizons site 8.55 E, 47.37 N, 0 km), 8 times on
// 2025-01-01, each at t - 1 min, t, t + 1 min
static const struct hrow hrate_topo[] = {
#include "data/horizons_rates_topo.inc"
};

TESTCASE(1,"apparent speed in the ICRF vs Horizons quantity 46, arcsec/hour") {
  int idx = GET_I(idx);
  double x[6];
  int rc = swe_calc(hrate[idx].jd, hrate[idx].ipl, fl49, x, serr);
  CHECK_I(rc);
  // degrees per day to arcsec per hour: * 3600 / 24
  double dra = x[3] * cos(x[1] * DEGTORAD) * 150 - hrate[idx].dra;
  double dde = x[4] * 150 - hrate[idx].dde;
  if (hrate[idx].ipl == SE_SUN) {
    double rate_sun_ra = dra, rate_sun_de = dde;
    CHECK_EQUALS_D(rate_sun_ra, 0.0);
    CHECK_EQUALS_D(rate_sun_de, 0.0);
  } else {
    // Horizons' rate is not the derivative of its positions (49.2)
    double rate_ra = dra, rate_de = dde;
    CHECK_D(rate_ra);
    CHECK_D(rate_de);
  }
  }

TESTCASE(2,"apparent speed vs the derivative of the Horizons positions, arcsec/hour") {
  int idx = GET_I(idx);
  const struct hrow *h = hrate1 + 3 * idx;
  double x[6], dt = (h[2].jd - h[0].jd) * 24;
  double hra = swe_difdeg2n(h[2].ra, h[0].ra) * 3600 * cos(h[1].de * DEGTORAD) / dt;
  double hde = (h[2].de - h[0].de) * 3600 / dt;
  int rc = swe_calc(h[1].jd, h[1].ipl, fl49, x, serr);
  CHECK_I(rc);
  double dra = x[3] * cos(x[1] * DEGTORAD) * 150 - hra;
  double dde = x[4] * 150 - hde;
  if (h[1].ipl == SE_MOON) {
    double moon_deriv_ra = dra, moon_deriv_de = dde;
    CHECK_EQUALS_D(moon_deriv_ra, 0.0);
    CHECK_EQUALS_D(moon_deriv_de, 0.0);
  } else {
    double deriv_ra = dra, deriv_de = dde;
    CHECK_EQUALS_D(deriv_ra, 0.0);
    CHECK_EQUALS_D(deriv_de, 0.0);
  }
  // Horizons' rate minus the derivative of its own positions
  double hor_rate_ra = h[1].dra - hra, hor_rate_de = h[1].dde - hde;
  CHECK_D(hor_rate_ra);
  CHECK_D(hor_rate_de);
  }

// Added 2026-11-27. Topocentric Moon: the derivative of SE's own positions
// agrees with the derivative of Horizons' positions within 0.0053
// arcsec/hour (checked); SE's speed is up to 0.21 arcsec/hour (1.4e-3
// deg/day) off: finding 29.2, recorded (with the tested patch
// topo_moon_speed_intv.diff, /udn/test3x/setest_fixes: within 0.0088; with
// moon_lt_rounding.diff, which removes the cause: 0.0022).
TESTCASE(3,"topocentric Moon: speed vs the derivative of the Horizons positions, arcsec/hour") {
  int idx = GET_I(idx);
  const struct hrow *h = hrate_topo + 3 * idx;
  double x[6], a[6], b[6], dt = (h[2].jd - h[0].jd) * 24;
  double hra = swe_difdeg2n(h[2].ra, h[0].ra) * 3600 * cos(h[1].de * DEGTORAD) / dt;
  double hde = (h[2].de - h[0].de) * 3600 / dt;
  swe_set_topo(8.55, 47.37, 0);
  int rc = swe_calc(h[1].jd, SE_MOON, fl49 | SEFLG_TOPOCTR, x, serr);
  CHECK_I(rc);
  swe_calc(h[0].jd, SE_MOON, fl49 | SEFLG_TOPOCTR, a, serr);
  swe_calc(h[2].jd, SE_MOON, fl49 | SEFLG_TOPOCTR, b, serr);
  double topo_deriv_ra = swe_difdeg2n(b[0], a[0]) * 3600 * cos(x[1] * DEGTORAD) / dt - hra;
  double topo_deriv_de = (b[1] - a[1]) * 3600 / dt - hde;
  CHECK_EQUALS_D(topo_deriv_ra, 0.0);
  CHECK_EQUALS_D(topo_deriv_de, 0.0);
  double topo_speed_ra = x[3] * cos(x[1] * DEGTORAD) * 150 - hra;
  double topo_speed_de = x[4] * 150 - hde;
  CHECK_EQUALS_D(topo_speed_ra, 0.0);
  CHECK_EQUALS_D(topo_speed_de, 0.0);
  double hor_rate_ra = h[1].dra - hra, hor_rate_de = h[1].dde - hde;
  CHECK_D(hor_rate_ra);
  CHECK_D(hor_rate_de);
  }

// rotations as ERFA eraRx(), eraRy(): r = R(angle) * r
static void rot_x(double phi, double r[3][3]) {
  double s = sin(phi), c = cos(phi);
  for (int j = 0; j < 3; j++) {
    double a1 = c * r[1][j] + s * r[2][j], a2 = -s * r[1][j] + c * r[2][j];
    r[1][j] = a1;
    r[2][j] = a2;
  }
}

static void rot_y(double theta, double r[3][3]) {
  double s = sin(theta), c = cos(theta);
  for (int j = 0; j < 3; j++) {
    double a0 = c * r[0][j] - s * r[2][j], a2 = s * r[0][j] + c * r[2][j];
    r[0][j] = a0;
    r[2][j] = a2;
  }
}

// Added 2026-11-27. Topocentric Moon position vs Horizons quantity 45. SE
// applies no polar motion (no code; swecl.c:502 lists it as an error source
// of the eclipse geography): up to 4.4 mas here, recorded. With the site
// turned by the polar motion of IERS 20 C04 (2025-01-01 xp 0.144115, yp
// 0.305105 arcsec; 2025-01-02 0.142956, 0.305005; linear) as in ERFA
// eraPom00(), V(ITRS) = Rx(-yp) Ry(-xp) V(TIRS), s' neglected, i.e. latitude
// +0.097, longitude +0.351 arcsec: within 0.7 mas, checked.
TESTCASE(4,"topocentric Moon: position vs Horizons, site without and with polar motion, mas") {
  int idx = GET_I(idx);
  const struct hrow *h = hrate_topo + 3 * idx + 1;
  double x[6], u[3], v[3], fr = h->jd - 2460676.5;
  double xp = (0.144115 + fr * (0.142956 - 0.144115)) / 3600 * DEGTORAD;
  double yp = (0.305105 + fr * (0.305005 - 0.305105)) / 3600 * DEGTORAD;
  double r[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
  double phi = 47.37 * DEGTORAD, lam = 8.55 * DEGTORAD;
  rot_y(-xp, r);
  rot_x(-yp, r);
  u[0] = cos(phi) * cos(lam);
  u[1] = cos(phi) * sin(lam);
  u[2] = sin(phi);
  // V(TIRS) = transposed matrix * V(ITRS)
  for (int k = 0; k < 3; k++)
    v[k] = r[0][k] * u[0] + r[1][k] * u[1] + r[2][k] * u[2];
  swe_set_topo(8.55, 47.37, 0);
  swe_calc(h->jd, SE_MOON, fl49 | SEFLG_TOPOCTR, x, serr);
  double topo_pos_mas = hypot(swe_difdeg2n(x[0], h->ra) * cos(x[1] * DEGTORAD), x[1] - h->de) * 3600000;
  CHECK_D(topo_pos_mas);
  swe_set_topo(atan2(v[1], v[0]) * RADTODEG, asin(v[2]) * RADTODEG, 0);
  swe_calc(h->jd, SE_MOON, fl49 | SEFLG_TOPOCTR, x, serr);
  double topo_pos_pm_mas = hypot(swe_difdeg2n(x[0], h->ra) * cos(x[1] * DEGTORAD), x[1] - h->de) * 3600000;
  CHECK_EQUALS_D(topo_pos_pm_mas, 0.0);
  }

// Added 2026-11-27. Geocentric Moon from de441.eph (SEFLG_JPLEPH), apparent
// ICRF, vs Horizons quantity 45 at the 8 Moon rows (5 dates of 49.1, 3 of
// 49.2). SE evaluates the ephemeris with TT as TDB (sweph.c:1843: "we assume
// Teph ~= TDB ~= TT. The maximum error is < 0.002 sec, corresponding to an
// ephemeris error < 0.001 arcsec for the moon"): up to 0.84 mas here,
// recorded. With TT + (TDB - TT) from the formula commented out there
// (sweph.c:1847; it divides by 8640.0, seconds to days is 86400): within
// 0.24 mas, checked; 0.015 mas with the tested patch moon_lt_rounding.diff.
TESTCASE(5,"Moon, de441.eph: position vs Horizons at TT and at TDB, mas") {
  int idx = GET_I(idx);
  const struct hrow *h = (idx < 5) ? hrate + 5 + idx : hrate1 + 12 + idx - 5;
  double x[6], T = (h->jd - 2451545.0) / 36525.0;
  double tdb_tt = 0.001657 * sin(628.3076 * T + 6.2401) + 0.000022 * sin(575.3385 * T + 4.2970) + 0.000014 * sin(1256.6152 * T + 6.1969);
  int fl = SEFLG_JPLEPH | SEFLG_EQUATORIAL | SEFLG_J2000 | SEFLG_ICRS;
  swe_set_jpl_file("de441.eph");
  int rc = swe_calc(h->jd, SE_MOON, fl, x, serr);
  CHECK_I(rc);
  double tt_pos_mas = hypot(swe_difdeg2n(x[0], h->ra) * cos(x[1] * DEGTORAD), x[1] - h->de) * 3600000;
  CHECK_D(tt_pos_mas);
  swe_calc(h->jd + tdb_tt / 86400.0, SE_MOON, fl, x, serr);
  double tdb_pos_mas = hypot(swe_difdeg2n(x[0], h->ra) * cos(x[1] * DEGTORAD), x[1] - h->de) * 3600000;
  CHECK_EQUALS_D(tdb_pos_mas, 0.0);
  }

// Added 2026-11-27. As 49.5 for the Sun, Mercury, Mars and the Jupiter and
// Saturn barycentres at the 5 dates of 49.1: at TT up to 0.09 mas
// (recorded), at TT + (TDB - TT) within 0.006 mas (checked): SE's apparent
// place equals Horizons' to the 9 decimals of a degree that Horizons prints
// (3.6 microarcseconds).
TESTCASE(6,"Sun and planets, de441.eph: position vs Horizons at TT and at TDB, mas") {
  int idx = GET_I(idx);
  const struct hrow *h = hrate + ((idx < 5) ? idx : idx + 5);
  double x[6], T = (h->jd - 2451545.0) / 36525.0;
  double tdb_tt = 0.001657 * sin(628.3076 * T + 6.2401) + 0.000022 * sin(575.3385 * T + 4.2970) + 0.000014 * sin(1256.6152 * T + 6.1969);
  int fl = SEFLG_JPLEPH | SEFLG_EQUATORIAL | SEFLG_J2000 | SEFLG_ICRS;
  swe_set_jpl_file("de441.eph");
  int rc = swe_calc(h->jd, h->ipl, fl, x, serr);
  CHECK_I(rc);
  double tt_plan_mas = hypot(swe_difdeg2n(x[0], h->ra) * cos(x[1] * DEGTORAD), x[1] - h->de) * 3600000;
  CHECK_D(tt_plan_mas);
  swe_calc(h->jd + tdb_tt / 86400.0, h->ipl, fl, x, serr);
  double tdb_plan_mas = hypot(swe_difdeg2n(x[0], h->ra) * cos(x[1] * DEGTORAD), x[1] - h->de) * 3600000;
  CHECK_EQUALS_D(tdb_plan_mas, 0.0);
  }

END_TESTSUITE
