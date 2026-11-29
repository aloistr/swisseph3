#include "testsuite_facade.h"

TESTSUITE(47,"Eclipse catalogs: all solar and lunar eclipses 2001 - 2100 vs NASA")

// Added 2026-11-27. NASA's Five Millennium Catalogs of Solar and Lunar
// Eclipses by Espenak and Meeus (eclipse.gsfc.nasa.gov/SEcat5/SE2001-2100.html,
// LEcat5/LE2001-2100.html, downloaded 27-nov-2026 to /udn/test3x/nasa_cat,
// rows made by /udn/test3x/nasa_tools/mk_nasa_rows.pl), with the Delta T of
// the catalog set via swe_set_delta_t_userdef(). Key (SEcatkey.html,
// LEcatkey.html): greatest eclipse = the instant when the axis of the Moon's
// shadow passes closest to the Earth's centre (solar), when the Moon passes
// closest to the axis of the Earth's shadow (lunar); gamma in Earth
// equatorial radii, + north. 47.1: 224 solar eclipses: type (P, A, T, H;
// central or not), Saros series, time of greatest eclipse, gamma (from
// swe_calc() at that time), magnitude attr[8] of swe_sol_eclipse_where(),
// place of greatest eclipse (whole degrees), central duration at that place
// (swe_sol_eclipse_when_loc()). For the 3 non-central total or annular
// eclipses NASA gives the fraction of the diameter covered, not the ratio of
// the diameters: attr[8] was the ratio attr[1] (0.032 off), since 28-nov-2026
// NASA's value (swecl.c nasa_magnitude(); attr[0] 0.0005 off). The path
// width of the catalog is not attr[3] (diameter of the core shadow). 47.2:
// 228 lunar eclipses: type, Saros series, time, gamma, penumbral and umbral
// magnitude, durations (only where the magnitude is more than 0.05 beyond
// the contact, else they are too sensitive).

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_delta_t_userdef(SE_DELTAT_AUTOMATIC);
  }

// gamma at tjd (TT): distance of the geocentre from the axis of the Moon's
// shadow (solar) or of the Moon from the axis of the Earth's shadow (lunar),
// in Earth equatorial radii, + north of the axis
static double gamma_at(double tjd, int solar) {
  double xm[6], xs[6], a[3], p[3], n = 0, ma = 0;
  swe_calc(tjd, SE_MOON, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_XYZ, xm, serr);
  swe_calc(tjd, SE_SUN, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_XYZ, xs, serr);
  // solar: axis through the Moon, direction Sun - Moon; lunar: anti-Sun axis through the geocentre
  for (int k = 0; k < 3; k++) {
    a[k] = solar ? xm[k] - xs[k] : -xs[k];
    n += a[k] * a[k];
  }
  n = sqrt(n);
  for (int k = 0; k < 3; k++) {
    a[k] /= n;
    ma += xm[k] * a[k];
  }
  // solar: p is the point of the axis nearest the geocentre; lunar: the Moon seen from the axis
  for (int k = 0; k < 3; k++) p[k] = xm[k] - ma * a[k];
  return sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) * 149597870.7 / 6378.137 * (p[2] < 0 ? -1 : 1);
}

// NASA SE2001-2100: date, TD of greatest eclipse (h, m, s), Delta T (s), Saros,
// type and its second character, gamma, magnitude, latitude, longitude (deg,
// + north, + east), Sun altitude (deg), path width (km, -1 = none), central
// duration (s, -1 = none)
static const struct sol_row { int y, m, d, h, mi, s, dt, saros; char t1, t2; double gamma, mag; int lat, lon, alt, width, dur; } sol_rows[] = {
#include "data/nasa_se2001_2100.inc"
};

// NASA LE2001-2100: date, TD of greatest eclipse (h, m, s), Delta T (s), Saros,
// type and its second character, gamma, penumbral and umbral magnitude,
// durations penumbral, partial, total (minutes, 0 = none)
static const struct lun_row { int y, m, d, h, mi, s, dt, saros; char t1, t2; double gamma, pen, umb, dpen, dpar, dtot; } lun_rows[] = {
#include "data/nasa_le2001_2100.inc"
};

TESTCASE(1,"solar eclipses 2001 - 2100 vs NASA: type, Saros, time, gamma, magnitude, place, central duration") {
  const struct sol_row *r = &sol_rows[GET_I(idx)];
  double tret[10], geo[10], attr[20], tl[10], attr2[20];
  swe_set_delta_t_userdef(r->dt / 86400.0);
  int rc = swe_sol_eclipse_when_glob(swe_julday(r->y, r->m, r->d, 0, SE_GREG_CAL) - 1, SEFLG_SWIEPH, 0, tret, 0, serr);
  CHECK_I(rc);
  if (rc <= 0) return;
  double tjd = tret[0] + r->dt / 86400.0;
  double cat_sol_td_s = (tjd - swe_julday(r->y, r->m, r->d, r->h + r->mi / 60.0 + r->s / 3600.0, SE_GREG_CAL)) * 86400;
  // type: P, A, T, H; central unless the second character is + or - (P: not compared)
  int type = r->t1 == 'P' ? SE_ECL_PARTIAL : r->t1 == 'A' ? SE_ECL_ANNULAR : r->t1 == 'T' ? SE_ECL_TOTAL : SE_ECL_ANNULAR_TOTAL;
  int noncentral = (r->t2 == '+' || r->t2 == '-');
  int central = noncentral ? SE_ECL_NONCENTRAL : SE_ECL_CENTRAL;
  int cat_sol_type_ok = ((rc & (SE_ECL_PARTIAL | SE_ECL_ANNULAR | SE_ECL_TOTAL | SE_ECL_ANNULAR_TOTAL)) == type)
                        && (r->t1 == 'P' || (rc & (SE_ECL_CENTRAL | SE_ECL_NONCENTRAL)) == central);
  double cat_sol_gamma = gamma_at(tjd, 1) - r->gamma;
  swe_sol_eclipse_where(tret[0], SEFLG_SWIEPH, geo, attr, serr);
  double cat_sol_place_deg = fmax(fabs(geo[1] - r->lat), fabs(swe_difdeg2n(geo[0], r->lon)) * cos(r->lat * DEGTORAD));
  double g[3] = { geo[0], geo[1], 0 };
  swe_sol_eclipse_how(tret[0], SEFLG_SWIEPH, g, attr2, serr);
  int cat_sol_saros_ok = ((int) attr2[9] == r->saros);
  double cat_sol_dur_s = 0;
  if (r->dur > 0) {
    swe_sol_eclipse_when_loc(tret[0] - 0.2, SEFLG_SWIEPH, g, tl, attr2, 0, serr);
    cat_sol_dur_s = (tl[3] - tl[2]) * 86400 - r->dur;
  }
  CHECK_EQUALS_I(cat_sol_type_ok, 1);
  CHECK_EQUALS_I(cat_sol_saros_ok, 1);
  CHECK_EQUALS_D(cat_sol_td_s, 0.0);
  CHECK_EQUALS_D(cat_sol_gamma, 0.0);
  CHECK_EQUALS_D(cat_sol_place_deg, 0.0);
  CHECK_EQUALS_D(cat_sol_dur_s, 0.0);
  if (noncentral) {
    // NASA gives the fraction of the diameter covered (about attr[0]); attr[8]
    // was the ratio attr[1] until 28-nov-2026, now NASA's value
    double cat_sol_mag_nc = attr[0] - r->mag, nc_mag8_diff = attr[8] - r->mag;
    CHECK_EQUALS_D(cat_sol_mag_nc, 0.0);
    CHECK_D(nc_mag8_diff);
    CHECK_EQUALS_D(nc_mag8_diff, 0.0);
  } else {
    double cat_sol_mag = attr[8] - r->mag;
    CHECK_EQUALS_D(cat_sol_mag, 0.0);
  }
  }

TESTCASE(2,"lunar eclipses 2001 - 2100 vs NASA: type, Saros, time, gamma, magnitudes, durations") {
  const struct lun_row *r = &lun_rows[GET_I(idx)];
  double tret[10], attr[20];
  swe_set_delta_t_userdef(r->dt / 86400.0);
  int rc = swe_lun_eclipse_when(swe_julday(r->y, r->m, r->d, 0, SE_GREG_CAL) - 1, SEFLG_SWIEPH, 0, tret, 0, serr);
  CHECK_I(rc);
  if (rc <= 0) return;
  swe_lun_eclipse_how(tret[0], SEFLG_SWIEPH, NULL, attr, serr);
  double tjd = tret[0] + r->dt / 86400.0;
  double td_s = (tjd - swe_julday(r->y, r->m, r->d, r->h + r->mi / 60.0 + r->s / 3600.0, SE_GREG_CAL)) * 86400;
  // penumbral eclipses (gamma 1.0 - 1.6) separately: up to 2.3 s, the least
  // apparent geocentric angle between the Moon and the anti-Sun point gives the same
  double cat_lun_td_s = 0, cat_lun_td_pen_s = 0;
  if (r->t1 == 'N') cat_lun_td_pen_s = td_s; else cat_lun_td_s = td_s;
  int type = r->t1 == 'N' ? SE_ECL_PENUMBRAL : r->t1 == 'P' ? SE_ECL_PARTIAL : SE_ECL_TOTAL;
  int cat_lun_type_ok = ((rc & (SE_ECL_PENUMBRAL | SE_ECL_PARTIAL | SE_ECL_TOTAL)) == type);
  int cat_lun_saros_ok = ((int) attr[9] == r->saros);
  double cat_lun_gamma = gamma_at(tjd, 0) - r->gamma;
  // attr[0] is 0 for penumbral eclipses, NASA gives the negative umbral magnitude
  double cat_lun_mag = fmax(fabs(attr[0] - fmax(r->umb, 0)), fabs(attr[1] - r->pen));
  double cat_lun_dur_min = 0;
  if (r->pen > 0.05) cat_lun_dur_min = fmax(cat_lun_dur_min, fabs((tret[7] - tret[6]) * 1440 - r->dpen));
  if (r->umb > 0.05) cat_lun_dur_min = fmax(cat_lun_dur_min, fabs((tret[3] - tret[2]) * 1440 - r->dpar));
  if (r->umb > 1.05) cat_lun_dur_min = fmax(cat_lun_dur_min, fabs((tret[5] - tret[4]) * 1440 - r->dtot));
  CHECK_EQUALS_I(cat_lun_type_ok, 1);
  CHECK_EQUALS_I(cat_lun_saros_ok, 1);
  CHECK_EQUALS_D(cat_lun_td_s, 0.0);
  CHECK_EQUALS_D(cat_lun_td_pen_s, 0.0);
  CHECK_EQUALS_D(cat_lun_gamma, 0.0);
  CHECK_EQUALS_D(cat_lun_mag, 0.0);
  CHECK_EQUALS_D(cat_lun_dur_min, 0.0);
  }

END_TESTSUITE
