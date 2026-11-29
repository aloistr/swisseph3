#include "testsuite_facade.h"

TESTSUITE(45,"Eclipse and occultation attributes: magnitude and obscuration vs the geometry of two discs")

// Added 2026-11-27. swe_sol_eclipse_how() and swe_lun_occult_when_loc()
// return attr[0] magnitude, attr[1] ratio of the diameters, attr[2]
// obscuration ("fraction of solar disc covered by moon", "fraction of
// object's disc covered by moon", swephprg3.md), attr[7] distance of the
// centres. From attr[1], attr[7] and the topocentric radius of the Sun the
// magnitude and the overlap area of two discs follow. 45.1 at 19 times of a
// local solar eclipse (total, annular, partial). 45.2 at the maximum of total
// occultations of planets. For SE_ECL_TOTAL attr[2] is the ratio of the disc
// areas, i.e. more than 1 (solar 1.118, planets about 30000): 514da09 had
// set it to 1, reverted 28-nov-2026 on Dieter's wish (the ratio tells how
// much larger the lunar disc is); checked: overlap, or this ratio in totality.
// 45.3: 21 lunar eclipses of Saros 123 and 136 (1087 - 2960) vs the NASA
// catalog (rows below): type, Saros, gamma, magnitudes, durations, time of
// greatest eclipse; no finding (setest.md).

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

// area of the intersection of two discs of radii R and r with centres d apart
static double overlap(double R, double r, double d) {
  if (d >= R + r) return 0;
  if (d <= fabs(R - r)) return M_PI * fmin(R, r) * fmin(R, r);
  double a = acos((d * d + R * R - r * r) / (2 * d * R)), b = acos((d * d + r * r - R * R) / (2 * d * r));
  return R * R * a + r * r * b - 0.5 * sqrt((-d + R + r) * (d + R - r) * (d - R + r) * (d + R + r));
}

TESTCASE(1,"local solar eclipse: magnitude and obscuration vs geometry, largest difference") {
  double geo[3] = { GET_D(geolon), GET_D(geolat), 0 }, tret[10], attr[20], x[6];
  int rc = swe_sol_eclipse_when_loc(GET_D(jd), SEFLG_SWIEPH, geo, tret, attr, 0, serr);
  CHECK_I(rc);
  if (rc <= 0) return;
  double dmag = 0, dobs = 0, obs_max = 0;
  swe_set_topo(geo[0], geo[1], geo[2]);
  for (int j = 1; j < 20; j++) {
    double t = tret[1] + (tret[4] - tret[1]) * j / 20.0;
    swe_sol_eclipse_how(t, SEFLG_SWIEPH, geo, attr, serr);
    swe_calc_ut(t, SE_SUN, SEFLG_SWIEPH | SEFLG_TOPOCTR, x, serr);
    // attr[1] with the lunar radius of the umbra (* 0.99916, NASA's k =
    // 0.2722810, since 28-nov-2026), attr[0] and attr[2] with the full radius
    double rs = asin(696000.0 / (x[2] * 149597870.7)) * RADTODEG, ru = rs * attr[1], rm = ru / 0.99916, d = attr[7];
    double mag = (rs + rm - d) / (2 * rs), obs = overlap(rs, rm, d) / (M_PI * rs * rs);
    // total (decided with the umbra): attr[2] is the ratio of the disc areas
    // (more than 1; kept on Dieter's wish, 28-nov-2026)
    if (d + rs <= ru) obs = rm * rm / (rs * rs);
    if (fabs(attr[0] - mag) > dmag) dmag = fabs(attr[0] - mag);
    if (fabs(attr[2] - obs) > dobs) dobs = fabs(attr[2] - obs);
    if (attr[2] > obs_max) obs_max = attr[2];
  }
  double mag_geometry = dmag;
  CHECK_EQUALS_D(mag_geometry, 0.0);
  double obs_geometry = dobs;
  CHECK_EQUALS_D(obs_geometry, 0.0);
  CHECK_D(obs_max);
  }

TESTCASE(2,"total occultation of a planet: obscuration at the maximum") {
  double geo[3] = { GET_D(geolon), GET_D(geolat), 0 }, tret[10], attr[20];
  int ipl = GET_I(ipl);
  int rc = swe_lun_occult_when_loc(GET_D(jd), ipl, NULL, SEFLG_SWIEPH, geo, tret, attr, 0, serr);
  CHECK_I(rc);
  if (rc <= 0) return;
  // ratio of the disc areas Moon / planet (about 30000), recorded
  double occ_obscuration = attr[2];
  CHECK_D(occ_obscuration);
  }

// NASA lunar eclipse Saros catalog, Espenak and Meeus, rows of Saros 123 and
// 136 (eclipse.gsfc.nasa.gov/LEsaros/LEsaros123.html, 136.html, read
// 27-nov-2026; VSOP87, ELP-2000/82, n-dot -25.858): Saros, member (Seq. Num.),
// calendar date (Julian before 1582 Oct 15), TD of greatest eclipse (h, m, s),
// Delta T of the table (s), type (N, P, T), gamma, penumbral and umbral
// magnitude, durations penumbral, partial, total (minutes, 0 for "-").
static const struct lun_row { int saros, member, y, m, d, h, mi, s; double dt; char type; double gamma, pen, umb, dpen, dpar, dtot; } lun_rows[] = {
  { 123,  1, 1087,  8, 16, 21, 27, 44, 1132, 'N', -1.5358, 0.0343, -0.9548,  51.8,   0.0,   0.0 },
  { 123,  2, 1105,  8, 27,  5,  2, 14, 1056, 'N', -1.4880, 0.1251, -0.8699,  98.6,   0.0,   0.0 },
  { 123, 10, 1249, 11, 21, 21, 38,  8,  597, 'N', -1.3179, 0.4603, -0.5806, 189.8,   0.0,   0.0 },
  { 123, 20, 1430,  3, 10,  7, 26, 31,  277, 'N', -1.2119, 0.6625, -0.3935, 230.5,   0.0,   0.0 },
  { 123, 30, 1610,  7,  6,  4,  8,  3,  107, 'P', -0.5273, 1.9212,  0.8600, 349.4, 199.1,   0.0 },
  { 123, 40, 1790, 10, 23,  0, 40, 41,   16, 'T',  0.1296, 2.6678,  1.5734, 376.7, 233.6, 100.9 },
  { 123, 50, 1971,  2, 10,  7, 45, 21,   41, 'T',  0.2741, 2.4026,  1.3082, 369.5, 224.7,  82.2 },
  { 123, 53, 2025,  3, 14,  6, 59, 56,   75, 'T',  0.3484, 2.2595,  1.1784, 362.6, 218.3,  65.4 },
  { 123, 60, 2151,  5, 30,  9,  9, 10,  331, 'P',  0.7403, 1.5216,  0.4780, 318.6, 155.1,   0.0 },
  { 123, 71, 2349,  9, 27, 14, 12, 31,  876, 'N',  1.4935, 0.1259, -0.8907, 101.4,   0.0,   0.0 },
  { 123, 72, 2367, 10,  8, 21, 52, 39,  938, 'N',  1.5336, 0.0521, -0.9642,  65.4,   0.0,   0.0 },
  { 136,  1, 1680,  4, 13, 23, 18,  0,   14, 'N',  1.5494, 0.0560, -1.0254,  73.6,   0.0,   0.0 },
  { 136,  2, 1698,  4, 25,  6, 11, 31,    8, 'N',  1.4876, 0.1675, -0.9101, 125.8,   0.0,   0.0 },
  { 136, 10, 1842,  7, 22, 10, 47, 38,    6, 'P',  0.8383, 1.3480,  0.2917, 311.6, 126.5,   0.0 },
  { 136, 20, 2022, 11,  8, 11,  0, 22,   73, 'T',  0.2570, 2.4143,  1.3589, 353.9, 219.8,  85.0 },
  { 136, 30, 2203,  2, 26, 22, 20, 39,  449, 'T',  0.1500, 2.5964,  1.5692, 343.9, 219.5,  96.1 },
  { 136, 40, 2383,  6, 16,  3, 39, 21,  994, 'T', -0.3291, 2.2398,  1.2682, 322.2, 205.5,  73.0 },
  { 136, 50, 2563, 10,  3,  6, 51,  7, 1745, 'P', -0.9842, 1.0318,  0.0718, 247.7,  58.2,   0.0 },
  { 136, 60, 2744,  1, 21, 20, 23, 11, 2704, 'N', -1.1723, 0.6919, -0.2785, 208.9,   0.0,   0.0 },
  { 136, 71, 2942,  5, 21, 17,  1, 36, 3999, 'N', -1.4688, 0.1397, -0.8146,  99.3,   0.0,   0.0 },
  { 136, 72, 2960,  6,  1,  0, 45, 28, 4129, 'N', -1.5287, 0.0294, -0.9242,  46.1,   0.0,   0.0 },
};

TESTCASE(3,"lunar eclipses 1087 - 2960 vs NASA Saros catalog: time, type, gamma, magnitudes, durations, Saros") {
  const struct lun_row *r = &lun_rows[GET_I(idx)];
  int cal = (r->y * 10000 + r->m * 100 + r->d < 15821015) ? SE_JUL_CAL : SE_GREG_CAL;
  double tret[10], attr[20], xm[6], xs[6], u[3], p[3], mu = 0;
  swe_set_delta_t_userdef(r->dt / 86400);
  int rc = swe_lun_eclipse_when(swe_julday(r->y, r->m, r->d, 0, cal) - 1, SEFLG_SWIEPH, 0, tret, 0, serr);
  CHECK_I(rc);
  swe_lun_eclipse_how(tret[0], SEFLG_SWIEPH, NULL, attr, serr);
  // gamma: distance of the Moon's centre from the shadow axis (anti-Sun
  // direction through the geocentre) in Earth radii, + north of the axis
  double tjd = tret[0] + r->dt / 86400;
  swe_calc(tjd, SE_MOON, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_XYZ, xm, serr);
  swe_calc(tjd, SE_SUN, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_XYZ, xs, serr);
  swe_set_delta_t_userdef(SE_DELTAT_AUTOMATIC);
  double ds = sqrt(xs[0] * xs[0] + xs[1] * xs[1] + xs[2] * xs[2]);
  for (int k = 0; k < 3; k++) {
    u[k] = -xs[k] / ds;
    mu += xm[k] * u[k];
  }
  for (int k = 0; k < 3; k++) p[k] = xm[k] - mu * u[k];
  double gamma = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) * 149597870.7 / 6378.137 * (p[2] < 0 ? -1 : 1);
  // the epochs farther than 200 years from 2000 get their own tolerance
  double td_s = (tjd - swe_julday(r->y, r->m, r->d, r->h + r->mi / 60.0 + r->s / 3600.0, cal)) * 86400;
  double lun_td_s = 0, lun_td_far_s = 0;
  if (abs(r->y - 2000) <= 200) lun_td_s = td_s; else lun_td_far_s = td_s;
  char type = (rc & SE_ECL_TOTAL) ? 'T' : (rc & SE_ECL_PARTIAL) ? 'P' : (rc & SE_ECL_PENUMBRAL) ? 'N' : '?';
  int lun_type_ok = (type == r->type);
  double lun_gamma = gamma - r->gamma;
  // attr[0] is 0 for penumbral eclipses, NASA gives the negative umbral magnitude
  double lun_mag = fmax(fabs(attr[0] - fmax(r->umb, 0)), fabs(attr[1] - r->pen));
  double lun_dur_min = fmax(fabs((tret[7] - tret[6]) * 1440 - r->dpen),
                       fmax(fabs((tret[3] - tret[2]) * 1440 - r->dpar), fabs((tret[5] - tret[4]) * 1440 - r->dtot)));
  int lun_saros_ok = ((int) attr[9] == r->saros && (int) attr[10] == r->member);
  CHECK_EQUALS_D(lun_td_s, 0.0);
  CHECK_EQUALS_D(lun_td_far_s, 0.0);
  CHECK_EQUALS_I(lun_type_ok, 1);
  CHECK_EQUALS_D(lun_gamma, 0.0);
  CHECK_EQUALS_D(lun_mag, 0.0);
  CHECK_EQUALS_D(lun_dur_min, 0.0);
  CHECK_EQUALS_I(lun_saros_ok, 1);
  }

END_TESTSUITE
