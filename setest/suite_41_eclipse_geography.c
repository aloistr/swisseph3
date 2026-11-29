#include "testsuite_facade.h"

TESTSUITE(41,"Solar eclipse geography: swe_sol_eclipse_where( ) vs NASA and along the central line")

// Added 2026-11-27. 41.1 compares the central line of swe_sol_eclipse_where()
// with NASA (eclipse.gsfc.nasa.gov, path tables of 2017-08-21 and 2024-04-08,
// with NASA's Delta T 68.4 s and 70.6 s; rows in
// /udn/test3x/horizons/cache/nasa_central_line_2017_2024.txt). 41.2: along
// the central line of an eclipse, the topocentric centres of Sun and Moon
// at the place given by swe_sol_eclipse_where() must coincide
// (swe_sol_eclipse_how() attr[7], elongation; it agrees with swe_calc()
// topocentric). Until c2a6016 eclipse_where() took the latitude of the point
// scaled for the oblateness: up to 45 km off (setest.md); since then NASA
// 2017 within 0.16 km, 2024 within 3.1 km; elongation 0.17 arcsec. 41.3 - 41.5 compare
// with an independent computation: central line begin/end = tangency of the
// shadow axis with the ellipsoid; first/last contact of the penumbra = the
// minimum over the ellipsoid of separation minus radii crosses 0; the
// partial occultation of Jupiter on 2001-05-21 (overlap 4.2 arcsec) is
// missed by the search (with the patch: 0.2 s, 6.2 s, found).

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

// NASA central line: date, UT, Delta T (s), latitude, longitude (degrees and minutes as printed)
static const struct { int y, m, d, hh, mm; double dt, lat, lon; } nasa[] = {
  {2024, 4, 8, 16, 42, 70.6, -(5 + 50.2 / 60), -(148 + 7.8 / 60)},
  {2024, 4, 8, 18, 18, 70.6, 25 + 29.1 / 60, -(103 + 56.8 / 60)},
  {2024, 4, 8, 19, 52, 70.6, 49 + 3.9 / 60, -(37 + 15.7 / 60)},
  {2017, 8, 21, 16, 50, 68.4, 41 + 29.2 / 60, -(162 + 51.0 / 60)},
  {2017, 8, 21, 18, 26, 68.4, 36 + 53.3 / 60, -(87 + 29.5 / 60)},
  {2017, 8, 21, 20, 0, 68.4, 13 + 34.6 / 60, -(37 + 39.5 / 60)},
};

TESTCASE(1,"central line vs NASA path tables, km") {
  int idx = GET_I(idx);
  double geo[10], attr[20];
  double t = swe_julday(nasa[idx].y, nasa[idx].m, nasa[idx].d, nasa[idx].hh + nasa[idx].mm / 60.0, SE_GREG_CAL);
  swe_set_delta_t_userdef(nasa[idx].dt / 86400);
  int rc = swe_sol_eclipse_where(t, SEFLG_SWIEPH, geo, attr, serr);
  CHECK_I(rc);
  double dlat_km = (geo[1] - nasa[idx].lat) * 111.2;
  double dlon_km = (geo[0] - nasa[idx].lon) * 111.2 * cos(geo[1] * DEGTORAD);
  double nasa_km = sqrt(dlat_km * dlat_km + dlon_km * dlon_km);
  CHECK_D(nasa_km);
  CHECK_EQUALS_D(nasa_km, 0.0);
  }

TESTCASE(2,"along the central line: Sun and Moon centres coincide at the place of swe_sol_eclipse_where( )") {
  double jd = GET_D(jd), tret[10], geo[10], attr[20], at[20];
  int ifltype = GET_I(ifltype);
  int rc = swe_sol_eclipse_when_glob(jd, SEFLG_SWIEPH, ifltype, tret, 0, serr);
  CHECK_I(rc);
  if (rc <= 0) return;
  double max_elong_arcsec = 0;
  for (int k = 0; k <= 20; k++) {
    double t = tret[6] + (tret[7] - tret[6]) * k / 20.0;
    if (swe_sol_eclipse_where(t, SEFLG_SWIEPH, geo, attr, serr) < 0) continue;
    double g[3] = { geo[0], geo[1], 0 };
    swe_sol_eclipse_how(t, SEFLG_SWIEPH, g, at, serr);
    if (at[7] * 3600 > max_elong_arcsec) max_elong_arcsec = at[7] * 3600;
  }
  CHECK_D(max_elong_arcsec);
  CHECK_EQUALS_D(max_elong_arcsec, 0.0);
  }

// independent geometry (41.3 - 41.5): apparent geocentric positions as in eclipse_where(), ellipsoid
// a = 6378.137 km, f = 1/298.257223563 (WGS84, sweph.h; used by swecl.c since
// 27-nov-2026, before a = 6378.140 km, f = 1/298.25642), radii of swecl.c (Sun 696000 km, Moon 1738.15 km;
// for the umbra 1738.15 * 0.99916 km, NASA's k = 0.2722810, swecl.c MOON_UMBRA_FACTOR since 28-nov-2026)
static double ga = 6378.137, gf = 1 / 298.257223563, gau = 149597870.7;
static double gS[3], gM[3], gR = 696000.0;
static int g_umbra = 0;   // 1: umbra (separation minus the difference of the radii)
static void gpos(double tut, int ipl) {
  double x[6], tt = tut + swe_deltat_ex(tut, SEFLG_SWIEPH, serr);
  swe_calc(tt, ipl, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_XYZ, x, serr);
  for (int i = 0; i < 3; i++) gS[i] = x[i] * gau;
  swe_calc(tt, SE_MOON, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_XYZ, x, serr);
  for (int i = 0; i < 3; i++) gM[i] = x[i] * gau;
}
// distance of the shadow axis from the geocentre in the frame with z / (1 - f), minus a (km)
static double axis_minus_a(double tut) {
  double m[3], e[3], ee, s;
  gpos(tut, SE_SUN);
  for (int i = 0; i < 3; i++) { m[i] = gM[i]; e[i] = gM[i] - gS[i]; }
  m[2] /= (1 - gf); e[2] /= (1 - gf);
  ee = sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]);
  for (int i = 0; i < 3; i++) e[i] /= ee;
  s = m[0] * e[0] + m[1] * e[1] + m[2] * e[2];
  return sqrt(m[0] * m[0] + m[1] * m[1] + m[2] * m[2] - s * s) - ga;
}
// at a point of the ellipsoid (geodetic latitude phi, right ascension alp): separation minus radii (rad)
static double gpt(double phi, double alp) {
  double e2 = gf * (2 - gf), sp = sin(phi), cp = cos(phi), N = ga / sqrt(1 - e2 * sp * sp);
  double p[3] = { N * cp * cos(alp), N * cp * sin(alp), N * (1 - e2) * sp }, s[3], m[3];
  for (int i = 0; i < 3; i++) { s[i] = gS[i] - p[i]; m[i] = gM[i] - p[i]; }
  double ds = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]), dm = sqrt(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]);
  double cx = s[1] * m[2] - s[2] * m[1], cy = s[2] * m[0] - s[0] * m[2], cz = s[0] * m[1] - s[1] * m[0];
  double sep = atan2(sqrt(cx * cx + cy * cy + cz * cz), s[0] * m[0] + s[1] * m[1] + s[2] * m[2]);
  if (g_umbra)
    return sep - fabs(asin(1738.15 * 0.99916 / dm) - asin(gR / ds));
  return sep - asin(gR / ds) - asin(1738.15 / dm);
}
// minimum over the ellipsoid of separation minus radii: grid of 3 deg, then descent
static double overlap_min(double tut, int ipl) {
  double best = 1e9, bp = 0, ba = 0;
  gpos(tut, ipl);
  for (int i = -90; i <= 90; i += 3) for (int k = 0; k < 360; k += 3) {
    double v = gpt(i * DEGTORAD, k * DEGTORAD);
    if (v < best) { best = v; bp = i * DEGTORAD; ba = k * DEGTORAD; }
  }
  for (double st = 1.5 * DEGTORAD; st > 1e-9; st /= 2) {
    int moved = 1;
    while (moved) {
      moved = 0;
      double c[4][2] = { { bp + st, ba }, { bp - st, ba }, { bp, ba + st }, { bp, ba - st } };
      for (int j = 0; j < 4; j++) {
        if (fabs(c[j][0]) > M_PI / 2) continue;
        double v = gpt(c[j][0], c[j][1]);
        if (v < best) { best = v; bp = c[j][0]; ba = c[j][1]; moved = 1; }
      }
    }
  }
  return best;
}
// root of f between t0 and t1 by bisection
static double root_axis(double t0, double t1) {
  double f0 = axis_minus_a(t0);
  for (int k = 0; k < 50; k++) { double tm = (t0 + t1) / 2, fm = axis_minus_a(tm); if ((fm > 0) == (f0 > 0)) { t0 = tm; f0 = fm; } else t1 = tm; }
  return (t0 + t1) / 2;
}
static double root_overlap(double t0, double t1) {
  double f0 = overlap_min(t0, SE_SUN);
  for (int k = 0; k < 40; k++) { double tm = (t0 + t1) / 2, fm = overlap_min(tm, SE_SUN); if ((fm > 0) == (f0 > 0)) { t0 = tm; f0 = fm; } else t1 = tm; }
  return (t0 + t1) / 2;
}

TESTCASE(3,"central line begin and end vs the exact tangency of the shadow axis with the ellipsoid, s") {
  double jd = GET_D(jd), tret[10];
  int ifltype = GET_I(ifltype);
  int rc = swe_sol_eclipse_when_glob(jd, SEFLG_SWIEPH, ifltype, tret, 0, serr);
  CHECK_I(rc);
  if (rc <= 0) return;
  double cl_begin_s = (tret[6] - root_axis(tret[0] - 0.2, tret[0])) * 86400;
  double cl_end_s = (tret[7] - root_axis(tret[0], tret[0] + 0.2)) * 86400;
  CHECK_D(cl_begin_s);
  CHECK_D(cl_end_s);
  CHECK_EQUALS_D(cl_begin_s, 0.0);
  CHECK_EQUALS_D(cl_end_s, 0.0);
  }

TESTCASE(4,"first and last contact of penumbra and umbra vs brute force over the ellipsoid, s") {
  double jd = GET_D(jd), tret[10];
  int rc = swe_sol_eclipse_when_glob(jd, SEFLG_SWIEPH, 0, tret, 0, serr);
  CHECK_I(rc);
  if (rc <= 0) return;
  double p1_s = (tret[2] - root_overlap(tret[0] - 0.15, tret[0] - 0.02)) * 86400;
  double p4_s = (tret[3] - root_overlap(tret[0] + 0.02, tret[0] + 0.15)) * 86400;
  CHECK_D(p1_s);
  CHECK_D(p4_s);
  CHECK_EQUALS_D(p1_s, 0.0);
  CHECK_EQUALS_D(p4_s, 0.0);
  // umbra: first and last contact (tret[4], tret[5])
  g_umbra = 1;
  double u1_s = (tret[4] - root_overlap(tret[0] - 0.12, tret[0] - 0.001)) * 86400;
  double u4_s = (tret[5] - root_overlap(tret[0] + 0.001, tret[0] + 0.12)) * 86400;
  g_umbra = 0;
  CHECK_D(u1_s);
  CHECK_D(u4_s);
  CHECK_EQUALS_D(u1_s, 0.0);
  CHECK_EQUALS_D(u4_s, 0.0);
  }

TESTCASE(5,"partial occultation of Jupiter 2001-05-21: exists (brute force), found by the search?") {
  double tret[10];
  gR = 71492.0;
  double jup_overlap_arcsec = overlap_min(2452053.8157, SE_JUPITER) * RADTODEG * 3600;
  gR = 696000.0;
  CHECK_D(jup_overlap_arcsec);
  int rc = swe_lun_occult_when_glob(2452040.5, SE_JUPITER, NULL, SEFLG_SWIEPH, 0, tret, 0, serr);
  CHECK_I(rc);
  CHECK_D(tret[0]);
  int found_may = fabs(tret[0] - 2452053.8157) < 0.01;
  CHECK_I(found_may);
  }

// NASA Saros catalog rows (eclipse.gsfc.nasa.gov/SEsaros/SEsaros139, 145, 144.html, 27-nov-2026):
// start of the search, TD of greatest eclipse (h), latitude, longitude, magnitude, central duration (s),
// Saros series, member (1 + relative number - first relative number), Delta T of the table (s)
static const struct { double start, td_h, lat, lon, mag; int dur_s, saros, member; double dt; int ifltype; } saros_rows[] = {
  { 2460400.5, 18 + 18 / 60.0 + 29 / 3600.0, 25.3, -104.1, 1.0566, 268, 139, 30, 74, SE_ECL_TOTAL | SE_ECL_CENTRAL },
  { 2457980.5, 18 + 26 / 60.0 + 40 / 3600.0, 37.0, -87.7, 1.0306, 160, 145, 22, 70, SE_ECL_TOTAL | SE_ECL_CENTRAL },
  { 2460580.5, 18 + 46 / 60.0 + 13 / 3600.0, -22.0, -114.5, 0.9326, 445, 144, 17, 74, SE_ECL_ANNULAR | SE_ECL_CENTRAL },
};

TESTCASE(6,"greatest eclipse vs NASA Saros catalog: time, place, duration, Saros, magnitude") {
  int idx = GET_I(idx);
  double tret[10], geo[10], attr[20], tl[10], attr2[20];
  swe_set_delta_t_userdef(saros_rows[idx].dt / 86400);
  int rc = swe_sol_eclipse_when_glob(saros_rows[idx].start, SEFLG_SWIEPH, saros_rows[idx].ifltype, tret, 0, serr);
  CHECK_I(rc);
  if (rc <= 0) return;
  double td = tret[0] + saros_rows[idx].dt / 86400 - 0.5;
  double td_s = ((td - floor(td)) * 24 - saros_rows[idx].td_h) * 3600;
  swe_sol_eclipse_where(tret[0], SEFLG_SWIEPH, geo, attr, serr);
  double place_deg = fmax(fabs(geo[1] - saros_rows[idx].lat), fabs(swe_difdeg2n(geo[0], saros_rows[idx].lon)));
  double g[3] = { geo[0], geo[1], 0 };
  swe_sol_eclipse_how(tret[0], SEFLG_SWIEPH, g, attr, serr);
  swe_sol_eclipse_when_loc(tret[0] - 0.2, SEFLG_SWIEPH, g, tl, attr2, 0, serr);
  double dur_s = (tl[3] - tl[2]) * 86400 - saros_rows[idx].dur_s;
  int saros_ok = ((int) attr[9] == saros_rows[idx].saros && (int) attr[10] == saros_rows[idx].member);
  double nasa_mag_diff = attr[8] - saros_rows[idx].mag;
  CHECK_EQUALS_D(td_s, 0.0);
  CHECK_EQUALS_D(place_deg, 0.0);
  CHECK_EQUALS_D(dur_s, 0.0);
  CHECK_EQUALS_I(saros_ok, 1);
  CHECK_D(nasa_mag_diff);
  CHECK_EQUALS_D(nasa_mag_diff, 0.0);
  }

TESTCASE(7,"2024-04-08 vs EclipseWise (Espenak): maximum, place, U1, U4, Sun, central duration") {
  // www.eclipsewise.com/solar/SEprime/2001-2100/SE2024Apr08Tprime.html (read
  // 27-nov-2026): JPL DE405, Delta T 71.5 s, k (penumbra) 0.2725076, k (umbra)
  // 0.2722810; greatest eclipse 18:18:29.4 TD at 25d17.4'N 104d08.3'W, Sun
  // altitude 69.8, azimuth 149.4, central duration 04m28.13s; U1 16:40:00.7 TD,
  // U4 19:56:45.7 TD. U1, U4: -0.04, -0.16 s since 28-nov-2026 (umbra with
  // k = 0.2722810 as EclipseWise, MOON_UMBRA_FACTOR); before -1.56, +1.36 s
  // (since c2a6016; before that -1.14, -4.25 s), SE's larger lunar radius for the umbra
  double dt = 71.5, tret[10], geo[10], attr[20], tl[10], a2[20];
  swe_set_delta_t_userdef(dt / 86400);
  int rc = swe_sol_eclipse_when_glob(2460408.5, SEFLG_SWIEPH, 0, tret, 0, serr);
  CHECK_I(rc);
  double t0 = swe_julday(2024, 4, 8, 0, SE_GREG_CAL) - dt / 86400;
  double ew_max_s = (tret[0] - t0) * 86400 - (18 * 3600 + 18 * 60 + 29.4);
  double ew_u1_s = (tret[4] - t0) * 86400 - (16 * 3600 + 40 * 60 + 0.7);
  double ew_u4_s = (tret[5] - t0) * 86400 - (19 * 3600 + 56 * 60 + 45.7);
  swe_sol_eclipse_where(tret[0], SEFLG_SWIEPH, geo, attr, serr);
  double lat = 25 + 17.4 / 60, lon = -(104 + 8.3 / 60);
  double ew_place_km = sqrt(pow((geo[1] - lat) * 111.2, 2) + pow((geo[0] - lon) * 111.2 * cos(lat * DEGTORAD), 2));
  double g[3] = { geo[0], geo[1], 0 };
  swe_sol_eclipse_how(tret[0], SEFLG_SWIEPH, g, a2, serr);
  double ew_sun_deg = fmax(fabs(a2[5] - 69.8), fabs(swe_difdeg2n(swe_degnorm(a2[4] + 180), 149.4)));
  swe_sol_eclipse_when_loc(tret[0] - 0.2, SEFLG_SWIEPH, g, tl, a2, 0, serr);
  double ew_dur_s = (tl[3] - tl[2]) * 86400 - (4 * 60 + 28.13);
  CHECK_EQUALS_D(ew_max_s, 0.0);
  CHECK_EQUALS_D(ew_place_km, 0.0);
  CHECK_EQUALS_D(ew_sun_deg, 0.0);
  CHECK_EQUALS_D(ew_dur_s, 0.0);
  CHECK_D(ew_u1_s);
  CHECK_D(ew_u4_s);
  CHECK_EQUALS_D(ew_u1_s, 0.0);
  CHECK_EQUALS_D(ew_u4_s, 0.0);
  }

END_TESTSUITE
