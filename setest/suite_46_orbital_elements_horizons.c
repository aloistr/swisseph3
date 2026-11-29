#include "testsuite_facade.h"

TESTSUITE(46,"swe_get_orbital_elements( ) vs JPL Horizons osculating elements")

// Added 2026-11-27. JPL Horizons API, EPHEM_TYPE ELEMENTS, heliocentric
// (500@10), ecliptic J2000, TDB, retrieved 27-nov-2026
// (/udn/test3x/horizons/cache/elements_<code>.txt); Mercury (199), Mars
// (499), Jupiter barycentre (5; the body centre 599 moves with the moons).
// Horizons uses GM(Sun) + GM(planet), as swe_get_orbital_elements() without
// SEFLG_ORBEL_AA. The J2000 ecliptic of Horizons has the obliquity 84381.448
// arcsec (IAU 1976), SE 84381.406: inclination, node and argument of
// perihelion differ by this frame (node and argument in opposite
// directions, more for small inclinations); semimajor axis, eccentricity
// and the mean longitude (node + argument + mean anomaly) do not.
// 46.2, 46.3: swe_nod_aps() with SEFLG_J2000 (osculating perihelion); until
// 27-nov-2026 nutation added and the J2000 obliquity used for points of date
// (fixed: ad954ca, frame bias c0849b4; setest.md). 46.4: output flags of
// swe_nod_aps() consistent, also SEFLG_SIDEREAL (nutation added until ad954ca).

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

// code, JD (TDB), e, i, node, argument of perihelion, mean anomaly (deg), a (km)
static const struct { int code; double jd, e, incl, node, w, ma, a_km; } hor[] = {
  { 199, 2451545.000000000, 2.056302933705567E-01, 7.005014303275355E+00, 4.833053855197922E+01, 2.912428165737838E+01, 1.747958829169579E+02, 5.790906829452708E+07 },
  { 199, 2460676.500000000, 2.056388859154261E-01, 7.003502017708398E+00, 4.829980532881731E+01, 2.919561108948743E+01, 1.039465145977117E+02, 5.790912226027437E+07 },
  { 499, 2451545.000000000, 9.331510145811761E-02, 1.849876477109795E+00, 4.956200565858587E+01, 2.865373830861814E+02, 1.935648274730694E+01, 2.279391329739321E+08 },
  { 499, 2460676.500000000, 9.343026241683372E-02, 1.847583389630714E+00, 4.948673257018439E+01, 2.867114828288203E+02, 1.244448881953490E+02, 2.279477777201247E+08 },
  { 5, 2451545.000000000, 4.877487762533089E-02, 1.304625372771513E+00, 1.004916213525931E+02, 2.750660120162461E+02, 1.881846789343971E+01, 7.785472065112798E+08 },
  { 5, 2460676.500000000, 4.828782921343010E-02, 1.303574694841987E+00, 1.005181108360165E+02, 2.735179614561354E+02, 5.907371736691861E+01, 7.782705456449131E+08 },
};

TESTCASE(1,"elements vs Horizons") {
  int idx = GET_I(idx);
  int ipl = (hor[idx].code == 199) ? SE_MERCURY : (hor[idx].code == 499) ? SE_MARS : SE_JUPITER;
  double d[50];
  int rc = swe_get_orbital_elements(hor[idx].jd, ipl, SEFLG_SWIEPH | SEFLG_J2000, d, serr);
  CHECK_I(rc);
  double a_rel = d[0] / (hor[idx].a_km / 149597870.7) - 1;
  double e_diff = d[1] - hor[idx].e;
  double meanlon_arcsec = swe_difdeg2n(d[3] + d[4] + d[6], hor[idx].node + hor[idx].w + hor[idx].ma) * 3600;
  CHECK_EQUALS_D(a_rel, 0.0);
  CHECK_EQUALS_D(e_diff, 0.0);
  CHECK_EQUALS_D(meanlon_arcsec, 0.0);
  // frame dependent: recorded
  double incl_arcsec = (d[2] - hor[idx].incl) * 3600;
  double node_arcsec = swe_difdeg2n(d[3], hor[idx].node) * 3600;
  CHECK_D(incl_arcsec);
  CHECK_D(node_arcsec);
  }

// direction of the perihelion from elements (deg), rotated from an ecliptic
// with obliquity eps_from (arcsec) to one with eps_to; returns lon, lat (deg)
static void peri_dir(double node, double incl, double w, double eps_from, double eps_to, double *lon, double *lat) {
  double O = node * DEGTORAD, i = incl * DEGTORAD, om = w * DEGTORAD;
  double p[3] = { cos(O) * cos(om) - sin(O) * sin(om) * cos(i), sin(O) * cos(om) + cos(O) * sin(om) * cos(i), sin(om) * sin(i) };
  double a = (eps_from - eps_to) / 3600 * DEGTORAD;
  double y = p[1] * cos(a) - p[2] * sin(a), z = p[1] * sin(a) + p[2] * cos(a);
  *lon = atan2(y, p[0]) * RADTODEG;
  *lat = asin(z) * RADTODEG;
}

TESTCASE(2,"swe_nod_aps( ) osculating perihelion, heliocentric, SEFLG_J2000, vs Horizons elements, arcsec") {
  // vs Horizons 0.003 - 0.139 arcsec (before ad954ca: nutation added, J2000
  // obliquity for points of date, 13.9 arcsec)
  int idx = GET_I(idx);
  int ipl = (hor[idx].code == 199) ? SE_MERCURY : (hor[idx].code == 499) ? SE_MARS : SE_JUPITER;
  double xn[6], xd[6], xp[6], xa[6], lon, lat;
  int rc = swe_nod_aps(hor[idx].jd, ipl, SEFLG_SWIEPH | SEFLG_HELCTR | SEFLG_J2000, SE_NODBIT_OSCU, xn, xd, xp, xa, serr);
  CHECK_I(rc);
  // Horizons ecliptic: obliquity 84381.448, SE J2000 ecliptic 84381.406
  peri_dir(hor[idx].node, hor[idx].incl, hor[idx].w, 84381.448, 84381.406, &lon, &lat);
  double dlon = swe_difdeg2n(xp[0], lon) * cos(lat * DEGTORAD), dlat = xp[1] - lat;
  double nodaps_peri_arcsec = sqrt(dlon * dlon + dlat * dlat) * 3600;
  double nodaps_q_rel = xp[2] / (hor[idx].a_km * (1 - hor[idx].e) / 149597870.7) - 1;
  CHECK_EQUALS_D(nodaps_peri_arcsec, 0.0);
  CHECK_EQUALS_D(nodaps_q_rel, 0.0);
  }

TESTCASE(3,"swe_nod_aps( ) SEFLG_J2000: perihelion vs swe_get_orbital_elements( ), nutation, 1000 - 3000, arcsec") {
  int ipl = GET_I(ipl), year = GET_I(year);
  double jd = swe_julday(year, 1, 1, 0, SE_GREG_CAL), d[50], xn[6], xd[6], xp[6], xa[6], yp[6], lon, lat;
  swe_get_orbital_elements(jd, ipl, SEFLG_SWIEPH, d, serr);
  peri_dir(d[3], d[2], d[4], 0, 0, &lon, &lat);
  swe_nod_aps(jd, ipl, SEFLG_SWIEPH | SEFLG_HELCTR | SEFLG_J2000 | SEFLG_NONUT, SE_NODBIT_OSCU, xn, xd, xp, xa, serr);
  double dlon = swe_difdeg2n(xp[0], lon) * cos(lat * DEGTORAD), dlat = xp[1] - lat;
  // 0.013 arcsec (before ad954ca up to 466 arcsec in 3000: obliquity of J2000)
  double nodaps_elem_arcsec = sqrt(dlon * dlon + dlat * dlat) * 3600;
  CHECK_EQUALS_D(nodaps_elem_arcsec, 0.0);
  // SEFLG_J2000 alone equals SEFLG_J2000 | SEFLG_NONUT, as in swe_calc( ) (since ad954ca)
  swe_nod_aps(jd, ipl, SEFLG_SWIEPH | SEFLG_HELCTR | SEFLG_J2000, SE_NODBIT_OSCU, xn, xd, yp, xa, serr);
  double nodaps_nut_arcsec = swe_difdeg2n(yp[0], xp[0]) * 3600;
  CHECK_EQUALS_D(nodaps_nut_arcsec, 0.0);
  }

TESTCASE(4,"swe_nod_aps( ) output flags: equatorial, XYZ, J2000 equatorial, sidereal, arcsec") {
  int ipl = GET_I(ipl), method = GET_I(method);
  double jd = 2460676.5, e[4][6], q[4][6], z[4][6], je[4][6], jq[4][6], s[4][6], n[6], aya;
  int f = SEFLG_SWIEPH | (ipl == SE_MOON ? 0 : SEFLG_HELCTR);
  swe_calc(jd, SE_ECL_NUT, 0, n, serr);
  swe_nod_aps(jd, ipl, f, method, e[0], e[1], e[2], e[3], serr);
  swe_nod_aps(jd, ipl, f | SEFLG_EQUATORIAL, method, q[0], q[1], q[2], q[3], serr);
  swe_nod_aps(jd, ipl, f | SEFLG_XYZ, method, z[0], z[1], z[2], z[3], serr);
  swe_nod_aps(jd, ipl, f | SEFLG_J2000 | SEFLG_NONUT, method, je[0], je[1], je[2], je[3], serr);
  swe_nod_aps(jd, ipl, f | SEFLG_J2000 | SEFLG_NONUT | SEFLG_EQUATORIAL, method, jq[0], jq[1], jq[2], jq[3], serr);
  swe_set_sid_mode(SE_SIDM_LAHIRI, 0, 0);
  swe_nod_aps(jd, ipl, f | SEFLG_SIDEREAL, method, s[0], s[1], s[2], s[3], serr);
  swe_get_ayanamsa_ex(jd, SEFLG_SWIEPH, &aya, serr);
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  double nodaps_flags_arcsec = 0, nodaps_sid_arcsec = 0;
  for (int k = 0; k < 4; k++) {
    double c[6], cz[3], cj[6], d;
    // ecliptic of date -> equator: true obliquity
    swe_cotrans(e[k], c, -n[0]);
    d = fmax(fabs(swe_difdeg2n(c[0], q[k][0]) * cos(c[1] * DEGTORAD)), fabs(c[1] - q[k][1])) * 3600;
    if (d > nodaps_flags_arcsec) nodaps_flags_arcsec = d;
    cz[0] = swe_degnorm(atan2(z[k][1], z[k][0]) * RADTODEG);
    cz[1] = atan2(z[k][2], sqrt(z[k][0] * z[k][0] + z[k][1] * z[k][1])) * RADTODEG;
    d = fmax(fabs(swe_difdeg2n(cz[0], e[k][0])), fabs(cz[1] - e[k][1])) * 3600;
    if (d > nodaps_flags_arcsec) nodaps_flags_arcsec = d;
    swe_cotrans(je[k], cj, -84381.406 / 3600);
    d = fmax(fabs(swe_difdeg2n(cj[0], jq[k][0]) * cos(cj[1] * DEGTORAD)), fabs(cj[1] - jq[k][1])) * 3600;
    if (d > nodaps_flags_arcsec) nodaps_flags_arcsec = d;
    // sidereal = tropical - ayanamsa, as swe_calc( ) (until ad954ca + nutation in longitude)
    d = swe_difdeg2n(s[k][0], e[k][0] - aya) * 3600;
    if (fabs(d) > fabs(nodaps_sid_arcsec)) nodaps_sid_arcsec = d;
  }
  CHECK_EQUALS_D(nodaps_flags_arcsec, 0.0);
  CHECK_EQUALS_D(nodaps_sid_arcsec, 0.0);
  }

END_TESTSUITE
