#include "testsuite_facade.h"

TESTSUITE(25,"Invariants of the topocentric observer, ascendant and MC formulas, user ayanamsa")

// Added 2026-11-27. Self-checks; tolerances in tolerances.c (suite 25);
// measured maxima and findings in setest.md.

#define AU_M 149597870700.0
#define EARTH_RADIUS_M 6378137.0          // sweph.h, WGS84 (until 27-nov-2026 6378136.6)
#define EARTH_FLAT (1.0 / 298.257223563)  // sweph.h, WGS84 (until 27-nov-2026 1/298.25642)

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

TESTCASE(1,"topocentric observer: geocentric - topocentric position = observer on the ellipsoid") {
  double jd = GET_D(jd);
  double geopos[3] = { GET_D(geolon), GET_D(geolat), GET_D(geoalt) };
  int ipl = GET_I(ipl);
  int iflag = SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_XYZ | SEFLG_TRUEPOS;
  double xg[6], xt[6], xs[6], xst[6], ob[3], obs[3];
  swe_set_topo(geopos[0], geopos[1], geopos[2]);
  int rc = swe_calc_ut(jd, ipl, iflag, xg, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  swe_calc_ut(jd, ipl, iflag | SEFLG_TOPOCTR, xt, serr);
  // the same observer vector with the Sun
  swe_calc_ut(jd, SE_SUN, iflag, xs, serr);
  swe_calc_ut(jd, SE_SUN, iflag | SEFLG_TOPOCTR, xst, serr);
  for (int k = 0; k < 3; k++) {
    ob[k] = (xg[k] - xt[k]) * AU_M;
    obs[k] = (xs[k] - xst[k]) * AU_M;
  }
  double ob_sun_m = sqrt((ob[0] - obs[0]) * (ob[0] - obs[0]) + (ob[1] - obs[1]) * (ob[1] - obs[1]) + (ob[2] - obs[2]) * (ob[2] - obs[2]));
  CHECK_EQUALS_D(ob_sun_m, 0.0);
  // length: ellipsoid with the constants of sweph.h
  double cf = cos(geopos[1] * DEGTORAD), sf = sin(geopos[1] * DEGTORAD);
  double cc = 1 / sqrt(cf * cf + (1 - EARTH_FLAT) * (1 - EARTH_FLAT) * sf * sf);
  double ss = (1 - EARTH_FLAT) * (1 - EARTH_FLAT) * cc;
  double rxy = (EARTH_RADIUS_M * cc + geopos[2]) * cf, rz = (EARTH_RADIUS_M * ss + geopos[2]) * sf;
  double ob_len_m = sqrt(ob[0] * ob[0] + ob[1] * ob[1] + ob[2] * ob[2]);
  double len_expected = sqrt(rxy * rxy + rz * rz);
  CHECK_EQUALS_D(ob_len_m, len_expected);
  // direction: right ascension = apparent sidereal time + longitude,
  // declination = geocentric latitude, in the true equator of date
  double ra = (swe_sidtime(jd) * 15 + geopos[0]) * DEGTORAD;
  double good[3] = { rxy * cos(ra), rxy * sin(ra), rz };
  double c = (ob[0] * good[0] + ob[1] * good[1] + ob[2] * good[2]) / ob_len_m / len_expected;
  double ob_dir_arcsec = acos(c > 1 ? 1 : c) * RADTODEG * 3600;
  CHECK_EQUALS_D(ob_dir_arcsec, 0.0);
  }

// ascendant from ARMC, latitude, obliquity (degrees)
static double asc_formula(double armc, double lat, double eps) {
  double a = armc * DEGTORAD, e = eps * DEGTORAD, f = lat * DEGTORAD;
  return swe_degnorm(atan2(cos(a), -(sin(a) * cos(e) + tan(f) * sin(e))) * RADTODEG);
}

// longitude of the ecliptic point with right ascension ra (degrees)
static double ecl_lon_of_ra(double ra, double eps) {
  return swe_degnorm(atan2(sin(ra * DEGTORAD), cos(ra * DEGTORAD) * cos(eps * DEGTORAD)) * RADTODEG);
}

TESTCASE(2,"swe_houses_armc( ): ascendant, MC, equatorial ascendant = closed formulas") {
  double armc = GET_D(armc), geolat = GET_D(geolat), eps = GET_D(eps);
  double cusps[13], ascmc[10];
  int rc = swe_houses_armc(armc, geolat, eps, 'P', cusps, ascmc);
  CHECK_I(rc);
  double fasc = asc_formula(armc, geolat, eps);
  double fmc = ecl_lon_of_ra(armc, eps);
  double feqasc = ecl_lon_of_ra(armc + 90, eps);
  double ang_asc = fasc + swe_difdeg2n(ascmc[0], fasc);
  // inside the polar circle SE has its own convention for the ascendant
  int polar = fabs(geolat) > 90 - eps;
  double ang_mc = fmc + swe_difdeg2n(ascmc[1], fmc);
  double ang_eqasc = feqasc + swe_difdeg2n(ascmc[4], feqasc);
  if (!polar) {
    CHECK_EQUALS_D(ang_asc, fasc);
  }
  CHECK_EQUALS_D(ang_mc, fmc);
  CHECK_EQUALS_D(ang_eqasc, feqasc);
  }

TESTCASE(3,"user-defined ayanamsa (SE_SIDM_USER): value at t0 = ayan_t0") {
  double t0 = GET_D(t0), ayan_t0 = GET_D(ayan_t0), daya, dayan, xnut[6];
  int bits = GET_I(sidbits);
  swe_set_sid_mode(SE_SIDM_USER | bits, t0, ayan_t0);
  int rc = swe_get_ayanamsa_ex(t0, SEFLG_SWIEPH | SEFLG_NONUT, &dayan, serr);
  CHECK_I(rc);
  // the ayanamsa is returned in 0 .. 360
  double ua_t0 = ayan_t0 + swe_difdeg2n(dayan, ayan_t0);
  CHECK_EQUALS_D(ua_t0, ayan_t0);
  swe_get_ayanamsa_ex(t0, SEFLG_SWIEPH, &daya, serr);
  swe_calc(t0, SE_ECL_NUT, 0, xnut, serr);
  double ua_nut = daya - dayan;
  CHECK_EQUALS_D(ua_nut, xnut[2]);
  // t0 is TT: the UT version at t0 - Delta T
  swe_get_ayanamsa_ex_ut(t0 - swe_deltat_ex(t0, SEFLG_SWIEPH, serr), SEFLG_SWIEPH | SEFLG_NONUT, &dayan, serr);
  double ua_ut = ayan_t0 + swe_difdeg2n(dayan, ayan_t0);
  CHECK_EQUALS_D(ua_ut, ayan_t0);
  }

// Added 2026-11-27. JPL Horizons site headers: E-longitude, latitude (deg),
// altitude (km), "Center cylindric" Dxy, Dz (km), computed by Horizons with
// the Earth radii 6378.137, 6356.752 km (WGS84; checked: all 10 within 5 mm
// of the WGS84 formulas); /udn/test3x/horizons/cache/site_*.txt, rows made
// by /udn/test3x/horizons/mk_site_rows.pl.
static const struct { double lon, lat, alt, dxy, dz; } hsite[] = {
#include "data/horizons_sites.inc"
};

// SE's observer of date (geocentric - topocentric Moon, geometric, true
// equator of date) vs Horizons' site coordinates (WGS84), m. obs_r_m, the
// distance from the geocentre, does not depend on the orientation. Since
// 27-nov-2026 SE uses WGS84 too (sweph.h): all three within 4.5 mm (the
// Horizons site values agree with the WGS84 formulas to 5 mm, setest.md);
// before, with a = 6378136.6 m, 1/f = 298.25642 (AA 2006), -0.40 m at the
// equator, -0.46 m at the poles.
// Until aacc132 the observer was tilted with the nutation (up to 290 m),
// until 6865952 by the neglected frame bias (0.74 m).
TESTCASE(4,"observer distance from the axis and the equator vs JPL Horizons sites, m") {
  int idx = GET_I(idx);
  double jd = GET_D(jd);
  int iflag = SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_XYZ | SEFLG_TRUEPOS;
  double xg[6], xt[6], ob[3];
  swe_set_topo(hsite[idx].lon, hsite[idx].lat, hsite[idx].alt * 1000);
  int rc = swe_calc(jd, SE_MOON, iflag, xg, serr);
  CHECK_I(rc);
  swe_calc(jd, SE_MOON, iflag | SEFLG_TOPOCTR, xt, serr);
  for (int k = 0; k < 3; k++)
    ob[k] = (xg[k] - xt[k]) * AU_M;
  double obs_r_m = sqrt(ob[0] * ob[0] + ob[1] * ob[1] + ob[2] * ob[2]) - sqrt(hsite[idx].dxy * hsite[idx].dxy + hsite[idx].dz * hsite[idx].dz) * 1000;
  CHECK_EQUALS_D(obs_r_m, 0.0);
  double obs_dxy_m = sqrt(ob[0] * ob[0] + ob[1] * ob[1]) - hsite[idx].dxy * 1000;
  CHECK_EQUALS_D(obs_dxy_m, 0.0);
  double obs_dz_m = ob[2] - hsite[idx].dz * 1000;
  CHECK_EQUALS_D(obs_dz_m, 0.0);
  }

// Added 2026-11-27. JPL Horizons airless azimuth (from north over east) and
// elevation of the Sun and the Moon, 48 times each on 2025-05-05, site
// 8.55 E, 47.37 N, 0 m (/udn/test3x/horizons/cache/azel_10_AIRLESS.txt,
// azel_301_AIRLESS.txt, rows made by /udn/test3x/horizons/mk_azel_rows.pl).
// Horizons includes polar motion and the IERS UT1 (manual: "polar motion
// is included"); SE has neither.
static const struct { int ipl; double jd, az, el; } hazel[] = {
#include "data/horizons_azel.inc"
};

// IERS 20 C04 (/udn/test3x/iers/eopc04.1962-now) at 0h UTC of 2025-05-05 and
// 2025-05-06 (MJD 60800, 60801): x, y (arcsec), UT1 - UTC (s)
static const double eop[2][3] = { { 0.088860, 0.421218, 0.0303144 }, { 0.089751, 0.422123, 0.0300589 } };

// angle between SE's (swe_azalt(), true altitude) and Horizons' place, arcsec
static double azel_diff(int idx, double jd_ut, double *geopos) {
  char serr2[AS_MAXCH];
  double x[6], xaz[3];
  swe_set_topo(geopos[0], geopos[1], geopos[2]);
  swe_calc(hazel[idx].jd, hazel[idx].ipl, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_TOPOCTR, x, serr2);
  swe_azalt(jd_ut, SE_EQU2HOR, geopos, 0, 10, x, xaz);
  double daz = swe_difdeg2n(swe_degnorm(xaz[0] + 180), hazel[idx].az) * cos(hazel[idx].el * DEGTORAD) * 3600;
  double del = (xaz[1] - hazel[idx].el) * 3600;
  return sqrt(daz * daz + del * del);
}

// azel_se_arcsec: SE as it is (own Delta T, no polar motion), recorded: 0.032
// arcsec since the Delta T table of 46c02fe (before 0.43: SE's Delta T was
// 52 ms off on that day). azel_iers_arcsec: with the IERS UT1 (swe_set_delta_t_userdef(), TT - UTC = 69.184 s) and the
// site moved by the polar motion: dphi = xp cos(lon) - yp sin(lon), dlon =
// (xp sin(lon) + yp cos(lon)) tan(phi), first order of the polar motion
// matrix V(TRS) = Rx(-yp) Ry(-xp) V(CIP) of IAU SOFA / ERFA pom00.c (rx.c,
// ry.c): checked, 0.029 arcsec (until aacc132 0.17 arcsec for the Moon: the
// observer tilted by the nutation).
TESTCASE(5,"azimuth and altitude vs JPL Horizons (airless), with IERS UT1 and polar motion, arcsec") {
  int idx = GET_I(idx);
  double geopos[3] = { 8.55, 47.37, 0 };
  double jd_ut = hazel[idx].jd - swe_deltat_ex(hazel[idx].jd, SEFLG_SWIEPH, serr);
  double azel_se_arcsec = azel_diff(idx, jd_ut, geopos);
  CHECK_D(azel_se_arcsec);
  // IERS values interpolated to the date (0h UTC of 2025-05-05 = JD 2460800.5)
  double f = (hazel[idx].jd - 69.184 / 86400 - 2460800.5);
  double xp = eop[0][0] + f * (eop[1][0] - eop[0][0]), yp = eop[0][1] + f * (eop[1][1] - eop[0][1]);
  double ut1_utc = eop[0][2] + f * (eop[1][2] - eop[0][2]);
  double dt = (69.184 - ut1_utc) / 86400;
  double lon = geopos[0] * DEGTORAD, lat = geopos[1] * DEGTORAD;
  double geo_pm[3] = { geopos[0] + (xp * sin(lon) + yp * cos(lon)) * tan(lat) / 3600, geopos[1] + (xp * cos(lon) - yp * sin(lon)) / 3600, 0 };
  swe_set_delta_t_userdef(dt);
  double azel_iers_arcsec = azel_diff(idx, hazel[idx].jd - dt, geo_pm);
  CHECK_EQUALS_D(azel_iers_arcsec, 0.0);
  swe_set_delta_t_userdef(SE_DELTAT_AUTOMATIC);
  }

END_TESTSUITE
