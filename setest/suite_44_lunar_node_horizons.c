#include "testsuite_facade.h"

TESTSUITE(44,"True lunar node and osculating apogee vs JPL Horizons state vectors of the Moon")

// Added 2026-11-27. JPL Horizons API, Moon (301) from the geocentre
// (500@399), geometric state vectors (VEC_CORR NONE), ecliptic of J2000
// (obliquity 84381.448 arcsec, IAU 1976), TT, retrieved 27-nov-2026
// (/udn/test3x/horizons/cache/moon_vec_ecl_j2000.txt). The vectors are
// rotated to the mean ecliptic of date with the precession of the library;
// the osculating node follows from h = r x v, the apogee from the
// eccentricity vector (GM of Earth + Moon). Compared with SE_TRUE_NODE and
// SE_OSCU_APOG (SEFLG_TRUEPOS | SEFLG_NONUT). The frame bias is not applied
// (about 0.02 arcsec in the ecliptic, more in the node of an orbit inclined by
// 5 deg). With SEFLG_J2000 SE gives the node of date in J2000 coordinates
// (documented since 1.50), not the node on the J2000 ecliptic.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

// internal functions of the library (swephlib.c); since Dec. 2026 the
// state is their first parameter: here the thread-local one, &swed
#include "sweph.h"
#include "swephlib.h"

static const struct { double jd; double v[6]; } moon_vec[] = {
  { 2451545.000000000, { -1.949281649999590E-03, -1.838126039717630E-03, 2.424579738876580E-04, 3.716704772402443E-04, -4.221785766016701E-04, -6.645539454493804E-06 } },
  { 2455197.500000000, { -5.439678776181856E-04, 2.339628925049296E-03, 3.031180609111177E-05, -6.116661703857334E-04, -1.524328912547885E-04, -5.793063291745928E-05 } },
  { 2458849.500000000, { 2.608229899872062E-03, -6.573673807697612E-04, -2.302817612181373E-04, 1.436522774846298E-04, 5.404334537370802E-04, -2.023803844504611E-05 } },
  { 2460676.500000000, { 1.016407250933940E-03, -2.331608497532371E-03, -2.049768023451493E-04, 5.386351549679953E-04, 2.578709778343530E-04, 2.214095761094711E-05 } },
  { 2460800.500000000, { -1.978177463586414E-03, 1.697259196244111E-03, 1.400245416738847E-04, -4.038779167709553E-04, -4.129278644234948E-04, -3.970896819033055E-05 } },
};

TESTCASE(1,"osculating node and apogee of the Moon from Horizons vectors vs SE_TRUE_NODE, SE_OSCU_APOG, arcsec") {
  int idx = GET_I(idx);
  double jd = moon_vec[idx].jd, v[6];
  for (int i = 0; i < 6; i++) v[i] = moon_vec[idx].v[i];
  double eps0 = 84381.448 / 3600 * DEGTORAD;
  swi_coortrf(v, v, -eps0);
  swi_coortrf(v + 3, v + 3, -eps0);
  swi_precess(&swed, v, jd, 0, -1);
  swi_precess(&swed, v + 3, jd, 0, -1);
  double eps = swi_epsiln(&swed, jd, 0);
  swi_coortrf(v, v, eps);
  swi_coortrf(v + 3, v + 3, eps);
  double hx = v[1] * v[5] - v[2] * v[4], hy = v[2] * v[3] - v[0] * v[5], hz = v[0] * v[4] - v[1] * v[3];
  double node = swe_degnorm(atan2(hx, -hy) * RADTODEG);
  double r = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
  double mu = 3.98600448e14 * (1 + 0.0123000383) / pow(1.49597870700e11, 3) * 86400.0 * 86400.0;
  double ex = (v[4] * hz - v[5] * hy) / mu - v[0] / r, ey = (v[5] * hx - v[3] * hz) / mu - v[1] / r;
  double apog = swe_degnorm(atan2(-ey, -ex) * RADTODEG);
  double xn[6], xa[6];
  swe_calc(jd, SE_TRUE_NODE, SEFLG_SWIEPH | SEFLG_TRUEPOS | SEFLG_NONUT | SEFLG_SPEED, xn, serr);
  swe_calc(jd, SE_OSCU_APOG, SEFLG_SWIEPH | SEFLG_TRUEPOS | SEFLG_NONUT | SEFLG_SPEED, xa, serr);
  double node_arcsec = swe_difdeg2n(xn[0], node) * 3600;
  double apog_arcsec = swe_difdeg2n(xa[0], apog) * 3600;
  CHECK_D(node_arcsec);
  CHECK_D(apog_arcsec);
  CHECK_EQUALS_D(node_arcsec, 0.0);
  CHECK_EQUALS_D(apog_arcsec, 0.0);
  }

END_TESTSUITE
