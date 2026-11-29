#include "testsuite_facade.h"

TESTSUITE(32,"Compressed ephemeris vs JPL DE441: documented largest deviations")

// Added 2026-11-27. The compressed files sepl*.se3 against the JPL file
// de441.eph (both with swe_calc()), at dates over the whole time range.
// The deviation must not exceed the largest value documented in
// /udn/doc/se3doc/02_ephemerides.md ("Precision of the compressed
// ephemeris", measured at 8.3 million dates per body). Checked as
// "excess" = deviation - documented maximum (<= 0). Needs de441.eph
// (environment, as suites 1 and 10).

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
  swe_set_jpl_file("de441.eph");
}

SETUP {
  *serr = '\0';
  }

// documented largest deviations in mas: geocentric apparent, barycentric geometric
static double doc_max_mas(int ipl, int bary) {
  switch (ipl) {
    case SE_SUN:     return bary ? -1 : 0.32;
    case SE_MOON:    return bary ? 0.19 : 1.71;
    case SE_MERCURY: return bary ? 0.69 : 0.40;
    case SE_VENUS:   return bary ? 0.30 : 1.12;
    case SE_MARS:    return bary ? 0.15 : 0.53;
    case SE_JUPITER: return bary ? 0.71 : 0.83;
    case SE_SATURN:  return bary ? 1.17 : 1.12;
    case SE_URANUS:  return bary ? 1.13 : 1.07;
    case SE_NEPTUNE: return bary ? 0.94 : 0.96;
    case SE_PLUTO:   return bary ? 1.20 : 1.16;
    case SE_EARTH:   return bary ? 0.19 : -1;
  }
  return -1;
}

TESTCASE(1,"angle between the compressed and the DE441 position <= documented maximum") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl), bary = GET_I(bary);
  double dmax = doc_max_mas(ipl, bary);
  if (dmax < 0) return;
  int fl = SEFLG_XYZ | (bary ? SEFLG_BARYCTR | SEFLG_TRUEPOS : 0);
  double xs[6], xj[6];
  int rcs = swe_calc(jd, ipl, SEFLG_SWIEPH | fl, xs, serr);
  CHECK_I(rcs);
  int rcj = swe_calc(jd, ipl, SEFLG_JPLEPH | fl, xj, serr);
  CHECK_I(rcj);
  if (rcs < 0 || rcj < 0) return;
  double rs = sqrt(xs[0] * xs[0] + xs[1] * xs[1] + xs[2] * xs[2]);
  double rj = sqrt(xj[0] * xj[0] + xj[1] * xj[1] + xj[2] * xj[2]);
  // angle from the cross product (acos of the scalar product is useless below 1e-8 rad)
  double cx = xs[1] * xj[2] - xs[2] * xj[1], cy = xs[2] * xj[0] - xs[0] * xj[2], cz = xs[0] * xj[1] - xs[1] * xj[0];
  double dev_mas = asin(sqrt(cx * cx + cy * cy + cz * cz) / rs / rj) * RADTODEG * 3600000;
  double excess_mas = (dev_mas > dmax) ? dev_mas - dmax : 0;
  CHECK_EQUALS_D(excess_mas, 0.0);
  }

END_TESTSUITE
