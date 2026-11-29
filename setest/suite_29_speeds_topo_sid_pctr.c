#include "testsuite_facade.h"

TESTSUITE(29,"Speeds of topocentric, sidereal and planetocentric positions")

// Added 2026-11-27. Speed = 4-point derivative of the positions (h = 1/256
// day, dates on whole or half days: exact steps). Complements suite 18.1
// (geocentric, heliocentric, barycentric). Tolerances in tolerances.c
// (suite 29); findings in setest.md.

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

TESTCASE(1,"speeds = derivative of the positions") {
  double jd = GET_D(jd), h = 1.0 / 256;
  int ipl = GET_I(ipl), iflag = GET_I(iflag) | SEFLG_SPEED, iplctr = GET_I(iplctr);
  double x[5][6];
  swe_set_topo(8.55, 47.38, 400);
  swe_set_sid_mode(SE_SIDM_LAHIRI, 0, 0);
  int rc = 0;
  for (int k = -2; k <= 2; k++) {
    int r = (iplctr >= 0) ? swe_calc_pctr(jd + k * h, ipl, iplctr, iflag, x[k + 2], serr)
                          : swe_calc(jd + k * h, ipl, iflag, x[k + 2], serr);
    if (k == 0) rc = r;
  }
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_DD(x[2], 6);
  if (rc < 0) return;
  double sp_lon = (8 * swe_difdeg2n(x[3][0], x[1][0]) - swe_difdeg2n(x[4][0], x[0][0])) / (12 * h);
  double sp_lat = (8 * (x[3][1] - x[1][1]) - (x[4][1] - x[0][1])) / (12 * h);
  double sp_distrel = (8 * (x[3][2] - x[1][2]) - (x[4][2] - x[0][2])) / (12 * h) / x[2][2];
  if ((ipl == SE_MOON || ipl == SE_TRUE_NODE) && (iflag & SEFLG_TOPOCTR)) {
    // topocentric Moon: up to 1.3e-3 deg/day (setest.md); the true node is
    // placed at the distance of the Moon and gets the same parallax
    double sp_lon_topomoon = sp_lon, sp_lat_topomoon = sp_lat, sp_distrel_topomoon = sp_distrel;
    CHECK_EQUALS_D(sp_lon_topomoon, x[2][3]);
    CHECK_EQUALS_D(sp_lat_topomoon, x[2][4]);
    CHECK_EQUALS_D(sp_distrel_topomoon, x[2][5] / x[2][2]);
  } else {
    CHECK_EQUALS_D(sp_lon, x[2][3]);
    CHECK_EQUALS_D(sp_lat, x[2][4]);
    CHECK_EQUALS_D(sp_distrel, x[2][5] / x[2][2]);
  }
  }

// Added 2026-11-27. Topocentric Moon, apparent: speed minus 4-point
// derivative (h = 1/256 day), maximum over 48 times of a day (2025-01-01).
// With SEFLG_TOPOCTR and aberration swe_calc() takes the speed from three
// positions at t +- MOON_SPEED_INTV (0.00005 day); the apparent position
// jumps by up to 0.6 mas where the light-time epoch t - dt is rounded to the
// resolution of a JD (setest.md), so the speed is up to 1.7e-3 deg/day (6
// arcsec/day) off. FINDING, recorded; tested patch topo_moon_speed_intv.diff
// (/udn/test3x/setest_fixes): step 0.001 day, 1.2e-4; moon_lt_rounding.diff
// (the cause: rounding of the light-time epoch) 3.3e-7.
TESTCASE(2,"topocentric Moon, apparent: speed vs derivative over a day, deg/day") {
  double lat = GET_D(lat), h = 1.0 / 256, x[5][6], mlon = 0, mlat = 0;
  int fl = SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_TOPOCTR;
  swe_set_topo(8.55, lat, 0);
  for (int i = 0; i < 48; i++) {
    double t = 2460676.5 + i / 48.0;
    for (int k = -2; k <= 2; k++)
      swe_calc(t + k * h, SE_MOON, fl, x[k + 2], serr);
    double dlon = (8 * swe_difdeg2n(x[3][0], x[1][0]) - swe_difdeg2n(x[4][0], x[0][0])) / (12 * h);
    double dlat = (8 * (x[3][1] - x[1][1]) - (x[4][1] - x[0][1])) / (12 * h);
    if (fabs(x[2][3] - dlon) > mlon) mlon = fabs(x[2][3] - dlon);
    if (fabs(x[2][4] - dlat) > mlat) mlat = fabs(x[2][4] - dlat);
  }
  double topomoon_day_lon = mlon, topomoon_day_lat = mlat;
  CHECK_EQUALS_D(topomoon_day_lon, 0.0);
  CHECK_EQUALS_D(topomoon_day_lat, 0.0);
  }

END_TESTSUITE
