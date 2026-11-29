#include "testsuite_facade.h"

TESTSUITE(43,"swe_rise_trans( ): fast method near its latitude limits, grazing sunsets")

// Added 2026-11-27. swe_rise_trans() uses a fast method for the Sun up to
// latitude 65, for the Moon and the planets up to 60 (swecl.c), otherwise
// the slow one (also with SE_BIT_FORCE_SLOW_METHOD); neither is described in
// swephprg3.md. 43.1: fast vs slow method, risings and settings on 30 days
// from 2025-06-10 (Sun) or 2025-07-01 (Moon): largest difference and number
// of differing events (at latitude 60 the fast method missed a moonset on
// 2025-07-10). 43.2: settings of the Sun near the polar circle in June/July 2025, at the edges of the midnight sun period
// vs a brute-force scan with the criterion of swe_rise_trans() (true height
// of the upper limb, then refraction via swe_azalt_rev()/swe_azalt()).
// Findings in setest.md; option patch rise_fast_limits_OPTION.diff (limits
// 62 and 55: below 0.5 s, the slow method is 15 - 30 times slower).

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

TESTCASE(1,"fast vs slow method, 30 days, seconds") {
  int ipl = GET_I(ipl);
  double lat = GET_D(lat), jd0 = GET_D(jd);
  double geo[3] = { 10, lat, 0 }, maxd_s = 0;
  int n_diff_events = 0;
  for (double day = jd0; day < jd0 + 30; day += 1) {
    for (int rs = SE_CALC_RISE; rs <= SE_CALC_SET; rs++) {
      double tf = 0, ts = 0;
      int rf = swe_rise_trans(day, ipl, NULL, SEFLG_SWIEPH, rs, geo, 1013.25, 10, &tf, serr);
      int rl = swe_rise_trans(day, ipl, NULL, SEFLG_SWIEPH, rs | SE_BIT_FORCE_SLOW_METHOD, geo, 1013.25, 10, &ts, serr);
      if (rf != rl || (rf == 0 && fabs(tf - ts) > 0.5)) {
        n_diff_events++;
        continue;
      }
      if (rf == 0 && fabs(tf - ts) * 86400 > maxd_s) maxd_s = fabs(tf - ts) * 86400;
    }
  }
  CHECK_D(maxd_s);
  CHECK_I(n_diff_events);
  double fast_slow_s = maxd_s;
  CHECK_EQUALS_D(fast_slow_s, 0.0);
  }

static double g_geo[3];
// apparent height of the upper limb as in swe_rise_trans()
static double limb_app(double t) {
  double x[6], az[3];
  swe_set_topo(g_geo[0], g_geo[1], g_geo[2]);
  swe_calc_ut(t, SE_SUN, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_TOPOCTR, x, serr);
  swe_azalt(t, SE_EQU2HOR, g_geo, 1013.25, 10, x, az);
  double rdi = asin(1392000000.0 / 2 / 149597870700.0 / x[2]) * RADTODEG;
  double xh[3] = { az[0], az[1] + rdi, 0 }, xc[3];
  swe_azalt_rev(t, SE_HOR2EQU, g_geo, xh, xc);
  swe_azalt(t, SE_EQU2HOR, g_geo, 1013.25, 10, xc, xh);
  return xh[2];
}

TESTCASE(2,"grazing sunsets near the polar circle vs brute force, seconds") {
  double jd0 = GET_D(jd);
  g_geo[0] = 25; g_geo[1] = GET_D(lat); g_geo[2] = 0;
  double maxd_s = 0;
  int n_missed = 0, n_extra = 0;
  for (double day = jd0; day < jd0 + 3; day += 1) {
    double tb = 0, prev = limb_app(day);
    for (double t = day + 60.0 / 86400; t <= day + 1; t += 60.0 / 86400) {
      double a = limb_app(t);
      if (prev > 0 && a <= 0) {
        double t0 = t - 60.0 / 86400, t1 = t;
        for (int k = 0; k < 40; k++) {
          double tm = (t0 + t1) / 2;
          if (limb_app(tm) > 0) t0 = tm; else t1 = tm;
        }
        tb = (t0 + t1) / 2;
        break;
      }
      prev = a;
    }
    double tret;
    int rc = swe_rise_trans(day, SE_SUN, NULL, SEFLG_SWIEPH, SE_CALC_SET, g_geo, 1013.25, 10, &tret, serr);
    int found = (rc == 0 && tret < day + 1);
    if (tb > 0 && !found) n_missed++;
    else if (tb == 0 && found) n_extra++;
    else if (tb > 0 && found && fabs(tret - tb) * 86400 > maxd_s) maxd_s = fabs(tret - tb) * 86400;
  }
  CHECK_I(n_missed);
  CHECK_I(n_extra);
  CHECK_D(maxd_s);
  double grazing_s = maxd_s;
  CHECK_EQUALS_D(grazing_s, 0.0);
  }

static double g_h;
static double centre_alt(double t) {
  double x[6], az[3];
  swe_set_topo(g_geo[0], g_geo[1], g_geo[2]);
  swe_calc_ut(t, SE_SUN, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_TOPOCTR, x, serr);
  swe_azalt(t, SE_EQU2HOR, g_geo, 0, 10, x, az);
  return az[1] - g_h;
}

TESTCASE(3,"end of evening twilight vs brute force (centre, true altitude -6, -12, -18), seconds") {
  double jd0 = GET_D(jd);
  int bit = GET_I(bit);
  g_h = GET_D(h);
  g_geo[0] = 10; g_geo[1] = GET_D(lat); g_geo[2] = 0;
  double maxd_s = 0;
  int n_missed = 0, n_extra = 0;
  for (double day = jd0; day < jd0 + 5; day += 1) {
    double tb = 0, prev = centre_alt(day);
    for (double t = day + 60.0 / 86400; t <= day + 1; t += 60.0 / 86400) {
      double a = centre_alt(t);
      if (prev > 0 && a <= 0) {
        double t0 = t - 60.0 / 86400, t1 = t;
        for (int k = 0; k < 40; k++) {
          double tm = (t0 + t1) / 2;
          if (centre_alt(tm) > 0) t0 = tm; else t1 = tm;
        }
        tb = (t0 + t1) / 2;
        break;
      }
      prev = a;
    }
    double tret;
    int rc = swe_rise_trans(day, SE_SUN, NULL, SEFLG_SWIEPH, SE_CALC_SET | bit, g_geo, 1013.25, 10, &tret, serr);
    int found = (rc == 0 && tret < day + 1);
    if (tb > 0 && !found) n_missed++;
    else if (tb == 0 && found) n_extra++;
    else if (tb > 0 && found && fabs(tret - tb) * 86400 > maxd_s) maxd_s = fabs(tret - tb) * 86400;
  }
  CHECK_I(n_missed);
  CHECK_I(n_extra);
  double twilight_s = maxd_s;
  CHECK_EQUALS_D(twilight_s, 0.0);
  }

END_TESTSUITE
