#include "testsuite_facade.h"

TESTSUITE(37,"No stale cached results after changing a setting or a flag")

// Added 2026-11-27. The library caches positions, obliquity and nutation of
// the last date. For each setting: compute at date t with setting A, switch
// to setting B, compute again at t, and compare with a fresh computation
// with B (after swe_close()). Differences in mas. swe_set_astro_models() and
// a change of SEFLG_JPLHOR_APPROX at the same date return stale values
// (setest.md; tested patch /udn/test3x/setest_fixes/cache_invalidation.diff);
// the other setters must give 0. Interpolated nutation: suite 36.3.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_close();
  swe_set_ephe_path(NULL);
  swe_set_topo(0, 0, 0);
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  swe_set_tid_acc(SE_TIDAL_AUTOMATIC);
  swe_set_delta_t_userdef(SE_DELTAT_AUTOMATIC);
  }

static void restart(void) {
  swe_close();
  swe_set_ephe_path(NULL);
}

// difference of longitude (x[0]) and latitude (x[1]) in mas
static double dlon_mas(double *a, double *b) { return swe_difdeg2n(a[0], b[0]) * 3600000; }
static double dlat_mas(double *a, double *b) { return (a[1] - b[1]) * 3600000; }

TESTCASE(1,"swe_set_astro_models( ): same date, and SEFLG_J2000 at another date") {
  double jd = GET_D(jd), x[6], after[6], fresh[6], after2[6], fresh2[6];
  char samod[AS_MAXCH];
  GET_S(samod);
  // fresh with the models
  restart();
  swe_set_astro_models(samod, SEFLG_SWIEPH);
  swe_calc(jd, SE_SUN, SEFLG_SPEED, fresh, serr);
  restart();
  swe_set_astro_models(samod, SEFLG_SWIEPH);
  swe_calc(jd + 1000, SE_MARS, SEFLG_SPEED | SEFLG_J2000, fresh2, serr);
  // default models first, then switch
  restart();
  swe_calc(jd, SE_SUN, SEFLG_SPEED, x, serr);
  swe_set_astro_models(samod, SEFLG_SWIEPH);
  swe_calc(jd, SE_SUN, SEFLG_SPEED, after, serr);
  swe_calc(jd + 1000, SE_MARS, SEFLG_SPEED | SEFLG_J2000, after2, serr);
  double stale_models_lon = dlon_mas(after, fresh), stale_models_j2000_lat = dlat_mas(after2, fresh2);
  CHECK_D(stale_models_lon);
  CHECK_D(stale_models_j2000_lat);
  CHECK_EQUALS_D(stale_models_lon, 0.0);
  CHECK_EQUALS_D(stale_models_j2000_lat, 0.0);
  }

TESTCASE(2,"SEFLG_JPLHOR_APPROX, then without, same date (JPL file)") {
  double jd = GET_D(jd), x[6], after[6], fresh[6];
  int fl = SEFLG_JPLEPH | SEFLG_SPEED;
  restart();
  swe_set_jpl_file("de441.eph");
  swe_calc(jd, SE_MARS, fl, fresh, serr);
  restart();
  swe_set_jpl_file("de441.eph");
  swe_calc(jd, SE_MARS, fl | SEFLG_JPLHOR_APPROX, x, serr);
  swe_calc(jd, SE_MARS, fl, after, serr);
  double stale_jplhor_lat = dlat_mas(after, fresh);
  CHECK_D(stale_jplhor_lat);
  CHECK_EQUALS_D(stale_jplhor_lat, 0.0);
  }

TESTCASE(3,"swe_set_topo( ), swe_set_sid_mode( ), swe_set_tid_acc( ), swe_set_delta_t_userdef( ), ephemeris, SEFLG_ICRS") {
  double jd = GET_D(jd), x[6], after[6], fresh[6];
  int what = GET_I(what);
  restart();
  // setting B, fresh
  switch (what) {
    case 1: swe_set_topo(-70, -30, 2000); swe_calc(jd, SE_MOON, SEFLG_SPEED | SEFLG_TOPOCTR, fresh, serr); break;
    case 2: swe_set_sid_mode(SE_SIDM_LAHIRI, 0, 0); swe_calc(jd, SE_SUN, SEFLG_SPEED | SEFLG_SIDEREAL, fresh, serr); break;
    case 3: swe_set_tid_acc(-26.0); swe_calc_ut(jd, SE_MOON, SEFLG_SPEED, fresh, serr); break;
    case 4: swe_set_delta_t_userdef(60.0 / 86400); swe_calc_ut(jd, SE_MOON, SEFLG_SPEED, fresh, serr); break;
    case 5: swe_set_jpl_file("de441.eph"); swe_calc(jd, SE_MARS, SEFLG_SPEED | SEFLG_JPLEPH, fresh, serr); break;
    case 6: swe_calc(jd, SE_MARS, SEFLG_SPEED | SEFLG_ICRS, fresh, serr); break;
  }
  restart();
  // setting A, then B
  switch (what) {
    case 1: swe_set_topo(8.55, 47.38, 400); swe_calc(jd, SE_MOON, SEFLG_SPEED | SEFLG_TOPOCTR, x, serr);
            swe_set_topo(-70, -30, 2000); swe_calc(jd, SE_MOON, SEFLG_SPEED | SEFLG_TOPOCTR, after, serr); break;
    case 2: swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0); swe_calc(jd, SE_SUN, SEFLG_SPEED | SEFLG_SIDEREAL, x, serr);
            swe_set_sid_mode(SE_SIDM_LAHIRI, 0, 0); swe_calc(jd, SE_SUN, SEFLG_SPEED | SEFLG_SIDEREAL, after, serr); break;
    case 3: swe_calc_ut(jd, SE_MOON, SEFLG_SPEED, x, serr);
            swe_set_tid_acc(-26.0); swe_calc_ut(jd, SE_MOON, SEFLG_SPEED, after, serr); break;
    case 4: swe_calc_ut(jd, SE_MOON, SEFLG_SPEED, x, serr);
            swe_set_delta_t_userdef(60.0 / 86400); swe_calc_ut(jd, SE_MOON, SEFLG_SPEED, after, serr); break;
    case 5: swe_calc(jd, SE_MARS, SEFLG_SPEED | SEFLG_SWIEPH, x, serr);
            swe_set_jpl_file("de441.eph"); swe_calc(jd, SE_MARS, SEFLG_SPEED | SEFLG_JPLEPH, after, serr); break;
    case 6: swe_calc(jd, SE_MARS, SEFLG_SPEED, x, serr);
            swe_calc(jd, SE_MARS, SEFLG_SPEED | SEFLG_ICRS, after, serr); break;
  }
  double stale_lon = dlon_mas(after, fresh), stale_lat = dlat_mas(after, fresh);
  CHECK_EQUALS_D(stale_lon, 0.0);
  CHECK_EQUALS_D(stale_lat, 0.0);
  }

END_TESTSUITE
