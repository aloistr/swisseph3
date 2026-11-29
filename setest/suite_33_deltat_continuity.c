#include "testsuite_facade.h"

TESTSUITE(33,"Delta T: continuity of all models, tidal correction, JPL Horizons")

// Added 2026-11-27. 33.1 scans Delta T of each model (first number of the
// swe_set_astro_models() string, 1 - 6) day by day from JD -3000000.5 to
// 7900000.5 (about 12900 BCE to 16900 CE) and records the largest deviation
// of a daily step from the mean of its two neighbour steps (a value jump J
// gives J, a change of slope S at most S/2), its date, and the number of
// places with more than 0.2 ms. 33.2 measures at the knots of the spline of
// the default model (dtcf20 in swephlib.c, Morrison et al. 2021) and at the
// transitions (-720 parabola, 1959 start of the linear blend, 1962 table,
// table end 2033, its end + 100 years, 2500 parabola) the value jump
// J = f(tb) - f(tb - 1e-5 day) and the change of the daily step. 33.3 checks
// the tidal correction -0.000091072 (n - n0) (Y - 1955.5)^2 s
// (webspace.science.uu.nl/~gent0113/deltat/deltat_modern.htm), applied by
// the default model up to 1962. 33.4 compares with JPL Horizons. 33.5
// compares with the IERS EOP C04 series 1973 - 2026 (TT - UT1): Jan 1 within
// 3.5 ms, but 2023.0 5.4 ms (table 69.2093, deltat.data 69.2039: digits
// transposed), quarters up to 28 ms (annual table), from 2025 on up to
// 0.12 s (2026.0 is the prediction 69.05 of 2022; IERS 69.1099); tested
// patch /udn/test3x/setest_fixes/deltat_table_2023_2026.diff. A file
// swe_deltat.txt or sedeltat.txt in the ephemeris path changes the table.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_tid_acc(SE_TIDAL_AUTOMATIC);
  swe_close();
  swe_set_ephe_path(NULL);
  }

// Delta T in seconds
static double dt_sec(double tjd) {
  return swe_deltat_ex(tjd, SEFLG_SWIEPH, serr) * 86400.0;
}

// largest step deviation per model, as measured on 27-nov-2026 (rounded up):
// 1 Stephenson/Morrison 1984 + Borkowski: 11.9 s at 948, 62.4 s at 1620;
// 2 Stephenson 1997: 7.3 ms at 1620; 3 Stephenson/Morrison 2004: 0.47 s at
// -1000; 4 Espenak/Meeus 2006: 0.25 s at 1600; 5 Stephenson et al. 2016:
// 3.4 ms at -720; 6 Morrison et al. 2021 (default): 1.05 ms at -720
static double max_dev_s(int model) {
  switch (model) {
    case 1: return 62.4;
    case 2: return 0.0074;
    case 3: return 0.468;
    case 4: return 0.252;
    case 5: return 0.0034;
    case 6: return 0.0011;
  }
  return 0;
}

TESTCASE(1,"daily scan of each Delta T model: largest deviation of a daily step") {
  int model = GET_I(model);
  char samod[AS_MAXCH];
  sprintf(samod, "%d,9,9,4,3,0,0,4", model);
  swe_set_astro_models(samod, SEFLG_SWIEPH);
  double t0 = -3000000.5, t1 = 7900000.5;
  double vp = dt_sec(t0), d1 = 0, d2 = 0, lastt = -1e10;
  double maxdev_s = 0, maxdev_jd = 0;
  int n = 0, nplaces = 0;
  for (double t = t0 + 1; t <= t1; t += 1, n++) {
    double v = dt_sec(t), d = v - vp;
    if (n >= 2) {
      // deviation of the step from t - 2 to t - 1 from the mean of its neighbours
      double j = d1 - 0.5 * (d2 + d);
      if (fabs(j) > 0.0002) {
        if (t - lastt > 3) nplaces++;
        lastt = t;
      }
      if (fabs(j) > fabs(maxdev_s)) {
        maxdev_s = j;
        maxdev_jd = t - 1;
      }
    }
    d2 = d1; d1 = d; vp = v;
  }
  CHECK_I(nplaces);
  CHECK_D(maxdev_s);
  CHECK_D(maxdev_jd);
  double excess_s = (fabs(maxdev_s) > max_dev_s(model)) ? fabs(maxdev_s) - max_dev_s(model) : 0;
  CHECK_EQUALS_D(excess_s, 0.0);
  }

TESTCASE(2,"default model: value jump and change of slope at the knots and transitions") {
  double tb = GET_D(jd), eps = 1e-5;
  int transition = GET_I(transition);
  double fl = dt_sec(tb - eps), fr = dt_sec(tb);
  double sl = fl - dt_sec(tb - eps - 1), sr = dt_sec(tb + 1) - fr;
  double dt_at = fr;
  CHECK_D(dt_at);
  double dt_jump = fr - fl;
  CHECK_EQUALS_D(dt_jump, 0.0);
  if (transition) {
    double dt_slope_trans = sr - sl;
    CHECK_EQUALS_D(dt_slope_trans, 0.0);
  } else {
    double dt_slope_knot = sr - sl;
    CHECK_EQUALS_D(dt_slope_knot, 0.0);
  }
  }

TESTCASE(3,"tidal acceleration n: Delta T changes by -0.000091072 (n - n0) (Y - 1955.5)^2 s before 1962") {
  double jd = GET_D(jd), tidacc = GET_D(tidacc);
  swe_set_tid_acc(SE_TIDAL_AUTOMATIC);
  double dt_auto = dt_sec(jd);
  double n_auto = swe_get_tid_acc();
  CHECK_D(n_auto);
  swe_set_tid_acc(tidacc);
  double dt_n = dt_sec(jd);
  // year as in deltat_stephenson_etc_2020() (Julian years from J2000)
  double Y = 2000.0 + (jd - 2451545.0) / 365.25, B = Y - 1955.5;
  double tid_formula = (jd < 2437665.5) ? -0.000091072 * (tidacc - n_auto) * B * B : 0;
  double tid_diff = dt_n - dt_auto;
  CHECK_EQUALS_D(tid_diff, tid_formula);
  }

// JPL Horizons API, observer quantity 30 (TDB-UT) at 0h UT, 25-nov-2026
// (/udn/doc/question_dieter_deltat_261125.txt); TDB - TT is up to 1.7 ms
static const struct { double jd, tdb_ut; } horizons_dt[] = {
  {  625307.5, 73313.349285 },  // -3000 Jan 1
  { 1355807.5, 25178.146226 },  // -1000 Jan 1
  { 1458076.5, 20447.512665 },  // -721 Dec 31 (parabola)
  { 1458077.5, 20447.468820 },  // -720 Jan 1 (spline)
  { 1721057.5, 10481.709009 },  // 0 Jan 1
  { 2086307.5,  1660.037348 },  // 1000 Jan 1
  { 2268932.5,   294.534564 },  // 1500 Jan 1
  { 2341972.5,    14.788743 },  // 1700 Jan 1 (Gregorian)
  { 2415020.5,    -1.944461 },  // 1900 Jan 1
};

TESTCASE(4,"Delta T vs JPL Horizons TDB-UT") {
  int idx = GET_I(idx);
  double dt_minus_hor = dt_sec(horizons_dt[idx].jd) - horizons_dt[idx].tdb_ut;
  CHECK_EQUALS_D(dt_minus_hor, 0.0);
  }

// IERS EOP 20 C04 (hpiers.obspm.fr/iers/eop/eopc04/eopc04.1962-now, UT1 - UTC
// at 0h UTC) and Leap_Second.dat (TAI - UTC), downloaded 27-nov-2026 to
// /udn/test3x/iers, rows made by /udn/test3x/nasa_tools/mk_iers_dt_rows.pl:
// MJD (UTC) and TT - UT1 = 32.184 s + (TAI - UTC) - (UT1 - UTC); Jan 1 of
// 1973 - 2026, the 1st of every 3rd month from 2024 on, 2026-10-27
static const struct { double mjd, tt_ut1; } iers_dt[] = {
#include "data/iers_tt_ut1.inc"
};

TESTCASE(5,"Delta T vs IERS EOP C04 (TT - UT1), 1973 - 2026") {
  int idx = GET_I(idx);
  double jd = iers_dt[idx].mjd + 2400000.5, h;
  int y, m, d;
  swe_revjul(jd, SE_GREG_CAL, &y, &m, &d, &h);
  double diff = dt_sec(jd) - iers_dt[idx].tt_ut1;
  // 2023.0 was 69.2093 in the table until 46c02fe (USNO deltat.data 69.2039)
  if (y <= 2025 && m == 1 && d == 1) {
    double dt_iers_s = diff;
    CHECK_EQUALS_D(dt_iers_s, 0.0);
  } else if (y == 2024) {
    // annual table: the seasonal variation of UT1 is not in it
    double dt_iers_season_s = diff;
    CHECK_EQUALS_D(dt_iers_season_s, 0.0);
  } else {
    // recorded: from 2026 on the table values are predictions (2026.0 corrected
    // in 46c02fe; 2027.0 69.14, IERS Bulletin A of 27-nov-2026: 69.31)
    double dt_iers_recent_s = diff;
    CHECK_D(dt_iers_recent_s);
  }
  }

END_TESTSUITE
