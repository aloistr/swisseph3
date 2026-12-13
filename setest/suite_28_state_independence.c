#include "testsuite_facade.h"

TESTSUITE(28,"Independence from earlier calls (state)")

// Added 2026-11-27. A result must be the same right after swe_close() and
// after other calls ("disturbances"): other dates, flags, bodies, settings
// that are reset afterwards, searches. 28.1 geocentric (also sidereal,
// heliocentric), 28.2 topocentric after setting the observer again; 28.3
// records which functions change the topocentric observer: until 3.00.0x
// the eclipse, rise/set and Gauquelin functions (11, 12, 13, 14, 16; they
// call swe_set_topo() internally), since 3.01.00 none (swi_topo_save()).
// 28.1 and 28.2 are unchanged by this.
// 28.4: SE_SIDBIT_PREC_ORIG changed the models for all later calls (fixed
// e2af43c). 28.5: swe_set_astro_models() of an old version left its tidal
// acceleration (fixed 87e4ca0). 28.6: heliocentric fixed stars used the
// Sun of an earlier call for the parallax (fixed 11 dec 2026). 28.7:
// swe_set_ephe_path() and swe_set_jpl_file() set a tidal acceleration of
// the application back to automatic (fixed 11 dec 2026).

static char serr[255];
static const double obs[3] = { 8.55, 47.38, 400 };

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
  }

static void fresh(void) {
  swe_close();
  swe_set_ephe_path(NULL);
  swe_set_topo(obs[0], obs[1], obs[2]);
  swe_set_sid_mode(SE_SIDM_LAHIRI, 0, 0);
}

// the disturbing calls; settings are reset as an application would do
static void disturb(int k) {
  double x[6], c[13], a[10], d, tret[10], attr[20], dret[50];
  double geo2[3] = { -70.65, -33.45, 570 };
  double datm[4] = { 1013.25, 15, 40, 0 }, dobs[6] = { 36, 1, 0, 0, 0, 0 };
  char st[AS_MAXCH];
  switch (k) {
    case 1: swe_calc(2600000.5, SE_MARS, SEFLG_SPEED, x, serr); break;
    case 2: swe_calc(2451545.0, SE_MOON, SEFLG_EQUATORIAL | SEFLG_SPEED | SEFLG_TRUEPOS, x, serr); break;
    case 3: swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0); swe_calc(2451545.0, SE_SUN, SEFLG_SIDEREAL, x, serr); swe_set_sid_mode(SE_SIDM_LAHIRI, 0, 0); break;
    case 4: strcpy(st, "Spica"); swe_fixstar(st, 2451545.0, 0, x, serr); break;
    case 5: swe_houses(2451545.0, 60, 10, 'K', c, a); break;
    case 6: swe_set_tid_acc(-25.8); swe_calc(2451545.0, SE_MOON, 0, x, serr); swe_set_tid_acc(SE_TIDAL_AUTOMATIC); break;
    case 7: swe_set_delta_t_userdef(0.001); swe_calc_ut(2451545.0, SE_SUN, 0, x, serr); swe_set_delta_t_userdef(SE_DELTAT_AUTOMATIC); break;
    case 8: swe_set_jpl_file("de441.eph"); swe_calc(2451545.0, SE_MARS, SEFLG_JPLEPH | SEFLG_SPEED, x, serr); break;
    case 9: swe_nod_aps(2451545.0, SE_MARS, SEFLG_SPEED, SE_NODBIT_OSCU, x, x, x, x, serr); break;
    case 10: swe_get_orbital_elements(2451545.0, SE_JUPITER, 0, dret, serr); break;
    case 11: swe_sol_eclipse_when_glob(2451545.0, SEFLG_SWIEPH, 0, tret, 0, serr); break;
    case 12: swe_rise_trans(2451545.0, SE_MOON, NULL, SEFLG_SWIEPH, SE_CALC_RISE, geo2, 0, 0, tret, serr); break;
    case 13: swe_sol_eclipse_when_loc(2451545.0, SEFLG_SWIEPH, geo2, tret, attr, 0, serr); break;
    case 14: swe_lun_eclipse_how(2451564.69, SEFLG_SWIEPH, geo2, attr, serr); break;
    case 15: swe_azalt(2451545.0, SE_ECL2HOR, geo2, 0, 0, x, attr); break;
    case 16: swe_gauquelin_sector(2451545.0, SE_MARS, NULL, SEFLG_SWIEPH, 2, geo2, 0, 0, &d, serr); break;
    case 17: swe_set_topo(geo2[0], geo2[1], geo2[2]); swe_calc(2451545.0, SE_MOON, SEFLG_TOPOCTR, x, serr); swe_set_topo(obs[0], obs[1], obs[2]); break;
    // 18 - 27 (13-dec-2026): the other functions with a place of their own
    case 18: swe_sol_eclipse_how(2451767.0, SEFLG_SWIEPH, geo2, attr, serr); break;
    case 19: swe_sol_eclipse_where(2451767.0, SEFLG_SWIEPH, dret, attr, serr); break;
    case 20: strcpy(st, "Regulus"); swe_lun_occult_where(2451545.0, 0, st, SEFLG_SWIEPH, dret, attr, serr); break;
    case 21: strcpy(st, "Regulus"); swe_lun_occult_when_loc(2451545.0, 0, st, SEFLG_SWIEPH, geo2, tret, attr, 0, serr); break;
    case 22: swe_lun_eclipse_when_loc(2451545.0, SEFLG_SWIEPH, geo2, tret, attr, 0, serr); break;
    case 23: swe_lun_eclipse_when(2451545.0, SEFLG_SWIEPH, 0, tret, 0, serr); break;
    case 24: swe_rise_trans_true_hor(2451545.0, SE_SUN, NULL, SEFLG_SWIEPH, SE_CALC_RISE, geo2, 0, 0, 1.0, tret, serr); break;
    case 25: strcpy(st, "Venus"); swe_vis_limit_mag(2451545.0, geo2, datm, dobs, st, 0, dret, serr); break;
    case 26: strcpy(st, "Venus"); swe_heliacal_pheno_ut(2451545.0, geo2, datm, dobs, st, SE_HELIACAL_RISING, 0, dret, serr); break;
    case 27: strcpy(st, "Venus"); swe_heliacal_ut(2451545.0, geo2, datm, dobs, st, SE_HELIACAL_RISING, SE_HELFLAG_NO_DETAILS, dret, serr); break;
  }
}

static void calc_after(int k, double jd, int ipl, int iflag, double *x, int set_topo_again) {
  fresh();
  disturb(k);
  if (set_topo_again) swe_set_topo(obs[0], obs[1], obs[2]);
  swe_calc(jd, ipl, iflag, x, serr);
}

TESTCASE(1,"geocentric, sidereal, heliocentric: the same after other calls") {
  double jd = GET_D(jd), x0[6], x1[6];
  int ipl = GET_I(ipl), iflag = GET_I(iflag) | SEFLG_SPEED, k = GET_I(disturb);
  calc_after(0, jd, ipl, iflag, x0, 0);
  calc_after(k, jd, ipl, iflag, x1, 0);
  CHECK_EQUALS_DD(x1, 6, x0);
  }

TESTCASE(2,"topocentric: the same after other calls, if the observer is set again") {
  double jd = GET_D(jd), x0[6], x1[6];
  int ipl = GET_I(ipl), iflag = SEFLG_TOPOCTR | SEFLG_SPEED, k = GET_I(disturb);
  calc_after(0, jd, ipl, iflag, x0, 0);
  calc_after(k, jd, ipl, iflag, x1, 1);
  CHECK_EQUALS_DD(x1, 6, x0);
  }

TESTCASE(3,"which functions change the topocentric observer") {
  double jd = 2451545.0, x0[6], x1[6];
  int k = GET_I(disturb);
  calc_after(0, jd, SE_MOON, SEFLG_TOPOCTR, x0, 0);
  calc_after(k, jd, SE_MOON, SEFLG_TOPOCTR, x1, 0);
  int observer_changed = (x1[0] != x0[0] || x1[1] != x0[1] || x1[2] != x0[2]);
  CHECK_I(observer_changed);
  }

TESTCASE(4,"SE_SIDBIT_PREC_ORIG: no effect after the sidereal mode is set again without it") {
  // until e2af43c swe_set_sid_mode() with SE_SIDBIT_PREC_ORIG replaced the
  // precession and nutation models and never restored them (tropical Sun in
  // -3000 72.1 arcsec); TEARDOWN calls swe_close()
  int mode = GET_I(mode);
  double a0, a1, a, x0[6], x1[6], x[6];
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  swe_get_ayanamsa_ex(2433282.42346, SEFLG_SWIEPH | SEFLG_NONUT, &a0, serr);
  swe_calc(625388.5, SE_SUN, SEFLG_SWIEPH, x0, serr);
  swe_set_sid_mode(mode | SE_SIDBIT_PREC_ORIG, 0, 0);
  swe_get_ayanamsa_ex(2451545.0, SEFLG_SWIEPH, &a, serr);
  swe_calc(2451545.0, SE_SUN, SEFLG_SWIEPH | SEFLG_SIDEREAL, x, serr);
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  swe_get_ayanamsa_ex(2433282.42346, SEFLG_SWIEPH | SEFLG_NONUT, &a1, serr);
  swe_calc(625388.5, SE_SUN, SEFLG_SWIEPH, x1, serr);
  double precorig_aya_arcsec = (a1 - a0) * 3600;
  double precorig_sun_arcsec = swe_difdeg2n(x1[0], x0[0]) * 3600;
  CHECK_EQUALS_D(precorig_aya_arcsec, 0.0);
  CHECK_EQUALS_D(precorig_sun_arcsec, 0.0);
  }

TESTCASE(5,"swe_set_astro_models( ) for an old version and back: tidal acceleration, Delta T") {
  // the models before SE 2.00 come with a tidal acceleration, which
  // swe_set_astro_models("") sets back since 87e4ca0 (before: Delta T in -3000
  // 444 s off); set back explicitly at the end anyway
  static const char *versions[] = { "SE1.80", "SE1.70", "SE2.00", "SE2.06" };
  const char *version = versions[GET_I(version)];
  double tid0 = swe_get_tid_acc(), dt0 = swe_deltat_ex(625387.5, SEFLG_SWIEPH, serr), x[6];
  swe_set_astro_models((char *) version, 0);
  swe_calc_ut(625387.5, SE_MOON, 0, x, serr);
  swe_set_astro_models("", 0);
  double tidacc_after_models = swe_get_tid_acc() - tid0;
  double deltat_after_models_s = (swe_deltat_ex(625387.5, SEFLG_SWIEPH, serr) - dt0) * 86400;
  CHECK_EQUALS_D(tidacc_after_models, 0.0);
  CHECK_EQUALS_D(deltat_after_models_s, 0.0);
  swe_set_tid_acc(SE_TIDAL_AUTOMATIC);
  }

// a fixed star with swe_fixstar2() (fn 0) or swe_fixstar() (fn 1)
static void star_fn(int fn, const char *star0, double jd, int32 iflag, double *x) {
  char st[AS_MAXCH];
  strcpy(st, star0);
  if (fn == 0)
    swe_fixstar2(st, jd, iflag, x, serr);
  else
    swe_fixstar(st, jd, iflag, x, serr);
}

// a heliocentric fixed star; before it, k == 0: the same star geocentric
// at the same date (with it, also the code before the fix had the right
// Sun); k > 0: Aldebaran geocentric 10 years later, then disturbance k
static void star_after(int k, int fn, const char *star0, double jd, double *x) {
  double xg[6];
  int32 iflag = SEFLG_SWIEPH | SEFLG_SPEED;
  fresh();
  if (k == 0)
    star_fn(fn, star0, jd, iflag, xg);
  else
    star_fn(fn, "Aldebaran", jd + 3652.5, iflag, xg);
  disturb(k);
  star_fn(fn, star0, jd, iflag | SEFLG_HELCTR, x);
}

TESTCASE(6,"heliocentric fixed stars: the same after a fixed star at another date and other calls") {
  static const char *stars[3] = { "Rigil Kentaurus", "Sirius", "Spica" };
  double jd = GET_D(jd), x0[6], x1[6];
  int k = GET_I(disturb), fn = GET_I(fn);
  const char *star = stars[GET_I(star)];
  star_after(0, fn, star, jd, x0);
  star_after(k, fn, star, jd, x1);
  CHECK_EQUALS_DD(x1, 6, x0);
  }

// idx 0: swe_set_ephe_path(NULL), 1: swe_set_jpl_file("de441.eph"), after
// swe_set_tid_acc(-20) (manual 10.3: it stays until SE_TIDAL_AUTOMATIC);
// with SE_TIDAL_AUTOMATIC, the value of the DE441 files
TESTCASE(7,"a tidal acceleration set by the application stays after swe_set_ephe_path( ), swe_set_jpl_file( )") {
  int idx = GET_I(idx);
  double tid_acc_kept, tid_acc_automatic;
  fresh();
  swe_set_tid_acc(-20.0);
  if (idx == 0)
    swe_set_ephe_path(NULL);
  else
    swe_set_jpl_file("de441.eph");
  tid_acc_kept = swe_get_tid_acc();
  swe_set_tid_acc(SE_TIDAL_AUTOMATIC);
  if (idx == 0)
    swe_set_ephe_path(NULL);
  else
    swe_set_jpl_file("de441.eph");
  tid_acc_automatic = swe_get_tid_acc();
  CHECK_EQUALS_D(tid_acc_kept, -20.0);
  CHECK_EQUALS_D(tid_acc_automatic, SE_TIDAL_DE441);
  }

END_TESTSUITE
