#include "testsuite_facade.h"
#include <pthread.h>
TESTSUITE(53,"State outside swe_calc( ): threads and independence from earlier calls")

// Added 2026-12-11, baseline for the state-free library (branch v31). Suite
// 50 covers swe_calc() with the Swiss Ephemeris, fixed stars and houses;
// this suite covers the other state of the library: mean node, mean and
// interpolated apogee and perigee (swemmoon.c), JPL file (swejpl.c),
// heliacal caches (swehel.c), asteroid diameter of swe_pheno_ut()
// (swed.ast_diam), Sunshine houses (saved Sun declination), lapse rate,
// eclipses and rise/set (swe_set_topo() inside).
// 53.1: the same work in 4 or 16 parallel threads equals one thread;
// 53.2: every thread has its own dates, places and lapse rate; 53.3: records
// for each target whether its result changes after another call
// (1 = depends on an earlier call); the expected values document the
// behaviour of 3.00.01.

static char serr[255];
#define NVAL_MAX 400
#define NTARGET 10
#define NDISTURB 10
#define LAPSE_DEFAULT 0.0065

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_close();
  swe_set_ephe_path(NULL);
  swe_set_lapse_rate(LAPSE_DEFAULT);
  swe_set_topo(0, 0, 0);
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  }

static void fresh(void) {
  swe_close();
  swe_set_ephe_path(NULL);
  swe_set_jpl_file("de441.eph");
  swe_set_lapse_rate(LAPSE_DEFAULT);
}

// one target computation; jd, geo vary with k; returns the number of values
static int target(int t, int k, double *out) {
  double jd = 2451545.0 + k * 37.31, geo[3] = { 8.55 - k * 3.1, 47.38 - k * 1.7, 400 + 10 * k };
  double datm[4] = { 1013.25, 15, 40, 0 }, dobs[6] = { 36, 1, 0, 0, 0, 0 };
  double x[50], c[13], a[10], cs[13], as[10], tret[10];
  char err[256], st[AS_MAXCH];
  int n = 0, i, rc;
  // the lunar points computed in swemmoon.c (swi_mean_node, swi_mean_apog,
  // swi_intp_apsides); SE3 has no Moshier Moon (SEFLG_MOSEPH = SEFLG_SWIEPH)
  static const int mmoon[4] = { SE_MEAN_NODE, SE_MEAN_APOG, SE_INTP_APOG, SE_INTP_PERG };
  memset(x, 0, sizeof(x));
  switch (t) {
    case 0: // mean node, mean apogee, interpolated apogee and perigee
      for (int b = 0; b < 4; b++) {
        rc = swe_calc(jd, mmoon[b], SEFLG_SWIEPH | SEFLG_SPEED, x, err);
        out[n++] = rc;
        for (i = 0; i < 6; i++) out[n++] = x[i];
      }
      break;
    case 1: // JPL file
      rc = swe_calc(jd, SE_MARS, SEFLG_JPLEPH | SEFLG_SPEED, x, err);
      out[n++] = rc;
      for (i = 0; i < 6; i++) out[n++] = x[i];
      rc = swe_calc(jd, SE_MOON, SEFLG_JPLEPH | SEFLG_SPEED, x, err);
      out[n++] = rc;
      for (i = 0; i < 6; i++) out[n++] = x[i];
      break;
    case 2: // heliacal rising of Venus
      strcpy(st, "Venus");
      rc = swe_heliacal_ut(jd, geo, datm, dobs, st, SE_HELIACAL_RISING, SEFLG_SWIEPH | SE_HELFLAG_NO_DETAILS, x, err);
      out[n++] = rc;
      for (i = 0; i < 3; i++) out[n++] = x[i];
      break;
    case 3: // Eros: diameter from the asteroid file (swed.ast_diam)
      rc = swe_pheno_ut(jd, SE_AST_OFFSET + 433, SEFLG_SWIEPH, x, err);
      out[n++] = rc;
      for (i = 0; i < 5; i++) out[n++] = x[i];
      break;
    case 4: // Venus phenomena
      rc = swe_pheno_ut(jd, SE_VENUS, SEFLG_SWIEPH, x, err);
      out[n++] = rc;
      for (i = 0; i < 5; i++) out[n++] = x[i];
      break;
    case 5: // Sunshine houses
      rc = swe_houses_ex2(jd, 0, geo[1], geo[0], 'I', c, a, cs, as, err);
      out[n++] = rc;
      for (i = 1; i <= 12; i++) { out[n++] = c[i]; out[n++] = cs[i]; }
      break;
    case 6: // magnitude of a fixed star
      strcpy(st, "Spica");
      rc = swe_fixstar2_mag(st, x, err);
      out[n++] = rc;
      out[n++] = x[0];
      break;
    case 7: // sunrise with the dip of the horizon (horhgt -100, lapse rate)
      rc = swe_rise_trans_true_hor(jd, SE_SUN, NULL, SEFLG_SWIEPH, SE_CALC_RISE, geo, 1013.25, 15, -100, x, err);
      out[n++] = rc;
      out[n++] = x[0];
      break;
    case 8: // local lunar eclipse
      rc = swe_lun_eclipse_when_loc(jd, SEFLG_SWIEPH, geo, tret, x, 0, err);
      out[n++] = rc;
      for (i = 0; i < 10; i++) out[n++] = tret[i];
      for (i = 0; i < 11; i++) out[n++] = x[i];
      break;
    case 9: // apparent altitude with refraction
      a[0] = 214; a[1] = 0.5; a[2] = 1;  // at the horizon
      swe_azalt(jd, SE_ECL2HOR, geo, 1013.25, 15, a, x);
      for (i = 0; i < 3; i++) out[n++] = x[i];
      break;
  }
  return n;
}

// the disturbing calls; settings are reset as an application would do
static void disturb(int d) {
  double x[50], c[13], a[10], cs[13], as[10], tret[10];
  double geo2[3] = { -70.65, -33.45, 570 };
  double datm[4] = { 1013.25, 15, 40, 0 }, dobs[6] = { 36, 1, 0, 0, 0, 0 };
  char err[256], st[AS_MAXCH];
  switch (d) {
    case 1: swe_calc(2400000.5, SE_MEAN_APOG, SEFLG_SWIEPH | SEFLG_SPEED, x, err); swe_calc(2400000.5, SE_INTP_PERG, SEFLG_SWIEPH | SEFLG_SPEED, x, err); break;
    case 2: swe_calc(2300000.5, SE_MARS, SEFLG_JPLEPH | SEFLG_SPEED, x, err); break;
    case 3: strcpy(st, "Mercury"); swe_heliacal_ut(2460000.5, geo2, datm, dobs, st, SE_HELIACAL_SETTING, SEFLG_SWIEPH | SE_HELFLAG_NO_DETAILS, x, err); break;
    case 4: swe_pheno_ut(2300000.5, SE_AST_OFFSET + 433, SEFLG_SWIEPH, x, err); swe_calc(2451545.0, SE_CHIRON, 0, x, err); break;
    case 5: swe_sol_eclipse_when_loc(2451545.0, SEFLG_SWIEPH, geo2, tret, x, 0, err); break;
    case 6: swe_houses_ex2(2460000.5, 0, -33.45, -70.65, 'I', c, a, cs, as, err); break;
    case 7: strcpy(st, "Aldebaran"); swe_fixstar2_mag(st, x, err); break;
    case 8: swe_set_lapse_rate(0.0100); swe_rise_trans_true_hor(2451545.0, SE_SUN, NULL, SEFLG_SWIEPH, SE_CALC_RISE, geo2, 0, 0, -100, x, err); swe_set_lapse_rate(LAPSE_DEFAULT); break;
    case 9: swe_rise_trans(2451545.0, SE_MOON, NULL, SEFLG_SWIEPH, SE_CALC_RISE, geo2, 0, 0, x, err); break;
  }
}

struct thr { int k, mode, n; double out[NVAL_MAX]; };

// the work of one thread; mode 1: the same for all, mode 2: own input
static int thr_work(int k, int mode, double *out) {
  int n = 0, kk = (mode == 1) ? 0 : k;
  swe_set_ephe_path(NULL);
  swe_set_jpl_file("de441.eph");
  swe_set_lapse_rate(mode == 1 ? LAPSE_DEFAULT : 0.0040 + 0.0004 * k);
  for (int t = 0; t < NTARGET; t++)
    n += target(t, kk, out + n);
  swe_close();
  return n;
}

static void *thr_main(void *arg) {
  struct thr *t = (struct thr *) arg;
  t->n = thr_work(t->k, t->mode, t->out);
  return NULL;
}

// runs nthr threads at the same time; counts the threads whose results
// differ from those of the same work done one after the other in this thread
static int run_threads(int nthr, int mode, int *nval) {
  static struct thr ref, t[16];
  pthread_t tid[16];
  int ndiff = 0;
  for (int i = 0; i < nthr; i++) {
    t[i].k = i;
    t[i].mode = mode;
    pthread_create(&tid[i], NULL, thr_main, &t[i]);
  }
  for (int i = 0; i < nthr; i++)
    pthread_join(tid[i], NULL);
  for (int i = 0; i < nthr; i++) {
    ref.n = thr_work(i, mode, ref.out);
    if (ref.n != t[i].n || memcmp(ref.out, t[i].out, sizeof(double) * ref.n) != 0)
      ndiff++;
  }
  *nval = ref.n;
  swe_set_ephe_path(NULL);
  swe_set_lapse_rate(LAPSE_DEFAULT);
  return ndiff;
}

TESTCASE(1,"the same work in 4 or 16 parallel threads equals one thread") {
  static const int nthr_list[2] = { 4, 16 };
  int nthr = nthr_list[GET_I(idx)], nval;
  int thread_diff = run_threads(nthr, 1, &nval);
  CHECK_I(nval);
  CHECK_EQUALS_I(thread_diff, 0);
  }

TESTCASE(2,"own dates, places and lapse rate per thread: no leak between threads") {
  static const int nthr_list[2] = { 4, 16 };
  int nthr = nthr_list[GET_I(idx)], nval;
  int thread_diff_settings = run_threads(nthr, 2, &nval);
  CHECK_I(nval);
  CHECK_EQUALS_I(thread_diff_settings, 0);
  }

TESTCASE(3,"which results depend on an earlier call") {
  // target t computed right after swe_close() and after disturbance d;
  // 1 = the result differs
  int t = GET_I(target), d = GET_I(disturb), n0, n1;
  double out0[NVAL_MAX], out1[NVAL_MAX];
  fresh();
  n0 = target(t, 0, out0);
  fresh();
  disturb(d);
  n1 = target(t, 0, out1);
  int depends_on_earlier_call = (n0 != n1 || memcmp(out0, out1, sizeof(double) * n0) != 0);
  CHECK_I(depends_on_earlier_call);
  // the values themselves once per target (return codes first)
  if (d == 0) {
    CHECK_I(n0);
    CHECK_DD(out0, n0);
  }
  }

END_TESTSUITE
