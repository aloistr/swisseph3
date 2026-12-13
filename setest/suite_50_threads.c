#include "testsuite_facade.h"
#include <pthread.h>
TESTSUITE(50,"Thread safety: results of parallel threads equal those of one thread")

// Added 2026-11-27. The state of the library is thread-local (TLS,
// sweodef.h: __thread). 50.1: 4, 16, 64 threads compute the same mix at the
// same time (planets, Moon, Chiron with speed; topocentric equatorial;
// fixed stars with swe_fixstar2(); houses with speeds) and each result must
// be bit-identical to the one of a single thread. 50.2: every thread uses
// its own settings (sidereal mode, observer); a setting must not leak into
// another thread: bit-identical to the same settings computed one after the
// other in one thread.
// 50.3 (2026-12-11): a setting made by the very first call of a new thread
// (fresh library state, like a new program) must be kept. Until 11 dec
// 2026, swe_set_tid_acc(), swe_set_delta_t_userdef() and
// swe_set_interpolate_nut() did not initialise the library state, and its
// first initialisation (swi_init_swed_if_start(), sweph.c) erased the
// setting again.
// 50.4 (2026-12-11): a fixed-star function as the very first call of a new
// thread must find the star file of the default ephemeris path and give
// the same result as after swe_set_ephe_path(NULL). Until 11 dec 2026,
// swe_fixstar2(), swe_fixstar2_mag(), swe_fixstar(), swe_fixstar_mag()
// read the star file before the library state was initialised, with an
// empty path (only the current directory); the first initialisation then
// lost the stars read (397 KB) and the open file.

static char serr[255];
#define NDATES 20
#define NBODY 12
#define NVAL_MAX 8000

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

struct thr { int k, mode, n; double out[NVAL_MAX]; };

// the work of one thread; mode 1: the same for all, mode 2: own settings
static int thr_work(int k, int mode, double *out) {
  static const int body[NBODY] = { SE_SUN, SE_MOON, SE_MERCURY, SE_VENUS, SE_MARS, SE_JUPITER, SE_SATURN,
    SE_URANUS, SE_NEPTUNE, SE_PLUTO, SE_TRUE_NODE, SE_CHIRON };
  static const char *star[2] = { "Spica", "Aldebaran" };
  char err[256], st[64];
  double x[6], c[13], a[10], cs[13], as[10];
  int n = 0, fl;
  swe_set_ephe_path(NULL);
  if (mode == 1) {
    swe_set_topo(8.55, 47.37, 400);
    fl = SEFLG_SWIEPH | SEFLG_SPEED;
  } else {
    swe_set_topo(-180 + (15 * k) % 360, -60 + 2 * (k % 60), 100 * k);
    swe_set_sid_mode(k % 40, 0, 0);
    fl = SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_SIDEREAL;
  }
  for (int d = 0; d < NDATES; d++) {
    double jd = 2378496.5 + d * 7305.37 + (mode == 2 ? k * 0.731 : 0);
    for (int b = 0; b < NBODY; b++) {
      swe_calc(jd, body[b], fl, x, err);
      for (int i = 0; i < 6; i++) out[n++] = x[i];
      swe_calc(jd, body[b], fl | SEFLG_EQUATORIAL | SEFLG_TOPOCTR, x, err);
      for (int i = 0; i < 6; i++) out[n++] = x[i];
    }
    for (int s = 0; s < 2; s++) {
      strcpy(st, star[s]);
      swe_fixstar2(st, jd, fl, x, err);
      for (int i = 0; i < 6; i++) out[n++] = x[i];
    }
    swe_houses_ex2(jd, (mode == 2) ? SEFLG_SIDEREAL : 0, (mode == 2) ? -60 + 2 * (k % 60) : 47.37,
      (mode == 2) ? -180 + (15 * k) % 360 : 8.55, 'P', c, a, cs, as, err);
    for (int i = 1; i <= 12; i++) { out[n++] = c[i]; out[n++] = cs[i]; }
  }
  swe_close();
  return n;
}

static void *thr_main(void *arg) {
  struct thr *t = (struct thr *) arg;
  t->n = thr_work(t->k, t->mode, t->out);
  return NULL;
}

// runs nthr threads at the same time; counts the threads whose results
// differ from those of the reference computed in the calling thread
static int run_threads(int nthr, int mode, int *nval) {
  static struct thr ref, t[64];
  pthread_t tid[64];
  int ndiff = 0;
  for (int i = 0; i < nthr; i++) {
    t[i].k = i;
    t[i].mode = mode;
    pthread_create(&tid[i], NULL, thr_main, &t[i]);
  }
  for (int i = 0; i < nthr; i++)
    pthread_join(tid[i], NULL);
  for (int i = 0; i < nthr; i++) {
    // reference: the same work, one after the other in this thread
    ref.n = thr_work(i, mode, ref.out);
    if (ref.n != t[i].n || memcmp(ref.out, t[i].out, sizeof(double) * ref.n) != 0)
      ndiff++;
  }
  *nval = ref.n;
  swe_set_ephe_path(NULL);
  return ndiff;
}

TESTCASE(1,"the same work in 4 to 64 parallel threads equals one thread") {
  static const int nthr_list[3] = { 4, 16, 64 };
  int nthr = nthr_list[GET_I(idx)], nval;
  int thread_diff = run_threads(nthr, 1, &nval);
  CHECK_I(nval);
  CHECK_EQUALS_I(thread_diff, 0);
  }

TESTCASE(2,"own settings per thread (sidereal mode and observer): no leak between threads") {
  static const int nthr_list[3] = { 4, 16, 64 };
  int nthr = nthr_list[GET_I(idx)], nval;
  int thread_diff_settings = run_threads(nthr, 2, &nval);
  CHECK_I(nval);
  CHECK_EQUALS_I(thread_diff_settings, 0);
  }

struct setthr { int setter, order; double v[2]; };

// setter 0: swe_set_tid_acc(-20), 1: swe_set_delta_t_userdef(0.001 day),
// 2: swe_set_interpolate_nut(1); order 0: the setter is the first call of
// the thread, then swe_set_topo(0, 0, 0), which initialises the library
// state; 1: swe_set_topo(0, 0, 0) first, then the setter; 2: no setter
// (the setting must have an effect). Not swe_set_ephe_path(): it resets
// the tidal acceleration to automatic (swi_close_keep_topo_etc(), sweph.c).
static void *set_thr_main(void *arg) {
  struct setthr *t = (struct setthr *) arg;
  char err[256];
  double x[6];
  if (t->order != 0)
    swe_set_topo(0, 0, 0);
  if (t->order != 2) {
    if (t->setter == 0)
      swe_set_tid_acc(-20.0);
    else if (t->setter == 1)
      swe_set_delta_t_userdef(0.001);
    else
      swe_set_interpolate_nut(1);
  }
  if (t->order == 0)
    swe_set_topo(0, 0, 0);
  if (t->setter == 0) {
    // Delta T in 1000 BCE depends on the tidal acceleration
    t->v[0] = swe_deltat_ex(1355807.5, SEFLG_SWIEPH, err);
    t->v[1] = swe_get_tid_acc();
  } else if (t->setter == 1) {
    swe_calc(2451545.0, SE_MOON, SEFLG_SWIEPH, x, err);
    t->v[0] = swe_deltat_ex(2451545.0, SEFLG_SWIEPH, err);
    t->v[1] = 0;
  } else {
    // the speed uses the interpolated nutation
    swe_calc(2400000.5, SE_SUN, SEFLG_SWIEPH, x, err);
    swe_calc(2451545.3, SE_MOON, SEFLG_SWIEPH | SEFLG_SPEED, x, err);
    t->v[0] = x[0];
    t->v[1] = x[3];
  }
  swe_close();
  return NULL;
}

TESTCASE(3,"a setting made by the first call of a new thread is kept") {
  struct setthr t[3];
  pthread_t tid;
  int setter = GET_I(idx);
  for (int o = 0; o < 3; o++) {
    t[o].setter = setter;
    t[o].order = o;
    t[o].v[0] = t[o].v[1] = 0;
    pthread_create(&tid, NULL, set_thr_main, &t[o]);
    pthread_join(tid, NULL);
  }
  int setting_kept = (memcmp(t[0].v, t[1].v, sizeof(t[0].v)) == 0);
  int setting_has_effect = (memcmp(t[1].v, t[2].v, sizeof(t[1].v)) != 0);
  CHECK_EQUALS_I(setting_kept, 1);
  CHECK_EQUALS_I(setting_has_effect, 1);
  }

struct starthr { int fn, setpath; int32 rc; double v[6]; };

// fn 0: swe_fixstar2(), 1: swe_fixstar(), 2: swe_fixstar2_mag(),
// 3: swe_fixstar_mag(), for Zaurak (not built in, from sefstars.txt);
// setpath: swe_set_ephe_path(NULL) first
static void *star_thr_main(void *arg) {
  struct starthr *t = (struct starthr *) arg;
  char err[256], st[64];
  double mag = 0;
  if (t->setpath)
    swe_set_ephe_path(NULL);
  strcpy(st, "Zaurak");
  memset(t->v, 0, sizeof(t->v));
  switch (t->fn) {
    case 0: t->rc = swe_fixstar2(st, 2460000.5, SEFLG_SWIEPH, t->v, err); break;
    case 1: t->rc = swe_fixstar(st, 2460000.5, SEFLG_SWIEPH, t->v, err); break;
    case 2: t->rc = swe_fixstar2_mag(st, &mag, err); t->v[0] = mag; break;
    default: t->rc = swe_fixstar_mag(st, &mag, err); t->v[0] = mag; break;
  }
  swe_close();
  return NULL;
}

TESTCASE(4,"a fixed-star function as the first call of a new thread finds the star file") {
  struct starthr t[2];
  pthread_t tid;
  int fn = GET_I(idx);
  for (int p = 0; p < 2; p++) {
    t[p].fn = fn;
    t[p].setpath = p;
    t[p].rc = ERR;
    pthread_create(&tid, NULL, star_thr_main, &t[p]);
    pthread_join(tid, NULL);
  }
  int star_found_first_call = (t[0].rc != ERR);
  int same_as_with_path_set = (t[0].rc == t[1].rc && memcmp(t[0].v, t[1].v, sizeof(t[0].v)) == 0);
  CHECK_EQUALS_I(star_found_first_call, 1);
  CHECK_EQUALS_I(same_as_with_path_set, 1);
  }

END_TESTSUITE
