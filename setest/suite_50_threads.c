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

END_TESTSUITE
