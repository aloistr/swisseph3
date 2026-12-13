/* ctxtest.c - test of the context API of SE 3.01.00 (Claude, 13-dec-2026)
 *
 * Made for the Windows DLLs (calling convention __stdcall, decorated
 * 32-bit names) and run on Linux as reference; the output of both must be
 * identical.
 *  1. the example of the manual (chapter 20.4): the Moon for Zurich
 *     (tropical) and Delhi (sidereal, Lahiri), one context each;
 *  2. NTHREAD jobs with their own settings (topocentric, sidereal,
 *     equatorial); even jobs use a context created in the main thread and
 *     used in the job's thread, odd jobs the default state of their thread
 *     (old API). Reference: all jobs computed in the main thread, the
 *     contexts interleaved date by date. Then the jobs in parallel threads;
 *     all results must be equal;
 *  3. a context keeps its geographic position after swe_ctx_rise_trans()
 *     and swe_ctx_sol_eclipse_how() at another place;
 *  4. a context and the default state do not share settings;
 *  5. swe_ctx_free(NULL); swe_ctx_close() and a new swe_ctx_set_ephe_path().
 *
 * usage: ctxtest <ephepath> [rounds]
 * Linux:   cc -O2 -I.. ctxtest.c ../libswe.a -lm -lpthread -ldl -o ctxtest
 * Windows: compiled with clang-cl /DUSE_DLL, linked with swedll64.lib or
 *          swedll32.lib (see windows/build.sh for the flags)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
# include <windows.h>
# include <process.h>
#else
# include <pthread.h>
#endif
#include "swephexp.h"
#define NTHREAD 8
#define NDATE 600
#define NPL 11
struct job {
  int id;
  swe_ctx *ctx;
  int32 iflag;
  double geopos[3];
  int sidmode;
  int nerr;
  char serr[AS_MAXCH];
  double res[NDATE][NPL][6];
};
static char *ephepath;
static struct job ref[NTHREAD], par[NTHREAD];
static int nfail = 0;
/* settings of job id; even jobs get a context */
static void setup_job(struct job *j, int id)
{
  memset(j, 0, sizeof(struct job));
  j->id = id;
  j->iflag = SEFLG_SWIEPH | SEFLG_SPEED;
  j->sidmode = -1;
  if (id % 4 == 1 || id % 4 == 2) {
    j->iflag |= SEFLG_TOPOCTR;
    j->geopos[0] = 8.55 + id * 10;
    j->geopos[1] = 47.37 - id * 5;
    j->geopos[2] = 400 + id * 100;
  }
  if (id % 4 == 2 || id % 4 == 3) {
    j->iflag |= SEFLG_SIDEREAL;
    j->sidmode = id;
  }
  if (id % 4 == 0)
    j->iflag |= SEFLG_EQUATORIAL;
  if (id % 2 == 0)
    j->ctx = swe_ctx_new();
}

/* settings of the job in its context or in the default state */
static void settings(struct job *j)
{
  if (j->ctx != NULL) {
    swe_ctx_set_ephe_path(j->ctx, ephepath);
    if (j->iflag & SEFLG_TOPOCTR)
      swe_ctx_set_topo(j->ctx, j->geopos[0], j->geopos[1], j->geopos[2]);
    if (j->iflag & SEFLG_SIDEREAL)
      swe_ctx_set_sid_mode(j->ctx, j->sidmode, 0, 0);
  } else {
    swe_set_ephe_path(ephepath);
    if (j->iflag & SEFLG_TOPOCTR)
      swe_set_topo(j->geopos[0], j->geopos[1], j->geopos[2]);
    if (j->iflag & SEFLG_SIDEREAL)
      swe_set_sid_mode(j->sidmode, 0, 0);
  }
}

/* date i of job j */
static void compute_date(struct job *j, int i)
{
  int k, ipl;
  int32 rc;
  double tjd = 2341972.5 + i * 243.4 + j->id * 0.37;
  char serr[AS_MAXCH];
  for (k = 0; k < NPL; k++) {
    ipl = (k < 10) ? k : SE_TRUE_NODE;
    *serr = '\0';
    if (j->ctx != NULL)
      rc = swe_ctx_calc_ut(j->ctx, tjd, ipl, j->iflag, j->res[i][k], serr);
    else
      rc = swe_calc_ut(tjd, ipl, j->iflag, j->res[i][k], serr);
    if (rc < 0) {
      j->nerr++;
      strcpy(j->serr, serr);
    }
  }
}

/* job j alone (in a thread) */
static void compute(struct job *j)
{
  int i;
  settings(j);
  for (i = 0; i < NDATE; i++)
    compute_date(j, i);
}

/* the reference: all jobs in the main thread; the context jobs
 * interleaved date by date, then the jobs without context one by one */
static void compute_reference(void)
{
  int i, n;
  for (n = 0; n < NTHREAD; n += 2)
    settings(&ref[n]);
  for (i = 0; i < NDATE; i++)
    for (n = 0; n < NTHREAD; n += 2)
      compute_date(&ref[n], i);
  for (n = 1; n < NTHREAD; n += 2) {
    compute(&ref[n]);
    swe_close();
  }
}

#ifdef _WIN32
static unsigned __stdcall thread_main(void *arg)
{
  compute((struct job *) arg);
  return 0;
}

static void run_threads(int n, struct job *jobs)
{
  HANDLE h[NTHREAD];
  int i;
  for (i = 0; i < n; i++)
    h[i] = (HANDLE) _beginthreadex(NULL, 0, thread_main, &jobs[i], 0, NULL);
  WaitForMultipleObjects(n, h, TRUE, INFINITE);
  for (i = 0; i < n; i++)
    CloseHandle(h[i]);
}
#else
static void *thread_main(void *arg)
{
  compute((struct job *) arg);
  return NULL;
}

static void run_threads(int n, struct job *jobs)
{
  pthread_t th[NTHREAD];
  int i;
  for (i = 0; i < n; i++)
    pthread_create(&th[i], NULL, thread_main, &jobs[i]);
  for (i = 0; i < n; i++)
    pthread_join(th[i], NULL);
}
#endif

static void result(const char *what, int ok)
{
  printf("RESULT %s: %s\n", what, ok ? "OK" : "FAILED");
  if (!ok)
    nfail++;
}

/* 1. the example of chapter 20.4 */
static void test_example(void)
{
  double tjd_ut, xz[6], xd[6];
  char serr[AS_MAXCH];
  int day, ok = 1;
  swe_ctx *zurich = swe_ctx_new();
  swe_ctx *delhi = swe_ctx_new();
  printf("1. example of the manual (chapter 20.4)\n");
  if (zurich == NULL || delhi == NULL) {
    result("1 example", 0);
    return;
  }
  swe_ctx_set_ephe_path(zurich, ephepath);
  swe_ctx_set_topo(zurich, 8.55, 47.37, 400);
  swe_ctx_set_ephe_path(delhi, ephepath);
  swe_ctx_set_topo(delhi, 77.21, 28.61, 216);
  swe_ctx_set_sid_mode(delhi, SE_SIDM_LAHIRI, 0, 0);
  for (day = 1; day <= 3; day++) {
    tjd_ut = swe_julday(2027, 1, day, 0, SE_GREG_CAL);
    if (swe_ctx_calc_ut(zurich, tjd_ut, SE_MOON, SEFLG_SPEED | SEFLG_TOPOCTR, xz, serr) < 0) {
      printf("error: %s\n", serr);
      ok = 0;
    }
    if (swe_ctx_calc_ut(delhi, tjd_ut, SE_MOON, SEFLG_SPEED | SEFLG_TOPOCTR | SEFLG_SIDEREAL, xd, serr) < 0) {
      printf("error: %s\n", serr);
      ok = 0;
    }
    printf("%d Jan 2027: Zurich %11.7f, Delhi %11.7f\n", day, xz[0], xd[0]);
  }
  swe_ctx_free(zurich);
  swe_ctx_free(delhi);
  result("1 example", ok);
}

/* 2. contexts and default states in parallel threads */
static void test_threads(int rounds)
{
  int i, r, d, k, nbad, ntotbad = 0, nerr = 0;
  printf("2. %d threads (even: context, odd: default state), %d dates x %d bodies, %d rounds\n", NTHREAD, NDATE, NPL, rounds);
  for (i = 0; i < NTHREAD; i++)
    setup_job(&ref[i], i);
  compute_reference();
  for (i = 0; i < NTHREAD; i++) {
    nerr += ref[i].nerr;
    if (ref[i].nerr > 0)
      printf("reference job %d: %d errors, last: %s\n", i, ref[i].nerr, ref[i].serr);
    swe_ctx_free(ref[i].ctx);
  }
  for (r = 1; r <= rounds; r++) {
    for (i = 0; i < NTHREAD; i++)
      setup_job(&par[i], i);
    run_threads(NTHREAD, par);
    for (i = 0; i < NTHREAD; i++) {
      nbad = 0;
      for (d = 0; d < NDATE; d++)
        for (k = 0; k < NPL; k++)
          if (memcmp(ref[i].res[d][k], par[i].res[d][k], 6 * sizeof(double)) != 0)
            nbad++;
      nerr += par[i].nerr;
      ntotbad += nbad;
      if (nbad > 0 || par[i].nerr > 0)
        printf("round %d job %d: %d different positions, %d errors %s\n", r, i, nbad, par[i].nerr, par[i].serr);
      swe_ctx_free(par[i].ctx);
    }
  }
  /* some values, to compare Windows with Linux */
  for (i = 0; i < NTHREAD; i++)
    printf("job %d (%s): Sun %.9f, Moon %.9f, true node %.9f\n", i, (i % 2 == 0) ? "context" : "default", ref[i].res[NDATE - 1][0][0], ref[i].res[NDATE - 1][1][0], ref[i].res[NDATE - 1][10][0]);
  printf("%d different positions, %d errors\n", ntotbad, nerr);
  result("2 threads", ntotbad == 0 && nerr == 0);
}

/* 3. the geographic position of a context stays after functions that
 * compute for a place of their own (since 3.01.00) */
static void test_topo_kept(void)
{
  double x0[6], x1[6], x2[6], tret[10], attr[20];
  double delhi[3] = { 77.21, 28.61, 216 }, tjd = 2461041.5;
  char serr[AS_MAXCH];
  int32 fl = SEFLG_SWIEPH | SEFLG_TOPOCTR;
  swe_ctx *ctx = swe_ctx_new();
  printf("3. geographic position of a context kept\n");
  swe_ctx_set_ephe_path(ctx, ephepath);
  swe_ctx_set_topo(ctx, 8.55, 47.37, 400);
  swe_ctx_calc_ut(ctx, tjd, SE_MOON, fl, x0, serr);
  swe_ctx_rise_trans(ctx, tjd, SE_SUN, NULL, SEFLG_SWIEPH, SE_CALC_RISE, delhi, 0, 0, tret, serr);
  swe_ctx_calc_ut(ctx, tjd, SE_MOON, fl, x1, serr);
  swe_ctx_sol_eclipse_how(ctx, tjd, SEFLG_SWIEPH, delhi, attr, serr);
  swe_ctx_calc_ut(ctx, tjd, SE_MOON, fl, x2, serr);
  printf("Moon Zurich %.9f, after rise_trans(Delhi) %.9f, after sol_eclipse_how(Delhi) %.9f\n", x0[0], x1[0], x2[0]);
  printf("sunrise Delhi %.9f\n", tret[0]);
  swe_ctx_free(ctx);
  result("3 position kept", x0[0] == x1[0] && x0[0] == x2[0]);
}

/* 4. a context and the default state of the thread are independent */
static void test_independent(void)
{
  double xd[6], xc[6], xc0[6], tjd = 2461041.5;
  char serr[AS_MAXCH];
  int32 fl = SEFLG_SWIEPH | SEFLG_SIDEREAL;
  swe_ctx *ctx = swe_ctx_new();
  printf("4. context and default state independent\n");
  swe_ctx_set_ephe_path(ctx, ephepath);
  swe_ctx_calc_ut(ctx, tjd, SE_SUN, fl, xc0, serr);
  swe_set_ephe_path(ephepath);
  swe_set_sid_mode(SE_SIDM_LAHIRI, 0, 0);
  swe_calc_ut(tjd, SE_SUN, fl, xd, serr);
  swe_ctx_calc_ut(ctx, tjd, SE_SUN, fl, xc, serr);
  printf("Sun sidereal: default state Lahiri %.9f, context Fagan/Bradley %.9f (before %.9f)\n", xd[0], xc[0], xc0[0]);
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  swe_close();
  swe_ctx_free(ctx);
  result("4 independent", xc[0] == xc0[0] && xd[0] != xc[0]);
}

/* 5. swe_ctx_free(NULL), swe_ctx_close() */
static void test_close(void)
{
  double x0[6], x1[6], tjd = 2461041.5;
  char serr[AS_MAXCH];
  int32 rc;
  swe_ctx *ctx = swe_ctx_new();
  printf("5. swe_ctx_free(NULL), swe_ctx_close()\n");
  swe_ctx_free(NULL);
  swe_ctx_set_ephe_path(ctx, ephepath);
  swe_ctx_calc_ut(ctx, tjd, SE_MARS, SEFLG_SWIEPH | SEFLG_SPEED, x0, serr);
  swe_ctx_close(ctx);
  swe_ctx_set_ephe_path(ctx, ephepath);
  rc = swe_ctx_calc_ut(ctx, tjd, SE_MARS, SEFLG_SWIEPH | SEFLG_SPEED, x1, serr);
  printf("Mars %.9f, after swe_ctx_close() %.9f, return %d\n", x0[0], x1[0], rc);
  swe_ctx_free(ctx);
  result("5 close", rc >= 0 && memcmp(x0, x1, sizeof(x0)) == 0);
}

int main(int argc, char **argv)
{
  int rounds = 3;
  char sver[AS_MAXCH];
  if (argc < 2) {
    fprintf(stderr, "usage: ctxtest <ephepath> [rounds]\n");
    return 2;
  }
#ifdef _WIN32
  SetErrorMode(SEM_FAILCRITICALERRORS | SEM_NOGPFAULTERRORBOX);
#endif
  ephepath = argv[1];
  if (argc > 2)
    rounds = atoi(argv[2]);
  printf("Swiss Ephemeris %s, context API test\n", swe_version(sver));
  test_example();
  test_threads(rounds);
  test_topo_kept();
  test_independent();
  test_close();
  printf("RESULT all: %s (%d failed)\n", nfail == 0 ? "OK" : "FAILED", nfail);
  return nfail == 0 ? 0 : 1;
}
