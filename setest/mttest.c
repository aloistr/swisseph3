/* mttest.c - multi-thread test of the Swiss Ephemeris (Claude, 8-dec-2026)
 *
 * NTHREAD threads compute Sun - Pluto and the true node with speed at the
 * same time, each with its own settings (ephemeris path, topocentric
 * position, sidereal mode, equatorial coordinates). The results are
 * compared with a serial computation of the same jobs made before in the
 * main thread. With thread-local storage (TLS) all results must be equal.
 * A last check shows whether a thread without swe_set_ephe_path() uses the
 * path of the main thread (no TLS) or the default path (TLS).
 *
 * usage: mttest <ephepath> [rounds]
 * Linux:   cc -O2 -I.. mttest.c ../libswe.a -lm -lpthread -ldl -o mttest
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
#define NDATE 1200
#define NPL 11
struct job {
  int id;
  int32 iflag;
  double geopos[3];
  int sidmode;
  int nerr;
  char serr[AS_MAXCH];
  double res[NDATE][NPL][6];
};
static char *ephepath;
static struct job ref[NTHREAD], par[NTHREAD];
static int32 info_retc;
static char info_serr[AS_MAXCH];
/* settings of job id: every fourth job topocentric, sidereal, equatorial */
static void setup_job(struct job *j, int id)
{
  memset(j, 0, sizeof(struct job));
  j->id = id;
  j->iflag = SEFLG_SWIEPH | SEFLG_SPEED;
  j->sidmode = -1;
  if (id % 4 == 1) {
    j->iflag |= SEFLG_TOPOCTR;
    j->geopos[0] = 8.55 + id * 10;
    j->geopos[1] = 47.37 - id * 5;
    j->geopos[2] = 400 + id * 100;
  }
  if (id % 4 == 2) {
    j->iflag |= SEFLG_SIDEREAL;
    j->sidmode = id;
  }
  if (id % 4 == 3)
    j->iflag |= SEFLG_EQUATORIAL;
}

/* computes job j: 1200 dates 1700 - 2100 (files sepl_12 and sepl_18) */
static void compute(struct job *j)
{
  int i, k, ipl;
  double tjd;
  char serr[AS_MAXCH];
  swe_set_ephe_path(ephepath);
  if (j->iflag & SEFLG_TOPOCTR)
    swe_set_topo(j->geopos[0], j->geopos[1], j->geopos[2]);
  if (j->iflag & SEFLG_SIDEREAL)
    swe_set_sid_mode(j->sidmode, 0, 0);
  for (i = 0; i < NDATE; i++) {
    tjd = 2341972.5 + i * 121.7 + j->id * 0.37;
    for (k = 0; k < NPL; k++) {
      ipl = (k < 10) ? k : SE_TRUE_NODE;
      *serr = '\0';
      if (swe_calc_ut(tjd, ipl, j->iflag, j->res[i][k], serr) < 0) {
        j->nerr++;
        strcpy(j->serr, serr);
      }
    }
  }
  swe_close();
}

/* thread without swe_set_ephe_path(): the Sun in the year 1000 needs the
 * file sepl_06.se3, which is in the path of the main thread */
static void info_thread(void)
{
  double x[6];
  *info_serr = '\0';
  info_retc = swe_calc_ut(2086302.5, SE_SUN, SEFLG_SWIEPH, x, info_serr);
}

#ifdef _WIN32
static unsigned __stdcall thread_main(void *arg)
{
  struct job *j = (struct job *) arg;
  compute(j);
  return 0;
}

static unsigned __stdcall thread_info(void *arg)
{
  info_thread();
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

static void run_info(void)
{
  HANDLE h = (HANDLE) _beginthreadex(NULL, 0, thread_info, NULL, 0, NULL);
  WaitForSingleObject(h, INFINITE);
  CloseHandle(h);
}
#else
static void *thread_main(void *arg)
{
  struct job *j = (struct job *) arg;
  compute(j);
  return NULL;
}

static void *thread_info(void *arg)
{
  info_thread();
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

static void run_info(void)
{
  pthread_t th;
  pthread_create(&th, NULL, thread_info, NULL);
  pthread_join(th, NULL);
}
#endif

int main(int argc, char **argv)
{
  int i, r, rounds = 3, nbad, ntotbad = 0, nerr = 0;
  char sver[AS_MAXCH];
  double x[6];
  if (argc < 2) {
    fprintf(stderr, "usage: mttest <ephepath> [rounds]\n");
    return 2;
  }
#ifdef _WIN32
  /* no error dialog if a thread crashes (test of DLLs without TLS) */
  SetErrorMode(SEM_FAILCRITICALERRORS | SEM_NOGPFAULTERRORBOX);
#endif
  ephepath = argv[1];
  if (argc > 2)
    rounds = atoi(argv[2]);
  printf("Swiss Ephemeris %s, %d threads, %d dates x %d bodies each, %d rounds\n", swe_version(sver), NTHREAD, NDATE, NPL, rounds);
  /* serial reference, in the main thread */
  for (i = 0; i < NTHREAD; i++) {
    setup_job(&ref[i], i);
    compute(&ref[i]);
    nerr += ref[i].nerr;
    if (ref[i].nerr > 0)
      printf("reference job %d: %d errors, last: %s\n", i, ref[i].nerr, ref[i].serr);
  }
  /* the same jobs in parallel threads */
  for (r = 1; r <= rounds; r++) {
    for (i = 0; i < NTHREAD; i++)
      setup_job(&par[i], i);
    run_threads(NTHREAD, par);
    for (i = 0; i < NTHREAD; i++) {
      nbad = 0;
      if (memcmp(ref[i].res, par[i].res, sizeof(ref[i].res)) != 0) {
        int d, k;
        for (d = 0; d < NDATE; d++)
          for (k = 0; k < NPL; k++)
            if (memcmp(ref[i].res[d][k], par[i].res[d][k], 6 * sizeof(double)) != 0)
              nbad++;
      }
      nerr += par[i].nerr;
      ntotbad += nbad;
      printf("round %d thread %d (iflag %d): %d of %d results differ, %d errors%s%s\n", r, i, par[i].iflag, nbad, NDATE * NPL, par[i].nerr, par[i].nerr > 0 ? ", last: " : "", par[i].nerr > 0 ? par[i].serr : "");
    }
  }
  printf("RESULT: %d differing results, %d errors -> %s\n", ntotbad, nerr, (ntotbad == 0 && nerr == 0) ? "OK" : "FAILED");
  /* info: settings per thread? */
  swe_set_ephe_path(ephepath);
  swe_calc_ut(2086302.5, SE_SUN, SEFLG_SWIEPH, x, info_serr);
  run_info();
  printf("INFO: thread without swe_set_ephe_path(), Sun in 1000 CE: return %d%s%s\n", info_retc, *info_serr ? ", " : "", info_serr);
  printf("      (TLS: the thread has its own, default path; no TLS: it uses the path of the main thread)\n");
  swe_close();
  return (ntotbad == 0 && nerr == 0) ? 0 : 1;
}
