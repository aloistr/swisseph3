#include "testsuite_facade.h"
#include <pthread.h>
#include <stdlib.h>
#include <unistd.h>
#include <math.h>
TESTSUITE(52,"Delta T file swe_deltat.txt in the ephemeris path")

// Added 2026-12-01. swe_deltat.txt (or sedeltat.txt) in the ephemeris path
// adds or overrides values of the built-in Delta T table (swephprg3.md
// 10.5). init_dt() (swephlib.c) reads it once, at the first computation of
// Delta T. Until 1 dec 2026 it searched only the current directory if the
// ephemeris path had not been set yet, and the file was then ignored for
// the whole process: if the first call of a program was swe_calc_ut(),
// swe_deltat() or (SE3, sidereal time before 1850) a house function.
// 52.1: every iteration starts a new thread, which begins with a fresh
// library state (thread-local, sweodef.h: TLS) like a new program, with
// SE_EPHE_PATH pointing to a temporary directory with swe_deltat.txt
// (2027 80.0). After the first call given by idx, Delta T at 2027.0 (the
// table index Y, swephlib.c deltat_aa()) must be the value of the file.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_ephe_path(NULL);
  }

struct dtthr { int mode; double dt; };

// first call of the thread; mode 0: swe_set_ephe_path(NULL), 1: swe_calc(),
// 2: swe_calc_ut(), 3: swe_deltat(), 4: swe_houses() for 1700
static void *dt_thr_main(void *arg) {
  struct dtthr *t = (struct dtthr *) arg;
  double tjd = 2451544.5 + 27 * 365.25, x[6], c[13], a[10];
  char err[256];
  if (t->mode == 0)
    swe_set_ephe_path(NULL);
  else if (t->mode == 1)
    swe_calc(tjd, SE_MOON, SEFLG_SWIEPH, x, err);
  else if (t->mode == 2)
    swe_calc_ut(tjd, SE_MOON, SEFLG_SWIEPH, x, err);
  else if (t->mode == 3)
    swe_deltat(tjd);
  else
    swe_houses(swe_julday(1700, 1, 1, 12, SE_GREG_CAL), 47.37, 8.55, 'P', c, a);
  t->dt = swe_deltat(tjd) * 86400;
  swe_close();
  return NULL;
}

TESTCASE(1,"file in the ephemeris path read whatever the first call is") {
  struct dtthr t;
  pthread_t tid;
  char dir[64] = "/tmp/setest52_XXXXXX", fn[96], old[AS_MAXCH] = "";
  char *sp;
  int had_env = 0;
  FILE *fp;
  t.mode = GET_I(idx);
  t.dt = 0;
  if (mkdtemp(dir) != NULL) {
    sprintf(fn, "%s/swe_deltat.txt", dir);
    if ((fp = fopen(fn, "w")) != NULL) {
      fprintf(fp, "# setest 52.1\n2027 80.0\n");
      fclose(fp);
      if ((sp = getenv("SE_EPHE_PATH")) != NULL && strlen(sp) < AS_MAXCH) {
        strcpy(old, sp);
        had_env = 1;
      }
      setenv("SE_EPHE_PATH", dir, 1);
      pthread_create(&tid, NULL, dt_thr_main, &t);
      pthread_join(tid, NULL);
      if (had_env)
        setenv("SE_EPHE_PATH", old, 1);
      else
        unsetenv("SE_EPHE_PATH");
      unlink(fn);
    }
    rmdir(dir);
  }
  double deltat_s = t.dt;
  int file_read = (fabs(deltat_s - 80.0) < 1e-9);
  CHECK_D(deltat_s);
  CHECK_EQUALS_I(file_read, 1);
  }

END_TESTSUITE
