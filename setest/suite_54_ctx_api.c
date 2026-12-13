#include "testsuite_facade.h"
#include <pthread.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#ifdef __linux__
#include <dirent.h>
#endif
TESTSUITE(54,"Context API: all functions swe_ctx_X( ), independent contexts")

// Added 2026-12-11 (branch v31, version 3.01.00). A context (swe_ctx,
// swephexp.h) is one state of the library; swe_ctx_new() creates it,
// swe_ctx_free() ends it. The test calls all 81 functions of the context
// API (swephexp.h); &swed (sweph.h) is the default state of the calling
// thread, which the functions swe_X() use.
// The work: 6 dates x 14 calls with planets, nodes and apsides, asteroid,
// planet centric positions, fixed stars, houses (also Sunshine with the
// declination of the Sun saved in the state), house position, ayanamsa,
// Delta T, sidereal time, nakshatras, UTC, equation of time, phenomena,
// refraction, horizon, rise and set, lunar and solar eclipses,
// occultations, heliacal events, crossings, Gauquelin sectors, planet
// name, file data, models; settings k = 0 none, 1 observer + Lahiri +
// lapse rate, 2 JPL file (with the nutation corrections of the EOP files) +
// tidal acceleration + Delta T by the user, 3 ephemeris path + user
// ayanamsa + interpolated nutation + true positions + astronomical models
// of SE 2.06.
// 54.1: a new context with settings k gives the same results as the default
// state of a new thread with settings k (bit-identical); so does the same
// context after swe_ctx_close() with the settings again;
// 54.2: one thread uses its default state and 4 contexts in turn, call by
// call; each state gives the same results as its settings alone in a new
// thread. The main thread creates and frees the contexts, another thread
// uses them;
// 54.3: 4 or 16 parallel threads, each with its own context;
// 54.4: swe_ctx_free() frees all memory and closes all files of a context:
// after 2 cycles of 4 contexts with the work, the heap has the same bytes in
// use (mallinfo2() of glibc, else not checked) and the process the same open
// files (/proc/self/fd of Linux, else not checked); swe_ctx_free(NULL) does
// nothing. Checked 2026-12-11 with changed libraries, first version of the
// suite (12 calls per date): if swe_ctx_free() does not call
// swe_ctx_close(), 4578336 bytes and 24 files are left; if swe_ctx_close()
// does not close the JPL file, 47616 bytes and 2 files. This version: if
// swe_houses_armc_ex2() reads the saved declination of the Sun from the
// default state instead of the context, 54.1, 54.2 and 54.3 fail.
// valgrind (memcheck) found no lost bytes and no errors in 54.1 and 54.4.

// the default state swed (internal)
#include "sweph.h"

#define NSET 4
#define NSTEP 6
#define NITEM 14
#define NCALL (NSTEP * NITEM)
#define NVAL_MAX 8000
// the most values of one call (one_call() stops the test if more)
#define NVAL_CALL 400

// the results of the work of one state with settings k
struct run { int k, n, nerr; int32 fl; double out[NVAL_MAX]; };

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  }

TEARDOWN {
  }

// settings k of a state; returns the flags for swe_calc()
static int32 settings(swe_ctx *st, int k) {
  switch (k) {
    case 1:
      swe_ctx_set_topo(st, 8.55, 47.38, 400);
      swe_ctx_set_sid_mode(st, SE_SIDM_LAHIRI, 0, 0);
      swe_ctx_set_lapse_rate(st, 0.0040);
      return SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_TOPOCTR | SEFLG_SIDEREAL;
    case 2:
      swe_ctx_set_jpl_file(st, "de441.eph");
      swe_ctx_set_tid_acc(st, SE_TIDAL_DE200);
      swe_ctx_set_delta_t_userdef(st, 70.0 / 86400.0);
      return SEFLG_JPLEPH | SEFLG_SPEED;
    case 3:
      swe_ctx_set_ephe_path(st, NULL);
      swe_ctx_set_sid_mode(st, SE_SIDM_USER, 2451545.0, 23.5);
      swe_ctx_set_interpolate_nut(st, TRUE);
      swe_ctx_set_astro_models(st, "SE2.06", SEFLG_SWIEPH);
      return SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_SIDEREAL | SEFLG_TRUEPOS;
  }
  return SEFLG_SWIEPH | SEFLG_SPEED;
}

// FNV-1a hash of a string, to compare strings as values of the results
static double str_hash(const char *s) {
  uint32 h = 2166136261u;
  for (; *s != '\0'; s++) {
    h ^= (unsigned char) *s;
    h *= 16777619u;
  }
  return (double) h;
}

// call c of the work (date c / NITEM, item c % NITEM) with state st;
// appends the results to r->out, counts the return codes < 0 in r->nerr
// (54.1: 2-4 per setting, all from swe_vis_limit_mag(): -2, Venus below the
// horizon)
static void one_call(swe_ctx *st, struct run *r, int c) {
  static const int body[17] = { SE_SUN, SE_MOON, SE_MERCURY, SE_VENUS, SE_MARS, SE_JUPITER, SE_SATURN,
    SE_URANUS, SE_NEPTUNE, SE_PLUTO, SE_TRUE_NODE, SE_MEAN_NODE, SE_MEAN_APOG, SE_OSCU_APOG,
    SE_INTP_APOG, SE_CHIRON, SE_AST_OFFSET + 433 };
  int s = c / NITEM, item = c % NITEM, k = r->k, i, nrc = 0;
  int32 fl = r->fl, ephe = fl & (SEFLG_SWIEPH | SEFLG_JPLEPH), rc[20];
  double jd = 2415020.5 + s * 7654.321, *out = r->out + r->n;
  double geo[3] = { 8.55 + 20 * k - 7 * s, 47.38 - 10 * k + 3 * s, 400 };
  double datm[4] = { 1013.25, 15, 40, 0 }, dobs[6] = { 36, 1, 0, 0, 0, 0 };
  double x[20], c13[13], a10[10], cs[13], as[10], tret[10], attr[20], d[50];
  char err[AS_MAXCH], st1[AS_MAXCH];
  int n = 0;
  if (r->n + NVAL_CALL > NVAL_MAX) {
    fprintf(stderr, "suite 54: more than %d values\n", NVAL_MAX);
    exit(1);
  }
  memset(x, 0, sizeof(x));
  memset(c13, 0, sizeof(c13));
  memset(a10, 0, sizeof(a10));
  memset(cs, 0, sizeof(cs));
  memset(as, 0, sizeof(as));
  memset(tret, 0, sizeof(tret));
  memset(attr, 0, sizeof(attr));
  memset(d, 0, sizeof(d));
  switch (item) {
    case 0: // planets, Moon, nodes and apsides, Chiron, Eros; Moon seen from Mars
      for (int b = 0; b < 17; b++) {
        rc[nrc++] = swe_ctx_calc(st, jd, body[b], fl, x, err);
        for (i = 0; i < 6; i++) out[n++] = x[i];
      }
      rc[nrc++] = swe_ctx_calc_pctr(st, jd, SE_MOON, SE_MARS, fl & ~SEFLG_TOPOCTR, x, err);
      for (i = 0; i < 6; i++) out[n++] = x[i];
      out[n++] = swe_ctx_get_denum(st);
      break;
    case 1: // UT
      rc[nrc++] = swe_ctx_calc_ut(st, jd, SE_SUN, fl, x, err);
      for (i = 0; i < 6; i++) out[n++] = x[i];
      rc[nrc++] = swe_ctx_calc_ut(st, jd, SE_MOON, fl, x, err);
      for (i = 0; i < 6; i++) out[n++] = x[i];
      break;
    case 2: // fixed stars
      strcpy(st1, s % 2 ? "Spica" : "Aldebaran");
      rc[nrc++] = swe_ctx_fixstar2_ut(st, st1, jd, fl, x, err);
      for (i = 0; i < 6; i++) out[n++] = x[i];
      strcpy(st1, "Sirius");
      rc[nrc++] = swe_ctx_fixstar_ut(st, st1, jd, fl, x, err);
      for (i = 0; i < 6; i++) out[n++] = x[i];
      strcpy(st1, "Regulus");
      rc[nrc++] = swe_ctx_fixstar2_mag(st, st1, x, err);
      out[n++] = x[0];
      // ET
      strcpy(st1, "Spica");
      rc[nrc++] = swe_ctx_fixstar(st, st1, jd, fl, x, err);
      for (i = 0; i < 6; i++) out[n++] = x[i];
      strcpy(st1, "Antares");
      rc[nrc++] = swe_ctx_fixstar2(st, st1, jd, fl, x, err);
      for (i = 0; i < 6; i++) out[n++] = x[i];
      strcpy(st1, "Vega");
      rc[nrc++] = swe_ctx_fixstar_mag(st, st1, x, err);
      out[n++] = x[0];
      break;
    case 3: { // houses Placidus, Sunshine, Koch, Regiomontanus, Campanus; house position
      double armc, xpin[2] = { 123.4 + 30 * s, 1.5 };
      rc[nrc++] = swe_ctx_houses_ex2(st, jd, fl & SEFLG_SIDEREAL, geo[1], geo[0], 'P', c13, a10, cs, as, err);
      for (i = 1; i <= 12; i++) { out[n++] = c13[i]; out[n++] = cs[i]; }
      for (i = 0; i < 8; i++) out[n++] = a10[i];
      armc = a10[2];
      rc[nrc++] = swe_ctx_houses_ex2(st, jd, fl & SEFLG_SIDEREAL, geo[1], geo[0], 'I', c13, a10, cs, as, err);
      for (i = 1; i <= 12; i++) { out[n++] = c13[i]; out[n++] = cs[i]; }
      rc[nrc++] = swe_ctx_houses(st, jd, geo[1], geo[0], 'K', c13, a10);
      for (i = 1; i <= 12; i++) out[n++] = c13[i];
      rc[nrc++] = swe_ctx_houses_ex(st, jd, fl & SEFLG_SIDEREAL, geo[1], geo[0], 'R', c13, a10);
      for (i = 1; i <= 12; i++) out[n++] = c13[i];
      rc[nrc++] = swe_ctx_houses_armc(st, armc, geo[1], 23.44, 'C', c13, a10);
      for (i = 1; i <= 12; i++) out[n++] = c13[i];
      // Sunshine with ascmc[9] = 99: the declination of the Sun of the last
      // call with 'I', saved in the state
      a10[9] = 99;
      rc[nrc++] = swe_ctx_houses_armc_ex2(st, armc, geo[1], 23.44, 'I', c13, a10, cs, as, err);
      for (i = 1; i <= 12; i++) out[n++] = c13[i];
      out[n++] = swe_ctx_house_pos(st, armc, geo[1], 23.44, 'P', xpin, err);
      break;
      }
    case 4: { // ayanamsa, Delta T, sidereal time, tidal acceleration, nakshatra
      int32 ideg, imin, isec, isgn;
      double dsecfr;
      rc[nrc++] = swe_ctx_get_ayanamsa_ex_ut(st, jd, fl, x, err);
      out[n++] = x[0];
      out[n++] = swe_ctx_deltat_ex(st, jd, ephe, err);
      out[n++] = swe_ctx_deltat(st, jd);
      out[n++] = swe_ctx_sidtime(st, jd);
      out[n++] = swe_ctx_get_tid_acc(st);
      rc[nrc++] = swe_ctx_get_ayanamsa_ex(st, jd, fl, x, err);
      out[n++] = x[0];
      out[n++] = swe_ctx_get_ayanamsa(st, jd);
      out[n++] = swe_ctx_get_ayanamsa_ut(st, jd);
      out[n++] = swe_ctx_sidtime0(st, jd, 23.44, 0.004);
      swe_ctx_split_deg(st, 123.456789 + 10 * s, SE_SPLIT_DEG_NAKSHATRA | SE_SPLIT_DEG_ROUND_SEC, &ideg, &imin, &isec, &dsecfr, &isgn);
      out[n++] = ideg; out[n++] = imin; out[n++] = isec; out[n++] = dsecfr; out[n++] = isgn;
      break;
      }
    case 5: { // UTC
      int32 iy, im, id, ih, imi;
      double dsec;
      rc[nrc++] = swe_ctx_utc_to_jd(st, 1900 + 21 * s, 6, 30, 23, 59, 59.5, SE_GREG_CAL, d, err);
      out[n++] = d[0];
      out[n++] = d[1];
      swe_ctx_jdet_to_utc(st, jd, SE_GREG_CAL, &iy, &im, &id, &ih, &imi, &dsec);
      out[n++] = iy; out[n++] = im; out[n++] = id; out[n++] = ih; out[n++] = imi; out[n++] = dsec;
      swe_ctx_jdut1_to_utc(st, jd + 0.3, SE_GREG_CAL, &iy, &im, &id, &ih, &imi, &dsec);
      out[n++] = iy; out[n++] = im; out[n++] = id; out[n++] = ih; out[n++] = imi; out[n++] = dsec;
      // equation of time, local mean time and local apparent time
      rc[nrc++] = swe_ctx_time_equ(st, jd, x, err);
      out[n++] = x[0];
      rc[nrc++] = swe_ctx_lmt_to_lat(st, jd, geo[0], x, err);
      out[n++] = x[0];
      rc[nrc++] = swe_ctx_lat_to_lmt(st, jd, geo[0], x, err);
      out[n++] = x[0];
      break;
      }
    case 6: // phenomena, refraction (lapse rate), horizon
      rc[nrc++] = swe_ctx_pheno_ut(st, jd, SE_VENUS, fl, attr, err);
      for (i = 0; i < 5; i++) out[n++] = attr[i];
      rc[nrc++] = swe_ctx_pheno_ut(st, jd, SE_AST_OFFSET + 433, fl, attr, err);
      for (i = 0; i < 5; i++) out[n++] = attr[i];
      x[0] = 214; x[1] = 0.5; x[2] = 1;
      swe_ctx_azalt(st, jd, SE_ECL2HOR, geo, 1013.25, 15, x, d);
      for (i = 0; i < 3; i++) out[n++] = d[i];
      rc[nrc++] = swe_ctx_pheno(st, jd, SE_MARS, fl, attr, err);
      for (i = 0; i < 5; i++) out[n++] = attr[i];
      // back from the horizon to the ecliptic
      swe_ctx_azalt_rev(st, jd, SE_HOR2ECL, geo, d, x);
      for (i = 0; i < 2; i++) out[n++] = x[i];
      break;
    case 7: // rise and set, dip of the horizon
      rc[nrc++] = swe_ctx_rise_trans(st, jd, SE_SUN, NULL, ephe, SE_CALC_RISE, geo, 1013.25, 15, tret, err);
      out[n++] = tret[0];
      rc[nrc++] = swe_ctx_rise_trans_true_hor(st, jd, SE_MOON, NULL, ephe, SE_CALC_SET, geo, 1013.25, 15, -100, tret, err);
      out[n++] = tret[0];
      break;
    case 8: // lunar eclipses; solar eclipses (one date)
      rc[nrc++] = swe_ctx_lun_eclipse_when_loc(st, jd, ephe, geo, tret, attr, 0, err);
      for (i = 0; i < 10; i++) out[n++] = tret[i];
      for (i = 0; i < 11; i++) out[n++] = attr[i];
      rc[nrc++] = swe_ctx_lun_eclipse_when(st, jd, ephe, 0, tret, 0, err);
      for (i = 0; i < 10; i++) out[n++] = tret[i];
      rc[nrc++] = swe_ctx_lun_eclipse_how(st, tret[0], ephe, geo, attr, err);
      for (i = 0; i < 11; i++) out[n++] = attr[i];
      if (s == 0) {
        rc[nrc++] = swe_ctx_sol_eclipse_when_glob(st, jd, ephe, 0, tret, 0, err);
        for (i = 0; i < 10; i++) out[n++] = tret[i];
        // where the eclipse is greatest, and how it is there
        rc[nrc++] = swe_ctx_sol_eclipse_where(st, tret[0], ephe, d, attr, err);
        for (i = 0; i < 2; i++) out[n++] = d[i];
        for (i = 0; i < 11; i++) out[n++] = attr[i];
        rc[nrc++] = swe_ctx_sol_eclipse_how(st, tret[0], ephe, d, attr, err);
        for (i = 0; i < 11; i++) out[n++] = attr[i];
        rc[nrc++] = swe_ctx_sol_eclipse_when_loc(st, jd, ephe, geo, tret, attr, 0, err);
        for (i = 0; i < 7; i++) out[n++] = tret[i];
        for (i = 0; i < 11; i++) out[n++] = attr[i];
      }
      break;
    case 9: // osculating and mean nodes and apsides, orbital elements, distances
      rc[nrc++] = swe_ctx_nod_aps_ut(st, jd, SE_MARS, fl & ~SEFLG_TOPOCTR, SE_NODBIT_OSCU, x, x + 6, d, d + 6, err);
      for (i = 0; i < 12; i++) { out[n++] = x[i]; out[n++] = d[i]; }
      rc[nrc++] = swe_ctx_get_orbital_elements(st, jd, SE_MARS, ephe, d, err);
      for (i = 0; i < 17; i++) out[n++] = d[i];
      rc[nrc++] = swe_ctx_nod_aps(st, jd, SE_JUPITER, fl & ~SEFLG_TOPOCTR, SE_NODBIT_MEAN, x, x + 6, d, d + 6, err);
      for (i = 0; i < 12; i++) { out[n++] = x[i]; out[n++] = d[i]; }
      rc[nrc++] = swe_ctx_orbit_max_min_true_distance(st, jd, SE_MARS, ephe, x, x + 1, x + 2, err);
      for (i = 0; i < 3; i++) out[n++] = x[i];
      break;
    case 10: // heliacal rising (one date), else limiting magnitude;
      // heliacal phenomena (one date), arcus visionis, heliacal angle
      strcpy(st1, "Venus");
      if (s == 0) {
        rc[nrc++] = swe_ctx_heliacal_ut(st, jd, geo, datm, dobs, st1, SE_HELIACAL_RISING, ephe | SE_HELFLAG_NO_DETAILS, d, err);
        for (i = 0; i < 3; i++) out[n++] = d[i];
      } else {
        rc[nrc++] = swe_ctx_vis_limit_mag(st, jd + 0.8, geo, datm, dobs, st1, ephe, d, err);
        for (i = 0; i < 8; i++) out[n++] = d[i];
      }
      if (s == 1) {
        strcpy(st1, "Venus");
        rc[nrc++] = swe_ctx_heliacal_pheno_ut(st, jd, geo, datm, dobs, st1, SE_HELIACAL_RISING, ephe, d, err);
        for (i = 0; i < 30; i++) out[n++] = d[i];
      }
      rc[nrc++] = swe_ctx_topo_arcus_visionis(st, jd, geo, datm, dobs, ephe, -4, 100, 2, 90, 0, -10, x, err);
      out[n++] = x[0];
      rc[nrc++] = swe_ctx_heliacal_angle(st, jd, geo, datm, dobs, ephe, -4, 100, 90, 0, -10, x, err);
      for (i = 0; i < 3; i++) out[n++] = x[i];
      break;
    case 11: // crossings, Gauquelin sector
      out[n++] = swe_ctx_solcross_ut(st, 0, jd, fl, err);
      out[n++] = swe_ctx_mooncross_ut(st, 0, jd, fl, err);
      rc[nrc++] = swe_ctx_gauquelin_sector(st, jd, SE_MARS, NULL, ephe, 0, geo, 0, 0, d, err);
      out[n++] = d[0];
      out[n++] = swe_ctx_solcross(st, 90, jd, fl, err);
      out[n++] = swe_ctx_mooncross(st, 90, jd, fl, err);
      out[n++] = swe_ctx_mooncross_node(st, jd, fl, x, x + 1, err);
      out[n++] = x[0]; out[n++] = x[1];
      out[n++] = swe_ctx_mooncross_node_ut(st, jd, fl, x, x + 1, err);
      out[n++] = x[0]; out[n++] = x[1];
      rc[nrc++] = swe_ctx_helio_cross(st, SE_MARS, 0, jd, fl & ~SEFLG_TOPOCTR, 0, x, err);
      out[n++] = x[0];
      rc[nrc++] = swe_ctx_helio_cross_ut(st, SE_MARS, 90, jd, fl & ~SEFLG_TOPOCTR, 0, x, err);
      out[n++] = x[0];
      break;
    case 12: // occultations by the Moon (3 dates); local search on one date
      if (s > 2)
        break;
      rc[nrc++] = swe_ctx_lun_occult_when_glob(st, jd, SE_VENUS, NULL, ephe, 0, tret, 0, err);
      for (i = 0; i < 10; i++) out[n++] = tret[i];
      rc[nrc++] = swe_ctx_lun_occult_where(st, tret[0], SE_VENUS, NULL, ephe, d, attr, err);
      for (i = 0; i < 2; i++) out[n++] = d[i];
      for (i = 0; i < 8; i++) out[n++] = attr[i];
      if (s == 1) {
        rc[nrc++] = swe_ctx_lun_occult_when_loc(st, jd, SE_VENUS, NULL, ephe, geo, tret, attr, 0, err);
        for (i = 0; i < 7; i++) out[n++] = tret[i];
        for (i = 0; i < 8; i++) out[n++] = attr[i];
      }
      if (s == 2) {
        strcpy(st1, "Regulus");
        rc[nrc++] = swe_ctx_lun_occult_when_glob(st, jd, 0, st1, ephe, 0, tret, 0, err);
        for (i = 0; i < 10; i++) out[n++] = tret[i];
      }
      break;
    case 13: { // planet name, file data, models
      const char *fnam;
      char sdet[AS_MAXCH * 4];
      int denum = 0;
      swe_ctx_get_planet_name(st, SE_AST_OFFSET + 433, st1);
      out[n++] = str_hash(st1);
      fnam = swe_ctx_get_current_file_data(st, 0, x, x + 1, &denum);
      out[n++] = str_hash(fnam != NULL ? fnam : "");
      out[n++] = x[0]; out[n++] = x[1]; out[n++] = denum;
      swe_ctx_get_astro_models(st, NULL, sdet, ephe);
      out[n++] = str_hash(sdet);
      break;
      }
  }
  for (i = 0; i < nrc; i++) {
    out[n++] = rc[i];
    if (rc[i] < 0) r->nerr++;
  }
  if (n > NVAL_CALL || nrc > 20) {
    fprintf(stderr, "suite 54: call %d has %d values, %d return codes\n", c, n, nrc);
    exit(1);
  }
  r->n += n;
}

// all calls of the work with state st, settings k
static void work(swe_ctx *st, struct run *r) {
  r->n = r->nerr = 0;
  r->fl = settings(st, r->k);
  for (int c = 0; c < NCALL; c++)
    one_call(st, r, c);
}

static int run_differs(struct run *a, struct run *b) {
  return a->n != b->n || a->nerr != b->nerr || memcmp(a->out, b->out, sizeof(double) * a->n) != 0;
}

// reference: the default state of a new thread with settings k
static void *ref_main(void *arg) {
  struct run *r = (struct run *) arg;
  work(&swed, r);
  swe_close();
  return NULL;
}

static struct run ref[NSET];

static void make_refs(void) {
  static int done = 0;
  pthread_t tid;
  if (done) return;
  for (int k = 0; k < NSET; k++) {
    ref[k].k = k;
    pthread_create(&tid, NULL, ref_main, &ref[k]);
    pthread_join(tid, NULL);
  }
  done = 1;
}

TESTCASE(1,"a new context with settings k equals the default state of a new thread with settings k, also after swe_ctx_close( )") {
  static struct run r, rc;
  int k = GET_I(settings);
  make_refs();
  swe_ctx *sc = swe_ctx_new();
  r.k = k;
  work(sc, &r);
  // the same context after swe_ctx_close(), with the settings again
  swe_ctx_close(sc);
  rc.k = k;
  work(sc, &rc);
  swe_ctx_free(sc);
  int nval = r.n, nerr = r.nerr;
  int ctx_diff = run_differs(&r, &ref[k]);
  int closed_ctx_diff = run_differs(&rc, &ref[k]);
  CHECK_I(nval);
  CHECK_I(nerr);
  CHECK_EQUALS_I(ctx_diff, 0);
  CHECK_EQUALS_I(closed_ctx_diff, 0);
  }

// 54.2: the default state of the thread (settings 1) and 4 contexts
// (settings 0-3), used in turn call by call
#define NSTATE 5
static struct run r2[NSTATE];
static swe_ctx *sc2[NSTATE];

static void *turn_main(void *arg) {
  swe_ctx *st[NSTATE];
  (void) arg;
  st[0] = &swed;
  for (int i = 1; i < NSTATE; i++)
    st[i] = sc2[i];
  for (int i = 0; i < NSTATE; i++) {
    r2[i].n = r2[i].nerr = 0;
    r2[i].fl = settings(st[i], r2[i].k);
  }
  for (int c = 0; c < NCALL; c++)
    for (int i = 0; i < NSTATE; i++)
      one_call(st[i], &r2[i], c);
  swe_close();
  return NULL;
}

TESTCASE(2,"one thread uses its default state and 4 contexts in turn, call by call") {
  pthread_t tid;
  int ndiff = 0;
  make_refs();
  r2[0].k = 1;
  for (int i = 1; i < NSTATE; i++) {
    sc2[i] = swe_ctx_new();
    r2[i].k = i - 1;
  }
  pthread_create(&tid, NULL, turn_main, NULL);
  pthread_join(tid, NULL);
  for (int i = 1; i < NSTATE; i++)
    swe_ctx_free(sc2[i]);
  for (int i = 0; i < NSTATE; i++)
    if (run_differs(&r2[i], &ref[r2[i].k]))
      ndiff++;
  int states_differing_from_alone = ndiff;
  CHECK_EQUALS_I(states_differing_from_alone, 0);
  }

// 54.3: parallel threads with a context each
static struct run r3[16];

static void *par_main(void *arg) {
  struct run *r = (struct run *) arg;
  swe_ctx *sc = swe_ctx_new();
  work(sc, r);
  swe_ctx_free(sc);
  return NULL;
}

TESTCASE(3,"4 or 16 parallel threads with a context each equal one thread") {
  static const int nthr_list[2] = { 4, 16 };
  int nthr = nthr_list[GET_I(idx)], ndiff = 0;
  pthread_t tid[16];
  make_refs();
  for (int i = 0; i < nthr; i++) {
    r3[i].k = i % NSET;
    pthread_create(&tid[i], NULL, par_main, &r3[i]);
  }
  for (int i = 0; i < nthr; i++)
    pthread_join(tid[i], NULL);
  for (int i = 0; i < nthr; i++)
    if (run_differs(&r3[i], &ref[r3[i].k]))
      ndiff++;
  int thread_diff = ndiff;
  CHECK_EQUALS_I(thread_diff, 0);
  }

// one cycle: a context per setting, the work, swe_ctx_free()
static void ctx_cycle(void) {
  static struct run r;
  for (int k = 0; k < NSET; k++) {
    swe_ctx *sc = swe_ctx_new();
    r.k = k;
    work(sc, &r);
    swe_ctx_free(sc);
  }
}

// the cycles run in a new thread: when it ends, glibc gives the blocks of
// its cache of freed blocks (tcache) back to the heap. Without this, the
// blocks in this cache count as in use, and the bytes in use after a cycle
// changed by up to 16 KB, depending on the earlier calls.
static void *cycle_main(void *arg) {
  int ncycle = *(int *) arg;
  for (int i = 0; i < ncycle; i++)
    ctx_cycle();
  return NULL;
}

static void run_cycles(int ncycle) {
  pthread_t tid;
  pthread_create(&tid, NULL, cycle_main, &ncycle);
  pthread_join(tid, NULL);
}

// bytes in use on the heap (glibc), else 0
static long heap_in_use(void) {
#ifdef __GLIBC__
  struct mallinfo2 m = mallinfo2();
  return (long) (m.uordblks + m.hblkhd);
#else
  return 0;
#endif
}

// number of open file descriptors (Linux), else 0
static int open_fds(void) {
  int n = 0;
#ifdef __linux__
  DIR *dp = opendir("/proc/self/fd");
  if (dp == NULL)
    return 0;
  while (readdir(dp) != NULL)
    n++;
  closedir(dp);
#endif
  return n;
}

TESTCASE(4,"swe_ctx_free( ) frees all memory of a context, swe_ctx_free(NULL) does nothing") {
  // first cycle: one-time allocations of the C library (thread stack,
  // arena of the thread)
  run_cycles(1);
  int fd0 = open_fds();
  long m0 = heap_in_use();
  run_cycles(2);
  long m1 = heap_in_use();
  int fd1 = open_fds();
  swe_ctx_free(NULL);
  int heap_bytes_left = (int) (m1 - m0);
  int open_files_left = fd1 - fd0;
  CHECK_EQUALS_I(heap_bytes_left, 0);
  CHECK_EQUALS_I(open_files_left, 0);
  }

END_TESTSUITE
