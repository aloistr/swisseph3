/* ut_files.c - unit tests: ephemeris file reader (sweph(), segments,
 * Chebyshev evaluation; swejpl.c for the JPL file), built-in ephemeris,
 * file data (Claude, 13-dec-2026). Positions with all later corrections
 * off: barycentric, J2000, ICRS, true positions, XYZ, with speed. */
#include "utest.h"
#define RAWFLAGS (SEFLG_SPEED | SEFLG_BARYCTR | SEFLG_J2000 | SEFLG_ICRS | SEFLG_TRUEPOS | SEFLG_NOABERR | SEFLG_NOGDEFL | SEFLG_XYZ)
static const int32 bodies[16] = {
  SE_SUN, SE_MOON, SE_MERCURY, SE_VENUS, SE_MARS, SE_JUPITER, SE_SATURN,
  SE_URANUS, SE_NEPTUNE, SE_PLUTO, SE_EARTH, SE_CHIRON, SE_PHOLUS,
  SE_CERES, SE_VESTA, SE_AST_OFFSET + 433
};
/* file boundary at 1 Jan 1800 (JD 2378496.5) and 2400: just before/after */
static const double bounds[4] = { 2378496.5 - 1e-3, 2378496.5 + 1e-3, 2597641.5 - 1e-3, 2597641.5 + 1e-3 };
static void raw(swe_ctx *ctx, const char *what, int32 ipl, double t, int32 eflag)
{
  char s[200], serr[AS_MAXCH];
  double xx[6];
  long rc;
  *serr = '\0';
  memset(xx, 0, sizeof(xx));
  rc = swe_ctx_calc(ctx, t, ipl, eflag | RAWFLAGS, xx, serr);
  snprintf(s, sizeof(s), "%s ipl=%d t=%.4f rc", what, ipl, t);
  ut_i(s, rc);
  if (rc < 0 && *serr != '\0') {
    /* the error text names the file and the path: only up to the path */
    char *sp = strstr(serr, " in PATH");
    if (sp != NULL)
      *sp = '\0';
    snprintf(s, sizeof(s), "%s ipl=%d t=%.4f serr", what, ipl, t);
    ut_s(s, serr);
  }
  snprintf(s, sizeof(s), "%s ipl=%d t=%.4f xx", what, ipl, t);
  ut_v(s, xx, 6);
}
static void file_data(swe_ctx *ctx, const char *what)
{
  int ifno, denum;
  double tfs, tfe;
  char s[200];
  for (ifno = 0; ifno <= 4; ifno++) {
    const char *fn = swe_ctx_get_current_file_data(ctx, ifno, &tfs, &tfe, &denum);
    const char *bn;
    if (fn == NULL)
      continue;
    bn = strrchr(fn, '/');
    bn = (bn == NULL) ? fn : bn + 1;
    snprintf(s, sizeof(s), "%s file %d name", what, ifno);
    ut_s(s, bn);
    snprintf(s, sizeof(s), "%s file %d start", what, ifno);
    ut_d(s, tfs);
    snprintf(s, sizeof(s), "%s file %d end", what, ifno);
    ut_d(s, tfe);
    snprintf(s, sizeof(s), "%s file %d denum", what, ifno);
    ut_i(s, denum);
  }
}
/* names of bodies (swe_get_planet_name: built-in names, fictitious bodies,
 * asteroid files, seasnam.txt, planetary moons, invalid numbers) */
static void names(swe_ctx *ctx)
{
  static const int32 ipl[] = {
    -2, -1, 0, 1, 2, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24,
    40, 41, 47, 48, 55, 58, 59, 100,
    SE_AST_OFFSET + 1, SE_AST_OFFSET + 2, SE_AST_OFFSET + 5, SE_AST_OFFSET + 433,
    SE_AST_OFFSET + 1181, SE_AST_OFFSET + 3753, SE_AST_OFFSET + 10000,
    SE_AST_OFFSET + 136199, SE_AST_OFFSET + 895910, SE_AST_OFFSET + 999999,
    SE_AST_OFFSET + 2000000,
    9401, 9501, 9502, 9599, 9601, 9699, 9701, 9801, 9901, 9999
  };
  char s[100], snam[AS_MAXCH];
  int i;
  for (i = 0; i < (int) (sizeof(ipl) / sizeof(ipl[0])); i++) {
    memset(snam, 0, sizeof(snam));
    swe_ctx_get_planet_name(ctx, ipl[i], snam);
    snprintf(s, sizeof(s), "name ipl=%d", ipl[i]);
    ut_s(s, snam);
  }
}

void ut_group_files(swe_ctx *ctx)
{
  int ib, id;
  swe_ctx *bctx;
  /* files of the ephemeris path */
  for (ib = 0; ib < 16; ib++) {
    for (id = 0; id < UT_NDATES; id++)
      raw(ctx, "file", bodies[ib], ut_dates[id], SEFLG_SWIEPH);
    for (id = 0; id < 4; id++)
      raw(ctx, "bound", bodies[ib], bounds[id], SEFLG_SWIEPH);
  }
  raw(ctx, "file", SE_MARS, 2451545.0, SEFLG_SWIEPH);
  file_data(ctx, "swieph");
  /* built-in ephemeris: a context whose path has no files (1200 - 2400) */
  bctx = swe_ctx_new();
  swe_ctx_set_ephe_path(bctx, "/nonexistent_utest_dir");
  for (ib = 0; ib < 11; ib++) {
    raw(bctx, "builtin", bodies[ib], 2451545.0, SEFLG_SWIEPH);
    raw(bctx, "builtin", bodies[ib], 2086302.5, SEFLG_SWIEPH);
    raw(bctx, "builtin", bodies[ib], 2378496.5 + 1e-3, SEFLG_SWIEPH);
  }
  raw(bctx, "builtin", SE_MARS, 625307.5, SEFLG_SWIEPH);
  raw(bctx, "builtin", SE_MARS, 2451545.0, SEFLG_SWIEPH);
  file_data(bctx, "builtin");
  swe_ctx_free(bctx);
  // the first day of a file (1 Jan 1800) is taken from the previous file,
  // here the built-in sepl_12: no "file not found" message after success
  // (until 3.01 the message of the failed open of sepl_12.se3 stayed in serr)
  bctx = swe_ctx_new();
  swe_ctx_set_ephe_path(bctx, "/nonexistent_utest_dir");
  {
    char serr[AS_MAXCH];
    double xx[6];
    *serr = '\0';
    ut_i("builtin prevfile rc", swe_ctx_calc(bctx, 2378496.55, SE_SUN, SEFLG_SWIEPH | SEFLG_SPEED, xx, serr));
    ut_s("builtin prevfile serr", serr);
    ut_v("builtin prevfile xx", xx, 6);
  }
  swe_ctx_free(bctx);
  // segment boundary of the Earth (EMB) at TT 2283528.076586: the apparent
  // Moon 1e-5 day after it (light-time 1.5e-5 day) had a step of 6.2 mas
  // until 3.02; the crossing of list report #13689 did not converge
  {
    char serr[AS_MAXCH];
    double xx[6];
    int k;
    for (k = -1; k <= 1; k++) {
      char lab[80];
      snprintf(lab, sizeof(lab), "segstep moon k=%d xx", k);
      *serr = '\0';
      swe_ctx_calc(ctx, 2283528.076586 + k * 1e-5, SE_MOON, SEFLG_SWIEPH | SEFLG_SPEED, xx, serr);
      ut_v(lab, xx, 6);
    }
    *serr = '\0';
    ut_d("segstep mooncross_ut", swe_ctx_mooncross_ut(ctx, 353.29116375, 2283500.8126717205, SEFLG_SWIEPH, serr));
    ut_s("segstep mooncross_ut serr", serr);
  }
  /* JPL file DE441 (swejpl.c) */
  swe_ctx_set_jpl_file(ctx, "de441.eph");
  for (ib = 0; ib < 11; ib++) {
    for (id = 0; id < UT_NDATES; id++)
      raw(ctx, "jpl", bodies[ib], ut_dates[id], SEFLG_JPLEPH);
  }
  raw(ctx, "jpl", SE_MARS, 2451545.0, SEFLG_JPLEPH);
  file_data(ctx, "jpl");
  swe_ctx_set_ephe_path(ctx, NULL);
  names(ctx);
}
