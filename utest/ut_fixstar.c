/* ut_fixstar.c - unit tests: fixed stars, both paths (swe_fixstar via the
 * star file record, swe_fixstar2 via the loaded table), ET and UT
 * (Claude, 13-dec-2026) */
#include "utest.h"
#include <unistd.h>
#include <sys/stat.h>
static const char *stars[9] = {
  "Aldebaran", "Sirius", "Rigil Kentaurus", "Polaris", "Spica",
  ",alTau", "17", ",SgrA*", ",GP1958"
};
static const double dates[4] = { 625307.5, 2378496.5, 2451545.0, 2460676.5 };
static const int32 flags[12] = {
  0,
  SEFLG_SPEED,
  SEFLG_SPEED | SEFLG_EQUATORIAL,
  SEFLG_SPEED | SEFLG_HELCTR,
  SEFLG_SPEED | SEFLG_BARYCTR,
  SEFLG_SPEED | SEFLG_TOPOCTR,
  SEFLG_SPEED | SEFLG_SIDEREAL,
  SEFLG_SPEED | SEFLG_J2000 | SEFLG_NONUT,
  SEFLG_SPEED | SEFLG_TRUEPOS | SEFLG_NOABERR | SEFLG_NOGDEFL,
  SEFLG_SPEED | SEFLG_XYZ,
  SEFLG_SPEED | SEFLG_RADIANS | SEFLG_EQUATORIAL,
  SEFLG_SPEED | SEFLG_ICRS
};
static void one(swe_ctx *ctx, int fn, const char *star0, double t, int32 iflag, const char *pre);
// a star file with Sirius (RA 06h or 07h, magnitude -1.46 or 4.00) and Procyon
static void write_star_file(const char *dir, int ivar)
{
  char fnam[200];
  FILE *fp;
  mkdir(dir, 0755);
  snprintf(fnam, sizeof(fnam), "%s/sefstars.txt", dir);
  fp = fopen(fnam, "w");
  if (ivar == 0)
    fprintf(fp, "Sirius,alCMa,ICRS,06,45,08.91728,-16,42,58.0171,-546.01,-1223.07,-5.5,379.21,-1.46,-16,1591\n");
  else
    fprintf(fp, "Sirius,alCMa,ICRS,07,45,08.91728,-16,42,58.0171,-546.01,-1223.07,-5.5,379.21,4.00,-16,1591\n");
  fprintf(fp, "Procyon,alCMi,ICRS,07,39,18.11950,+05,13,29.9552,-714.59,-1036.80,-3.2,284.56,0.37,5,1739\n");
  fclose(fp);
}

// swe_close() and another star file: the stars of the last calls must not
// survive (until 3.01 all four fixed-star functions and the heliacal
// magnitude kept the data of the old file); a failed magnitude lookup of
// the heliacal functions must fail again on the next call
static void star_file_change(void)
{
  static const char *dirs[2] = { "ut_tmp_stars_a", "ut_tmp_stars_b" };
  double dgeo[3] = {-74.0, 40.7, 0}, datm[4] = {0}, dobs[6] = {0}, dret[50], mag;
  char star[AS_MAXCH], serr[AS_MAXCH], pre[100], fnam[200];
  int i, fn;
  swe_ctx *c2 = swe_ctx_new();
  swe_ctx_set_ephe_path(c2, "/nonexistent_utest_dir");
  for (i = 0; i < 2; i++) {
    strcpy(star, "Spica");
    *serr = '\0';
    snprintf(pre, sizeof(pre), "starfile vis_limit_mag Spica no file call %d rc", i);
    ut_i(pre, swe_ctx_vis_limit_mag(c2, 2460310.95, dgeo, datm, dobs, star, SEFLG_SWIEPH, dret, serr));
  }
  for (i = 0; i < 2; i++) {
    write_star_file(dirs[i], i);
    swe_ctx_close(c2);
    swe_ctx_set_ephe_path(c2, dirs[i]);
    for (fn = 0; fn < 4; fn++) {
      snprintf(pre, sizeof(pre), "starfile %d fn=%d", i, fn);
      one(c2, fn, "Sirius", 2460310.5, 0, pre);
    }
    strcpy(star, "Sirius");
    snprintf(pre, sizeof(pre), "starfile %d fixstar_mag rc", i);
    ut_i(pre, swe_ctx_fixstar_mag(c2, star, &mag, serr));
    snprintf(pre, sizeof(pre), "starfile %d fixstar_mag", i);
    ut_d(pre, mag);
    strcpy(star, "Sirius");
    snprintf(pre, sizeof(pre), "starfile %d fixstar2_mag rc", i);
    ut_i(pre, swe_ctx_fixstar2_mag(c2, star, &mag, serr));
    snprintf(pre, sizeof(pre), "starfile %d fixstar2_mag", i);
    ut_d(pre, mag);
    strcpy(star, "Sirius");
    snprintf(pre, sizeof(pre), "starfile %d vis_limit_mag rc", i);
    ut_i(pre, swe_ctx_vis_limit_mag(c2, 2460310.75, dgeo, datm, dobs, star, SEFLG_SWIEPH, dret, serr));
    snprintf(pre, sizeof(pre), "starfile %d vis_limit_mag dret[7]", i);
    ut_d(pre, dret[7]);
  }
  swe_ctx_free(c2);
  for (i = 0; i < 2; i++) {
    snprintf(fnam, sizeof(fnam), "%s/sefstars.txt", dirs[i]);
    remove(fnam);
    rmdir(dirs[i]);
  }
}

/* fn 0 swe_fixstar, 1 swe_fixstar_ut, 2 swe_fixstar2, 3 swe_fixstar2_ut */
static void one(swe_ctx *ctx, int fn, const char *star0, double t, int32 iflag, const char *pre)
{
  char star[AS_MAXCH], serr[AS_MAXCH], s[200];
  double xx[6];
  long rc;
  strcpy(star, star0);
  *serr = '\0';
  memset(xx, 0, sizeof(xx));
  switch (fn) {
    case 0: rc = swe_ctx_fixstar(ctx, star, t, iflag, xx, serr); break;
    case 1: rc = swe_ctx_fixstar_ut(ctx, star, t, iflag, xx, serr); break;
    case 2: rc = swe_ctx_fixstar2(ctx, star, t, iflag, xx, serr); break;
    default: rc = swe_ctx_fixstar2_ut(ctx, star, t, iflag, xx, serr); break;
  }
  snprintf(s, sizeof(s), "%s rc", pre);
  ut_i(s, rc);
  snprintf(s, sizeof(s), "%s name", pre);
  ut_s(s, star);
  if (*serr != '\0') {
    snprintf(s, sizeof(s), "%s serr", pre);
    ut_s(s, serr);
  }
  snprintf(s, sizeof(s), "%s xx", pre);
  ut_v(s, xx, 6);
}
void ut_group_fixstar(swe_ctx *ctx)
{
  int is, id, ifl, fn;
  char pre[160], star[AS_MAXCH], serr[AS_MAXCH];
  double mag;
  swe_ctx_set_topo(ctx, 8.55, 47.38, 400);
  swe_ctx_set_sid_mode(ctx, SE_SIDM_LAHIRI, 0, 0);
  for (is = 0; is < 9; is++) {
    for (id = 0; id < 4; id++) {
      for (ifl = 0; ifl < 12; ifl++) {
        for (fn = 0; fn < 4; fn++) {
          snprintf(pre, sizeof(pre), "fixstar fn=%d star=%d t=%.1f f=%d", fn, is, dates[id], flags[ifl]);
          one(ctx, fn, stars[is], dates[id], flags[ifl], pre);
        }
      }
    }
    /* magnitudes, both paths */
    strcpy(star, stars[is]);
    *serr = '\0';
    mag = 0;
    snprintf(pre, sizeof(pre), "fixstar_mag star=%d rc", is);
    ut_i(pre, swe_ctx_fixstar_mag(ctx, star, &mag, serr));
    snprintf(pre, sizeof(pre), "fixstar_mag star=%d mag", is);
    ut_d(pre, mag);
    strcpy(star, stars[is]);
    *serr = '\0';
    mag = 0;
    snprintf(pre, sizeof(pre), "fixstar2_mag star=%d rc", is);
    ut_i(pre, swe_ctx_fixstar2_mag(ctx, star, &mag, serr));
    snprintf(pre, sizeof(pre), "fixstar2_mag star=%d mag", is);
    ut_d(pre, mag);
  }
  /* a star-based ayanamsa (True Citra: Spica at 180 deg) */
  swe_ctx_set_sid_mode(ctx, SE_SIDM_TRUE_CITRA, 0, 0);
  for (fn = 0; fn < 4; fn++) {
    for (id = 0; id < 4; id++) {
      snprintf(pre, sizeof(pre), "fixstar true_citra fn=%d t=%.1f", fn, dates[id]);
      one(ctx, fn, "Spica", dates[id], SEFLG_SPEED | SEFLG_SIDEREAL, pre);
    }
  }
  /* unknown star */
  for (fn = 0; fn < 4; fn++) {
    snprintf(pre, sizeof(pre), "fixstar unknown fn=%d", fn);
    one(ctx, fn, "Xyzzy", 2451545.0, 0, pre);
  }
  swe_ctx_set_sid_mode(ctx, SE_SIDM_FAGAN_BRADLEY, 0, 0);
  star_file_change();
}
