/* ut_swehouse.c - unit tests: house systems (CalcH via
 * swe_ctx_houses_armc_ex2), house positions, sidereal houses
 * (Claude, 13-dec-2026) */
#include "utest.h"
static const char hsystems[] = "ABCDEFGHIiJKLMNOPQRSTUVWXY";
static const double armcs[5] = { 0, 47.3, 133.7, 201.1, 289.9 };
static const double lats[7] = { 0, 23.5, 47.4, 63.5, 66.7, -35.2, 78.9 };
#define EPS 23.4392911
static void print_houses(const char *pre, int hsys, int rc, char *serr, double *cusps, double *ascmc, double *cusp_speed, double *ascmc_speed)
{
  char s[160];
  int ncusp = (hsys == 'G') ? 36 : 12;
  snprintf(s, sizeof(s), "%s rc", pre);
  ut_i(s, rc);
  if (*serr != '\0') {
    snprintf(s, sizeof(s), "%s serr", pre);
    ut_s(s, serr);
  }
  snprintf(s, sizeof(s), "%s cusps", pre);
  ut_v(s, cusps + 1, ncusp);
  snprintf(s, sizeof(s), "%s ascmc", pre);
  ut_v(s, ascmc, 8);
  snprintf(s, sizeof(s), "%s cusp_speed", pre);
  ut_v(s, cusp_speed + 1, ncusp);
  snprintf(s, sizeof(s), "%s ascmc_speed", pre);
  ut_v(s, ascmc_speed, 8);
}
void ut_group_swehouse(swe_ctx *ctx)
{
  int ih, ia, il, ip, rc;
  char s[160], serr[AS_MAXCH];
  double cusps[37], ascmc[10], cusp_speed[37], ascmc_speed[10];
  static const double pts[4][2] = { { 12.3, 0 }, { 101.7, 4.2 }, { 222.2, -5.1 }, { 333.3, 1.1 } };
  for (ih = 0; hsystems[ih] != '\0'; ih++) {
    int hsys = hsystems[ih];
    for (ia = 0; ia < 5; ia++) {
      for (il = 0; il < 7; il++) {
        memset(cusps, 0, sizeof(cusps));
        memset(ascmc, 0, sizeof(ascmc));
        memset(cusp_speed, 0, sizeof(cusp_speed));
        memset(ascmc_speed, 0, sizeof(ascmc_speed));
        *serr = '\0';
        /* Sunshine houses ('I', 'i'): declination of the Sun in ascmc[9] */
        if (hsys == 'I' || hsys == 'i')
          ascmc[9] = 17.25;
        rc = swe_ctx_houses_armc_ex2(ctx, armcs[ia], lats[il], EPS, hsys, cusps, ascmc, cusp_speed, ascmc_speed, serr);
        snprintf(s, sizeof(s), "houses %c armc=%.1f lat=%.1f", hsys, armcs[ia], lats[il]);
        print_houses(s, hsys, rc, serr, cusps, ascmc, cusp_speed, ascmc_speed);
        /* house positions on a smaller grid */
        if (ia % 2 == 0 && il < 5 && hsys != 'i') {
          for (ip = 0; ip < 4; ip++) {
            double xp[2];
            xp[0] = pts[ip][0];
            xp[1] = pts[ip][1];
            *serr = '\0';
            snprintf(s, sizeof(s), "house_pos %c armc=%.1f lat=%.1f pt=%d", hsys, armcs[ia], lats[il], ip);
            ut_d(s, swe_ctx_house_pos(ctx, armcs[ia], lats[il], EPS, hsys, xp, serr));
            if (*serr != '\0') {
              strcat(s, " serr");
              ut_s(s, serr);
            }
          }
        }
      }
    }
  }
  /* sidereal houses: traditional, ecliptic of t0, solar system plane */
  {
    static const int32 sidm[3] = { SE_SIDM_LAHIRI, SE_SIDM_LAHIRI | SE_SIDBIT_ECL_T0, SE_SIDM_LAHIRI | SE_SIDBIT_SSY_PLANE };
    static const char sidsys[] = "PKOWNE";
    int im;
    for (im = 0; im < 3; im++) {
      swe_ctx_set_sid_mode(ctx, sidm[im], 0, 0);
      for (ih = 0; sidsys[ih] != '\0'; ih++) {
        for (il = 0; il < 4; il++) {
          int hsys = sidsys[ih];
          *serr = '\0';
          memset(cusp_speed, 0, sizeof(cusp_speed));
          memset(ascmc_speed, 0, sizeof(ascmc_speed));
          rc = swe_ctx_houses_ex2(ctx, 2460676.5 + il * 3.7, SEFLG_SIDEREAL, lats[il], 8.55, hsys, cusps, ascmc, cusp_speed, ascmc_speed, serr);
          snprintf(s, sizeof(s), "sid houses mode=%d %c lat=%.1f", sidm[im], hsys, lats[il]);
          print_houses(s, hsys, rc, serr, cusps, ascmc, cusp_speed, ascmc_speed);
        }
      }
    }
    swe_ctx_set_sid_mode(ctx, SE_SIDM_FAGAN_BRADLEY, 0, 0);
  }
}
