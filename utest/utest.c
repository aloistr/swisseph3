/* utest.c - runner of the unit tests (Claude, 13-dec-2026)
 * usage: utest [group]   without argument: all groups */
#include "utest.h"
const double ut_dates[UT_NDATES] = {
  -3026604.5,  /* 11 Aug -12999 (Julian) */
  625307.5,    /* 1 Jan -3000 (Julian) */
  1721057.5,   /* 1 Jan 0 (Julian) */
  2086302.5,   /* 27 Dec 999 (Julian) */
  2378496.5,   /* 1 Jan 1800 */
  2415020.5,   /* 1 Jan 1900 */
  2451545.0,   /* J2000, 1 Jan 2000 12h TT */
  2460676.5,   /* 1 Jan 2025 */
  2488069.5,   /* 1 Jan 2100 */
  2816787.5,   /* 1 Jan 3000 */
  4547420.5,   /* 25 Apr 7738 */
  7930192.5    /* 11 Jan 17000, beyond the ephemeris files: formulas only */
};
static const struct ut_group groups[] = {
  { "swephlib_frames", ut_group_swephlib_frames },
  { "swehouse", ut_group_swehouse },
  { "swecl_eclipse", ut_group_swecl_eclipse },
  { "swecl_rise", ut_group_swecl_rise },
  { "fixstar", ut_group_fixstar },
  { "files", ut_group_files },
  { "calc", ut_group_calc },
  { "derived", ut_group_derived },
  { "heliacal", ut_group_heliacal },
};
void ut_d(const char *label, double x)
{
  printf("%s %a %.17g\n", label, x, x);
}
void ut_v(const char *label, const double *x, int n)
{
  int i;
  char s[256];
  for (i = 0; i < n; i++) {
    snprintf(s, sizeof(s), "%s[%d]", label, i);
    ut_d(s, x[i]);
  }
}
void ut_i(const char *label, long i)
{
  printf("%s %ld\n", label, i);
}
void ut_s(const char *label, const char *s)
{
  printf("%s \"%s\"\n", label, s);
}
int main(int argc, char **argv)
{
  int i, n = (int) (sizeof(groups) / sizeof(groups[0])), nrun = 0;
  for (i = 0; i < n; i++) {
    swe_ctx *ctx;
    if (argc > 1 && strcmp(argv[1], groups[i].name) != 0)
      continue;
    ctx = swe_ctx_new();
    if (ctx == NULL) {
      fprintf(stderr, "utest: no memory\n");
      return 2;
    }
    swe_ctx_set_ephe_path(ctx, NULL);
    printf("==== %s\n", groups[i].name);
    groups[i].run(ctx);
    swe_ctx_free(ctx);
    nrun++;
  }
  if (nrun == 0) {
    fprintf(stderr, "utest: no group %s\n", argc > 1 ? argv[1] : "");
    return 2;
  }
  return 0;
}
