/* utest.h - unit tests of internal functions of the Swiss Ephemeris
 * (Claude, 13-dec-2026). Every test prints its results; make utest compares
 * the output with expected.txt (first generated from release 3.01.00;
 * regenerated only for changes of results that were checked, see the git
 * log, and needs the data files listed in README.md). Doubles are
 * printed with %a (exact, hexadecimal) and %.17g (readable), so any change
 * in the last bit shows as a diff line naming the function and the input. */
#ifndef UTEST_H
#define UTEST_H
#include <stdio.h>
#include <string.h>
#include "swephexp.h"
#include "sweph.h"
#include "swephlib.h"
/* a test group: a function that prints results for one unit */
struct ut_group {
  const char *name;
  void (*run)(swe_ctx *ctx);
};
extern void ut_d(const char *label, double x);
extern void ut_v(const char *label, const double *x, int n);
extern void ut_i(const char *label, long i);
extern void ut_s(const char *label, const char *s);
/* dates of the grid, -12999 to +17000 */
#define UT_NDATES 12
extern const double ut_dates[UT_NDATES];
/* groups, one file each */
extern void ut_group_swephlib_frames(swe_ctx *ctx);
extern void ut_group_swehouse(swe_ctx *ctx);
extern void ut_group_swecl_eclipse(swe_ctx *ctx);
extern void ut_group_swecl_rise(swe_ctx *ctx);
extern void ut_group_fixstar(swe_ctx *ctx);
extern void ut_group_files(swe_ctx *ctx);
extern void ut_group_calc(swe_ctx *ctx);
extern void ut_group_derived(swe_ctx *ctx);
extern void ut_group_heliacal(swe_ctx *ctx);
#endif
