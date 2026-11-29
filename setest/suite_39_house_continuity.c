#include "testsuite_facade.h"

TESTSUITE(39,"House cusps: continuity over ARMC, whole sign jumps, horizon system in the tropics")

// Added 2026-11-27. 39.1 computes the cusps of a house system with
// swe_houses_armc() for ARMC 0 - 360 in steps of 0.05 deg at a latitude and
// counts the changes of a cusp by more than 1 deg between two steps (none
// for all systems except W outside the polar circles; a change of more than
// 1 deg is refined in 0.001 deg substeps; a jump is a substep change of more
// than 10 deg, steep continuous changes are no jumps). 39.2: whole sign
// houses jump by exactly 30 deg, 144 times per ARMC turn. 39.3 records for
// the horizontal system 'H' the share of ARMC values with cusp 1 in the
// western half (hour angle 0 - 180); documented: "located precisely in the
// east" (06_houses.md); finding in setest.md.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

static const char *hsys_list = "PKORCAEXHTBMUGYIiFLNQDJVSk";

TESTCASE(1,"cusps continuous over ARMC (0.05 deg steps)") {
  int ih = GET_I(ih);
  double lat = GET_D(lat), eps = 23.44;
  char hsys = hsys_list[ih];
  double cp[37], c[37], a[10], max_step_deg = 0;
  int njumps = 0, nerr = 0;
  int nc = (hsys == 'G') ? 36 : 12;
  swe_houses_armc(0, lat, eps, hsys, cp, a);
  for (int k = 1; k <= 7200; k++) {
    if (swe_houses_armc(k * 0.05, lat, eps, hsys, c, a) < 0) nerr++;
    for (int i = 1; i <= nc; i++) {
      double d = fabs(swe_difdeg2n(c[i], cp[i]));
      if (d > 1.0) {
        // steep or a jump? refine the step into 50 substeps of 0.001 deg
        double s0[37], s1[37], dmax = 0;
        swe_houses_armc((k - 1) * 0.05, lat, eps, hsys, s0, a);
        for (int m = 1; m <= 50; m++) {
          swe_houses_armc((k - 1) * 0.05 + m * 0.001, lat, eps, hsys, s1, a);
          double ds = fabs(swe_difdeg2n(s1[i], s0[i]));
          if (ds > dmax) dmax = ds;
          memcpy(s0, s1, sizeof(s1));
        }
        d = dmax;
        // real jumps are 30 deg or more; H near |lat| = eps changes by up to 1 deg per 0.001 deg
        if (d > 10.0) njumps++;
      }
      if (d > max_step_deg) max_step_deg = d;
    }
    memcpy(cp, c, sizeof(c));
  }
  CHECK_I(nerr);
  CHECK_D(max_step_deg);
  if (hsys == 'H' && fabs(lat) < eps) {
    // H in the tropics: cusp 1 is kept in the east (since 27-nov-2026), so
    // the cusps 1 - 3, 11, 12 turn by 180 deg where the ecliptic passes the
    // zenith (the documented definition implies it); recorded
    int h_zenith_jumps = njumps;
    CHECK_I(h_zenith_jumps);
  } else {
    CHECK_EQUALS_I(njumps, 0);
  }
  }

TESTCASE(2,"whole sign houses: 144 jumps of 30 deg per ARMC turn") {
  double lat = GET_D(lat), eps = 23.44, cp[13], c[13], a[10];
  int njumps = 0, n30 = 0;
  swe_houses_armc(0, lat, eps, 'W', cp, a);
  for (int k = 1; k <= 7200; k++) {
    swe_houses_armc(k * 0.05, lat, eps, 'W', c, a);
    for (int i = 1; i <= 12; i++) {
      double d = fabs(swe_difdeg2n(c[i], cp[i]));
      if (d > 1.0) njumps++;
      if (fabs(d - 30) < 1e-9) n30++;
    }
    memcpy(cp, c, sizeof(c));
  }
  CHECK_EQUALS_I(njumps, 144);
  CHECK_EQUALS_I(n30, 144);
  }

TESTCASE(3,"horizontal system H: share of ARMC with cusp 1 in the western half") {
  double lat = GET_D(lat), eps = 23.44;
  int nwest = 0;
  for (int k = 0; k < 3600; k++) {
    double c[13], a[10], x[3], armc = k * 0.1;
    swe_houses_armc(armc, lat, eps, 'H', c, a);
    x[0] = c[1]; x[1] = 0; x[2] = 1;
    swe_cotrans(x, x, -eps);
    double ha = swe_degnorm(armc - x[0]);
    if (ha > 0 && ha < 180) nwest++;
  }
  double west_percent = 100.0 * nwest / 3600;
  CHECK_D(west_percent);
  }

TESTCASE(4,"Munkasey co-ascendant ascmc[6]: share of ARMC with the point in the western half (setting)") {
  double lat = GET_D(lat), eps = 23.44;
  int nwest = 0;
  for (int k = 0; k < 3600; k++) {
    double c[13], a[10], armc = k * 0.1, x[3];
    swe_houses_armc(armc, lat, eps, 'P', c, a);
    x[0] = a[6]; x[1] = 0; x[2] = 1;
    swe_cotrans(x, x, -eps);
    double ha = swe_degnorm(armc - x[0]);
    if (ha > 0 && ha < 180) nwest++;
  }
  double coasc_west_percent = 100.0 * nwest / 3600;
  CHECK_D(coasc_west_percent);
  }

END_TESTSUITE
