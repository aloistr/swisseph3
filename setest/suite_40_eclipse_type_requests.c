#include "testsuite_facade.h"

TESTSUITE(40,"Eclipse and occultation searches: requested types SE_ECL_CENTRAL, SE_ECL_NONCENTRAL")

// Added 2026-11-27. swephprg3.md: swe_lun_occult_when_glob() has the "same
// declaration as swe_sol_eclipse_when_glob()"; SE_ECL_CENTRAL and
// SE_ECL_NONCENTRAL restrict the search. 40.1: SE_ECL_CENTRAL alone or
// SE_ECL_NONCENTRAL alone (no eclipse type) find nothing, the search runs to
// the end of the ephemeris (30 s from 2024; here started in 16972 CE) and
// returns ERR with a message about the ephemeris file. 40.2: the occultation
// search adds both bits whenever a type is given, so that TOTAL | CENTRAL
// also returned non-central occultations (counted). Both fixed in 3edc887:
// 40.1 now finds the eclipses (recorded), 40.2 has 0 mismatches (checked).

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TESTCASE(1,"SE_ECL_CENTRAL or SE_ECL_NONCENTRAL alone, eclipse and occultation of Venus, from 16972 CE") {
  int ifltype = GET_I(ifltype), occ = GET_I(occ);
  double tret[10];
  int rc;
  char star[AS_MAXCH] = "";
  if (occ)
    rc = swe_lun_occult_when_glob(7920000.5, SE_VENUS, star, SEFLG_SWIEPH, ifltype, tret, 0, serr);
  else
    rc = swe_sol_eclipse_when_glob(7920000.5, SEFLG_SWIEPH, ifltype, tret, 0, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  if (rc > 0) {
    int type_ok = (rc & ifltype) != 0;
    CHECK_EQUALS_I(type_ok, 1);
  }
  }

TESTCASE(2,"occultations of Venus: returned central/non-central vs requested") {
  int ifltype = GET_I(ifltype);
  double t = GET_D(jd), tret[10];
  int n_found = 0, n_mismatch = 0;
  for (int k = 0; k < 6; k++) {
    char star[AS_MAXCH] = "";
    int rc = swe_lun_occult_when_glob(t, SE_VENUS, star, SEFLG_SWIEPH, ifltype, tret, 0, serr);
    if (rc <= 0) break;
    n_found++;
    if ((rc & (SE_ECL_CENTRAL | SE_ECL_NONCENTRAL) & ifltype) == 0) n_mismatch++;
    t = tret[0] + 1;
  }
  CHECK_I(n_found);
  CHECK_EQUALS_I(n_mismatch, 0);
  }

END_TESTSUITE
