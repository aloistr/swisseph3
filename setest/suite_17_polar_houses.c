#include "testsuite_facade.h"

TESTSUITE(17,"Houses at polar latitudes")

// Added 2026-11-26. Critical case: latitudes at and beyond the polar circle
// (90 - eps = 66.56 degrees), where Placidus, Koch and some other systems
// are not defined (error, fallback to Porphyry) and the ascendant can be
// on the "wrong" side; swe_houses_armc_ex2() with given ARMC, so that the
// cases do not depend on dates. With the ascendant and MC returned in
// ascmc[0] and ascmc[1], cusps 1 and 10 must equal them for the quadrant
// systems that do not fall back to another system (checked as EQUALS
// where the fixture says equal_asc: 1).

static char serr[255];

SETUP {
  *serr = '\0';
  }

TESTCASE(1,"swe_houses_armc_ex2( ) at polar latitudes") {
  double cusps[37], ascmc[10], cusp_speed[37], ascmc_speed[10];
  double armc = GET_D(armc);
  double geolat = GET_D(geolat);
  int ihsy = GET_I(ihsy);
  int rc = swe_houses_armc_ex2(armc, geolat, 23.4392911, ihsy, cusps, ascmc, cusp_speed, ascmc_speed, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_DD(cusps,13);
  CHECK_DD(ascmc,4);
  CHECK_DD(cusp_speed,13);
  if (rc == OK && GET_I(equal_asc)) {
    CHECK_EQUALS_D(cusps[1], ascmc[0]);
    CHECK_EQUALS_D(cusps[10], ascmc[1]);
  }
  }

END_TESTSUITE
