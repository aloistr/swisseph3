#include "testsuite_facade.h"

TESTSUITE(14,"Angle and centisecond utilities")

// Added 2026-11-26. Pure arithmetic functions without ephemeris; all double
// results are compared with the tolerance 1e-12 (tolerances.c, Q_EXACT).
// Critical cases: negative angles, exactly 0, 180 and 360 degrees,
// rounding at the end of a minute, degree or sign.

TESTCASE(1,"swe_degnorm( ), swe_radnorm( )") {
  double x = GET_D(x);
  double dn = swe_degnorm(x);
  CHECK_D(dn);
  double rn = swe_radnorm(x * DEGTORAD);
  CHECK_D(rn);
  }

TESTCASE(2,"swe_difdegn( ), swe_difdeg2n( ), swe_difrad2n( ), swe_deg_midp( ), swe_rad_midp( )") {
  double p1 = GET_D(p1), p2 = GET_D(p2);
  double dn = swe_difdegn(p1, p2);
  CHECK_D(dn);
  double d2n = swe_difdeg2n(p1, p2);
  CHECK_D(d2n);
  double r2n = swe_difrad2n(p1 * DEGTORAD, p2 * DEGTORAD);
  CHECK_D(r2n);
  double mid = swe_deg_midp(p1, p2);
  CHECK_D(mid);
  double rmid = swe_rad_midp(p1 * DEGTORAD, p2 * DEGTORAD);
  CHECK_D(rmid);
  }

TESTCASE(3,"swe_csnorm( ), swe_difcsn( ), swe_difcs2n( ), swe_csroundsec( ), swe_d2l( )") {
  int c1 = GET_I(c1), c2 = GET_I(c2);
  int csn = swe_csnorm(c1);
  CHECK_I(csn);
  int difcsn = swe_difcsn(c1, c2);
  CHECK_I(difcsn);
  int difcs2n = swe_difcs2n(c1, c2);
  CHECK_I(difcs2n);
  int csr = swe_csroundsec(c1);
  CHECK_I(csr);
  int d2l = swe_d2l(c1 / 100.0 + 0.5);
  CHECK_I(d2l);
  }

TESTCASE(4,"swe_split_deg( )") {
  double ddeg = GET_D(ddeg);
  int roundflag = GET_I(roundflag);
  int ideg, imin, isec, isgn;
  double dsecfr;
  swe_split_deg(ddeg, roundflag, &ideg, &imin, &isec, &dsecfr, &isgn);
  CHECK_I(ideg);
  CHECK_I(imin);
  CHECK_I(isec);
  CHECK_D(dsecfr);
  CHECK_I(isgn);
  }

TESTCASE(5,"swe_cs2timestr( ), swe_cs2lonlatstr( ), swe_cs2degstr( )") {
  int c1 = GET_I(c1);
  char stime[AS_MAXCH], stime0[AS_MAXCH], slonlat[AS_MAXCH], sdeg[AS_MAXCH];
  swe_cs2timestr(c1, ':', FALSE, stime);
  CHECK_S(stime);
  swe_cs2timestr(c1, ':', TRUE, stime0);
  CHECK_S(stime0);
  swe_cs2lonlatstr(c1, 'N', 'S', slonlat);
  CHECK_S(slonlat);
  swe_cs2degstr(c1, sdeg);
  CHECK_S(sdeg);
  }

END_TESTSUITE
