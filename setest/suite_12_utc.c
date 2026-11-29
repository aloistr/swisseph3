#include "testsuite_facade.h"

TESTSUITE(12,"UTC, time zones and calendar dates")

// Added 2026-11-26. Round trips UTC -> JD -> UTC must return the input
// (CHECK_EQUALS), also at leap seconds and before 1972 (UT1 = UTC).

static char serr[255];

SETUP {
  *serr = '\0';
  }

TESTCASE(1,"swe_utc_to_jd( ), swe_jdet_to_utc( ), swe_jdut1_to_utc( )") {
  int year = GET_I(year), month = GET_I(month), day = GET_I(day);
  int hour = GET_I(hour), min = GET_I(min);
  double sec = GET_D(sec);
  int gregflag = GET_I(gregflag);
  double dret[2];
  int ry, rm, rd, rh, rmi;
  double rsec;
  int rc = swe_utc_to_jd(year, month, day, hour, min, sec, gregflag, dret, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  if (rc == ERR) return;
  CHECK_DD(dret,2);
  // roundtrip 0 skips the way back; since 27-nov-2026 all iterations have
  // roundtrip 1 (before, swe_jdet_to_utc() switched to UT1 after the leap
  // seconds table, swe_utc_to_jd() not; SE2 has the UT1 rule in both)
  if (!GET_I(roundtrip)) return;
  // back from TT
  swe_jdet_to_utc(dret[0], gregflag, &ry, &rm, &rd, &rh, &rmi, &rsec);
  CHECK_EQUALS_I(ry, year);
  CHECK_EQUALS_I(rm, month);
  CHECK_EQUALS_I(rd, day);
  CHECK_EQUALS_I(rh, hour);
  CHECK_EQUALS_I(rmi, min);
  CHECK_EQUALS_D(rsec, sec);
  // back from UT1
  int uy, um, ud, uh, umi;
  double usec;
  swe_jdut1_to_utc(dret[1], gregflag, &uy, &um, &ud, &uh, &umi, &usec);
  CHECK_EQUALS_I(uy, year);
  CHECK_EQUALS_I(um, month);
  CHECK_EQUALS_I(ud, day);
  CHECK_EQUALS_I(uh, hour);
  CHECK_EQUALS_I(umi, min);
  CHECK_EQUALS_D(usec, sec);
  }

TESTCASE(2,"swe_utc_time_zone( ) - local time to UTC and back") {
  int year = GET_I(year), month = GET_I(month), day = GET_I(day);
  int hour = GET_I(hour), min = GET_I(min);
  double sec = GET_D(sec);
  double tz = GET_D(tz);
  int ry, rm, rd, rh, rmi;
  double rsec;
  int by, bm, bd, bh, bmi;
  double bsec;
  swe_utc_time_zone(year, month, day, hour, min, sec, tz, &ry, &rm, &rd, &rh, &rmi, &rsec);
  CHECK_I(ry);
  CHECK_I(rm);
  CHECK_I(rd);
  CHECK_I(rh);
  CHECK_I(rmi);
  CHECK_D(rsec);
  swe_utc_time_zone(ry, rm, rd, rh, rmi, rsec, -tz, &by, &bm, &bd, &bh, &bmi, &bsec);
  CHECK_EQUALS_I(by, year);
  CHECK_EQUALS_I(bm, month);
  CHECK_EQUALS_I(bd, day);
  CHECK_EQUALS_I(bh, hour);
  CHECK_EQUALS_I(bmi, min);
  CHECK_EQUALS_D(bsec, sec);
  }

TESTCASE(3,"swe_date_conversion( ) - validity of a calendar date") {
  double tjd;
  char cal = (char) GET_I(cal);
  int rc = swe_date_conversion(GET_I(year), GET_I(month), GET_I(day), GET_D(hour), cal, &tjd);
  CHECK_I(rc);
  if (rc == OK) {
    CHECK_D(tjd);
  }
  }

TESTCASE(4,"swe_day_of_week( )") {
  int dow = swe_day_of_week(GET_D(jd));
  CHECK_I(dow);
  }

// IERS leap seconds: { year, month, day, TAI - UTC from that date }
static const struct { int y, m, d, tai_utc; } iers_leap[] = {
#include "data/iers_leap_seconds.inc"
};

TESTCASE(5,"leap seconds vs IERS Leap_Second.dat: TT - UTC at 0h of each date and 1 s before") {
  // added 27-nov-2026; 28 dates 1972 - 2017 (none since, Bulletin C 72, July 2026)
  int idx = GET_I(idx), y = iers_leap[idx].y, m = iers_leap[idx].m, d = iers_leap[idx].d;
  double dret[2];
  swe_utc_to_jd(y, m, d, 0, 0, 0.0, SE_GREG_CAL, dret, serr);
  double leap_ttutc_s = (dret[0] - swe_julday(y, m, d, 0, SE_GREG_CAL)) * 86400 - (32.184 + iers_leap[idx].tai_utc);
  CHECK_EQUALS_D(leap_ttutc_s, 0.0);
  if (idx > 0) {
    int y0 = y, m0 = m - 1;
    if (m0 == 0) { m0 = 12; y0--; }
    int d0 = (m0 == 6) ? 30 : 31;
    swe_utc_to_jd(y0, m0, d0, 23, 59, 59.0, SE_GREG_CAL, dret, serr);
    double leap_before_s = (dret[0] - swe_julday(y0, m0, d0, 23 + 59 / 60.0 + 59 / 3600.0, SE_GREG_CAL)) * 86400 - (32.184 + iers_leap[idx - 1].tai_utc);
    CHECK_EQUALS_D(leap_before_s, 0.0);
  }
  }

END_TESTSUITE
