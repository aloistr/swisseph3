#include "testsuite_facade.h"
#include <sys/stat.h>

TESTSUITE(48,"Planetary moons and centres of body: file integrity, JPL Horizons")

// Added 2026-11-27. Bodies 9000 + Horizons number (moons, 9x99 = centre of
// body), files sat/sepm*.se1. 48.1 reads every file in steps of 100 days
// over its range (swe_get_current_file_data()) and counts errors, and checks
// the file size: the segment index of a .se1 file has 3 bytes per segment,
// so a file must be smaller than 16 MiB. FIXED 27-nov-2026: sepm9402.se1
// (Deimos), sepm9601.se1 (Mimas), sepm9808.se1 (Proteus) of March 2026 were
// 19.5 - 21.1 MB; beyond 16 MiB swe_calc() failed ("N coefficients instead
// of M", read at a wrong position) or returned wrong positions (Deimos from
// 2142, Mimas from 2127, Proteus from 2037-10-23). Rebuilt with chopt3 (now
// checking the size): Deimos, Mimas 1800 - 2099, Proteus 1900 - 2099. 48.2 compares the position
// relative to the system barycentre (geometric, ICRS) with Horizons VECTORS
// (body relative to its barycentre, TDB): within 0.05 km, but Triton and
// Nereid 61 - 365 km, Proteus 3 km (the files of March 2026 follow
// nep097/nep105, Horizons now nep098; kept, 28-nov-2026). 48.3 compares geocentric astrometric positions with
// Horizons quantity 1: Mars, Jupiter, Saturn, Pluto systems within 0.6 mas;
// Uranus and Neptune systems recorded (up to 0.2 arcsec: Horizons' observer
// tables of 7xx, 8xx use the barycentre of ura184, nep098, SE that of DE441,
// as for the planets; relative vectors agree, 48.2). Horizons answers:
// /udn/test3x/horizons/cache/moons_*.txt, 27-nov-2026; rows made by
// /udn/test3x/horizons/mk_moon_rows.pl.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

static const int moon_ipl[] = { 9401, 9402, 9501, 9502, 9503, 9504, 9599, 9601, 9602, 9603, 9604, 9605, 9606, 9607, 9608, 9699,
  9701, 9702, 9703, 9704, 9705, 9799, 9801, 9802, 9808, 9899, 9901, 9902, 9903, 9904, 9905, 9999 };

TESTCASE(1,"file integrity: every file read in steps of 100 days, number of errors") {
  int ipl = moon_ipl[GET_I(idx)], denum;
  double x[6], tfstart, tfend;
  swe_calc(2451545.0, ipl, SEFLG_SWIEPH, x, serr);
  const char *fpath = swe_get_current_file_data(3, &tfstart, &tfend, &denum);
  struct stat st;
  int moon_file_too_large = (fpath != NULL && stat(fpath, &st) == 0 && st.st_size > 16777215);
  CHECK_EQUALS_I(moon_file_too_large, 0);
  int moon_file_errors = 0, n = 0;
  for (double t = tfstart + 0.001; t < tfend - 0.001; t += 100, n++) {
    *serr = '\0';
    int rc = swe_calc(t, ipl, SEFLG_SWIEPH | SEFLG_BARYCTR | SEFLG_TRUEPOS | SEFLG_XYZ, x, serr);
    if (rc < 0 || *serr != '\0') moon_file_errors++;
  }
  CHECK_I(n);
  CHECK_I(moon_file_errors);
  }

// Horizons VECTORS: number, JD (TDB), x, y, z (AU, ICRF) relative to the system barycentre
static const struct { int code; double jd, x, y, z; } moon_vec[] = {
#include "data/horizons_moons_vec.inc"
};

TESTCASE(2,"position relative to the system barycentre vs Horizons, km") {
  int idx = GET_I(idx), code = moon_vec[idx].code;
  int fl = SEFLG_SWIEPH | SEFLG_BARYCTR | SEFLG_J2000 | SEFLG_ICRS | SEFLG_TRUEPOS | SEFLG_EQUATORIAL | SEFLG_XYZ;
  double x[6], r[6], d = 0;
  int rc = swe_calc(moon_vec[idx].jd, 9000 + code, fl, x, serr);
  CHECK_I(rc);
  if (rc < 0) return;
  swe_calc(moon_vec[idx].jd, code / 100, fl, r, serr);
  d += pow((x[0] - r[0] - moon_vec[idx].x) * 149597870.7, 2);
  d += pow((x[1] - r[1] - moon_vec[idx].y) * 149597870.7, 2);
  d += pow((x[2] - r[2] - moon_vec[idx].z) * 149597870.7, 2);
  if (code == 801 || code == 802 || code == 808) {
    // Triton, Nereid, Proteus: files of March 2026 from nep097/nep105, Horizons now nep098 (kept)
    double moon_vec_nep_km = sqrt(d);
    CHECK_D(moon_vec_nep_km);
  } else {
    double moon_vec_km = sqrt(d);
    CHECK_EQUALS_D(moon_vec_km, 0.0);
  }
  }

// Horizons quantity 1: number, JD (TT), astrometric RA, Dec (deg, ICRF), geocentric
static const struct { int code; double jd, ra, de; } moon_q1[] = {
#include "data/horizons_moons_q1.inc"
};

TESTCASE(3,"geocentric astrometric position vs Horizons, mas") {
  int idx = GET_I(idx), code = moon_q1[idx].code;
  double x[6];
  int rc = swe_calc(moon_q1[idx].jd, 9000 + code, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_J2000 | SEFLG_ICRS | SEFLG_NOABERR | SEFLG_NOGDEFL, x, serr);
  CHECK_I(rc);
  if (rc < 0) return;
  double dra = swe_difdeg2n(x[0], moon_q1[idx].ra) * cos(moon_q1[idx].de * DEGTORAD) * 3600000;
  double dde = (x[1] - moon_q1[idx].de) * 3600000;
  if (code / 100 == 7 || code / 100 == 8) {
    // Horizons' observer tables use the barycentre of ura184, nep098, SE that of DE441
    double moon_q1_urnep_mas = sqrt(dra * dra + dde * dde);
    CHECK_D(moon_q1_urnep_mas);
  } else {
    double moon_q1_mas = sqrt(dra * dra + dde * dde);
    CHECK_EQUALS_D(moon_q1_mas, 0.0);
  }
  }

END_TESTSUITE
