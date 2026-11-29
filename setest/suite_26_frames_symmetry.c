#include "testsuite_facade.h"

TESTSUITE(26,"Invariants of planetocentric positions, frame bias, centre bodies")

// Added 2026-11-27. Self-checks; tolerances in tolerances.c (suite 26).

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TESTCASE(1,"swe_calc_pctr( ): A seen from B = - (B seen from A), geometric") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl), iplctr = GET_I(iplctr), iflag = GET_I(iflag) | SEFLG_TRUEPOS | SEFLG_XYZ | SEFLG_SPEED;
  double xa[6], xb[6];
  int rc = swe_calc_pctr(jd, ipl, iplctr, iflag, xa, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_DD(xa, 6);
  swe_calc_pctr(jd, iplctr, ipl, iflag, xb, serr);
  double pcs[6];
  for (int i = 0; i < 6; i++) pcs[i] = -xb[i];
  CHECK_EQUALS_DD(pcs, 6, xa);
  }

// frame bias matrix of swephlib.c (IAU 2006), J2000 = rb^T * ICRS
static const double rb[3][3] = {
  {+0.99999999999999412, +0.00000007078368695, -0.00000008056214212},
  {-0.00000007078368961, +0.99999999999999700, -0.00000003306427981},
  {+0.00000008056213978, +0.00000003306428553, +0.99999999999999634}};

TESTCASE(2,"SEFLG_ICRS: J2000 position = frame bias matrix * ICRS position") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  int iflag = SEFLG_SWIEPH | SEFLG_TRUEPOS | SEFLG_J2000 | SEFLG_NONUT | SEFLG_XYZ | SEFLG_EQUATORIAL | SEFLG_SPEED;
  double xi[6], xj[6], fb[6];
  int rc = swe_calc(jd, ipl, iflag | SEFLG_ICRS, xi, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  swe_calc(jd, ipl, iflag, xj, serr);
  for (int i = 0; i < 3; i++) {
    fb[i] = rb[0][i] * xi[0] + rb[1][i] * xi[1] + rb[2][i] * xi[2];
    fb[i + 3] = rb[0][i] * xi[3] + rb[1][i] * xi[4] + rb[2][i] * xi[5];
  }
  CHECK_EQUALS_DD(fb, 6, xj);
  }

TESTCASE(3,"centre body itself: geocentric Earth = 0, heliocentric Sun = 0, swe_calc_pctr(ipl = iplctr) = error") {
  // names unique within an iteration (t.exp has one value per name)
  double jd = GET_D(jd), xearth_geo[6], xsun_hel[6], xpc[6];
  int rc_earth = swe_calc(jd, SE_EARTH, SEFLG_SWIEPH | SEFLG_SPEED, xearth_geo, serr);
  CHECK_I(rc_earth);
  CHECK_DD(xearth_geo, 6);
  int rc_sun = swe_calc(jd, SE_SUN, SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_HELCTR, xsun_hel, serr);
  CHECK_I(rc_sun);
  CHECK_DD(xsun_hel, 6);
  int rc_pctr = swe_calc_pctr(jd, SE_MARS, SE_MARS, SEFLG_SWIEPH | SEFLG_SPEED, xpc, serr);
  CHECK_I(rc_pctr);
  // the message ends with a newline (setest.md); one line in t.exp
  for (char *p = serr; *p != '\0'; p++)
    if (*p == '\n') *p = '|';
  CHECK_S(serr);
  }

// Added 2026-11-27. JPL Horizons quantity 1 (astrometric RA/Dec, ICRF, TT)
// of Sun, Earth, Moon, Venus, Saturn seen from the Mars and the Jupiter
// barycentres (CENTER 500@4, 500@5), 5 dates 1801 - 2054
// (/udn/test3x/horizons/cache/pctr_q1_*.txt, rows made by
// /udn/test3x/horizons/mk_pctr_rows.pl).
static const struct { int ipl, ictr; double jd, ra, de; } hpctr[] = {
#include "data/horizons_pctr.inc"
};

// swe_calc_pctr( ), astrometric (J2000, ICRS, no aberration, no deflection):
// with the JPL file (DE441, as Horizons) within 0.033 mas (pctr_jpl_mas);
// with the compressed files recorded (pctr_se_mas, up to 0.59 mas from
// Jupiter: the compression error of the planet files, see suite 32).
TESTCASE(4,"swe_calc_pctr( ) vs JPL Horizons, seen from Mars and Jupiter, mas") {
  int idx = GET_I(idx), iephe = GET_I(iephe);
  int fl = iephe | SEFLG_EQUATORIAL | SEFLG_J2000 | SEFLG_ICRS | SEFLG_NOABERR | SEFLG_NOGDEFL;
  double x[6];
  int rc = swe_calc_pctr(hpctr[idx].jd, hpctr[idx].ipl, hpctr[idx].ictr, fl, x, serr);
  CHECK_I(rc);
  double dra = swe_difdeg2n(x[0], hpctr[idx].ra) * cos(hpctr[idx].de * DEGTORAD) * 3600000;
  double dde = (x[1] - hpctr[idx].de) * 3600000;
  if (iephe == SEFLG_JPLEPH) {
    double pctr_jpl_mas = sqrt(dra * dra + dde * dde);
    CHECK_EQUALS_D(pctr_jpl_mas, 0.0);
  } else {
    double pctr_se_mas = sqrt(dra * dra + dde * dde);
    CHECK_D(pctr_se_mas);
  }
  }

END_TESTSUITE
