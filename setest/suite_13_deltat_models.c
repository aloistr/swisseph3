#include "testsuite_facade.h"

TESTSUITE(13,"Delta T, tidal acceleration, astronomical models, sidereal time")

// Added 2026-11-26. These functions change global settings of the library;
// TEARDOWN restores the defaults after every iteration, so that the
// following suites are not affected.

static char serr[255];
static double xx[6];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_delta_t_userdef(SE_DELTAT_AUTOMATIC);
  swe_set_interpolate_nut(FALSE);
  swe_close();
  swe_set_ephe_path(NULL);
  }

// replace line ends by '|', so that a multi-line text fits into one line of the .exp file
static void one_line(char *s) {
  for (; *s != '\0'; s++) {
    if (*s == '\n') *s = '|';
  }
}

TESTCASE(1,"swe_deltat_ex( ) - Delta T over the whole time range") {
  double jd = GET_D(jd);
  int iephe = GET_I(iephe);
  double deltat = swe_deltat_ex(jd, iephe, serr);
  CHECK_D(deltat);
  CHECK_S(serr);
  }

TESTCASE(2,"swe_set_tid_acc( ), swe_get_tid_acc( ) - tidal acceleration of the Moon") {
  double jd = GET_D(jd);
  swe_set_tid_acc(GET_D(tidacc_in));
  double tidacc = swe_get_tid_acc();
  CHECK_D(tidacc);
  double deltat = swe_deltat(jd);
  CHECK_D(deltat);
  }

TESTCASE(3,"swe_set_delta_t_userdef( ) - fixed Delta T, used by swe_calc_ut( )") {
  double jd = GET_D(jd);
  double dt_user = GET_D(dt_user);
  int ipl = GET_I(ipl);
  swe_set_delta_t_userdef(dt_user);
  double deltat = swe_deltat(jd);
  CHECK_EQUALS_D(deltat, dt_user);
  // swe_calc_ut() with the user-defined Delta T must equal swe_calc() at jd + dt_user
  double xref[6];
  int rc = swe_calc_ut(jd, ipl, SEFLG_SPEED, xx, serr);
  CHECK_I(rc);
  CHECK_DD(xx,6);
  swe_calc(jd + dt_user, ipl, SEFLG_SPEED, xref, serr);
  CHECK_EQUALS_D(xx[0], xref[0]);
  CHECK_EQUALS_D(xx[1], xref[1]);
  }

TESTCASE(4,"swe_set_astro_models( ), swe_get_astro_models( ) - models of older releases") {
  char samod[AS_MAXCH], sdet[AS_MAXCH * 4];
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  GET_S(samod);
  swe_set_astro_models(samod, SEFLG_SWIEPH);
  // sdet NULL is allowed (until 26-nov-2026 a crash: *sdet before the NULL test)
  swe_get_astro_models(NULL, NULL, SEFLG_SWIEPH);
  swe_get_astro_models(NULL, sdet, SEFLG_SWIEPH);
  one_line(sdet);
  CHECK_S(sdet);
  double deltat = swe_deltat(jd);
  CHECK_D(deltat);
  int rc = swe_calc_ut(jd, ipl, SEFLG_SPEED, xx, serr);
  CHECK_I(rc);
  CHECK_DD(xx,6);
  double sidt = swe_sidtime(jd);
  CHECK_D(sidt);
  }

TESTCASE(5,"swe_sidtime0( ) with obliquity and nutation equals swe_sidtime( )") {
  double jd = GET_D(jd);
  double xnut[6];
  double tjd_et = jd + swe_deltat(jd);
  swe_calc(tjd_et, SE_ECL_NUT, 0, xnut, serr);
  double sidt = swe_sidtime(jd);
  CHECK_D(sidt);
  double sidt0 = swe_sidtime0(jd, xnut[0], xnut[2]);
  CHECK_EQUALS_D(sidt0, sidt);
  // mean sidereal time: true obliquity, no nutation
  double sidt_mean = swe_sidtime0(jd, xnut[0], 0);
  CHECK_D(sidt_mean);
  }

TESTCASE(6,"swe_set_interpolate_nut( ) - interpolated nutation") {
  double jd = GET_D(jd);
  int ipl = GET_I(ipl);
  swe_set_interpolate_nut(TRUE);
  int rc = swe_calc(jd, ipl, SEFLG_SPEED, xx, serr);
  CHECK_I(rc);
  CHECK_DD(xx,6);
  }

// Added 2026-11-27. Reference values of the IAU SOFA library, as copied
// into the test program of ERFA (t_erfa_c.c, liberfa/erfa on GitHub, in
// /udn/test3x/erfa); UT1 = TT (Delta T 0), dates MJD. SE agrees within
// 0.0002 mas, except: Nut00b - FINDING: SE's IAU 2000B (the default
// nutation) lacks the fixed offsets -0.135 mas (dpsi), +0.388 mas (deps)
// that replace the planetary nutation (ERFA nut00b.c, Note 7; option patch
// in /udn/test3x/setest_fixes). Gst06a: SE's equation of the equinoxes
// uses the true obliquity, SOFA the mean one (ee00.c, Note 2): 0.032 mas.
// Gst00b: in addition GMST of IAU 2006 instead of IAU 2000 (-0.070 mas).
// Gst94: SE's IAU 1976 sidereal time lacks the terms 0.00264" sin(Om) +
// 0.000063" sin(2 Om) of the equation of the equinoxes (eqeq94.c).
#define SOFA_DPSI 0
#define SOFA_DEPS 1
#define SOFA_EPS0 2
#define SOFA_GMST 3   // swe_sidtime0(jd, eps, 0): GMST plus the complementary terms (IERS 2010 model)
#define SOFA_GAST 4   // swe_sidtime(jd)
static const struct { const char *models; int q, exact; double mjd, ref; } sofa_ref[] = {
  { "6,12,12,3,3,0,0,4", SOFA_DPSI, 1, 53736.0, -0.9630912025820308797e-5 },  // Nut06a, IAU 2000A
  { "6,12,12,3,3,0,0,4", SOFA_DEPS, 1, 53736.0, 0.4063238496887249798e-4 },
  { "", SOFA_DPSI, 0, 53736.0, -0.9632552291148362783e-5 },                   // Nut00b, IAU 2000B (default)
  { "", SOFA_DEPS, 0, 53736.0, 0.4063197106621159367e-4 },
  { "6,12,12,1,3,0,0,4", SOFA_DPSI, 1, 53736.0, -0.9643658353226563966e-5 },  // Nut80, IAU 1980
  { "6,12,12,1,3,0,0,4", SOFA_DEPS, 1, 53736.0, 0.4060051006879713322e-4 },
  { "6,8,8,4,3,0,0,4", SOFA_EPS0, 1, 54388.0, 0.4090749229387258204 },        // Obl06, IAU 2006
  { "6,1,1,4,3,0,0,4", SOFA_EPS0, 1, 54388.0, 0.4090751347643816218 },        // Obl80, IAU 1976
  { "", SOFA_GMST, 1, 53736.0, 1.754174971870091203 + 0.2046085004885125264e-8 },  // Gmst06 + Eect00
  { "6,12,12,3,3,0,0,4", SOFA_GAST, 0, 53736.0, 1.754166137675019159 },       // Gst06a
  { "", SOFA_GAST, 0, 53736.0, 1.754166136510680589 },                        // Gst00b
  { "6,12,12,4,3,0,0,1", SOFA_GMST, 1, 53736.0, 1.754174981860675096 },       // Gmst82
  { "6,1,1,1,3,0,0,1", SOFA_GAST, 0, 53736.0, 1.754166136020645203 },         // Gst94
};

TESTCASE(7,"nutation, obliquity, sidereal time vs IAU SOFA reference values, mas") {
  int idx = GET_I(idx);
  double jd = 2400000.5 + sofa_ref[idx].mjd, v = 0;
  swe_set_astro_models((char *) sofa_ref[idx].models, SEFLG_SWIEPH);
  swe_set_delta_t_userdef(0);
  swe_calc(jd, SE_ECL_NUT, SEFLG_SWIEPH, xx, serr);
  switch (sofa_ref[idx].q) {
    case SOFA_DPSI: v = xx[2]; break;
    case SOFA_DEPS: v = xx[3]; break;
    case SOFA_EPS0: v = xx[1]; break;
    case SOFA_GMST: v = swe_sidtime0(jd, xx[0], 0) * 15; break;
    case SOFA_GAST: v = swe_sidtime(jd) * 15; break;
  }
  double d = swe_difdeg2n(v, sofa_ref[idx].ref * RADTODEG) * 3600000;
  if (sofa_ref[idx].exact) {
    double sofa_mas = d;
    CHECK_EQUALS_D(sofa_mas, 0.0);
  } else {
    double sofa_conv_mas = d;
    CHECK_D(sofa_conv_mas);
  }
  }

// Added 2026-11-27. The whole chain frame bias - precession - nutation vs
// the SOFA matrices of t_erfa_c.c at TT = MJD 50123.9999: SE has no matrix
// function, so the matrix is applied to SE's geometric ICRS vector of a
// body (J2000 for the IAU 1976 models, which have no frame bias) and
// compared with SE's vector of date (mean of date for the P matrices);
// largest angle of 7 bodies. IAU 1976/1980 and Pmat00 exact, IAU 2006
// within 0.001 mas, Pnm00a 0.0045 mas (SE adds the IAU 2006 adjustments
// of the nutation also with the IAU 2000 precession, swephlib.c). Pnm00b
// recorded: the missing fixed offsets of IAU 2000B (13.7), up to 0.41 mas.
static const struct { const char *models; int nonut, icrs, exact; double r[3][3]; } sofa_mat[] = {
  { "6,8,8,3,3,0,0,4", 0, 1, 1, { { 0.9999995832794205484, 0.8372382772630962111e-3, 0.3639684771140623099e-3 },  // Pnm06a
    { -0.8372533744743683605e-3, 0.9999996486492861646, 0.4132905944611019498e-4 },
    { -0.3639337469629464969e-3, -0.4163377605910663999e-4, 0.9999999329094260057 } } },
  { "6,8,8,3,3,0,0,4", 1, 1, 1, { { 0.9999995505176007047, 0.8695404617348208406e-3, 0.3779735201865589104e-3 },  // Pmat06
    { -0.8695404723772031414e-3, 0.9999996219496027161, -0.1361752497080270143e-6 },
    { -0.3779734957034089490e-3, -0.1924880847894457113e-6, 0.9999999285679971958 } } },
  { "6,6,6,3,2,0,0,4", 0, 1, 1, { { 0.9999995832793134257, 0.8372384254137809439e-3, 0.3639684306407150645e-3 },  // Pnm00a
    { -0.8372535226570394543e-3, 0.9999996486491582471, 0.4132915262664072381e-4 },
    { -0.3639337004054317729e-3, -0.4163386925461775873e-4, 0.9999999329094390695 } } },
  { "6,6,6,3,2,0,0,4", 1, 1, 1, { { 0.9999995505175087260, 0.8695405883617884705e-3, 0.3779734722239007105e-3 },  // Pmat00
    { -0.8695405990410863719e-3, 0.9999996219494925900, -0.1360775820404982209e-6 },
    { -0.3779734476558184991e-3, -0.1925857585832024058e-6, 0.9999999285680153377 } } },
  { "6,6,6,4,2,0,0,4", 0, 1, 0, { { 0.9999995832776208280, 0.8372401264429654837e-3, 0.3639691681450271771e-3 },  // Pnm00b
    { -0.8372552234147137424e-3, 0.9999996486477686123, 0.4132832190946052890e-4 },
    { -0.3639344385341866407e-3, -0.4163303977421522785e-4, 0.9999999329092049734 } } },
  { "6,1,1,1,1,0,0,4", 0, 0, 1, { { 0.9999995831934611169, 0.8373654045728124011e-3, 0.3639121916933106191e-3 },  // Pnm80
    { -0.8373804896118301316e-3, 0.9999996485439674092, 0.4130202510421549752e-4 },
    { -0.3638774789072144473e-3, -0.4160674085851722359e-4, 0.9999999329310274805 } } },
  { "6,1,1,1,1,0,0,4", 1, 0, 1, { { 0.9999995504328350733, 0.8696632209480960785e-3, 0.3779153474959888345e-3 },  // Pmat76
    { -0.8696632209485112192e-3, 0.9999996218428560614, -0.1643284776111886407e-6 },
    { -0.3779153474950335077e-3, -0.1643306746147366896e-6, 0.9999999285899790119 } } },
};

TESTCASE(8,"bias, precession, nutation vs the IAU SOFA matrices, mas") {
  int idx = GET_I(idx);
  static const int ipl[7] = { SE_SUN, SE_MOON, SE_MARS, SE_JUPITER, SE_SATURN, SE_NEPTUNE, SE_PLUTO };
  int fl = SEFLG_SWIEPH | SEFLG_TRUEPOS | SEFLG_EQUATORIAL | SEFLG_XYZ;
  double tjd = 2400000.5 + 50123.9999, xi[6], xd[6], y[3], c[3], dmax = 0;
  swe_set_astro_models((char *) sofa_mat[idx].models, SEFLG_SWIEPH);
  for (int j = 0; j < 7; j++) {
    swe_calc(tjd, ipl[j], fl | SEFLG_J2000 | (sofa_mat[idx].icrs ? SEFLG_ICRS : 0), xi, serr);
    swe_calc(tjd, ipl[j], fl | (sofa_mat[idx].nonut ? SEFLG_NONUT : 0), xd, serr);
    for (int i = 0; i < 3; i++)
      y[i] = sofa_mat[idx].r[i][0] * xi[0] + sofa_mat[idx].r[i][1] * xi[1] + sofa_mat[idx].r[i][2] * xi[2];
    // angle from the cross product (acos would quantize at a few mas)
    c[0] = y[1] * xd[2] - y[2] * xd[1];
    c[1] = y[2] * xd[0] - y[0] * xd[2];
    c[2] = y[0] * xd[1] - y[1] * xd[0];
    double r2 = xd[0] * xd[0] + xd[1] * xd[1] + xd[2] * xd[2];
    double d = sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]) / r2 * RADTODEG * 3600000;
    if (d > dmax) dmax = d;
  }
  if (sofa_mat[idx].exact) {
    double sofa_mat_mas = dmax;
    CHECK_EQUALS_D(sofa_mat_mas, 0.0);
  } else {
    double sofa_conv_mas = dmax;
    CHECK_D(sofa_conv_mas);
  }
  }

END_TESTSUITE
