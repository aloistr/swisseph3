#include "testsuite_facade.h"

TESTSUITE(42,"Planetary magnitudes and phase angles of swe_pheno( ) vs JPL Horizons")

// Added 2026-11-27. JPL Horizons API, observer table, geocentric (500@399),
// quantities 9 (APmag) and 24 (phase angle S-T-O), TT dates, retrieved
// 27-nov-2026 (/udn/test3x/horizons/cache/mag_q9_<code>.txt). swe_pheno()
// attr[0] phase angle, attr[4] magnitude. The code (swecl.c) states its
// simplifications: Mars without the terms L(lambda_e), L(Ls) ("smaller than
// 0.1m"), Saturn ring tilt ("< 0.02m"), Uranus without the sub-latitude term
// ("+-0.03m"). Findings in setest.md: Saturn was 0.034m off when Sun and Earth
// are on opposite sides of the ring plane (fixed in 8e9b9ea, now equal);
// Pluto without a phase term (difference -0.041 mag per degree).

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

// Horizons body code, JD (TT), phase angle (deg), APmag
static const struct { int code; double jd, phase, mag; } hor[] = {
  { 199, 2451545.000000000, 18.2395, -0.734 },
  { 199, 2455197.500000000, 151.0759, 2.729 },
  { 199, 2458849.500000000, 12.2382, -0.903 },
  { 199, 2460676.500000000, 56.8756, -0.374 },
  { 199, 2460800.500000000, 72.1063, -0.067 },
  { 299, 2451545.000000000, 58.9242, -4.066 },
  { 299, 2455197.500000000, 3.5683, -3.912 },
  { 299, 2458849.500000000, 49.9697, -3.973 },
  { 299, 2460676.500000000, 83.7067, -4.428 },
  { 299, 2460800.500000000, 111.0359, -4.708 },
  { 499, 2451545.000000000, 31.4633, 1.083 },
  { 499, 2455197.500000000, 22.1039, -0.726 },
  { 499, 2458849.500000000, 24.2588, 1.548 },
  { 499, 2460676.500000000, 12.8876, -1.257 },
  { 499, 2460800.500000000, 36.9363, 1.019 },
  { 599, 2451545.000000000, 11.0305, -2.521 },
  { 599, 2455197.500000000, 8.1167, -2.106 },
  { 599, 2458849.500000000, 0.6245, -1.838 },
  { 599, 2460676.500000000, 5.1375, -2.739 },
  { 599, 2460800.500000000, 6.8696, -1.970 },
  { 699, 2451545.000000000, 5.3163, 0.104 },
  { 699, 2455197.500000000, 5.9270, 0.867 },
  { 699, 2458849.500000000, 1.1124, 0.591 },
  { 699, 2460676.500000000, 5.2540, 1.057 },
  { 699, 2460800.500000000, 4.3749, 1.165 },
  { 799, 2451545.000000000, 1.6032, 5.942 },
  { 799, 2455197.500000000, 2.6771, 5.945 },
  { 799, 2458849.500000000, 2.6204, 5.777 },
  { 799, 2460676.500000000, 2.1090, 5.669 },
  { 799, 2460800.500000000, 0.6086, 5.847 },
  { 899, 2451545.000000000, 0.7299, 7.853 },
  { 899, 2455197.500000000, 1.3098, 7.825 },
  { 899, 2458849.500000000, 1.7244, 7.789 },
  { 899, 2460676.500000000, 1.8331, 7.771 },
  { 899, 2460800.500000000, 1.3291, 7.807 },
  { 999, 2451545.000000000, 0.9488, 13.902 },
  { 999, 2455197.500000000, 0.2668, 14.096 },
  { 999, 2458849.500000000, 0.3608, 14.384 },
  { 999, 2460676.500000000, 0.5655, 14.541 },
  { 999, 2460800.500000000, 1.6114, 14.526 },
};

static int ipl_of(int code) {
  switch (code) {
    case 199: return SE_MERCURY;
    case 299: return SE_VENUS;
    case 499: return SE_MARS;
    case 599: return SE_JUPITER;
    case 699: return SE_SATURN;
    case 799: return SE_URANUS;
    case 899: return SE_NEPTUNE;
  }
  return SE_PLUTO;
}

TESTCASE(1,"phase angle and magnitude vs Horizons") {
  int idx = GET_I(idx);
  int ipl = ipl_of(hor[idx].code);
  double attr[20];
  int rc = swe_pheno(hor[idx].jd, ipl, SEFLG_SWIEPH, attr, serr);
  CHECK_I(rc);
  double phase_diff = attr[0] - hor[idx].phase;
  CHECK_EQUALS_D(phase_diff, 0.0);
  double dmag = attr[4] - hor[idx].mag;
  CHECK_D(dmag);
  // tolerance by body (tolerances.c)
  if (ipl == SE_MARS) { double dmag_mars = dmag; CHECK_EQUALS_D(dmag_mars, 0.0); }
  else if (ipl == SE_SATURN) { double dmag_saturn = dmag; CHECK_EQUALS_D(dmag_saturn, 0.0); }
  else if (ipl == SE_URANUS) { double dmag_uranus = dmag; CHECK_EQUALS_D(dmag_uranus, 0.0); }
  else if (ipl == SE_PLUTO) { double dmag_pluto = dmag; CHECK_EQUALS_D(dmag_pluto, 0.0); }
  else { double dmag_exact = dmag; CHECK_EQUALS_D(dmag_exact, 0.0); }
  }

// Horizons quantities 9, 10, 13, 23 (27-nov-2026, /udn/test3x/horizons/cache/pheno_q9_10_13_23_<code>.txt):
// body code, JD (TT), APmag, illuminated fraction (%), angular diameter (arcsec, equatorial), elongation S-O-T (deg)
static const struct { int code; double jd, mag, illu, diam, elong; } hor2[] = {
  { 301, 2451545.000000000, -8.566, 23.01237, 1781.076, 57.2043 },
  { 301, 2455197.500000000, -12.824, 99.93760, 1994.434, 177.1249 },
  { 301, 2458849.500000000, -9.030, 29.94973, 1774.541, 66.2126 },
  { 301, 2460676.500000000, -5.415, 1.46535, 1877.503, 13.8647 },
  { 301, 2460800.500000000, -10.253, 54.44988, 1835.287, 94.9588 },
  { 199, 2451545.000000000, -0.734, 97.48628, 4.754605, 8.5378 },
  { 199, 2455197.500000000, 2.729, 6.23930, 9.576461, 8.7001 },
  { 199, 2458849.500000000, -0.903, 98.86269, 4.693184, 5.7683 },
  { 199, 2460676.500000000, -0.374, 77.31900, 5.862928, 20.9721 },
  { 199, 2460800.500000000, -0.067, 65.35833, 6.382962, 23.6791 },
  { 299, 2451545.000000000, -4.066, 75.80522, 14.67015, 38.8496 },
  { 299, 2455197.500000000, -3.912, 99.90276, 9.770177, 2.6377 },
  { 299, 2458849.500000000, -3.973, 82.16280, 13.05787, 34.4429 },
  { 299, 2460676.500000000, -4.428, 55.48434, 22.22436, 46.9146 },
  { 299, 2460800.500000000, -4.708, 32.04893, 34.29236, 42.1954 },
  { 499, 2451545.000000000, 1.083, 92.65052, 5.063190, 47.6037 },
  { 499, 2455197.500000000, -0.726, 96.32663, 12.67575, 141.4775 },
  { 499, 2458849.500000000, 1.548, 95.58339, 4.287319, 41.6259 },
  { 499, 2460676.500000000, -1.257, 98.74151, 14.26067, 158.5510 },
  { 499, 2460800.500000000, 1.019, 89.96552, 6.420719, 82.6973 },
  { 599, 2451545.000000000, -2.521, 99.07603, 42.66147, 104.8812 },
  { 599, 2455197.500000000, -2.106, 99.49962, 34.97103, 45.9157 },
  { 599, 2458849.500000000, -1.838, 99.99697, 31.75211, 3.3397 },
  { 599, 2460676.500000000, -2.739, 99.79874, 47.04312, 152.3967 },
  { 599, 2460800.500000000, -1.970, 99.64151, 33.47713, 37.4217 },
  { 699, 2451545.000000000, 0.104, 99.78469, 19.20704, 119.9974 },
  { 699, 2455197.500000000, 0.867, 99.73276, 17.82700, 95.9391 },
  { 699, 2458849.500000000, 0.591, 99.99067, 15.11352, 11.3863 },
  { 699, 2460676.500000000, 1.057, 99.79013, 16.57748, 63.7281 },
  { 699, 2460800.500000000, 1.165, 99.85405, 16.20091, 46.5459 },
  { 799, 2451545.000000000, 5.942, 99.98054, 3.400429, 34.4465 },
  { 799, 2455197.500000000, 5.945, 99.94550, 3.460319, 72.6412 },
  { 799, 2458849.500000000, 5.777, 99.94763, 3.629544, 112.6845 },
  { 799, 2460676.500000000, 5.669, 99.96600, 3.734763, 132.8225 },
  { 799, 2460800.500000000, 5.847, 99.99723, 3.435048, 11.7884 },
  { 899, 2451545.000000000, 7.853, 99.99600, 2.201131, 22.8260 },
  { 899, 2455197.500000000, 7.825, 99.98702, 2.222772, 44.1333 },
  { 899, 2458849.500000000, 7.789, 99.97742, 2.252625, 66.2599 },
  { 899, 2460676.500000000, 7.771, 99.97445, 2.268071, 76.4885 },
  { 899, 2460800.500000000, 7.807, 99.98646, 2.230661, 43.5573 },
  { 999, 2451545.000000000, 13.902, 99.99308, 0.105486, 30.7184 },
  { 999, 2455197.500000000, 14.096, 99.99944, 0.100104, 8.7675 },
  { 999, 2458849.500000000, 14.384, 99.99904, 0.093865, 12.3938 },
  { 999, 2460676.500000000, 14.541, 99.99761, 0.090795, 20.5039 },
  { 999, 2460800.500000000, 14.526, 99.98025, 0.093489, 100.9189 },
};

TESTCASE(2,"illuminated fraction, elongation, apparent diameter, magnitude of the Moon vs Horizons") {
  int idx = GET_I(idx);
  int ipl = (hor2[idx].code == 301) ? SE_MOON : ipl_of(hor2[idx].code);
  double attr[20];
  swe_pheno(hor2[idx].jd, ipl, SEFLG_SWIEPH, attr, serr);
  double illum_diff_percent = attr[1] * 100 - hor2[idx].illu;
  CHECK_EQUALS_D(illum_diff_percent, 0.0);
  double elong_diff = attr[2] - hor2[idx].elong;
  CHECK_EQUALS_D(elong_diff, 0.0);
  // SE: from the mean radius (sweph.h pla_diam); Horizons: equatorial width
  double diam_rel = attr[3] * 3600 / hor2[idx].diam - 1;
  CHECK_D(diam_rel);
  CHECK_EQUALS_D(diam_rel, 0.0);
  if (ipl == SE_MOON) {
    // below phase angle 147.14 deg Allen's formula as Horizons; above, Samaha (swecl.c)
    double dmag_moon = attr[4] - hor2[idx].mag;
    CHECK_D(dmag_moon);
    if (attr[0] < 147.1) {
      double dmag_moon_allen = dmag_moon;
      CHECK_EQUALS_D(dmag_moon_allen, 0.0);
    }
  }
  }

END_TESTSUITE
