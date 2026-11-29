#include "testsuite_facade.h"

TESTSUITE(31,"Star-based ayanamsas, names and values of all sidereal modes")

// Added 2026-11-27. 31.1: the "true" and galactic ayanamsas are defined by a
// reference star (or the galactic pole) at a fixed sidereal longitude
// (sweph.c, swi_get_ayanamsa_ex): in that sidereal mode the star must have
// this longitude exactly, also with SEFLG_TRUEPOS, SEFLG_NOABERR,
// SEFLG_NOGDEFL, SEFLG_NONUT ("The star will have the intended fixed position
// even if these flags are provided"); the galactic pole modes are computed
// with SEFLG_TRUEPOS and are checked with it. 31.2 records the name and the
// value at J2000 of every predefined sidereal mode.

static char serr[255];

SUITE_INIT {
  swe_set_ephe_path(NULL);
}

SETUP {
  *serr = '\0';
  }

TEARDOWN {
  swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
  }

TESTCASE(1,"star-based ayanamsas: the reference star at its defined sidereal longitude") {
  double jd = GET_D(jd), lon = GET_D(lon), x[6];
  int sid_mode = GET_I(sid_mode), iflag = GET_I(iflag);
  char star[AS_MAXCH], s[AS_MAXCH];
  GET_S(star);
  swe_set_sid_mode(sid_mode, 0, 0);
  strcpy(s, star);
  int rc = swe_fixstar(s, jd, iflag | SEFLG_SIDEREAL, x, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  double star_lon = lon + swe_difdeg2n(x[0], lon);
  CHECK_EQUALS_D(star_lon, lon);
  }

TESTCASE(2,"all predefined sidereal modes: name and ayanamsa at J2000") {
  int sid_mode = GET_I(sid_mode);
  char aname[AS_MAXCH];
  double daya;
  swe_set_sid_mode(sid_mode, 0, 0);
  const char *p = swe_get_ayanamsa_name(sid_mode);
  strcpy(aname, (p == NULL) ? "(null)" : p);
  CHECK_S(aname);
  int rc = swe_get_ayanamsa_ex(2451545.0, SEFLG_SWIEPH, &daya, serr);
  CHECK_I(rc);
  CHECK_S(serr);
  CHECK_D(daya);
  }

// Added 2026-11-27. Ayanamshas defined with an older precession model get a
// constant correction (get_aya_correction(); off with SE_SIDBIT_NO_PREC_OFFSET).
// The documentation lists them (/udn/doc/se3doc/10g_precession.md, table
// "corrected since version 2.09"): 0 Fagan-Bradley 0.41256", 1 Lahiri
// -0.13036", 3 Raman, 5 Krishnamurti, 43 0.82800". Measured: 0.41258,
// -0.13036, 0.82795 (tolerance 0.0001"). Docs items: mode 43 is called
// "Lahiri (1967)" there, "Lahiri 1940" in the library; mode 46 (Lahiri
// ICRC) has a correction of 0.36113" (recorded), not in the table.
static const struct { int mode; double doc_arcsec; } aya_corr[6] = {
  { 0, 0.41256 }, { 1, -0.13036 }, { 3, 0.82800 }, { 5, 0.82800 }, { 43, 0.82800 }, { 46, 0 },
};

TESTCASE(3,"precession corrections of the ayanamshas = documentation, arcsec") {
  int idx = GET_I(idx);
  double jd = GET_D(jd), a1, a2;
  swe_set_sid_mode(aya_corr[idx].mode, 0, 0);
  swe_get_ayanamsa_ex(jd, SEFLG_SWIEPH | SEFLG_NONUT, &a1, serr);
  swe_set_sid_mode(aya_corr[idx].mode | SE_SIDBIT_NO_PREC_OFFSET, 0, 0);
  swe_get_ayanamsa_ex(jd, SEFLG_SWIEPH | SEFLG_NONUT, &a2, serr);
  double c = swe_difdeg2n(a2, a1) * 3600;
  if (aya_corr[idx].mode == 46) {
    double aya_corr_undoc = c;
    CHECK_D(aya_corr_undoc);
  } else {
    double aya_corr_arcsec = c;
    CHECK_EQUALS_D(aya_corr_arcsec, aya_corr[idx].doc_arcsec);
  }
  }

END_TESTSUITE
