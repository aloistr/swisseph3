/* ut_calc.c - unit tests: apparent positions of swe_calc (light time,
 * aberration, deflection, precession, nutation, frames, topocentric,
 * sidereal) and derived functions (planet-centric, nodes and apsides,
 * orbital elements, ayanamsas, phenomena, Delta T, sidereal time,
 * equation of time, crossings) (Claude, 13-dec-2026) */
#include "utest.h"
static const int32 bodies[21] = {
  SE_SUN, SE_MOON, SE_MERCURY, SE_VENUS, SE_MARS, SE_JUPITER, SE_SATURN,
  SE_URANUS, SE_NEPTUNE, SE_PLUTO, SE_MEAN_NODE, SE_TRUE_NODE, SE_MEAN_APOG,
  SE_OSCU_APOG, SE_INTP_APOG, SE_INTP_PERG, SE_EARTH, SE_CHIRON, SE_CERES,
  SE_AST_OFFSET + 433, SE_CUPIDO
};
static const int32 flags[21] = {
  0, SEFLG_SPEED,
  SEFLG_SPEED | SEFLG_EQUATORIAL, SEFLG_SPEED | SEFLG_HELCTR,
  SEFLG_SPEED | SEFLG_BARYCTR, SEFLG_SPEED | SEFLG_TOPOCTR,
  SEFLG_SPEED | SEFLG_SIDEREAL, SEFLG_SPEED | SEFLG_J2000,
  SEFLG_SPEED | SEFLG_NONUT, SEFLG_SPEED | SEFLG_TRUEPOS,
  SEFLG_SPEED | SEFLG_NOABERR, SEFLG_SPEED | SEFLG_NOGDEFL,
  SEFLG_SPEED | SEFLG_ICRS, SEFLG_SPEED | SEFLG_RADIANS,
  SEFLG_SPEED | SEFLG_XYZ, SEFLG_SPEED | SEFLG_ASTROMETRIC,
  SEFLG_SPEED | SEFLG_EQUATORIAL | SEFLG_TOPOCTR,
  SEFLG_SPEED | SEFLG_SIDEREAL | SEFLG_EQUATORIAL,
  SEFLG_SPEED | SEFLG_JPLHOR_APPROX, SEFLG_SPEED3,
  SEFLG_SPEED | SEFLG_CENTER_BODY
};
static const double dates[6] = { 625307.5, 2378496.5, 2451545.0, 2460676.5, 2488069.5, 2816787.5 };
static void calc1(swe_ctx *ctx, int ut, int32 ipl, double t, int32 iflag, const char *pre)
{
  char s[200], serr[AS_MAXCH];
  double xx[6];
  long rc;
  *serr = '\0';
  memset(xx, 0, sizeof(xx));
  if (ut)
    rc = swe_ctx_calc_ut(ctx, t, ipl, iflag, xx, serr);
  else
    rc = swe_ctx_calc(ctx, t, ipl, iflag, xx, serr);
  snprintf(s, sizeof(s), "%s rc", pre);
  ut_i(s, rc);
  if (*serr != '\0') {
    char *sp = strstr(serr, " in PATH");
    if (sp != NULL)
      *sp = '\0';
    snprintf(s, sizeof(s), "%s serr", pre);
    ut_s(s, serr);
  }
  snprintf(s, sizeof(s), "%s xx", pre);
  ut_v(s, xx, 6);
}
void ut_group_calc(swe_ctx *ctx)
{
  int ib, ifl, id, m;
  char pre[200];
  swe_ctx_set_topo(ctx, 8.55, 47.38, 400);
  swe_ctx_set_sid_mode(ctx, SE_SIDM_LAHIRI, 0, 0);
  for (ib = 0; ib < 21; ib++) {
    for (ifl = 0; ifl < 21; ifl++) {
      for (id = 0; id < 6; id++) {
        snprintf(pre, sizeof(pre), "calc ipl=%d f=%d t=%.1f", bodies[ib], flags[ifl], dates[id]);
        calc1(ctx, 0, bodies[ib], dates[id], flags[ifl], pre);
      }
    }
    /* UT version at two dates */
    snprintf(pre, sizeof(pre), "calc_ut ipl=%d t=2451545.0", bodies[ib]);
    calc1(ctx, 1, bodies[ib], 2451545.0, SEFLG_SPEED, pre);
    snprintf(pre, sizeof(pre), "calc_ut ipl=%d t=2378496.5", bodies[ib]);
    calc1(ctx, 1, bodies[ib], 2378496.5, SEFLG_SPEED | SEFLG_TOPOCTR, pre);
  }
  /* nutation and obliquity (SE_ECL_NUT) */
  for (id = 0; id < UT_NDATES; id++) {
    snprintf(pre, sizeof(pre), "calc ecl_nut t=%.1f", ut_dates[id]);
    calc1(ctx, 0, SE_ECL_NUT, ut_dates[id], 0, pre);
  }
  /* sidereal modes with the projection bits, Sun and Moon */
  for (m = 0; m < 3; m++) {
    static const int32 bits[3] = { 0, SE_SIDBIT_ECL_T0, SE_SIDBIT_SSY_PLANE };
    swe_ctx_set_sid_mode(ctx, SE_SIDM_FAGAN_BRADLEY | bits[m], 0, 0);
    for (id = 0; id < 6; id++) {
      snprintf(pre, sizeof(pre), "calc sid bits=%d Sun t=%.1f", bits[m], dates[id]);
      calc1(ctx, 0, SE_SUN, dates[id], SEFLG_SPEED | SEFLG_SIDEREAL, pre);
      snprintf(pre, sizeof(pre), "calc sid bits=%d Moon t=%.1f", bits[m], dates[id]);
      calc1(ctx, 0, SE_MOON, dates[id], SEFLG_SPEED | SEFLG_SIDEREAL, pre);
    }
  }
  swe_ctx_set_sid_mode(ctx, SE_SIDM_FAGAN_BRADLEY, 0, 0);
}
void ut_group_derived(swe_ctx *ctx)
{
  int i, k, id, m;
  long rc;
  char s[200], serr[AS_MAXCH];
  double xx[6], dret[50], attr[20], xn[6], xd[6], xp[6], xa[6], daya, dmax, dmin, dtrue, te, xlon, xlat, jdc;
  static const double d3[3] = { 2378496.5, 2451545.0, 2460676.5 };
  static const int32 nodpl[9] = { SE_MOON, SE_MERCURY, SE_VENUS, SE_MARS, SE_JUPITER, SE_SATURN, SE_URANUS, SE_NEPTUNE, SE_PLUTO };
  static const int32 methods[4] = { SE_NODBIT_MEAN, SE_NODBIT_OSCU, SE_NODBIT_OSCU_BAR, SE_NODBIT_OSCU | SE_NODBIT_FOPOINT };
  static const int32 orbpl[10] = { SE_MERCURY, SE_VENUS, SE_EARTH, SE_MARS, SE_JUPITER, SE_SATURN, SE_NEPTUNE, SE_PLUTO, SE_CHIRON, SE_CERES };
  /* planet-centric positions */
  for (id = 0; id < 3; id++) {
    static const int32 pc[4][2] = { { SE_MARS, SE_VENUS }, { SE_JUPITER, SE_MARS }, { SE_SUN, SE_JUPITER }, { SE_MOON, SE_MARS } };
    for (i = 0; i < 4; i++) {
      for (k = 0; k < 2; k++) {
        int32 fl = SEFLG_SPEED | (k ? SEFLG_EQUATORIAL : 0);
        *serr = '\0';
        memset(xx, 0, sizeof(xx));
        rc = swe_ctx_calc_pctr(ctx, d3[id], pc[i][0], pc[i][1], fl, xx, serr);
        snprintf(s, sizeof(s), "pctr ipl=%d ctr=%d f=%d t=%.1f", pc[i][0], pc[i][1], fl, d3[id]);
        ut_i(s, rc);
        ut_v(s, xx, 6);
      }
    }
  }
  /* planet-centric with the sidereal variants (the code shared with
   * app_pos_rest() since 3.02) */
  {
    static const int32 sm[4] = { SE_SIDM_LAHIRI, SE_SIDM_LAHIRI | SE_SIDBIT_ECL_T0, SE_SIDM_LAHIRI | SE_SIDBIT_SSY_PLANE, SE_SIDM_TRUE_CITRA };
    static const int32 sf[4] = { SEFLG_SIDEREAL | SEFLG_SPEED, SEFLG_SIDEREAL | SEFLG_SPEED | SEFLG_EQUATORIAL, SEFLG_SIDEREAL | SEFLG_SPEED | SEFLG_RADIANS, SEFLG_SIDEREAL | SEFLG_SPEED | SEFLG_XYZ };
    for (m = 0; m < 4; m++) {
      swe_ctx_set_sid_mode(ctx, sm[m], 0, 0);
      for (k = 0; k < 4; k++) {
        *serr = '\0';
        memset(xx, 0, sizeof(xx));
        rc = swe_ctx_calc_pctr(ctx, 2451545.0, SE_JUPITER, SE_MARS, sf[k], xx, serr);
        snprintf(s, sizeof(s), "pctr sid mode=%d f=%d", sm[m], sf[k]);
        ut_i(s, rc);
        ut_v(s, xx, 6);
      }
    }
    swe_ctx_set_sid_mode(ctx, SE_SIDM_FAGAN_BRADLEY, 0, 0);
  }
  /* nodes and apsides */
  for (id = 0; id < 3; id++) {
    for (i = 0; i < 9; i++) {
      for (m = 0; m < 4; m++) {
        *serr = '\0';
        memset(xn, 0, sizeof(xn)); memset(xd, 0, sizeof(xd));
        memset(xp, 0, sizeof(xp)); memset(xa, 0, sizeof(xa));
        rc = swe_ctx_nod_aps_ut(ctx, d3[id], nodpl[i], SEFLG_SPEED, methods[m], xn, xd, xp, xa, serr);
        snprintf(s, sizeof(s), "nod_aps ipl=%d m=%d t=%.1f", nodpl[i], methods[m], d3[id]);
        ut_i(s, rc);
        ut_v(s, xn, 6); ut_v(s, xd, 6); ut_v(s, xp, 6); ut_v(s, xa, 6);
      }
    }
  }
  /* nodes and apsides with the flags of the common end (split in 3.02) */
  {
    static const int32 nfl[9] = { SEFLG_SPEED | SEFLG_TOPOCTR, SEFLG_SPEED | SEFLG_HELCTR, SEFLG_SPEED | SEFLG_BARYCTR, SEFLG_SPEED | SEFLG_J2000, SEFLG_SPEED | SEFLG_SIDEREAL, SEFLG_SPEED | SEFLG_EQUATORIAL, SEFLG_SPEED | SEFLG_XYZ, SEFLG_SPEED | SEFLG_RADIANS, SEFLG_SPEED | SEFLG_TRUEPOS | SEFLG_NONUT };
    static const int32 npl[6] = { SE_MOON, SE_MERCURY, SE_MARS, SE_JUPITER, SE_NEPTUNE, SE_EARTH };
    swe_ctx_set_topo(ctx, 8.55, 47.38, 400);
    swe_ctx_set_sid_mode(ctx, SE_SIDM_LAHIRI, 0, 0);
    for (i = 0; i < 6; i++) {
      for (m = 0; m < 4; m++) {
        for (k = 0; k < 9; k++) {
          *serr = '\0';
          memset(xn, 0, sizeof(xn)); memset(xd, 0, sizeof(xd));
          memset(xp, 0, sizeof(xp)); memset(xa, 0, sizeof(xa));
          rc = swe_ctx_nod_aps_ut(ctx, 2460676.5, npl[i], nfl[k], methods[m], xn, xd, xp, xa, serr);
          snprintf(s, sizeof(s), "nod_aps flags ipl=%d m=%d f=%d", npl[i], methods[m], nfl[k]);
          ut_i(s, rc);
          ut_v(s, xn, 6); ut_v(s, xd, 6); ut_v(s, xp, 6); ut_v(s, xa, 6);
        }
      }
    }
    swe_ctx_set_sid_mode(ctx, SE_SIDM_FAGAN_BRADLEY, 0, 0);
  }
  /* orbital elements and distances */
  for (id = 0; id < 3; id++) {
    for (i = 0; i < 10; i++) {
      *serr = '\0';
      memset(dret, 0, sizeof(dret));
      rc = swe_ctx_get_orbital_elements(ctx, d3[id], orbpl[i], 0, dret, serr);
      snprintf(s, sizeof(s), "orbel ipl=%d t=%.1f", orbpl[i], d3[id]);
      ut_i(s, rc);
      ut_v(s, dret, 17);
      dmax = dmin = dtrue = 0;
      rc = swe_ctx_orbit_max_min_true_distance(ctx, d3[id], orbpl[i], 0, &dmax, &dmin, &dtrue, serr);
      snprintf(s, sizeof(s), "orbdist ipl=%d t=%.1f", orbpl[i], d3[id]);
      ut_i(s, rc);
      ut_d(s, dmax); ut_d(s, dmin); ut_d(s, dtrue);
    }
  }
  /* all predefined ayanamsas */
  for (m = 0; m < SE_NSIDM_PREDEF; m++) {
    swe_ctx_set_sid_mode(ctx, m, 0, 0);
    for (id = 0; id < 3; id++) {
      for (k = 0; k < 2; k++) {
        *serr = '\0';
        daya = 0;
        rc = swe_ctx_get_ayanamsa_ex_ut(ctx, d3[id], k ? SEFLG_NONUT : 0, &daya, serr);
        snprintf(s, sizeof(s), "ayanamsa mode=%d nonut=%d t=%.1f", m, k, d3[id]);
        ut_i(s, rc);
        ut_d(s, daya);
      }
    }
  }
  swe_ctx_set_sid_mode(ctx, SE_SIDM_FAGAN_BRADLEY, 0, 0);
  /* phenomena */
  for (id = 0; id < 3; id++) {
    static const int32 phpl[12] = { SE_SUN, SE_MOON, SE_MERCURY, SE_VENUS, SE_MARS, SE_JUPITER, SE_SATURN, SE_URANUS, SE_NEPTUNE, SE_PLUTO, SE_CERES, SE_AST_OFFSET + 433 };
    for (i = 0; i < 12; i++) {
      *serr = '\0';
      memset(attr, 0, sizeof(attr));
      rc = swe_ctx_pheno_ut(ctx, d3[id], phpl[i], 0, attr, serr);
      snprintf(s, sizeof(s), "pheno ipl=%d t=%.1f", phpl[i], d3[id]);
      ut_i(s, rc);
      ut_v(s, attr, 6);
    }
  }
  /* Delta T, sidereal time, equation of time */
  for (id = 0; id < UT_NDATES; id++) {
    snprintf(s, sizeof(s), "deltat t=%.1f", ut_dates[id]);
    ut_d(s, swe_ctx_deltat_ex(ctx, ut_dates[id], SEFLG_SWIEPH, serr));
    snprintf(s, sizeof(s), "sidtime t=%.1f", ut_dates[id]);
    ut_d(s, swe_ctx_sidtime(ctx, ut_dates[id]));
    te = 0;
    rc = swe_ctx_time_equ(ctx, ut_dates[id], &te, serr);
    snprintf(s, sizeof(s), "time_equ t=%.1f", ut_dates[id]);
    ut_i(s, rc);
    ut_d(s, te);
  }
  /* crossings */
  for (i = 0; i < 4; i++) {
    snprintf(s, sizeof(s), "solcross x=%d", i * 90);
    ut_d(s, swe_ctx_solcross_ut(ctx, i * 90.0, 2451545.0, SEFLG_SWIEPH, serr));
    snprintf(s, sizeof(s), "mooncross x=%d", i * 90);
    ut_d(s, swe_ctx_mooncross_ut(ctx, i * 90.0, 2451545.0, SEFLG_SWIEPH, serr));
    jdc = 0;
    rc = swe_ctx_helio_cross_ut(ctx, SE_MARS, i * 90.0, 2451545.0, SEFLG_SWIEPH, i % 2 ? -1 : 1, &jdc, serr);
    snprintf(s, sizeof(s), "helio_cross Mars x=%d", i * 90);
    ut_i(s, rc);
    ut_d(s, jdc);
  }
  /* ET versions (since 3.02 the same core as the UT versions) */
  for (i = 0; i < 4; i++) {
    snprintf(s, sizeof(s), "solcross et x=%d", i * 90);
    ut_d(s, swe_ctx_solcross(ctx, i * 90.0, 2451545.0, SEFLG_SWIEPH, serr));
    snprintf(s, sizeof(s), "mooncross et x=%d", i * 90);
    ut_d(s, swe_ctx_mooncross(ctx, i * 90.0, 2451545.0, SEFLG_SWIEPH, serr));
    jdc = 0;
    rc = swe_ctx_helio_cross(ctx, SE_MARS, i * 90.0, 2451545.0, SEFLG_SWIEPH, i % 2 ? -1 : 1, &jdc, serr);
    snprintf(s, sizeof(s), "helio_cross et Mars x=%d", i * 90);
    ut_i(s, rc);
    ut_d(s, jdc);
  }
  xlon = xlat = 0;
  ut_d("mooncross_node et", swe_ctx_mooncross_node(ctx, 2451545.0, SEFLG_SWIEPH, &xlon, &xlat, serr));
  ut_d("mooncross_node et lon", xlon);
  ut_d("mooncross_node et lat", xlat);
  xlon = xlat = 0;
  ut_d("mooncross_node", swe_ctx_mooncross_node_ut(ctx, 2451545.0, SEFLG_SWIEPH, &xlon, &xlat, serr));
  ut_d("mooncross_node lon", xlon);
  ut_d("mooncross_node lat", xlat);
  // unknown nutation model number: default model (until 3.01 the nutation was
  // left unset: swe_calc() without nutation, swe_sidtime() and swe_houses()
  // with an uninitialised value)
  for (m = 0; m < 2; m++) {
    swe_ctx *c2 = swe_ctx_new();
    double cusp[13], ascmc[10];
    swe_ctx_set_ephe_path(c2, NULL);
    if (m == 1)
      swe_ctx_set_astro_models(c2, "0,0,0,9", 0);
    snprintf(s, sizeof(s), "nutation model %s", m == 0 ? "default" : "9");
    *serr = '\0';
    rc = swe_ctx_calc(c2, 2461041.5, SE_MARS, SEFLG_SWIEPH, xx, serr);
    ut_i(s, rc);
    ut_v(s, xx, 3);
    ut_d(s, swe_ctx_sidtime(c2, 2461041.5));
    swe_ctx_houses_ex(c2, 2461041.5, 0, 47.38, 8.55, 'P', cusp, ascmc);
    ut_v(s, ascmc, 2);
    swe_ctx_free(c2);
  }
}
