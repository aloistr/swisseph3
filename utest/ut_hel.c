/* ut_hel.c - unit tests: heliacal events, swe_heliacal_ut() (Claude,
 * 14-dec-2026). The first cases are the evening lasts of Mercury reported
 * on the mailing list on 14-dec-2026: until 3.01.00 find_conjunct_sun()
 * ended up to weeks away from the inferior conjunction, and the events were
 * days to weeks too early or were missed (3 Sep instead of 20 Sep 2015, 8
 * Jan 1963 instead of 26 Sep 1962). Then one search per body and event type. */
#include "utest.h"
struct hel_case {
  const char *obj;
  int year, month, day;
  double lon, lat, alt;
  int32 ev;
};
static const struct hel_case hc[] = {
  // reported cases: Sao Paulo and Mumbai, evening last of Mercury
  { "Mercury", 2015, 9, 1, -46.633, -23.55, 760, SE_EVENING_LAST },   // 20 Sep 2015
  { "Mercury", 1962, 9, 13, -46.633, -23.55, 760, SE_EVENING_LAST },  // 26 Sep 1962
  { "Mercury", 1962, 5, 20, -46.633, -23.55, 760, SE_EVENING_LAST },  // 26 Sep 1962
  { "Mercury", 1995, 9, 1, -46.633, -23.55, 760, SE_EVENING_LAST },   // 24 Sep 1995
  { "Mercury", 2023, 1, 1, -46.633, -23.55, 760, SE_EVENING_LAST },   // 26 Aug 2023
  { "Mercury", 1962, 6, 18, 72.878, 19.076, 10, SE_EVENING_LAST },    // 19 Sep 1962
  { "Mercury", 2015, 9, 1, 72.878, 19.076, 10, SE_EVENING_LAST },     // 12 Sep 2015
  // one search per body and event type
  { "Mercury", 2026, 1, 1, 8.55, 30.0, 0, SE_MORNING_FIRST },
  { "Mercury", 2026, 1, 1, 8.55, 30.0, 0, SE_EVENING_FIRST },
  { "Mercury", 2026, 1, 1, 8.55, 30.0, 0, SE_MORNING_LAST },
  { "Venus", 2026, 1, 1, 8.55, 47.38, 400, SE_MORNING_FIRST },
  { "Venus", 2026, 1, 1, 8.55, 47.38, 400, SE_EVENING_LAST },
  { "Venus", 2026, 1, 1, 8.55, 47.38, 400, SE_EVENING_FIRST },
  { "Venus", 2026, 1, 1, 8.55, 47.38, 400, SE_MORNING_LAST },
  { "Mars", 2026, 1, 1, 8.55, 47.38, 400, SE_MORNING_FIRST },
  { "Mars", 2026, 1, 1, 8.55, 47.38, 400, SE_EVENING_LAST },
  { "Jupiter", 2026, 1, 1, -46.633, -23.55, 760, SE_MORNING_FIRST },
  { "Jupiter", 2026, 1, 1, -46.633, -23.55, 760, SE_EVENING_LAST },
  { "Saturn", 2026, 1, 1, 72.878, 19.076, 10, SE_MORNING_FIRST },
  { "Saturn", 2026, 1, 1, 72.878, 19.076, 10, SE_EVENING_LAST },
  { "Moon", 2026, 1, 1, 8.55, 47.38, 400, SE_EVENING_FIRST },
  { "Moon", 2026, 1, 1, 8.55, 47.38, 400, SE_MORNING_LAST },
  { "Sirius", 2026, 1, 1, 31.2, 30.0, 20, SE_MORNING_FIRST },
  { "Sirius", 2026, 1, 1, 31.2, 30.0, 20, SE_EVENING_LAST },
};

void ut_group_heliacal(swe_ctx *ctx)
{
  double geopos[3], datm[4], dobs[6], dret[50], tjd;
  char s[200], serr[AS_MAXCH], obj[AS_MAXCH];
  long rc;
  int i;
  for (i = 0; i < (int) (sizeof(hc) / sizeof(hc[0])); i++) {
    geopos[0] = hc[i].lon; geopos[1] = hc[i].lat; geopos[2] = hc[i].alt;
    memset(datm, 0, sizeof(datm));
    memset(dobs, 0, sizeof(dobs));
    memset(dret, 0, sizeof(dret));
    memset(serr, 0, sizeof(serr));
    strcpy(obj, hc[i].obj);
    tjd = swe_julday(hc[i].year, hc[i].month, hc[i].day, 0.0, SE_GREG_CAL);
    rc = swe_ctx_heliacal_ut(ctx, tjd, geopos, datm, dobs, obj, hc[i].ev, SEFLG_SWIEPH, dret, serr);
    snprintf(s, sizeof(s), "heliacal %s %04d-%02d-%02d lat %.2f ev %d", hc[i].obj, hc[i].year, hc[i].month, hc[i].day, hc[i].lat, (int) hc[i].ev);
    ut_i(s, rc);
    ut_v(s, dret, 3);
    // the error string must be empty after success (two buffers were read
    // uninitialised on the Moon path until 3.01.00)
    ut_s(s, serr);
  }
  // arcus visionis method PTO with a star that is circumpolar at the place:
  // until 3.01 the search went back in time without end
  geopos[0] = 8.55; geopos[1] = 47.38; geopos[2] = 400;
  memset(datm, 0, sizeof(datm));
  memset(dobs, 0, sizeof(dobs));
  memset(dret, 0, sizeof(dret));
  memset(serr, 0, sizeof(serr));
  strcpy(obj, "Capella");
  rc = swe_ctx_heliacal_ut(ctx, 2461041.5, geopos, datm, dobs, obj, SE_HELIACAL_RISING, SEFLG_SWIEPH | SE_HELFLAG_AVKIND_PTO, dret, serr);
  ut_i("heliacal Capella PTO circumpolar", rc);
  ut_s("heliacal Capella PTO circumpolar", serr);
  // the caller's datm[] and dobs[] stay unchanged (until 3.01 the defaults
  // were written into them, and a reused array kept the atmosphere of
  // the previous place: Venus at Sao Paulo after Zurich 2 days late)
  memset(datm, 0, sizeof(datm));
  memset(dobs, 0, sizeof(dobs));
  strcpy(obj, "venus");
  geopos[0] = 8.55; geopos[1] = 47.38; geopos[2] = 400;
  rc = swe_ctx_heliacal_ut(ctx, 2433282.5, geopos, datm, dobs, obj, SE_EVENING_FIRST, SEFLG_SWIEPH, dret, serr);
  ut_v("heliacal datm after call", datm, 4);
  ut_v("heliacal dobs after call", dobs, 6);
  geopos[0] = -46.633; geopos[1] = -23.55; geopos[2] = 760;
  rc = swe_ctx_heliacal_ut(ctx, 2433482.5, geopos, datm, dobs, obj, SE_EVENING_FIRST, SEFLG_SWIEPH, dret, serr);
  ut_i("heliacal Venus Sao Paulo reused arrays rc", rc);
  ut_d("heliacal Venus Sao Paulo reused arrays t", dret[0]);
  geopos[0] = 8.55; geopos[1] = 47.38; geopos[2] = 400;
  // method PTO, event found: until 3.01 the return value was a flag value
  // (36434) instead of OK
  memset(dret, 0, sizeof(dret));
  memset(serr, 0, sizeof(serr));
  strcpy(obj, "venus");
  rc = swe_ctx_heliacal_ut(ctx, 2461041.5, geopos, datm, dobs, obj, SE_HELIACAL_RISING, SEFLG_SWIEPH | SE_HELFLAG_AVKIND_PTO, dret, serr);
  ut_i("heliacal Venus PTO rc", rc);
  ut_d("heliacal Venus PTO t", dret[0]);
}
