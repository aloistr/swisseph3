#include "setest.h"
#include <math.h>

// Tolerances per kind of quantity, in the units of the compared values.
// Decided 2026-11-22 (Alois, setest maintainer); see setest.md.
// Numerical noise between builds with gcc -g, gcc -O2 and clang -O2 was below 1e-13 (x86_64).
#define TOL_ANGLE_DEG  3e-8                   // 0.1 mas; compressed files: 1 mas (swisseph.md)
#define TOL_ANGLE_RAD  (TOL_ANGLE_DEG * M_PI / 180.0)
#define TOL_SEARCH_DEG (1.0 / 3600000.0)      // 1 mas, documented precision of the crossing functions
#define TOL_DIST_AU    1e-10                  // 15 m
#define TOL_KM         0.015                  // 15 m
#define TOL_SPEED      1e-9                   // per day (degrees, radians or AU), as before
#define TOL_TIME_DAY   1e-8                   // about 1 ms; the Moon moves about 0.5 mas in 1 ms
#define TOL_TIME_HOUR  (TOL_TIME_DAY * 24.0)
#define TOL_TIME_YEAR  (TOL_TIME_DAY / 365.25)
#define TOL_TIME_SEC   1e-4                   // seconds of a clock time (suite 12)
#define TOL_EXACT      1e-12                  // pure arithmetic (suite 14)
#define TOL_DIMLESS    1e-7                   // magnitudes, fractions, eccentricity, saros numbers
#define TOL_HOUSEPOS   1e-9                   // house or sector position; 0.1 mas for a house of 30 degrees
#define TOL_RELATIVE   1e-14                  // lower limit relative to the expected value, for large values
// suite 18 (2026-11-26): invariants of swe_calc(); measured maxima in setest.md
#define TOL_INV_DEG    1e-10                  // 0.36 microarcsec; angles or degrees per day from two flag sets (max 1.1e-13)
#define TOL_INV_AU     1e-13                  // 1.5 cm; AU or AU per day from two flag sets (max 2.6e-14)
#define TOL_INV_EXACT  1e-12                  // conversions without approximation (radians, obliquity sum)
// speed vs 4-point derivative (1/256 day, exact steps); apparent positions: SE neglects small terms (setest.md, suite 18)
#define TOL_NUMSPD_DEG      2e-4              // degrees per day, apparent (max 1.6e-4, Mercury heliocentric)
#define TOL_NUMSPD_DEG_TRUE 5e-5              // degrees per day, SEFLG_TRUEPOS (max: latitude 1.3e-5, nutation)
#define TOL_NUMSPD_REL      5e-6              // distance speed / distance, per day, apparent (measured max 1.9e-6)
#define TOL_NUMSPD_REL_TRUE 1e-6              // the same, SEFLG_TRUEPOS (measured max 1.3e-8)
// suite 19 (2026-11-26): rise and transit residuals as time, seconds (measured: Moon rise 0.43 with the
// fast method at latitude 60, all transits 0.00002 since the fix of calc_mer_trans(); others 0.007)
#define TOL_EVENT_SEC       0.02
#define TOL_EVENT_SEC_MOON  1.5
#define TOL_TRANSIT_SEC     1e-3              // transits vs the true meridian transit (measured 2.0e-5 since the fix of calc_mer_trans(), 26-nov; tightened 27-nov)
#define TOL_HOUSEPOS_INV    1e-7              // house position of a cusp (measured 4.5e-8, Gauquelin)
// suite 20 (2026-11-26)
#define TOL_INV_DEG_N0      1e-8              // true anomaly from the eccentric anomaly (measured 7.5e-10)
#define TOL_LE_SEC          0.5               // lunar eclipse maximum vs least distance Moon - antisolar point (measured 0.2 s; 5.7 s before the fix of 26-nov-2026)
// suite 21 (2026-11-26): maxima of solar eclipses and occultations, seconds
#define TOL_GLOB_MAX_SEC    0.05              // global maximum vs shadow axis closest to the Earth's centre (measured 0.0116 s, tightened 27-nov;
                                              // up to 6.1 s before the fix of 27-nov-2026, setest.md)
#define TOL_LOC_MAX_SEC     0.1               // local visible maximum vs least topocentric distance (measured 0.032 s with moon_lt_rounding, before 0.15 s;
                                              // occultations up to 1.1 s before the fix of 27-nov-2026)
// suite 22 (2026-11-27): speeds vs 4-point derivative (h = 1/4096 day), frames
#define TOL_HOUSE_SPEED     5e-4              // deg/day, house cusps and ascmc (h = 1/4096 day)
#define TOL_HOUSE_SPEED_I   0.5               // deg/day, Sunshine cusps (measured 0.33 at latitude 60, setest.md)
#define TOL_NODE_SPEED_LON  5e-4              // deg/day, nodes and osculating apsides (measured 2.5e-4)
#define TOL_NODE_SPEED_LAT  5e-5              // deg/day (measured 1.8e-5: nutation, as in suite 18)
#define TOL_NODE_SPEED_REL  5e-6              // distance speed / distance, 1/day (measured 1.8e-6)
#define TOL_NODE_LAT        1e-10             // deg, heliocentric osculating node, geometric, in the ecliptic of date (measured 1e-14)
#define TOL_GQ_SECTOR       1e-4              // Gauquelin sector (measured 2.3e-5; 1e-4 sector = 0.3 s)
#define TOL_PCTR_NUT        5e-7              // deg, swe_calc_pctr(Earth) with nutation or apparent (measured 2.7e-7)
#define TOL_PCTR_DIST       1e-13             // distance ratio - 1
// suite 23 (2026-11-27): contacts, seconds
#define TOL_LC_SEC          2.0               // lunar eclipse contacts vs swe_lun_eclipse_how() (measured 1.5 s, short totality 2003-11-09)
#define TOL_CT_SEC          5e-3              // local contacts, geometric with the radii of swecl.c (measured 0.00123 s; 0.05 until 27-nov)
#define TOL_CT_SEC_STAR     0.05              // the same for occultations of stars (measured 0.0106 s since 20220d9; 0.067 before, 0.1 until 27-nov)
// suite 24 (2026-11-27): fixed stars, asteroid numbers, refraction
#define TOL_STAR_SPEED      2e-7              // deg/day, star speeds vs derivative (measured 5.8e-8 since frame_speeds 27-nov; before 6.1e-6, nutation)
#define TOL_STAR_RDOT       1e-7              // AU/day, 24.8 star distance speed vs derivative of the distance, h 0.5 day (measured 2.7e-8; until 8d76f00 1.2e-2)
#define TOL_STAR_RDOT_EQ    1e-10             // AU/day, 24.8 the same with other flags, swe_fixstar2() (measured 1.7e-11 topocentric with SEFLG_ICRS, else 1.3e-14; until 8d76f00 1.3e-2)
#define TOL_AST_FILES       2e-5              // deg, Chiron from sepl and from the asteroid file (measured 7.2e-6, 1800)
#define TOL_AST_FILES_PHOLUS 1e-2             // deg, Pholus from sepl and from ast5/se05145.se1 of 16-dec-2026 (measured 4.97e-3, 1800; 3.6e-5 - 4.5e-5, 2000 - 2025)
#define TOL_REFR_EXT        1e-5              // deg, swe_refrac_extended() round trip (measured 4.8e-7)
#define TOL_REFR_TRIP       3e-3              // deg, swe_refrac() round trip (measured 1.7e-3 = 6 arcsec)
#define TOL_REFR_NEG        6e-4              // deg, negative refraction of swe_refrac() near the zenith (measured 4.1e-4)
#define TOL_REFR_VS_EXT     5e-3              // deg, swe_refrac() vs swe_refrac_extended() at sea level (measured 2.2e-3)
// suite 25 (2026-11-27): observer, house angles, user ayanamsa
#define TOL_OBS_M           0.01              // m, observer vector: length and body independence (measured 0.4 mm)
#define TOL_OBS_DIR_ARCSEC  0.02              // arcsec, observer direction (measured 0.0053 since aacc132, 6865952; before 8.3: nutation)
#define TOL_OBS_HZ_M        0.006             // m, observer vs Horizons sites (25.4, WGS84 since 27-nov-2026: measured 4.5 mm)
#define TOL_AZEL_ARCSEC     0.0001            // arcsec, recorded azimuth/altitude vs Horizons (25.5)
#define TOL_AZEL_HOR        0.05              // arcsec, 25.5 with IERS UT1 and polar motion vs Horizons (measured 0.029 since aacc132)
// suite 26.4 (2026-11-27): swe_calc_pctr() vs Horizons
#define TOL_PCTR_JPL_MAS    0.05              // mas, with DE441 (measured 0.033)
#define TOL_PCTR_SE_MAS     0.001             // mas, recorded, compressed files (up to 0.59)
// suite 24.5 (2026-11-27): the IAU SOFA test star
#define TOL_STAR_SOFA_MAS   0.001             // mas, recorded SE - SOFA (Roemer effect not applied by SE, 0.032 mas)
#define TOL_STAR_ROEMER_MAS 0.005             // mas, SE + Roemer term vs SOFA (measured 0.0024; SOFA Earth: 0.005, atci13.c Note 4)
#define TOL_BUILTIN_MAS     1e-6              // mas, built-in star = star file record (identical data)
#define TOL_DUP_DEG         1e-9              // deg, RA/Dec of the record found for a name with several records
// suite 31.3 (2026-11-27): precession corrections of the ayanamshas
#define TOL_AYA_CORR_DOC    0.0001            // arcsec, vs the table of 10g_precession.md (measured 0.00005)
#define TOL_AYA_CORR_UNDOC  1e-6              // arcsec, recorded: mode 46, not in the table
#define TOL_ASC_FORMULA     1e-8              // deg, ascendant vs formula (2e-10 near the polar circle at ARMC 270, singular point)
// suite 29 (2026-11-27): topocentric Moon speeds vs derivative (measured 1.2e-3 deg/day, 5.6e-4, 1.8e-5 per day; setest.md)
#define TOL_TOPOMOON_LON    1e-6              // deg/day, topocentric Moon apparent (measured 1.9e-7 with moon_lt_rounding; 2.07e-4 before)
#define TOL_TOPOMOON_LAT    1e-6              // deg/day (measured 1.2e-7 with moon_lt_rounding; 5.0e-5 before)
#define TOL_TOPOMOON_REL    1e-7              // distance speed / distance (measured 1.1e-8 with moon_lt_rounding; 6.2e-6 before)
#define TOL_TOPOMOON_DAY    1e-6              // deg/day, 29.2 maximum over a day, checked (measured 3.3e-7 with moon_lt_rounding; 1.7e-3 before)
// suite 49 (2026-11-27): apparent speeds vs JPL Horizons (arcsec/hour, setest.md)
#define TOL_RATE_SUN        2e-4              // Sun vs Horizons quantity 46 (measured 4.8e-5)
#define TOL_RATE_DERIV      3e-4              // Sun, planets vs the derivative of Horizons' positions (measured 7e-5)
#define TOL_RATE_DERIV_MOON 0.003             // topocentric Moon vs the derivative of Horizons' positions, 49.3 (measured 1.04e-3 with moon_lt_rounding + moon_lt_speed; geocentric 2.6e-5, now under TOL_RATE_DERIV; 5.6e-3 before)
#define TOL_RATE_REC        1e-4              // recorded: Moon, planets vs quantity 46 (up to 0.15); Horizons' rate vs its positions; 49.3, 49.4
#define TOL_TOPO_POS_PM     1.0               // mas, 49.4 topocentric Moon vs Horizons, site with polar motion (measured 0.70)
#define TOL_TOPO_SPEED      0.005             // arcsec/hour, 49.3 topocentric Moon speed vs the derivative of Horizons (measured 0.0022 with moon_lt_rounding; 0.21 before)
#define TOL_TDB_POS         0.05              // mas, 49.5 Moon (de441.eph) at TDB vs Horizons (measured 0.0155 with moon_lt_rounding; 0.24 before)
#define TOL_TDB_PLAN        0.01              // mas, 49.6 Sun and planets (de441.eph) at TDB vs Horizons (measured 0.0058)
// suite 33 (2026-11-27): Delta T
#define TOL_DT_JUMP         1.1e-3            // s, value jump at a knot or transition (measured 1.0003e-3: coefficients with 3 decimals)
#define TOL_DT_SLOPE_KNOT   1e-5              // s/day, change of the daily step at a spline knot (measured 5.2e-6)
#define TOL_DT_SLOPE_TRANS  2.1e-3            // s/day, the same at a transition (measured 2.05e-3 at 2500)
#define TOL_DT_TIDAL        1e-9              // s, tidal correction vs formula (measured 6.8e-12)
#define TOL_DT_HOR          2e-3              // s, Delta T (TT - UT) vs Horizons TDB - UT (measured 7.7e-4; TDB - TT up to 1.7e-3)
#define TOL_DT_IERS         4e-3              // s, Delta T vs IERS C04 TT - UT1 at Jan 1 1973 - 2025 (measured 3.5e-3, 1977)
#define TOL_LEAP_S          1e-4              // s, 12.5 TT - UTC vs IERS leap seconds (measured 2e-5: resolution of a JD)
#define TOL_DT_IERS_SEASON  0.035             // s, same at the quarters of 2024 (annual table; measured 0.028, with patch 13 0.031)
#define TOL_DT_IERS_REC     1e-4              // s, recorded values from 2025-04-01 on (table predictions; 2023.0 checked since 46c02fe)
// suite 34 (2026-11-27): sidereal time
#define TOL_SIDT_JUMP       1e-4              // s of time, jump at 1850 and 2050 (measured 3.4e-5 since d3e75d9; before 0.125 s at 2050)
#define TOL_SIDT_MEAN_APP   1e-6              // s, jump of mean vs apparent sidereal time
#define TOL_SIDT_DT         5e-5              // s, change for Delta T + 100 s vs expected (measured 2.2e-5, IERS expression: precession and nutation at TT)
// suite 36 (2026-11-27): interpolated nutation (code comment: about 3 mas)
#define TOL_NUTI_PSI        3.5               // mas, dpsi interpolated - exact (measured 2.95)
#define TOL_NUTI_EPS        1.5               // mas, deps (measured 1.27)
#define TOL_NUTI_SPD        16.0              // mas/day, Moon speed (measured 13.6)
#define TOL_NUTI_HIST       6.0               // mas, dpsi after a call 0.9 day earlier vs later
#define TOL_NUTI_RESET      1e-10             // deg, Moon after switching interpolation off vs exact (equal since 52ddb26; before 4.0e-7)
// suite 37 (2026-11-27): stale cached results, mas (tested patch cache_invalidation.diff: 0)
#define TOL_STALE_MODELS    1e-9              // swe_set_astro_models(), same date (exact since ea9c432; before 95.6, Sun 1600, SE1.00)
#define TOL_STALE_J2000     1e-9              // swe_set_astro_models(), SEFLG_J2000 at another date (exact since ea9c432; before 35.9)
#define TOL_STALE_JPLHOR    1e-9              // SEFLG_JPLHOR_APPROX toggled at the same date (exact since ea9c432; before 54.3)
// suite 38 (2026-11-27): jumps at the file boundaries, mas (0 between files of one build run)
#define TOL_FJUMP_PLANET    1.0               // planets and Sun (measured 0.705 Pluto, -12600)
#define TOL_FJUMP_MOON      0.3               // Moon (measured 0.200, -12600)
#define TOL_FJUMP_AST       2.5               // Chiron, Pholus, Ceres - Vesta (measured 2.239 Pallas, -4200)
// suite 41 (2026-11-27): eclipse geography (tested patch eclipse_where_position.diff: 3.1 km, 0.17 arcsec)
#define TOL_ECL_NASA_KM     5.0               // km, swe_sol_eclipse_where() vs NASA central line (measured 3.09 (2024; 2017 0.16) since c2a6016; before 45.2)
#define TOL_ECL_ELONG       0.1               // arcsec, elongation at the where-point along the central line (measured 0.048 since c2a6016, aacc132; before 4.33)
#define TOL_ECL_CLINE_S     0.5               // s, central line begin/end vs exact tangency (measured 0.18 since c2a6016; before 12.95, 1860)
#define TOL_ECL_CONTACT_S   10.0              // s, P1/P4 vs brute force (measured 6.2 since c2a6016: shadow cone in the scaled frame; before 15.8)
#define TOL_ECL_UMBRA_S     0.5               // s, U1/U4 vs brute force (measured 0.35 since c2a6016; before 6.79)
#define TOL_SAROS_TD_S      1.0               // s, greatest eclipse vs NASA Saros table (whole seconds; measured 0.4)
#define TOL_SAROS_PLACE     0.06              // deg, place of greatest eclipse (NASA 0.1 deg; measured 0.05)
#define TOL_SAROS_DUR_S     1.0               // s, central duration (NASA whole seconds)
#define TOL_SAROS_MAG       0.0002            // magnitude attr[8] (ratio with the umbra radius since 28-nov-2026; before 0.0009: NASA = ratio * 0.99916)
// suite 42 (2026-11-27): magnitudes vs Horizons (code comments in swe_pheno())
#define TOL_PHASE_DEG       1e-3              // deg, phase angle (measured 1e-4)
#define TOL_MAG_EXACT       0.002             // Mercury, Venus, Jupiter, Neptune (measured 0.001)
#define TOL_MAG_MARS        0.1               // code comment (measured 0.051)
#define TOL_MAG_SATURN      0.04              // code comment 0.02 (measured 0.034, 2025-05; saturn_ring_tilt.diff: 0.009)
#define TOL_MAG_URANUS      0.03              // code comment (measured 0.026)
#define TOL_MAG_PLUTO       0.07              // no phase term (measured 0.066 at phase 1.6 deg)
#define TOL_ILLUM_PERCENT   0.01              // illuminated fraction in % (measured 0.0043)
#define TOL_ELONG_DEG       1e-4              // elongation (measured 6e-5)
#define TOL_DIAM_REL        0.04              // mean vs equatorial diameter (measured -0.0338, Saturn)
#define TOL_MAG_MOON        0.005             // Moon, phase angle below 147.1 deg (measured 0.002)
// suite 43 (2026-11-27): swe_rise_trans fast method (option patch rise_fast_limits_OPTION.diff: 0.46 s)
#define TOL_FAST_SLOW_S     15.0              // s, fast vs slow method (measured 13.3, Sun 65; 13.0 Moon 60)
#define TOL_GRAZING_S       0.05              // s, slow method vs brute force at grazing sunsets (measured 0.007)
// suite 44 (2026-11-27): lunar node and apogee vs Horizons vectors (frame bias not applied)
#define TOL_LUNAR_POINTS    0.5               // arcsec (measured node 0.24, apogee 0.08)
// suite 45 (2026-11-27): eclipse attributes vs disc geometry
#define TOL_MAG_GEOMETRY    1e-9              // magnitude (measured 3e-16)
#define TOL_DUR23           0.01              // s, 23.5 recorded duration of totality near the annular/total transition (plausible since 20220d9)
#define TOL_LUNRISE_S       0.01              // s, 23.7 tret[8], tret[9] = lower limb rising, setting (measured 0)
#define TOL_LUN_TD_S        1.0               // s, lunar eclipse greatest vs NASA, 1800 - 2200 (measured 0.4)
#define TOL_LUN_TD_FAR_S    15.0              // s, same before 1800, after 2200 (measured 12.2 in 2942)
#define TOL_LUN_GAMMA       0.0003            // Earth radii, gamma vs NASA (measured 0.0001)
#define TOL_LUN_MAG         0.001             // umbral, penumbral magnitude vs NASA (measured 0.0006)
#define TOL_LUN_DUR_MIN     0.35              // min, durations vs NASA (0.1 min; measured 0.27, partial 2563)
#define TOL_STATE_RESET     1e-9              // 28.4, 28.5: no effect after the setting is reset (exactly 0 since e2af43c, 87e4ca0; before 72.1 arcsec, 444 s)
#define TOL_NODAPS_HOR      0.2               // arcsec, 46.2 osculating perihelion (SEFLG_J2000) vs Horizons (measured 0.139 since ad954ca, c0849b4; before 13.9)
#define TOL_NODAPS_ELEM     0.03              // arcsec, 46.3 perihelion vs swe_get_orbital_elements(), 1000 - 3000 (measured 0.013; before 466)
#define TOL_NODAPS_NUT      1e-6              // arcsec, 46.3/46.4 SEFLG_J2000 or SEFLG_SIDEREAL without nutation (measured 0 and 3.1e-8; before 17.4)
#define TOL_NODAPS_Q        1e-7              // perihelion distance vs Horizons, relative (measured 4e-8)
#define TOL_NODAPS_FLAGS    1e-5              // arcsec, swe_nod_aps() output flags consistent (measured 9.8e-7, rounding)
#define TOL_EW_MAX_S        0.15              // s, 41.7 maximum vs EclipseWise (0.1 s; measured 0.01)
#define TOL_EW_PLACE_KM     0.1               // km, place of greatest eclipse vs EclipseWise (measured 0.04 since c2a6016; before 0.8)
#define TOL_EW_SUN_DEG      0.06              // deg, Sun altitude, azimuth (0.1 deg; measured 0.03)
#define TOL_EW_DUR_S        0.2               // s, central duration (measured 0.10)
#define TOL_EW_U_S          0.25              // s, U1, U4 (measured -0.04, -0.16 since 28-nov-2026: umbra k = 0.2722810; before -1.56, +1.36)
#define TOL_MOON_VEC_KM     0.1               // km, moon relative to the system barycentre vs Horizons (measured 0.049)
#define TOL_MOON_NEP_KM     0.01              // km, recorded Triton, Nereid, Proteus (finding, up to 365 km)
#define TOL_MOON_Q1_MAS     1.0               // mas, astrometric, Mars, Jupiter, Saturn, Pluto systems (measured 0.57)
#define TOL_MOON_URNEP_MAS  0.01              // mas, recorded Uranus, Neptune systems (Horizons barycentres)
// suite 13.7 (2026-11-27): IAU SOFA reference values (nutation, obliquity, sidereal time)
#define TOL_SOFA_MAS        0.001             // mas, agreeing models (measured max 0.0002)
#define TOL_SOFA_CONV_MAS   0.001             // mas, recorded differences of convention (setest.md, 13.7)
#define TOL_SOFA_MAT_MAS    0.01              // mas, SOFA matrices, 7 bodies (measured max 0.0045, Pnm00a; IAU 2006 0.0010)
#define TOL_CAT_SOL_TD_S    1.0               // s, solar greatest eclipse vs NASA catalog 2001 - 2100 (whole seconds; measured 0.55)
#define TOL_CAT_SOL_GAMMA   0.0002            // Earth radii (measured 0.00006)
#define TOL_CAT_SOL_PLACE_DEG 0.75            // deg, place of greatest eclipse (NASA whole degrees; measured 0.514 since c2a6016; before 0.96)
#define TOL_CAT_SOL_DUR_S   1.0               // s, central duration (NASA whole seconds; measured 0.72 since c2a6016; before 1.64)
#define TOL_CAT_SOL_MAG     0.0002            // attr[8] (measured partial 0.00011, central 0.00008 since 28-nov-2026, nasa_magnitude(); before 0.0004, 0.0009)
#define TOL_CAT_SOL_MAG_NC  0.0006            // attr[0], non-central total or annular (measured 0.00049; NASA uses the umbra radius too)
#define TOL_CAT_NC_MAG8     0.0002            // attr[8] - NASA, non-central (measured 0.00005 since 28-nov-2026; before up to 0.032, finding)
#define TOL_CAT_LUN_TD_S    1.2               // s, umbral lunar eclipses (measured 1.00)
#define TOL_CAT_LUN_TD_PEN_S 2.5              // s, penumbral lunar eclipses (measured 2.32)
#define TOL_CAT_LUN_GAMMA   0.0002            // Earth radii (measured 0.00012)
#define TOL_CAT_LUN_MAG     0.001             // penumbral, umbral magnitude (measured 0.0008)
#define TOL_CAT_LUN_DUR_MIN 0.35              // min, durations with margin > 0.05 (measured 0.28)
// suite 46 (2026-11-27): orbital elements vs Horizons (frame-independent quantities)
#define TOL_ORBEL_REL       2e-7              // a relative, e (measured 3.6e-8)
#define TOL_ORBEL_MEANLON   0.05              // arcsec, mean longitude (measured 0.009)
// suite 35 (2026-11-27): precession blend, speeds in the ecliptic of date
#define TOL_PREC_JUMP       1e-10             // deg, precession in longitude across a blend boundary (measured 1.1e-12)
#define TOL_PREC_LATJUMP    1e-8              // deg, Sun latitude of date across a blend boundary (measured 1.4e-9)
#define TOL_PREC_OBLKINK    5e-9              // deg/day, change of the obliquity rate at a blend boundary (measured 3.2e-9: linear blend)
#define TOL_PREC_SPD_LON    2e-10             // deg/day, longitude speed of date vs derivative (measured 5.4e-11 since 175780b; before 4.1e-8)
#define TOL_PREC_SPD_LAT    2e-10             // deg/day, latitude speed of date (measured 6.9e-11 since 175780b; before 4.2e-7)
#define TOL_PREC_SPD_J2000  1e-10             // deg/day, the same in the J2000 frame (measured 5.4e-11)
#define TOL_XYZ_SPD_AU      1e-9              // AU/day, cartesian speeds of date vs derivative (measured 2.9e-10 since 175780b; before 6.9e-6, Pluto)

typedef enum {
  Q_UNKNOWN,
  Q_ANGLE,        // degrees, or radians with SEFLG_RADIANS
  Q_ANGLE_DEG,    // always degrees
  Q_SEARCH,       // self-check of a search function against its target position, degrees
  Q_DIST,         // AU
  Q_KM,
  Q_SPEED,        // per day
  Q_TIME_DAY,     // Julian day or days
  Q_TIME_HOUR,
  Q_TIME_YEAR,
  Q_TIME_SEC,
  Q_EXACT,
  Q_DIMLESS,
  Q_HOUSEPOS,
  Q_INV_DEG,
  Q_INV_AU,
  Q_INV_EXACT,
  Q_NUMSPD_DEG,
  Q_NUMSPD_REL,
  Q_EVENT_SEC,
  Q_EVENT_SEC_MOON,
  Q_HOUSEPOS_INV,
  Q_INV_DEG_N0,
  Q_LE_SEC,
  Q_GLOB_MAX_SEC,
  Q_LOC_MAX_SEC,
  Q_HOUSE_SPEED,
  Q_HOUSE_SPEED_I,
  Q_NODE_SPEED_LON,
  Q_NODE_SPEED_LAT,
  Q_NODE_SPEED_REL,
  Q_NODE_LAT,
  Q_GQ_SECTOR,
  Q_PCTR_NUT,
  Q_PCTR_DIST,
  Q_LC_SEC,
  Q_CT_SEC,
  Q_CT_SEC_STAR,
  Q_STAR_SPEED,
  Q_STAR_RDOT,
  Q_STAR_RDOT_EQ,
  Q_AST_FILES,
  Q_AST_FILES_PHOLUS,
  Q_REFR_EXT,
  Q_REFR_TRIP,
  Q_REFR_NEG,
  Q_REFR_VS_EXT,
  Q_OBS_M,
  Q_OBS_DIR,
  Q_OBS_HZ_M,
  Q_AZEL_ARCSEC,
  Q_AZEL_HOR,
  Q_PCTR_JPL_MAS,
  Q_PCTR_SE_MAS,
  Q_STAR_SOFA_MAS,
  Q_STAR_ROEMER_MAS,
  Q_BUILTIN_MAS,
  Q_DUP_DEG,
  Q_AYA_CORR_DOC,
  Q_AYA_CORR_UNDOC,
  Q_ASC_FORMULA,
  Q_TOPOMOON_LON,
  Q_TOPOMOON_LAT,
  Q_TOPOMOON_REL,
  Q_DT_JUMP,
  Q_DT_SLOPE_KNOT,
  Q_DT_SLOPE_TRANS,
  Q_DT_TIDAL,
  Q_DT_HOR,
  Q_DT_IERS,
  Q_LEAP_S,
  Q_DT_IERS_SEASON,
  Q_DT_IERS_REC,
  Q_SIDT_JUMP,
  Q_SIDT_MEAN_APP,
  Q_SIDT_DT,
  Q_PREC_JUMP,
  Q_PREC_LATJUMP,
  Q_PREC_OBLKINK,
  Q_PREC_SPD_LON,
  Q_PREC_SPD_LAT,
  Q_PREC_SPD_J2000,
  Q_XYZ_SPD_AU,
  Q_NUTI_PSI,
  Q_NUTI_EPS,
  Q_NUTI_SPD,
  Q_NUTI_HIST,
  Q_NUTI_RESET,
  Q_STALE_MODELS,
  Q_STALE_J2000,
  Q_STALE_JPLHOR,
  Q_FJUMP_PLANET,
  Q_FJUMP_MOON,
  Q_FJUMP_AST,
  Q_ECL_NASA_KM,
  Q_ECL_ELONG,
  Q_ECL_CLINE_S,
  Q_ECL_CONTACT_S,
  Q_ECL_UMBRA_S,
  Q_SAROS_TD_S,
  Q_SAROS_PLACE,
  Q_SAROS_DUR_S,
  Q_SAROS_MAG,
  Q_PHASE_DEG,
  Q_MAG_EXACT,
  Q_MAG_MARS,
  Q_MAG_SATURN,
  Q_MAG_URANUS,
  Q_MAG_PLUTO,
  Q_ILLUM_PERCENT,
  Q_ELONG_DEG,
  Q_DIAM_REL,
  Q_MAG_MOON,
  Q_FAST_SLOW_S,
  Q_GRAZING_S,
  Q_LUNAR_POINTS,
  Q_MAG_GEOMETRY,
  Q_DUR23,
  Q_LUNRISE_S,
  Q_LUN_TD_S,
  Q_LUN_TD_FAR_S,
  Q_LUN_GAMMA,
  Q_LUN_MAG,
  Q_LUN_DUR_MIN,
  Q_STATE_RESET,
  Q_TOPOMOON_DAY,
  Q_RATE_SUN,
  Q_RATE_DERIV,
  Q_RATE_DERIV_MOON,
  Q_RATE_REC,
  Q_TOPO_POS_PM,
  Q_TOPO_SPEED,
  Q_TDB_POS,
  Q_TDB_PLAN,
  Q_TRANSIT_SEC,
  Q_NODAPS_HOR,
  Q_NODAPS_ELEM,
  Q_NODAPS_NUT,
  Q_NODAPS_Q,
  Q_NODAPS_FLAGS,
  Q_EW_MAX_S,
  Q_EW_PLACE_KM,
  Q_EW_SUN_DEG,
  Q_EW_DUR_S,
  Q_EW_U_S,
  Q_MOON_VEC_KM,
  Q_MOON_NEP_KM,
  Q_MOON_Q1_MAS,
  Q_MOON_URNEP_MAS,
  Q_SOFA_MAS,
  Q_SOFA_CONV_MAS,
  Q_SOFA_MAT_MAS,
  Q_CAT_SOL_TD_S,
  Q_CAT_SOL_GAMMA,
  Q_CAT_SOL_PLACE_DEG,
  Q_CAT_SOL_DUR_S,
  Q_CAT_SOL_MAG,
  Q_CAT_SOL_MAG_NC,
  Q_CAT_NC_MAG8,
  Q_CAT_LUN_TD_S,
  Q_CAT_LUN_TD_PEN_S,
  Q_CAT_LUN_GAMMA,
  Q_CAT_LUN_MAG,
  Q_CAT_LUN_DUR_MIN,
  Q_ORBEL_REL,
  Q_ORBEL_MEANLON
} quantity;

// Split "xxattr[3]" into base "xxattr" and index 3; index -1 if there is none
static int split_name(const char *name, char *base, int maxlen) {
  int n = 0, idx = -1;
  while (name[n] != '\0' && name[n] != '[' && n < maxlen - 1) {
    base[n] = name[n];
    n++;
  }
  base[n] = '\0';
  if (name[n] == '[') idx = atoi(name + n + 1);
  return idx;
}

static bool is(const char *base, const char *s) {
  return strcmp(base, s) == 0;
}

// Position vector as returned by swe_calc(): longitude, latitude, distance and their speeds,
// or x, y, z and their speeds with SEFLG_XYZ
static quantity kind_position(int idx, int iflag) {
  if (iflag & SEFLG_XYZ) return (idx <= 2) ? Q_DIST : Q_SPEED;
  if (idx <= 1) return Q_ANGLE;
  if (idx == 2) return Q_DIST;
  return Q_SPEED;
}

// swe_get_orbital_elements(), dret[0..16] (swephprg.md)
static quantity kind_orbital_element(int idx) {
  if (idx == 0 || idx == 15 || idx == 16) return Q_DIST;  // semimajor axis, perihelion and aphelion distance
  if (idx == 1) return Q_DIMLESS;                         // eccentricity
  if (idx >= 2 && idx <= 9) return Q_ANGLE_DEG;           // inclination, node, perihelion, anomalies, mean longitude
  if (idx == 10 || idx == 12) return Q_TIME_YEAR;         // sidereal and tropical period
  if (idx == 11) return Q_SPEED;                          // mean daily motion
  if (idx == 13 || idx == 14) return Q_TIME_DAY;          // synodic period, time of perihelion passage
  return Q_UNKNOWN;
}

// Eclipse and occultation attributes attr[] (swephprg.md); suite 8,
// test cases 9 and 10 are lunar eclipses, where attr[3] is not used
static quantity kind_eclipse_attr(int tcase, int idx) {
  if (idx >= 4 && idx <= 7) return Q_ANGLE_DEG;           // azimuth, true and apparent altitude, elongation
  if (idx == 3 && tcase != 9 && tcase != 10) return Q_KM; // diameter of core shadow
  return Q_DIMLESS;                                       // fractions, magnitudes, saros numbers
}

// swe_pheno(), attr[0..4] (swephprg.md): phase angle, phase, elongation, apparent diameter, magnitude
static quantity kind_pheno(int idx) {
  if (idx == 0 || idx == 2 || idx == 3) return Q_ANGLE_DEG;
  return Q_DIMLESS;
}

static quantity kind_of(int suite, int tcase, const char *base, int idx, int iflag) {
  // suite 28 (2026-11-27): 28.4 SE_SIDBIT_PREC_ORIG
  if (suite == 28 && (is(base, "precorig_aya_arcsec") || is(base, "precorig_sun_arcsec"))) return Q_STATE_RESET;
  if (suite == 28 && (is(base, "tidacc_after_models") || is(base, "deltat_after_models_s"))) return Q_STATE_RESET;
  // suite 41.7 (2026-11-27): 2024-04-08 vs EclipseWise
  if (suite == 41 && tcase == 7) {
    if (is(base, "ew_max_s")) return Q_EW_MAX_S;
    if (is(base, "ew_place_km")) return Q_EW_PLACE_KM;
    if (is(base, "ew_sun_deg")) return Q_EW_SUN_DEG;
    if (is(base, "ew_dur_s")) return Q_EW_DUR_S;
    if (is(base, "ew_u1_s") || is(base, "ew_u4_s")) return Q_EW_U_S;
  }
  // suite 49 (2026-11-27): apparent speeds vs JPL Horizons
  if (suite == 49) {
    if (is(base, "rate_sun_ra") || is(base, "rate_sun_de")) return Q_RATE_SUN;
    if (is(base, "deriv_ra") || is(base, "deriv_de")) return Q_RATE_DERIV;
    if (is(base, "moon_deriv_ra") || is(base, "moon_deriv_de")) return Q_RATE_DERIV;  // since moon_lt_speed (28-nov): as the planets
    if (is(base, "topo_deriv_ra") || is(base, "topo_deriv_de")) return Q_RATE_DERIV_MOON;
    if (is(base, "rate_ra") || is(base, "rate_de") || is(base, "hor_rate_ra") || is(base, "hor_rate_de")) return Q_RATE_REC;
    if (is(base, "topo_speed_ra") || is(base, "topo_speed_de")) return Q_TOPO_SPEED;
    if (is(base, "topo_pos_mas")) return Q_RATE_REC;
    if (is(base, "topo_pos_pm_mas")) return Q_TOPO_POS_PM;
    if (is(base, "tdb_pos_mas")) return Q_TDB_POS;
    if (is(base, "tt_pos_mas")) return Q_RATE_REC;
    if (is(base, "tdb_plan_mas")) return Q_TDB_PLAN;
    if (is(base, "tt_plan_mas")) return Q_RATE_REC;
  }
  // suite 48 (2026-11-27): planetary moons
  if (suite == 48) {
    if (is(base, "moon_vec_km")) return Q_MOON_VEC_KM;
    if (is(base, "moon_vec_nep_km")) return Q_MOON_NEP_KM;
    if (is(base, "moon_q1_mas")) return Q_MOON_Q1_MAS;
    if (is(base, "moon_q1_urnep_mas")) return Q_MOON_URNEP_MAS;
  }
  // suite 47 (2026-11-27): eclipse catalogs 2001 - 2100 vs NASA
  if (suite == 47) {
    if (is(base, "cat_sol_td_s")) return Q_CAT_SOL_TD_S;
    if (is(base, "cat_sol_gamma")) return Q_CAT_SOL_GAMMA;
    if (is(base, "cat_sol_place_deg")) return Q_CAT_SOL_PLACE_DEG;
    if (is(base, "cat_sol_dur_s")) return Q_CAT_SOL_DUR_S;
    if (is(base, "cat_sol_mag")) return Q_CAT_SOL_MAG;
    if (is(base, "cat_sol_mag_nc")) return Q_CAT_SOL_MAG_NC;
    if (is(base, "nc_mag8_diff")) return Q_CAT_NC_MAG8;
    if (is(base, "cat_lun_td_s")) return Q_CAT_LUN_TD_S;
    if (is(base, "cat_lun_td_pen_s")) return Q_CAT_LUN_TD_PEN_S;
    if (is(base, "cat_lun_gamma")) return Q_CAT_LUN_GAMMA;
    if (is(base, "cat_lun_mag")) return Q_CAT_LUN_MAG;
    if (is(base, "cat_lun_dur_min")) return Q_CAT_LUN_DUR_MIN;
  }
  // suite 46 (2026-11-27): orbital elements vs Horizons
  if (suite == 46) {
    if (is(base, "a_rel") || is(base, "e_diff")) return Q_ORBEL_REL;
    if (is(base, "meanlon_arcsec")) return Q_ORBEL_MEANLON;
    if (is(base, "nodaps_peri_arcsec")) return Q_NODAPS_HOR;
    if (is(base, "nodaps_elem_arcsec")) return Q_NODAPS_ELEM;
    if (is(base, "nodaps_nut_arcsec") || is(base, "nodaps_sid_arcsec")) return Q_NODAPS_NUT;
    if (is(base, "nodaps_flags_arcsec")) return Q_NODAPS_FLAGS;
    if (is(base, "nodaps_q_rel")) return Q_NODAPS_Q;
  }
  // suite 45 (2026-11-27): eclipse attributes
  if (suite == 45) {
    if (is(base, "mag_geometry") || is(base, "obs_geometry") || is(base, "occ_obscuration")) return Q_MAG_GEOMETRY;
    if (is(base, "lun_td_s")) return Q_LUN_TD_S;
    if (is(base, "lun_td_far_s")) return Q_LUN_TD_FAR_S;
    if (is(base, "lun_gamma")) return Q_LUN_GAMMA;
    if (is(base, "lun_mag")) return Q_LUN_MAG;
    if (is(base, "lun_dur_min")) return Q_LUN_DUR_MIN;
  }
  // suite 44 (2026-11-27): lunar node and apogee vs Horizons
  if (suite == 44) {
    if (is(base, "node_arcsec") || is(base, "apog_arcsec")) return Q_LUNAR_POINTS;
  }
  // suite 43 (2026-11-27): rise/set fast method
  if (suite == 43) {
    if (is(base, "fast_slow_s")) return Q_FAST_SLOW_S;
    if (is(base, "grazing_s")) return Q_GRAZING_S;
    if (is(base, "twilight_s")) return Q_GRAZING_S;
  }
  // suite 42 (2026-11-27): magnitudes vs Horizons
  if (suite == 42) {
    if (is(base, "phase_diff")) return Q_PHASE_DEG;
    if (is(base, "dmag_exact")) return Q_MAG_EXACT;
    if (is(base, "dmag_mars")) return Q_MAG_MARS;
    if (is(base, "dmag_saturn")) return Q_MAG_SATURN;
    if (is(base, "dmag_uranus")) return Q_MAG_URANUS;
    if (is(base, "dmag_pluto")) return Q_MAG_PLUTO;
    if (is(base, "illum_diff_percent")) return Q_ILLUM_PERCENT;
    if (is(base, "elong_diff")) return Q_ELONG_DEG;
    if (is(base, "diam_rel")) return Q_DIAM_REL;
    if (is(base, "dmag_moon_allen")) return Q_MAG_MOON;
  }
  // suite 41 (2026-11-27): eclipse geography
  if (suite == 41) {
    if (is(base, "nasa_km")) return Q_ECL_NASA_KM;
    if (is(base, "max_elong_arcsec")) return Q_ECL_ELONG;
    if (is(base, "cl_begin_s") || is(base, "cl_end_s")) return Q_ECL_CLINE_S;
    if (is(base, "p1_s") || is(base, "p4_s")) return Q_ECL_CONTACT_S;
    if (is(base, "u1_s") || is(base, "u4_s")) return Q_ECL_UMBRA_S;
    if (is(base, "td_s")) return Q_SAROS_TD_S;
    if (is(base, "place_deg")) return Q_SAROS_PLACE;
    if (is(base, "dur_s")) return Q_SAROS_DUR_S;
    if (is(base, "nasa_mag_diff")) return Q_SAROS_MAG;
  }
  // suite 38 (2026-11-27): jumps at the file boundaries
  if (suite == 38) {
    if (is(base, "jump_planet_mas")) return Q_FJUMP_PLANET;
    if (is(base, "jump_moon_mas")) return Q_FJUMP_MOON;
    if (is(base, "jump_ast_mas")) return Q_FJUMP_AST;
  }
  // suite 37 (2026-11-27): no stale cached results
  if (suite == 37) {
    if (is(base, "stale_models_lon")) return Q_STALE_MODELS;
    if (is(base, "stale_models_j2000_lat")) return Q_STALE_J2000;
    if (is(base, "stale_jplhor_lat")) return Q_STALE_JPLHOR;
    if (is(base, "stale_lon") || is(base, "stale_lat")) return Q_INV_EXACT;
  }
  // suite 36 (2026-11-27): interpolated nutation
  if (suite == 36) {
    if (is(base, "dpsi_err_mas") || is(base, "moon_lon_err_mas")) return Q_NUTI_PSI;
    if (is(base, "deps_err_mas")) return Q_NUTI_EPS;
    if (is(base, "moon_spd_err_mas")) return Q_NUTI_SPD;
    if (is(base, "dpsi_history_mas")) return Q_NUTI_HIST;
    if (is(base, "lon_reset") || is(base, "spd_reset")) return Q_NUTI_RESET;
  }
  // suite 35 (2026-11-27): precession blend, speeds in the ecliptic of date
  if (suite == 35) {
    if (is(base, "obl_jump")) return Q_INV_EXACT;
    if (is(base, "prec_jump")) return Q_PREC_JUMP;
    if (is(base, "lat_jump")) return Q_PREC_LATJUMP;
    if (is(base, "obl_kink")) return Q_PREC_OBLKINK;
    if (is(base, "dlon_date")) return Q_PREC_SPD_LON;
    if (is(base, "dlat_date")) return Q_PREC_SPD_LAT;
    if (is(base, "dlon_j2000") || is(base, "dlat_j2000")) return Q_PREC_SPD_J2000;
    if (is(base, "dvmax_au")) return Q_XYZ_SPD_AU;
  }
  // suite 34 (2026-11-27): sidereal time
  if (suite == 34) {
    if (is(base, "sidt_jump_s")) return Q_SIDT_JUMP;
    if (is(base, "sidt_mean_jump_s")) return Q_SIDT_MEAN_APP;
    if (is(base, "dsidt_lterm_s") || is(base, "dsidt_iers_s")) return Q_SIDT_DT;
  }
  // suite 12.5 (2026-11-27): leap seconds
  if (suite == 12 && (is(base, "leap_ttutc_s") || is(base, "leap_before_s"))) return Q_LEAP_S;
  // suite 33 (2026-11-27): Delta T
  if (suite == 33) {
    if (is(base, "excess_s")) return Q_INV_EXACT;
    if (is(base, "dt_jump")) return Q_DT_JUMP;
    if (is(base, "dt_slope_knot")) return Q_DT_SLOPE_KNOT;
    if (is(base, "dt_slope_trans")) return Q_DT_SLOPE_TRANS;
    if (is(base, "tid_diff")) return Q_DT_TIDAL;
    if (is(base, "dt_minus_hor")) return Q_DT_HOR;
    if (is(base, "dt_iers_s")) return Q_DT_IERS;
    if (is(base, "dt_iers_season_s")) return Q_DT_IERS_SEASON;
    if (is(base, "dt_iers_recent_s")) return Q_DT_IERS_REC;
  }
  // suite 29 (2026-11-27): speeds of topocentric, sidereal, planetocentric positions
  if (suite == 29) {
    if (is(base, "sp_lon") || is(base, "sp_lat")) return Q_NUMSPD_DEG;
    if (is(base, "sp_distrel")) return Q_NUMSPD_REL;
    if (is(base, "sp_lon_topomoon")) return Q_TOPOMOON_LON;
    if (is(base, "sp_lat_topomoon")) return Q_TOPOMOON_LAT;
    if (is(base, "sp_distrel_topomoon")) return Q_TOPOMOON_REL;
    if (is(base, "topomoon_day_lon") || is(base, "topomoon_day_lat")) return Q_TOPOMOON_DAY;
  }
  // suite 32 (2026-11-27): compressed vs DE441
  if (suite == 32 && is(base, "excess_mas")) return Q_INV_EXACT;
  // suite 31 (2026-11-27): star-based ayanamsas
  if (suite == 31 && is(base, "star_lon")) return Q_INV_DEG;
  if (suite == 31 && is(base, "aya_corr_arcsec")) return Q_AYA_CORR_DOC;
  if (suite == 31 && is(base, "aya_corr_undoc")) return Q_AYA_CORR_UNDOC;
  // suite 28 (2026-11-27): state independence
  if (suite == 28 && is(base, "x1")) return Q_INV_EXACT;
  // suite 27 (2026-11-27): invalid input
  if (suite == 27) {
    if (is(base, "hp_cusp2") || is(base, "hp_cusp11") || is(base, "jd13")) return Q_INV_EXACT;
    if (is(base, "inv_aya")) return Q_INV_DEG;
  }
  // suite 26 (2026-11-27): planetocentric symmetry, frame bias
  if (suite == 26) {
    if (is(base, "pcs") || is(base, "fb")) return Q_INV_EXACT;
    if (is(base, "pctr_jpl_mas")) return Q_PCTR_JPL_MAS;
    if (is(base, "pctr_se_mas")) return Q_PCTR_SE_MAS;
  }
  // suite 25 (2026-11-27): observer, house angles, user ayanamsa
  if (suite == 25) {
    if (is(base, "ob_sun_m") || is(base, "ob_len_m")) return Q_OBS_M;
    if (is(base, "ob_dir_arcsec")) return Q_OBS_DIR;
    if (is(base, "obs_r_m") || is(base, "obs_dxy_m") || is(base, "obs_dz_m")) return Q_OBS_HZ_M;
    if (is(base, "azel_se_arcsec")) return Q_AZEL_ARCSEC;
    if (is(base, "azel_iers_arcsec")) return Q_AZEL_HOR;
    if (is(base, "ang_asc")) return Q_ASC_FORMULA;
    if (is(base, "ang_mc") || is(base, "ang_eqasc")) return Q_INV_DEG;
    if (is(base, "ua_t0") || is(base, "ua_nut") || is(base, "ua_ut")) return Q_INV_DEG;
  }
  // suite 24 (2026-11-27): fixed stars, asteroid numbers, refraction
  if (suite == 24) {
    if (is(base, "x1") || is(base, "x2") || is(base, "x3") || is(base, "x4") || is(base, "x5")) return Q_INV_EXACT;
    if (is(base, "ssp_lon") || is(base, "ssp_lat")) return Q_STAR_SPEED;
    if (is(base, "rsp_deriv")) return Q_STAR_RDOT;
    if (is(base, "rsp_flags") || is(base, "rsp_api2")) return Q_STAR_RDOT_EQ;
    if (is(base, "rsp_xx5")) return Q_SPEED;
    if (is(base, "ast_lon_files") || is(base, "ast_lat_files")) return Q_AST_FILES;
    if (is(base, "pholus_lon_files") || is(base, "pholus_lat_files")) return Q_AST_FILES_PHOLUS;
    if (is(base, "rx_back")) return Q_REFR_EXT;
    if (is(base, "r_back")) return Q_REFR_TRIP;
    if (is(base, "r_neg")) return Q_REFR_NEG;
    if (is(base, "r_vs_ext")) return Q_REFR_VS_EXT;
    if (is(base, "star_sofa_ra_mas") || is(base, "star_sofa_de_mas")) return Q_STAR_SOFA_MAS;
    if (is(base, "star_roemer_ra_mas") || is(base, "star_roemer_de_mas")) return Q_STAR_ROEMER_MAS;
    if (is(base, "builtin_mas")) return Q_BUILTIN_MAS;
    if (is(base, "dup_ra") || is(base, "dup_de") || is(base, "dup_old_ra") || is(base, "dup_old_de")) return Q_DUP_DEG;
  }
  // suite 23 (2026-11-27): contacts
  if (suite == 23) {
    if (is(base, "lc_dsec")) return Q_LC_SEC;
    if (is(base, "ct_dsec")) return (tcase == 3) ? Q_CT_SEC_STAR : Q_CT_SEC;
    if (is(base, "dur23_s")) return Q_DUR23;
    if (is(base, "lunrise_bottom_s") || is(base, "lunrise_upper_s")) return Q_LUNRISE_S;
  }
  // suite 22 (2026-11-27): speeds, ayanamsa, sidereal houses, Gauquelin sectors, planetocentric
  if (suite == 22) {
    if (is(base, "hsp_cusp") || is(base, "hsp_ascmc")) return Q_HOUSE_SPEED;
    if (is(base, "hsp_cusp_sunshine")) return Q_HOUSE_SPEED_I;
    if (is(base, "nsp_lon")) return Q_NODE_SPEED_LON;
    if (is(base, "nsp_lat")) return Q_NODE_SPEED_LAT;
    if (is(base, "nsp_distrel")) return Q_NODE_SPEED_REL;
    if (is(base, "node_lat")) return Q_NODE_LAT;
    if (is(base, "aya_nut") || is(base, "sid_cusp") || is(base, "sid_ascmc")) return Q_INV_DEG;
    if (is(base, "dgsect")) return Q_GQ_SECTOR;
    if (is(base, "pc_lon") || is(base, "pc_lat")) return Q_INV_DEG;
    if (is(base, "pc_lon_nut") || is(base, "pc_lat_nut")) return Q_PCTR_NUT;
    if (is(base, "pc_distrel")) return Q_PCTR_DIST;
    if (is(base, "daya")) return Q_ANGLE_DEG;
  }
  // suite 21 (2026-11-26): maxima of solar eclipses and occultations
  if (suite == 21) {
    if (is(base, "se_dsec") || is(base, "oc_dsec")) return Q_GLOB_MAX_SEC;
    if (is(base, "sl_dsec") || is(base, "ol_dsec")) return Q_LOC_MAX_SEC;
  }
  // suite 20 (2026-11-26): orbital elements, houses, Gauquelin sectors, eclipses
  if (suite == 20) {
    if (is(base, "orb_q") || is(base, "orb_Q")) return Q_INV_AU;
    if (is(base, "orb_peri") || is(base, "orb_lm") || is(base, "orb_m0")) return Q_INV_DEG;
    if (is(base, "orb_n0")) return Q_INV_DEG_N0;
    if (is(base, "hs_armc") || is(base, "hs_cusp") || is(base, "hs_ascmc")) return Q_INV_DEG;
    if (is(base, "gq_sector") || is(base, "dgsect")) return Q_HOUSEPOS_INV;
    if (is(base, "le_dsec")) return Q_LE_SEC;
    if (is(base, "se_attr")) return Q_INV_EXACT;
  }
  // suite 19 (2026-11-26): invariants of event and auxiliary functions
  if (suite == 19) {
    if (is(base, "rs_dsec")) return Q_EVENT_SEC;
    if (is(base, "tr_dsec") || is(base, "tr_dsec_moon")) return Q_TRANSIT_SEC;
    if (is(base, "rs_dsec_moon")) return Q_EVENT_SEC_MOON;
    if (is(base, "hp_cusp")) return Q_HOUSEPOS_INV;
    if (is(base, "ph_phase") || is(base, "cal_jd")) return Q_INV_EXACT;
    if (is(base, "ph_elong") || is(base, "aya_ut")) return Q_INV_DEG;
  }
  // suite 18 (2026-11-26): invariants of swe_calc()
  if (suite == 18) {
    if (is(base, "nspd_ang_lon") || is(base, "nspd_ang_lat")) return Q_NUMSPD_DEG;
    if (is(base, "nspd_distrel")) return Q_NUMSPD_REL;
    if (is(base, "xyz") || is(base, "xbary") || is(base, "xearth")) return Q_INV_AU;
    if (is(base, "xrad") || is(base, "eps_true")) return Q_INV_EXACT;
    if (is(base, "xequ_ra") || is(base, "xequ") || is(base, "xjequ_ra") || is(base, "xjequ")) return Q_INV_DEG;
    if (is(base, "xsid_lon") || is(base, "xsid_lat")) return Q_INV_DEG;
  }
  // suite 16 (2026-11-26): heliacal helper functions return angles
  if (suite == 16 && (is(base, "xxdret") || is(base, "tav"))) return Q_ANGLE_DEG;
  // suite 15 (2026-11-26): file limits
  if (suite == 15 && (is(base, "tfstart") || is(base, "tfend"))) return Q_TIME_DAY;
  // suite 14 (2026-11-26): pure arithmetic
  if (suite == 14) return Q_EXACT;
  // suite 13 (2026-11-26): Delta T, models, sidereal time
  if (suite == 13) {
    if (is(base, "sofa_mas")) return Q_SOFA_MAS;
    if (is(base, "sofa_conv_mas")) return Q_SOFA_CONV_MAS;
    if (is(base, "sofa_mat_mas")) return Q_SOFA_MAT_MAS;
    if (is(base, "tidacc")) return Q_DIMLESS;
    if (is(base, "sidt") || is(base, "sidt0") || is(base, "sidt_mean")) return Q_TIME_HOUR;
  }
  // suite 12 (2026-11-26): UTC and calendar
  if (suite == 12) {
    if (is(base, "dret") || is(base, "tjd")) return Q_TIME_DAY;
    if (is(base, "rsec") || is(base, "usec") || is(base, "bsec") || is(base, "sec")) return Q_TIME_SEC;
  }
  // suite 52 (2026-12-01): Delta T from swe_deltat.txt, in seconds
  if (suite == 52 && is(base, "deltat_s")) return Q_TIME_SEC;
  if (suite == 10 && (is(base, "xcross") || is(base, "xx"))) return Q_SEARCH;
  if (is(base, "xx")) return (suite == 6) ? Q_ANGLE_DEG : kind_position(idx, iflag);
  if (is(base, "xxaphe") || is(base, "xxperi") || is(base, "xxnasc") || is(base, "xxndsc")) return kind_position(idx, iflag);
  if (is(base, "xxdret")) return kind_orbital_element(idx);
  if (is(base, "dmax") || is(base, "dmin") || is(base, "dtrue")) return Q_DIST;
  if (is(base, "xxtret")) {
    // suite 9: heliacal_pheno_ut() returns altitudes, vis_limit_mag() a magnitude, altitude and azimuth
    if (suite == 9 && tcase == 4) return Q_ANGLE_DEG;
    if (suite == 9 && tcase == 5) return (idx == 0) ? Q_DIMLESS : Q_ANGLE_DEG;
    return Q_TIME_DAY;
  }
  if (is(base, "tret")) return Q_TIME_DAY;
  if (is(base, "xxgeopos")) return Q_ANGLE_DEG;
  if (is(base, "xxattr")) return kind_eclipse_attr(tcase, idx);
  if (is(base, "mag")) return Q_DIMLESS;
  if (is(base, "daya") || is(base, "daya_ut") || is(base, "daya_ex") || is(base, "daya_ex_ut")) return Q_ANGLE_DEG;
  if (is(base, "jd") || is(base, "jd_ut") || is(base, "deltat") || is(base, "E")) return Q_TIME_DAY;
  if (is(base, "tjd_lat") || is(base, "tjd_lmt") || is(base, "jx")) return Q_TIME_DAY;
  if (is(base, "ut")) return Q_TIME_HOUR;  // swe_revjul() returns hours
  if (is(base, "cusps") || is(base, "ascmc")) return Q_ANGLE;
  if (is(base, "cusp_speed") || is(base, "ascmc_speed")) return Q_SPEED;
  if (is(base, "armc") || is(base, "xlon") || is(base, "xlat")) return Q_ANGLE_DEG;
  if (is(base, "hp") || is(base, "gp")) return Q_HOUSEPOS;
  // suite 11 (2026-11-22)
  if (is(base, "xpheno")) return kind_pheno(idx);
  if (is(base, "xaz") || is(base, "alt") || is(base, "xrefr")) return Q_ANGLE_DEG;
  if (is(base, "xpn") || is(base, "xback")) {
    // swe_cotrans(_sp)(): longitude, latitude, distance and their speeds, in degrees;
    // swe_azalt_rev(): longitude and latitude or right ascension and declination
    if (idx <= 1) return Q_ANGLE_DEG;
    if (idx == 2) return Q_DIST;
    return Q_SPEED;
  }
  return Q_UNKNOWN;
}

// Tolerance for a compared value, or -1 if its kind of quantity is unknown
double tolerance_for(const char *name, const double exp, test_context *ctx) {
  char base[SETEST_MAX_SYMBOL_SIZE + 6];
  int idx = split_name(name, base, sizeof(base));
  entry e = get_entry("iflag", I, ctx);
  int iflag = e.not_found ? 0 : e.pair.tvalue.value.i;
  double tol;
  switch (kind_of(ctx->current.suite.id, ctx->current.testcase.id, base, idx, iflag)) {
    case Q_ANGLE:     tol = (iflag & SEFLG_RADIANS) ? TOL_ANGLE_RAD : TOL_ANGLE_DEG; break;
    case Q_ANGLE_DEG: tol = TOL_ANGLE_DEG; break;
    case Q_SEARCH:    tol = TOL_SEARCH_DEG; break;
    case Q_DIST:      tol = TOL_DIST_AU; break;
    case Q_KM:        tol = TOL_KM; break;
    case Q_SPEED:     tol = TOL_SPEED; break;
    case Q_TIME_DAY:  tol = TOL_TIME_DAY; break;
    case Q_TIME_HOUR: tol = TOL_TIME_HOUR; break;
    case Q_TIME_YEAR: tol = TOL_TIME_YEAR; break;
    case Q_TIME_SEC:  tol = TOL_TIME_SEC; break;
    case Q_EXACT:     tol = TOL_EXACT; break;
    case Q_DIMLESS:   tol = TOL_DIMLESS; break;
    case Q_HOUSEPOS:  tol = TOL_HOUSEPOS; break;
    case Q_INV_DEG:   tol = TOL_INV_DEG; break;
    case Q_INV_AU:    tol = TOL_INV_AU; break;
    case Q_INV_EXACT: tol = TOL_INV_EXACT; break;
    case Q_NUMSPD_DEG: tol = (iflag & SEFLG_TRUEPOS) ? TOL_NUMSPD_DEG_TRUE : TOL_NUMSPD_DEG; break;
    case Q_NUMSPD_REL: tol = (iflag & SEFLG_TRUEPOS) ? TOL_NUMSPD_REL_TRUE : TOL_NUMSPD_REL; break;
    case Q_EVENT_SEC: tol = TOL_EVENT_SEC; break;
    case Q_EVENT_SEC_MOON: tol = TOL_EVENT_SEC_MOON; break;
    case Q_HOUSEPOS_INV: tol = TOL_HOUSEPOS_INV; break;
    case Q_INV_DEG_N0: tol = TOL_INV_DEG_N0; break;
    case Q_LE_SEC:    tol = TOL_LE_SEC; break;
    case Q_GLOB_MAX_SEC: tol = TOL_GLOB_MAX_SEC; break;
    case Q_LOC_MAX_SEC: tol = TOL_LOC_MAX_SEC; break;
    case Q_HOUSE_SPEED: tol = TOL_HOUSE_SPEED; break;
    case Q_HOUSE_SPEED_I: tol = TOL_HOUSE_SPEED_I; break;
    case Q_NODE_SPEED_LON: tol = TOL_NODE_SPEED_LON; break;
    case Q_NODE_SPEED_LAT: tol = TOL_NODE_SPEED_LAT; break;
    case Q_NODE_SPEED_REL: tol = TOL_NODE_SPEED_REL; break;
    case Q_NODE_LAT:  tol = TOL_NODE_LAT; break;
    case Q_GQ_SECTOR: tol = TOL_GQ_SECTOR; break;
    case Q_PCTR_NUT:  tol = TOL_PCTR_NUT; break;
    case Q_PCTR_DIST: tol = TOL_PCTR_DIST; break;
    case Q_LC_SEC:    tol = TOL_LC_SEC; break;
    case Q_CT_SEC:    tol = TOL_CT_SEC; break;
    case Q_CT_SEC_STAR: tol = TOL_CT_SEC_STAR; break;
    case Q_STAR_SPEED: tol = TOL_STAR_SPEED; break;
    case Q_STAR_RDOT: tol = TOL_STAR_RDOT; break;
    case Q_STAR_RDOT_EQ: tol = TOL_STAR_RDOT_EQ; break;
    case Q_AST_FILES: tol = TOL_AST_FILES; break;
    case Q_AST_FILES_PHOLUS: tol = TOL_AST_FILES_PHOLUS; break;
    case Q_REFR_EXT:  tol = TOL_REFR_EXT; break;
    case Q_REFR_TRIP: tol = TOL_REFR_TRIP; break;
    case Q_REFR_NEG:  tol = TOL_REFR_NEG; break;
    case Q_REFR_VS_EXT: tol = TOL_REFR_VS_EXT; break;
    case Q_OBS_M:     tol = TOL_OBS_M; break;
    case Q_OBS_DIR:   tol = TOL_OBS_DIR_ARCSEC; break;
    case Q_OBS_HZ_M:  tol = TOL_OBS_HZ_M; break;
    case Q_AZEL_ARCSEC: tol = TOL_AZEL_ARCSEC; break;
    case Q_AZEL_HOR: tol = TOL_AZEL_HOR; break;
    case Q_PCTR_JPL_MAS: tol = TOL_PCTR_JPL_MAS; break;
    case Q_PCTR_SE_MAS: tol = TOL_PCTR_SE_MAS; break;
    case Q_STAR_SOFA_MAS: tol = TOL_STAR_SOFA_MAS; break;
    case Q_STAR_ROEMER_MAS: tol = TOL_STAR_ROEMER_MAS; break;
    case Q_BUILTIN_MAS: tol = TOL_BUILTIN_MAS; break;
    case Q_DUP_DEG: tol = TOL_DUP_DEG; break;
    case Q_AYA_CORR_DOC: tol = TOL_AYA_CORR_DOC; break;
    case Q_AYA_CORR_UNDOC: tol = TOL_AYA_CORR_UNDOC; break;
    case Q_ASC_FORMULA: tol = TOL_ASC_FORMULA; break;
    case Q_TOPOMOON_LON: tol = TOL_TOPOMOON_LON; break;
    case Q_TOPOMOON_LAT: tol = TOL_TOPOMOON_LAT; break;
    case Q_TOPOMOON_REL: tol = TOL_TOPOMOON_REL; break;
    case Q_DT_JUMP:   tol = TOL_DT_JUMP; break;
    case Q_DT_SLOPE_KNOT: tol = TOL_DT_SLOPE_KNOT; break;
    case Q_DT_SLOPE_TRANS: tol = TOL_DT_SLOPE_TRANS; break;
    case Q_DT_TIDAL:  tol = TOL_DT_TIDAL; break;
    case Q_DT_HOR:    tol = TOL_DT_HOR; break;
    case Q_DT_IERS:   tol = TOL_DT_IERS; break;
    case Q_LEAP_S:    tol = TOL_LEAP_S; break;
    case Q_DT_IERS_SEASON: tol = TOL_DT_IERS_SEASON; break;
    case Q_DT_IERS_REC: tol = TOL_DT_IERS_REC; break;
    case Q_SIDT_JUMP: tol = TOL_SIDT_JUMP; break;
    case Q_SIDT_MEAN_APP: tol = TOL_SIDT_MEAN_APP; break;
    case Q_SIDT_DT:   tol = TOL_SIDT_DT; break;
    case Q_PREC_JUMP: tol = TOL_PREC_JUMP; break;
    case Q_PREC_LATJUMP: tol = TOL_PREC_LATJUMP; break;
    case Q_PREC_OBLKINK: tol = TOL_PREC_OBLKINK; break;
    case Q_PREC_SPD_LON: tol = TOL_PREC_SPD_LON; break;
    case Q_PREC_SPD_LAT: tol = TOL_PREC_SPD_LAT; break;
    case Q_PREC_SPD_J2000: tol = TOL_PREC_SPD_J2000; break;
    case Q_XYZ_SPD_AU: tol = TOL_XYZ_SPD_AU; break;
    case Q_NUTI_PSI:  tol = TOL_NUTI_PSI; break;
    case Q_NUTI_EPS:  tol = TOL_NUTI_EPS; break;
    case Q_NUTI_SPD:  tol = TOL_NUTI_SPD; break;
    case Q_NUTI_HIST: tol = TOL_NUTI_HIST; break;
    case Q_NUTI_RESET: tol = TOL_NUTI_RESET; break;
    case Q_STALE_MODELS: tol = TOL_STALE_MODELS; break;
    case Q_STALE_J2000: tol = TOL_STALE_J2000; break;
    case Q_STALE_JPLHOR: tol = TOL_STALE_JPLHOR; break;
    case Q_FJUMP_PLANET: tol = TOL_FJUMP_PLANET; break;
    case Q_FJUMP_MOON: tol = TOL_FJUMP_MOON; break;
    case Q_FJUMP_AST: tol = TOL_FJUMP_AST; break;
    case Q_ECL_NASA_KM: tol = TOL_ECL_NASA_KM; break;
    case Q_ECL_ELONG: tol = TOL_ECL_ELONG; break;
    case Q_ECL_CLINE_S: tol = TOL_ECL_CLINE_S; break;
    case Q_ECL_CONTACT_S: tol = TOL_ECL_CONTACT_S; break;
    case Q_ECL_UMBRA_S: tol = TOL_ECL_UMBRA_S; break;
    case Q_SAROS_TD_S: tol = TOL_SAROS_TD_S; break;
    case Q_SAROS_PLACE: tol = TOL_SAROS_PLACE; break;
    case Q_SAROS_DUR_S: tol = TOL_SAROS_DUR_S; break;
    case Q_SAROS_MAG: tol = TOL_SAROS_MAG; break;
    case Q_PHASE_DEG: tol = TOL_PHASE_DEG; break;
    case Q_MAG_EXACT: tol = TOL_MAG_EXACT; break;
    case Q_MAG_MARS:  tol = TOL_MAG_MARS; break;
    case Q_MAG_SATURN: tol = TOL_MAG_SATURN; break;
    case Q_MAG_URANUS: tol = TOL_MAG_URANUS; break;
    case Q_MAG_PLUTO: tol = TOL_MAG_PLUTO; break;
    case Q_ILLUM_PERCENT: tol = TOL_ILLUM_PERCENT; break;
    case Q_ELONG_DEG: tol = TOL_ELONG_DEG; break;
    case Q_DIAM_REL:  tol = TOL_DIAM_REL; break;
    case Q_MAG_MOON:  tol = TOL_MAG_MOON; break;
    case Q_FAST_SLOW_S: tol = TOL_FAST_SLOW_S; break;
    case Q_GRAZING_S: tol = TOL_GRAZING_S; break;
    case Q_LUNAR_POINTS: tol = TOL_LUNAR_POINTS; break;
    case Q_MAG_GEOMETRY: tol = TOL_MAG_GEOMETRY; break;
    case Q_DUR23:     tol = TOL_DUR23; break;
    case Q_LUNRISE_S: tol = TOL_LUNRISE_S; break;
    case Q_LUN_TD_S:  tol = TOL_LUN_TD_S; break;
    case Q_LUN_TD_FAR_S: tol = TOL_LUN_TD_FAR_S; break;
    case Q_LUN_GAMMA: tol = TOL_LUN_GAMMA; break;
    case Q_LUN_MAG:   tol = TOL_LUN_MAG; break;
    case Q_LUN_DUR_MIN: tol = TOL_LUN_DUR_MIN; break;
    case Q_STATE_RESET: tol = TOL_STATE_RESET; break;
    case Q_TOPOMOON_DAY: tol = TOL_TOPOMOON_DAY; break;
    case Q_RATE_SUN: tol = TOL_RATE_SUN; break;
    case Q_RATE_DERIV: tol = TOL_RATE_DERIV; break;
    case Q_RATE_DERIV_MOON: tol = TOL_RATE_DERIV_MOON; break;
    case Q_RATE_REC: tol = TOL_RATE_REC; break;
    case Q_TOPO_POS_PM: tol = TOL_TOPO_POS_PM; break;
    case Q_TOPO_SPEED: tol = TOL_TOPO_SPEED; break;
    case Q_TDB_POS: tol = TOL_TDB_POS; break;
    case Q_TDB_PLAN: tol = TOL_TDB_PLAN; break;
    case Q_TRANSIT_SEC: tol = TOL_TRANSIT_SEC; break;
    case Q_NODAPS_HOR: tol = TOL_NODAPS_HOR; break;
    case Q_NODAPS_ELEM: tol = TOL_NODAPS_ELEM; break;
    case Q_NODAPS_NUT: tol = TOL_NODAPS_NUT; break;
    case Q_NODAPS_Q:  tol = TOL_NODAPS_Q; break;
    case Q_NODAPS_FLAGS: tol = TOL_NODAPS_FLAGS; break;
    case Q_EW_MAX_S:  tol = TOL_EW_MAX_S; break;
    case Q_EW_PLACE_KM: tol = TOL_EW_PLACE_KM; break;
    case Q_EW_SUN_DEG: tol = TOL_EW_SUN_DEG; break;
    case Q_EW_DUR_S:  tol = TOL_EW_DUR_S; break;
    case Q_EW_U_S:    tol = TOL_EW_U_S; break;
    case Q_MOON_VEC_KM: tol = TOL_MOON_VEC_KM; break;
    case Q_MOON_NEP_KM: tol = TOL_MOON_NEP_KM; break;
    case Q_MOON_Q1_MAS: tol = TOL_MOON_Q1_MAS; break;
    case Q_MOON_URNEP_MAS: tol = TOL_MOON_URNEP_MAS; break;
    case Q_SOFA_MAS: tol = TOL_SOFA_MAS; break;
    case Q_SOFA_CONV_MAS: tol = TOL_SOFA_CONV_MAS; break;
    case Q_SOFA_MAT_MAS: tol = TOL_SOFA_MAT_MAS; break;
    case Q_CAT_SOL_TD_S: tol = TOL_CAT_SOL_TD_S; break;
    case Q_CAT_SOL_GAMMA: tol = TOL_CAT_SOL_GAMMA; break;
    case Q_CAT_SOL_PLACE_DEG: tol = TOL_CAT_SOL_PLACE_DEG; break;
    case Q_CAT_SOL_DUR_S: tol = TOL_CAT_SOL_DUR_S; break;
    case Q_CAT_SOL_MAG: tol = TOL_CAT_SOL_MAG; break;
    case Q_CAT_SOL_MAG_NC: tol = TOL_CAT_SOL_MAG_NC; break;
    case Q_CAT_NC_MAG8: tol = TOL_CAT_NC_MAG8; break;
    case Q_CAT_LUN_TD_S: tol = TOL_CAT_LUN_TD_S; break;
    case Q_CAT_LUN_TD_PEN_S: tol = TOL_CAT_LUN_TD_PEN_S; break;
    case Q_CAT_LUN_GAMMA: tol = TOL_CAT_LUN_GAMMA; break;
    case Q_CAT_LUN_MAG: tol = TOL_CAT_LUN_MAG; break;
    case Q_CAT_LUN_DUR_MIN: tol = TOL_CAT_LUN_DUR_MIN; break;
    case Q_ORBEL_REL: tol = TOL_ORBEL_REL; break;
    case Q_ORBEL_MEANLON: tol = TOL_ORBEL_MEANLON; break;
    default:          return -1;
  }
  if (TOL_RELATIVE * fabs(exp) > tol) tol = TOL_RELATIVE * fabs(exp);
  return tol;
}
