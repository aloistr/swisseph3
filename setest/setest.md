# Swiss Ephemeris test cases

Developed in cooperation with Rüdiger Plantiko, by Dieter Koch.
Maintained by Alois Treindl since July 2021.

The test procedure with git is:

- master branch is the released SE branch

- branch 'devel' is a branch with correctes or additions to the source code

- checkout master branch, command: make test.exp

  It builds setest/setest, statically linked with SE

  It  creates expectations values setest/t.exp

- checkout branch devel, command: make test


# How to make a new t.exp

t.exp holds the expected values. setest writes it itself (`setest -g t`)
from the fixture file t.fix, with the library setest is linked with and
the data files found in the ephemeris path. Generate it again whenever
the library or the data files change (e.g. new *.se1 files); otherwise
`setest t` reports failures.

From the top directory of the repository:

    make libswe.a              # static library from the current sources
    (cd setest && make clean)  # make does not relink setest after a library change
    make test.exp              # builds setest, runs ./setest -g t, writes setest/t.exp
    make test                  # runs ./setest t, should report 0 failures

Notes:

- Keep a copy of the old t.exp if you want to compare.
- Inside setest/, `make t.exp` does nothing if t.exp exists (the rule
  has no prerequisites); use `./setest -g t` instead.
- Inside setest/, `make test` runs the self-tests of setest (t/test.sh),
  not the Swiss Ephemeris tests.
- If constants in swephexp.h have changed, run generate_prepare_fix_m4.pl
  first (see the history of 25-jan-21).


# Tolerances

Since 2026-11-22 every compared floating-point value has a tolerance
according to its kind of quantity (tolerances.c), in the units of the
value:

    angles (positions, cusps, ayanamsa, azimuth, altitude)  3e-8 deg = 0.1 mas
                                       (radians with SEFLG_RADIANS)
    position at a found crossing time (suite 10)     1 mas
    distances                                        1e-10 AU = 15 m
    diameter of the core shadow                      0.015 km
    speeds (per day)                                 1e-9
    times                                            1e-8 day = about 1 ms
    magnitudes, fractions, eccentricity, saros       1e-7
    house and sector positions                       1e-9

For large values the tolerance is at least 1e-14 of the expected value.
Integers and strings must be equal.

`precision` and `precision-xx` in t.fix are used only for values that
tolerances.c does not know; they now apply only to their own test case
(before, they carried over to all later test cases). With
`setest -p "precision:X" t` one tolerance X is used for all values.


# Environment in the header of t.exp

Since 2026-11-22 `setest -g` writes the data files the library uses into
the header of the .exp file (environment.c): for planets, Moon, main
asteroids and Eros the file used for J2000 with its DE number and SHA1,
for the JPL file name, size and date, and whether the EOP files for the
JPL Horizons mode exist (env-eop-files). Comment lines give the full paths.
In test mode setest computes the same and compares it, and the library
version, with the header; every difference gives a warning on stderr,
and the tests continue. Files of other centuries are not checked.


# Writing a suite (since 2026-11-22)

A second GET of the same key in the same iteration returns the same value
(multivalues.c, since 27-nov-2026). Before, a second GET of a key with several
values advanced it again and disturbed the iteration (the first version of
suite 30 produced 18215 iterations instead of 80).

Each suite_*.c file is turned into its own C file gen_suite_*.c by
testsuite.m4; run_tests() is made by testsuite_runner.m4. The suite code
is at file scope, so that setest builds with gcc and clang:

- declare variables at suite level as `static`
- put statements that run once before the test cases into
  `SUITE_INIT { ... }`, e.g. `swe_set_ephe_path(NULL);`
- a helper function at suite level is `static` and gets `ctx` as a
  parameter if it uses GET_x macros (see set_sid_mode in suite 4)
- SETUP, TEARDOWN and TESTCASE work as before

The suites run in the order of their file names.


# Running a part of the tests (since 2026-11-26)

    ./setest -l t                  # list all suites and test cases
    ./setest -s 12 t               # suite 12 only
    ./setest -s 1,5-7,6.3 t        # suites 1, 5 to 7, and test case 3 of suite 6
    ./setest -s 8.2-4,9.1.12 t     # test cases 2 to 4 of suite 8, iteration 12 of 9.1
    ./setest -s 6 -l t             # list the test cases of suite 6

Selectors are separated by commas; suite and test case may be ranges,
the iteration is a single number. -s and -l work only in test mode (a
partial t.exp written with -g would replace the complete one). Each
failure report starts with the -s selector that repeats it.
If there are failures, the last line gives the failed iterations per
suite, e.g. "failed iterations per suite: 6: 12, 15: 57".

Comments: since 2026-11-26 a section line may have a comment
("ITERATION  # text"). Before, such a line was not recognized as a section,
and the values after it were ignored (the previous iteration's values
were found first). This had disabled two iterations: 1.1 "equatorial
before ecliptic" (t.fix line 35) and 7.1 swe_nod_aps() for the Sun (line
659, "enable only later" after a bugfix in 2.05). Both now run (+33
iterations); all other values of t.exp are unchanged.


# Findings of the new suites (26-nov-2026), summary

Details in the sections of the suites. Fixed = in /home/se3work only,
SE2 (/home/swehome) unchanged.

| Finding | Suite | State |
|---|---|---|
| section lines with a comment were not recognized; 1.1 and 7.1 iterations silently ignored | reader.c | fixed (6dc1f7c) |
| SE3 segfix not applied: results in file overlaps depend on history | 15.2 | fixed (0efed94) |
| sweph(): a file opened by an evaluation within a day of the swe_calc() date (true node, osc. apogee, topocentric speeds) got tnom1 = 0 (tjd_nom compared with tjd, not tsel): history before JD 0 (true node 19.9, apogee 25.5 mas at -4800), reopens after; the previous file opened at every file open (James, groups.io #13627) | 15.5 | fixed (29-nov-2026) |
| heliocentric positions astrometric (SEFLG_NOABERR forced): Horizons q31 / LT+S vectors from 500@10 include the aberration of the Sun's barycentric velocity, about 10 mas | 1, 10, 11, 18, 42 | fixed by Dieter (29-nov-2026) for Moon and Mercury - Pluto: vs Horizons LT+S 0.001 mas (before 9.9 - 10.9); asteroids and Earth since 29-nov-2026 too (Dieter: "please do so"): aberration = Horizons LT+S - LT within 0.000 mas, Earth direct 0.001 mas (app_pos_etc_sun() used the Earth's velocity: 20.8", fixed) |
| swe_cs2timestr(): garbage for negative times | 14.5 | fixed (4696f28) |
| swe_cs2degstr(): wrong strings for negative values | 14.5 | fixed (261575d) |
| swe_cs2degstr(): truncated seconds, the others round | 14.5 | fixed (d060bb4) |
| swe_get_astro_models(): crash with sdet NULL, "(null)" with samod NULL | 13.4 | fixed (929754a) |
| swephprg3.md 3.5: "swe_calc_ut(), swe_calc_ut()" | - | fixed in /udn/doc |
| UTC after the leap-second table: swe_utc_to_jd() and swe_jdet_to_utc() disagree | 12 | fixed (cefe296, 27-nov-2026, with Dieter): no UT1 rule |
| swe_calc_ut() without ephemeris flag: no SEFLG_SWIEPH in the return value, swe_calc() called twice | 13 | fixed (f6a674e, 27-nov-2026, with Dieter): line active again |
| Moon apparent speed: change of light-time neglected (0.19 arcsec/day) | 18.1 | open; same convention as the JPL Horizons velocity |
| Moon light-time computed in one pass: astrometric/apparent Moon wrong by up to 1.2 mas (3.3 m), plus jumps of 0.3 mas from rounding of t - light-time | (Horizons) | second pass fixed in SE3 (rounding jumps remain) |
| apparent distance speed changed by aberration (1.8e-6 x distance per day); cause (27-nov-2026 11:17): the speed term for the change of the aberration, dt * Earth's acceleration (xobs - xobs2), is added as a whole vector, its radial part changes the distance speed by (a . u) / c * distance; the geocentric Sun has no such term at all: its speed 5.9e-7 deg/day off the derivative (with the transverse term 9.9e-10, /udn/test3x/setest_fixes/tools/sunacc.c) | 18.1 | FIXED 28-nov-2026 (Dieter: "apply all the patches 1, 2, 3 and 4"): moon_lt_rounding, moon_lt_speed, aberr_speed_radial, lunar_points_equ_speed applied in se3work; 29.2, 49.3 now checks; Moon vs Horizons derivative tolerance 3e-4 geocentric (as the planets), 0.003 topocentric |
| heliocentric speed of Mercury differs from the derivative of its positions by 0.57 arcsec/day | 18.1 | no error: equals the JPL Horizons velocity; SE uses two speed conventions (geocentric planets with the change of light-time, heliocentric and Moon without) |
| latitude speed with nutation off by 0.047 arcsec/day | 18.1 | fixed (175780b, 27-nov-2026): the rotation of the speed into the ecliptic lacked the rate of the obliquity (mean and nutation); (/udn/test3x/setest_fixes/frame_speeds.diff) |
| Moon rise/set, fast method at latitude 60: up to 0.43 s | 19.1 | open |
| Moon transit: 4 iterations neglecting the Moon's motion: up to 0.79 s | 19.2 | fixed in SE3 (calc_mer_trans) |
| fixed star transits: star position not recomputed: Polaris up to 1.8 s | 19.6 | fixed in SE3 (calc_mer_trans) |
| lunar eclipse maximum: radii of Earth and Sun in the search, up to 5.7 s from NASA's greatest eclipse | 20.4 | fixed in SE3 (swe_lun_eclipse_when) |
| solar eclipse and occultation maximum (global): radii in the search, up to 7.0 s from NASA's greatest eclipse | 21.1, 21.3 | fixed in SE3 (least distance of the shadow axis) |
| occultation maximum (local): radii in the search, up to 1.1 s | 21.4 | fixed in SE3 (occult_when_loc) |
| lunar eclipse maximum near the shadow axis: 0.2 s (sharp maximum of the angle) | 20.4 | fixed in SE3 (1 + cos) |
| swe_nod_aps() mean apsides: latitude speed = latitude one day later (Moon 4.8 deg/day), geocentric longitude speed up to 0.2 deg/day | 22.2 | fixed (6b76789, 27-nov-2026) |
| Sunshine house cusp speeds up to 0.33 deg/day off at latitude 60 | 22.1 | convention (solar declination held fixed); kept, comments 27-nov |
| swe_calc_pctr(Earth) with nutation up to 0.3 mas (apparent 1 mas) from swe_calc() | 22.6 | open |
| swe_sol_eclipse_when_glob() with combined types without SE_ECL_CENTRAL/NONCENTRAL: no eclipse, 30 s search, misleading error | 23.4 | fixed (3edc887, 27-nov-2026; eclipse_types.diff, also CENTRAL or NONCENTRAL alone, and the occultation search: see 40) |
| swe_sol_eclipse_how() magnitude vs 2nd/3rd contact: up to 3 s (lunar radius 0.99916 in the contact search only) | 23.2 | convention since 28-nov-2026 (Dieter, NASA): the type of how() changes at the returned 2nd/3rd contacts (radius of the umbra; before 2.2 - 2.4 s off); attr[0] keeps the full radius and reaches 1 2.3 s before/after (tools/sol_how_contacts.c) |
| swe_refrac() apparent -> true: negative refraction near the zenith (1.5 arcsec), round trip up to 6 arcsec | 24.4 | open |
| SE_CHIRON, SE_PHOLUS vs asteroid numbers 2060, 5145: up to 26 mas (different files) | 24.3 | open (data) |
| topocentric observer placed with mean sidereal time on the mean equator: direction up to 9 arcsec off, topocentric Moon up to 0.16 arcsec (Horizons: 163 mas, with the fix 10 mas) | 25.1 | fixed (aacc132, 27-nov-2026) |
| five error messages end with a newline; typo "occulation" | 26.3 | open (cosmetic) |
| invalid input without error: unknown house letter = Placidus, invalid sidereal mode = Fagan/Bradley, calendar letter 'x' = Julian | 27 | open (document?) |
| eclipse, rising and heliacal functions change the topocentric observer (swe_set_topo() internally, not restored, not documented) | 28.3 | documented (28-nov-2026, Alois: swephprg3.md section 11 "Functions that change the geographic position"; no code change); fixed in 3.01.00 (v31, 13-dec-2026): the functions keep the position of the caller (swi_topo_save()) |
| topocentric (and SEFLG_SPEED3) speeds: calc_speed() returns the derivative at t + dt instead of t; topocentric Moon up to 1.3e-3 deg/day (4.7 arcsec/day) | 29.1 | fixed (146df62, 27-nov-2026) |
| Delta T, default model: jumps of 1 ms at 18 of the 38 spline knots from -100 to 1959 (coefficients with 3 decimals: the end of a segment and the start of the next differ by 0.001 s; the Moon moves 0.5 mas in 1 ms) | 33.2 | open (data; published table not checked, HMNAO page HTTP 503) |
| Delta T, model 1 (SE 1.00 - 1.63): jump of 62.4 s at 1620 and 11.9 s at 948; comment "Borkowski, before 948 and between 1600 and 1620", but the code uses Stephenson/Morrison 1984 up to 1620 (swephlib.c:2696, 2702) | 33.1 | open (old model, kept for compatibility) |
| Delta T table: 2023.0 = 69.2093 instead of 69.2039 (USNO deltat.data, IERS C04: digits transposed, 5.4 ms); 2026.0 = 69.05 is the prediction of 2022 (IERS: 69.1099): Delta T 0.06 s off on 2026-01-01, 0.12 s on 2026-10-27 (1.8 arcsec Earth rotation); 2027.0 69.14 vs Bulletin A 69.31 | 33.5 | fixed (46c02fe, 27-nov-2026: 2023.0 and 2026.0); predictions from 2027.0 open |
| sidereal time jumps by -0.007 s at 1850 and -0.125 s (1.9 arcsec) at 2050: constant offsets SIDT_LTERM_OFS0/1 (SE 2.02) fit Delta T 6.9 s / 121.0 s, sidtime_long_term() changes by 0.002738 s per second of Delta T (mean Sun at TT) | 34.1, 34.3 | fixed (d3e75d9, 27-nov-2026); question to Dieter: Delta T dependence of the long-term model (0.84 deg at -3000) |
| speeds of date: swi_precess_speed() adds only the precession rate in longitude (Vondrak, also with Owen positions), not the motion of the ecliptic: equatorial speeds up to 3.4e-7, ecliptic latitude speeds up to 4.2e-7 deg/day (geometric, without nutation) | 35.2 | fixed (175780b, 27-nov-2026): 7e-11 |
| apparent speeds: the change of light-time is taken over one day (backward difference, app_pos_etc_plan, _osc, swe_calc_pctr): Mercury up to 3.5e-6 deg/day (12 mas/day), Mercury from Venus 5.4e-6; the aberration part leaves 5.8e-7 (Sun) | (tools) | fixed (5337c80, 27-nov-2026: 0.001 day, Mercury 1.3e-7) |
| swe_set_interpolate_nut(FALSE): positions of a date computed with interpolation stay in the caches (Moon 1.45 mas off); interpolation error 2.95 mas (code comment: about 3 mas), Moon speed 13.6 mas/day; function not in swephprg3.md | 36 | fixed (52ddb26, 27-nov-2026) |
| stale caches: obliquity and nutation are cached by date only; swe_set_astro_models() resets nothing (Sun 95.6 mas at the same date; J2000 obliquity kept for all dates: SEFLG_J2000 latitude 42 mas), SEFLG_JPLHOR_APPROX toggled at the same date 54 mas; t.exp of 1.1.213 was recorded after 1.1.212 (same date) and is 40 mas off its standalone result | 37, 1.1.213 | fixed (ea9c432, 27-nov-2026) |
| file boundaries: 48 of 50 boundaries of the 600-year .se3 files join without jump (planets 0.000 mas, Moon <= 0.019); at -12600 and -4200 (seplm132.se3, seplm42.se3 rebuilt singly on 22-nov for the segfix rule) jumps up to 0.70 mas (Pluto), Moon 0.20, Pallas 2.24, Vesta 1.78 | 38 | kept (28-nov, Alois): jumps of 0.02 - 0.71 mas (planets), up to 2.2 mas (Pallas) at two dates, within the compression precision; no rebuild. Open (docs): swephprg3.md:1801 "barycentric Sun 0.1 arcsec" contradicts 02_ephemerides.md (0.17 km; measured up to 0.22 arcsec) |
| horizontal house system H: in the tropics cusp 1 lies in the western half for up to 50 % of ARMC (equator; 36.7 % at 10, 18.3 % at 20 deg; 0 % outside), documented "located precisely in the east" (06_houses.md:137); cusps then clockwise; over latitude 180 deg jumps at the equator and at -eps ; the same for the Munkasey co-ascendant ascmc[6] (39.4) | 39.3 | FIXED 27-nov (Dieter: cusp 1 always east): horizon_cusp1_east patch; cusps 1 - 3, 11, 12 now turn by 180 deg where the ecliptic passes the zenith (39.1 records it) |
| swe_lun_occult_when_glob() ignores SE_ECL_CENTRAL / NONCENTRAL when a type is given (both bits always added; TOTAL | CENTRAL returned 2 non-central of 6 Venus occultations, TOTAL | NONCENTRAL 4 central); SE_ECL_CENTRAL or NONCENTRAL alone (eclipses and occultations): no result, 30 - 60 s search to the end of the ephemeris, ERR with an ephemeris-file message | 40 | fixed (3edc887, 27-nov-2026) |
| swe_sol_eclipse_where() / swe_lun_occult_where(): geographic position off the shadow axis (latitude of the point scaled for the oblateness, iterated scale factor): vs NASA central line 2017-08-21 and 2024-04-08 1.3 - 45 km, along the central line Sun and Moon centres up to 4.3 arcsec apart ; the iterated scale factor also makes central line begin/end up to 13 s and P1/P4 up to 16 s wrong (independent geometry) and misses the partial occultation of Jupiter 2001-05-21 | 41 | fixed (c2a6016, 27-nov-2026: NASA 0.02 - 0.16 km (2017), 0.65 - 3.1 km (2024); central line 0.18 s; P1/P4 6.2 s; U1/U4 0.35 s (now 6.8 s); Jupiter found) |
| swe_pheno() magnitudes vs JPL Horizons: Saturn 0.034 mag too bright on 2025-05-04 (Sun and Earth on opposite sides of the ring plane: B must be 0, the code takes the mean tilt; code comment "< 0.02m"); Pluto without a phase term (-0.041 mag/deg); Mars 0.051, Uranus 0.026 as stated in the code | 42 | Saturn fixed (8e9b9ea, 27-nov-2026); Pluto open |
| swe_rise_trans() fast method (default; Sun up to latitude 65, Moon and planets up to 60; not documented, nor SE_BIT_FORCE_SLOW_METHOD): up to 13 s off the slow method at these limits, a moonset missed at 60 N on 2025-07-10; the slow method is exact (0.003 s) also for grazing polar sunsets | 43 | FIXED 27-nov (Dieter: if below 1 s): limits 63 (Sun) and 56 (Moon, planets); 2025: Sun 0.85 s, Moon 0.71 s, no different events |
| eclipse/occultation attr[2] (obscuration, documented as "fraction of the disc covered"): for SE_ECL_TOTAL the ratio of the disc areas, i.e. more than 1: total solar eclipse 1.118, total occultation of Venus 33486, of Jupiter 3118 (also in t.exp of 8.7) | 45 | KEPT (Dieter 28-nov: the ratio shows how much larger the lunar disc is); 514da09 reverted, docs say it |
| eclipse attr[8] "magnitude acc. to NASA" for total and annular eclipses = attr[1] (documented), 0.0008 - 0.0009 larger than NASA's catalog (NASA = ratio * 0.99916, the radius SE uses for 2nd/3rd contacts) | 41.6 | fixed (28-nov-2026, Dieter: agree with NASA): attr[1], attr[8] with the radius of the umbra: 41.6 0.00001; 440 central eclipses 1901 - 2200 0.00009 (tools/sol_cat_k.c) |
| eclipse attr[8] "magnitude acc. to NASA" for non-central total and annular eclipses: NASA's catalog gives the fraction of the diameter covered (attr[0]; 13 of 13 eclipses 1901 - 2200 within 0.0007), attr[8] is the ratio attr[1]: up to 0.044 off (2043-04-09: 1.0418 vs 1.0095) | 47.1 | fixed (28-nov-2026): attr[8] = NASA's fraction of the diameter (Besselian, both radii; swecl.c nasa_magnitude()): 47.1 0.00005, 13 eclipses 1901 - 2200 0.00010 |
| swe_sol_eclipse_when_loc() near the annular/total transition: the 2nd/3rd contacts mix the full lunar radius (dc[1] at the maximum) and the radius * 0.99916 (dc[0], dc[2], refinement): totality -2.3 s, -0.03 s, 0.002 s instead of about 3 s, with patch 10 once 14719 s; the same in swe_lun_occult_when_loc(): near the limit of an occultation of Venus durations of -653 to 4640 s, and contacts of normal star occultations 0.067 - 0.14 s off (with the patch 0.002 - 0.011 s) | 23.5, 23.6, 23.3, 8.7 | fixed (20220d9, 27-nov-2026); since 28-nov-2026 the local type also with the radius of the umbra (occultations too, Alois 28-nov: 23.6.4 - 23.6.13 partial instead of total without 2nd/3rd contact), no 'total without 2nd/3rd contact' (23.5: 3 places partial and 5 annular instead of total, 2 annular with 3.3 and 3.8 s instead of partial) |
| eclipse types at the annular/total limit differ from NASA's catalogs (1901 - 2200: 1948-05-09, 2146-03-12, 2191-04-23 NASA annular, SE hybrid; 2172-10-17 NASA hybrid, SE total); with SE's ratio * 0.99916 all four agree | 47 (scratch) | fixed (28-nov-2026, Dieter: factor for all umbral quantities): 0 of 687 eclipses 1901 - 2200 differ (before 5, also 1927-01-03 NASA A, SE H; tools/sol_cat_k.c) |
| planetary moon files sepm9402.se1 (Deimos), sepm9601.se1 (Mimas), sepm9808.se1 (Proteus): segments with more coefficients than the order allows (e.g. 48 instead of 38); swe_calc() fails on 3.7 - 6.7 % of the dates from 2142-04-12, 2127-05-02, 2037-10-23 | 48.1 | FIXED 27-nov: cause = 3-byte segment index, files > 16 MiB (see Suite 48); rebuilt shorter, installed as80 + wwx, chopt3 checks the size; 48.1 checks it too |
| Triton and Nereid relative to Neptune's barycentre differ from Horizons (nep098) by 61 - 365 km, smoothly with the orbital period; Proteus 3 km: another solution than Horizons' | 48.2 | kept (28-nov, Alois): JPL changed nep097/nep105 (March 2026 files) to nep098; at most 0.017 arcsec from Earth |
| docs: planetary moon files "1900 to 2047" (02_ephemerides.md:295); now 1800 - 2199, Phobos 1899 - 2047, Proteus to 2099 | 48 | open (doc) |
| swe_nod_aps() with SEFLG_J2000: adds the nutation (13.9 arcsec at J2000.0; swe_calc() does not) and turns the points of date to the equator with the J2000 obliquity: perihelion latitude off by (eps(t) - eps(J2000)) * sin(lon), Mercury 11.4 arcsec in 2025, 466 in 3000; with SEFLG_SIDEREAL also the nutation added (sidereal = tropical - ayanamsa + nutation, up to 17 arcsec) | 46.2 - 46.4 | fixed (ad954ca, 27-nov-2026) |
| swe_set_sid_mode() with SE_SIDBIT_PREC_ORIG replaces the precession and nutation models (IAU 1976 / Newcomb with their nutations) and never restores them: after a later swe_set_sid_mode() without the bit all calculations, also tropical ones, keep the old models (tropical Sun in -3000 +33 / +72 arcsec, 2025 +0.07 arcsec) | 28.4 | fixed (e2af43c, 27-nov-2026) |
| swe_set_astro_models() for versions before 2.00 also sets their tidal acceleration; swe_set_astro_models("") does not set it back: Delta T in -3000 246 s ("SE1.80") or 444 s ("SE1.70") off, Moon at a given UT in -3000 136 arcsec | 28.5 | fixed (87e4ca0, 27-nov-2026) |
| swe_nod_aps() osculating: the positions from swe_calc() (J2000 frame) get the frame bias a second time in swi_plan_for_osc_elem(): about 0.02 arcsec in all frames, nodes of low inclination orbits up to 0.29 arcsec | 7, 46.2, 46.3 | fixed (c0849b4, 27-nov-2026) |
| swe_sol_eclipse_when_loc() leaves tret[5], tret[6] (sunrise, sunset during the eclipse) as the caller had them if there is none (garbage or values of an earlier call) | 23.8 | fixed (5e23d60, 27-nov-2026) |
| IAU 2000B nutation (the default) without its fixed offsets -0.135 mas (dpsi), +0.388 mas (deps) (ERFA nut00b.c Note 7): vs the IAU SOFA value Nut00b +0.133 / -0.388 mas; SOFA values of the other models (2000A, 1980, obliquities, GMST) within 0.0002 mas | 13.7 | question; option patch tested (/udn/test3x/setest_fixes/nut2000b_offsets_OPTION.diff) |
| swi_get_observer() neglects the frame bias, but the observer is added to the Earth in the ICRS: up to 0.72 m, topocentric Moon up to 0.4 mas; found with the Horizons site coordinates (Dxy, Dz vary with the date after observer_nutation.diff) | 25.4 | fixed (6865952, 27-nov-2026) |
| observer ellipsoid a = 6378136.6 m, 1/f = 298.25642 (AA 2006), not WGS84 as Horizons and GPS: 0.40 - 0.46 m, topocentric Moon up to 0.27 mas; the docs do not name the ellipsoid | 25.4 | CHANGED 27-nov: WGS84 (Dieter, Alois); 25.4 now checks 0 within 6 mm; docs still to name it |
| built-in galactic centre ",SgrA*" (get_builtin_star(), used by the SE_SIDM_GALCENT_* ayanamsas) has the ICRS numbers of sefstars.txt but epoch 2000 (FK5): 34 mas from "Galactic Center"; ayanamsas 20 - 23 mas | 24.6 | fixed (e127a60, 27-nov-2026) |
| sefstars.txt: stale second "Virgo Cluster" record (1.1 deg, returned by name), "Proxima Centauri,alCen" with the data of alpha Centauri; names with several records: the record found is unspecified (qsort/bsearch) | 24.7 | FIXED 27-nov: sefstars_duplicates.diff installed in /home/ephe, fixstar_equal_keys.diff in SE2 (as80, wwx) and SE3; swe_fixstar2() = swe_fixstar() (first record of the file) |
| built-in elements of Kronos (swemplan.c, used without seorbel.txt): semi-axis 64.81960 instead of 64.81690 (seorbel.txt): -19.7 arcsec in 2025 | scratch (tools/kronos.c) | fixed (f212b21, 27-nov-2026) ; Dieter 28-nov: "I can't find the original data, but I think you're right") |
| topocentric Moon, apparent: speed from three positions over +- 0.00005 day, the light-time epoch rounded to a JD: up to 1.7e-3 deg/day (6 arcsec/day) off the derivative; vs the derivative of JPL Horizons' positions up to 0.21 arcsec/hour (49.3; the derivative of SE's positions 0.0053) | 29.2, 49.3 | FIXED 28-nov-2026 (Dieter: "apply all the patches 1, 2, 3 and 4"): moon_lt_rounding, moon_lt_speed, aberr_speed_radial, lunar_points_equ_speed applied in se3work; 29.2, 49.3 now checks; Moon vs Horizons derivative tolerance 3e-4 geocentric (as the planets), 0.003 topocentric |
| Moon light-time step (app_pos_etc_moon()): (a) the Moon is computed at t - dt rounded to a double (2^-31 day = 40 microseconds near JD 2.46e6): positions jump by up to 0.3 mas (light-time only position minus an independent one -0.129 to +0.118 mas within an hour, 2023-02-25), same with de441.eph; this is the cause of 29.2 and moves local eclipse maxima (21.2: 0.149 s from the least topocentric distance); (b) the speed is the velocity of the light-time corrected state without the factor 1 - d(dt)/dt, the convention of the heliocentric planets and of JPL Horizons' vectors with VEC_CORR=LT (row "heliocentric speed of Mercury"), not that of the geocentric planets: geocentric Moon speed 0.0056 arcsec/hour (3e-6) off the derivative of JPL Horizons' positions (49.2); (a) and (b) together: the Moon speed up to 9.6e-5 deg/day off the derivative of SE's positions | 49.2, 29.2, 21.2 | FIXED 28-nov-2026 (Dieter: "apply all the patches 1, 2, 3 and 4"): moon_lt_rounding, moon_lt_speed, aberr_speed_radial, lunar_points_equ_speed applied in se3work; 29.2, 49.3 now checks; Moon vs Horizons derivative tolerance 3e-4 geocentric (as the planets), 0.003 topocentric |
| no polar motion: the site (ITRS) is turned with the sidereal time as if it were in the frame of the true pole; 2025-01-01 the site is off by 0.097 arcsec in latitude and 0.351 in longitude (about 3 m and 7 m at 47 N), the topocentric Moon up to 4.4 mas vs JPL Horizons; with the polar motion of IERS 20 C04 applied to the site 0.70 mas; swecl.c:502 names polar motion as an error source of the eclipse geography, the manuals do not mention it | 49.4 | documented 28-nov-2026 (Alois): swephprg3.md section 11, SE2 swephprg.md swe_set_topo() |
| ephemerides evaluated with TT as TDB (sweph.c:1843, "maximum error < 0.002 sec ... < 0.001 arcsec for the moon"): the Moon (de441.eph) up to 0.84 mas off Horizons, 0.24 mas at TT + (TDB - TT) (0.015 with moon_lt_rounding.diff); the Sun and planets up to 0.09 mas, at TDB 0.006 mas; the manuals do not say it; the TDB formula commented out at sweph.c:1847 divides seconds by 8640.0 instead of 86400 (factor 10, if it were enabled) | 49.5, 49.6 | design as documented in the code; documented 28-nov-2026 (Alois): swisseph3 02_ephemerides.md "How a position is computed", SE2 swisseph.md (Horizons comparison) |
| lunar_osc_elem(): the true node and the osculating apogee are turned to the equator of date without the rate of the obliquity (as app_pos_rest() before frame_speeds.diff): true node declination speed 2.0e-5 deg/day off the derivative (18.1 1.16e-5, within its tolerance); intp_apsides(): the light-time loop starts at i = 1 (x not corrected; interpolated apsides up to 6.4 mas); observations: osculating apogee speed 1.35e-5 deg/day off (step NODE_CALC_INTV 0.0001 day), interpolated apogee latitude speed 1.86e-5 (central difference over 0.1 day) | 18.1 | FIXED 28-nov-2026 (Dieter: "apply all the patches 1, 2, 3 and 4"): moon_lt_rounding, moon_lt_speed, aberr_speed_radial, lunar_points_equ_speed applied in se3work; 29.2, 49.3 now checks; Moon vs Horizons derivative tolerance 3e-4 geocentric (as the planets), 0.003 topocentric |


# External references (overview, 27-nov-2026)

Test cases that compare SE with data from outside the library (details and
findings in the sections of the suites; generators of the data files in
setest/data/README):

| test | reference | quantity | agreement (state 27-nov-2026) |
|---|---|---|---|
| 12.5 | IERS Leap_Second.dat | TT - UTC at the 28 leap seconds | 2e-5 s (resolution of a JD) |
| 13.7 | IAU SOFA test values (ERFA t_erfa_c.c) | nutation, obliquity, GMST, GAST | 0.0002 mas; IAU 2000B offsets missing (0.39 mas, option patch); GAST conventions recorded |
| 13.8 | IAU SOFA matrices | bias - precession - nutation | IAU 2006 0.001 mas, IAU 1976/1980 exact |
| 24.5 | IAU SOFA test star (eraAtcc13, eraAtci13) | astrometric and apparent place | 0.03 mas = Roemer effect, with it 0.0024 mas |
| 25.4 | JPL Horizons site header (WGS84) | observer position | within 4.5 mm since WGS84 (27-nov; before ellipsoid 0.40 - 0.46 m); tilt up to 290 m (patches 1, 20) |
| 25.5 | JPL Horizons quantity 4 (airless), IERS 20 C04 | azimuth, altitude of Sun and Moon | Moon 0.17 arcsec (patch 1: 0.03), Sun 0.03 |
| 26.4 | JPL Horizons quantity 1 from 500@4, 500@5 | swe_calc_pctr() | DE441 0.033 mas, compressed 0.59 mas |
| 32 | JPL DE441 file | compressed ephemeris | see suite 32 |
| 33.4, 33.5 | JPL Horizons TDB - UT; IERS 20 C04 | Delta T | Horizons 0.8 ms; C04: table 2023.0, 2026.0 (patch 13) |
| 41.1, 41.6 | NASA path tables, Saros catalog | central line, greatest eclipse | up to 45 km (patch 10: 0.16 km) |
| 41.7 | EclipseWise (Espenak), 2024-04-08 | maximum, place, contacts | 0.01 s, 0.8 km (patch 10: 0.04 km) |
| 42.1, 42.2 | JPL Horizons quantities 9, 10, 13, 23 | magnitudes, phase angles | phase angles equal; Saturn 0.034 mag (patch 11) |
| 44.1 | JPL Horizons vectors of the Moon | true node, osculating apogee | 0.24 / 0.08 arcsec |
| 45.3 | NASA lunar eclipse catalog | 21 eclipses 1087 - 2960 | gamma 0.0001, time 0.4 - 12 s |
| 46.1, 46.2 | JPL Horizons osculating elements | orbital elements, swe_nod_aps() | a, e 3.6e-8; SEFLG_J2000 of swe_nod_aps() (patch 15) |
| 47.1, 47.2 | NASA SEcat5, LEcat5 2001 - 2100 | all 452 eclipses | types and Saros equal; time 0.55 s / 1.0 s |
| 48.2, 48.3 | JPL Horizons vectors and quantity 1 | planetary moons | 0.05 km, 0.6 mas; Triton, Nereid, Proteus: other solution |
| 49.1, 49.2 | JPL Horizons quantities 45, 46 (ICRF apparent RA/Dec, rates) | apparent speeds | derivative of Horizons' positions 7e-5 arcsec/hour (Moon 0.006); Horizons' rates are not that derivative (planets 0.022, Moon 0.15) |
| 49.3, 49.4 | JPL Horizons quantity 45, topocentric; IERS 20 C04 polar motion | topocentric Moon speed and position | derivative of positions 0.0053 arcsec/hour, speed 0.21 (finding 29.2); position 4.4 mas, with polar motion 0.70 mas |
| 49.5, 49.6 | JPL Horizons quantity 45, de441.eph | geocentric Moon, Sun, planets, TT and TDB | at TT Moon up to 0.84 mas, planets 0.09 (SE uses TT as TDB); at TT + (TDB - TT) Moon 0.24 mas (0.015 with moon_lt_rounding.diff), Sun and planets 0.006 mas |


# Suite 12: UTC, time zones and calendar dates (2026-11-26)

swe_utc_to_jd(), swe_jdet_to_utc(), swe_jdut1_to_utc() with round trips
(leap second 2016-12-31 23:59:60, invalid leap second 2015, 1972, before
1972, Julian calendar, invalid dates), swe_utc_time_zone() there and back,
swe_date_conversion() (leap years, invalid dates), swe_day_of_week().

Finding: for dates after the leap seconds table, where Delta T - leap
seconds - 32.184 s >= 1 s, swe_jdet_to_utc() returns UT1, but SE3
swe_utc_to_jd() (unlike SE2) still treats the input as UTC; the round trip
fails (2100: 24.4 s, 3000: 53.7 min). Fixed on 27-nov-2026 (cefe296), as
agreed with Dieter (/hm/se3_questions_dieter_20261126.md): no more leap
seconds are expected, so the fixed 37 s of swe_utc_to_jd() is right; the UT1
rule of swe_jdet_to_utc() is removed. The iterations of 2100 and 3000 now
have roundtrip: 1 and pass.


12.5 (added 27-nov-2026): the leap seconds of swe_utc_to_jd() vs the IERS
list Leap_Second.dat (hpiers.obspm.fr, updated through Bulletin C 72, July
2026; setest/data/iers_leap_seconds.inc): TT - UTC at 0h UTC of each of the
28 dates 1972 - 2017 and 1 s before agree (2e-5 s, the resolution of a JD).
No finding.

# Suite 13: Delta T, tidal acceleration, models, sidereal time (2026-11-26)

swe_deltat_ex() from 13000 BCE to 17000 CE (around -720 closely),
swe_set_tid_acc()/swe_get_tid_acc(), swe_set_delta_t_userdef() (with
swe_calc_ut() = swe_calc() at jd + Delta T), swe_set_astro_models() /
swe_get_astro_models() for the model sets of SE1.70 to SE3.00 and explicit
model numbers, swe_sidtime0() = swe_sidtime() with true obliquity and
nutation, swe_set_interpolate_nut(). TEARDOWN restores all settings
(swe_close(), Delta T automatic, no interpolation).
In t.fix the SE_TIDAL_* constants cannot be used (parenthesized negative
values), the numbers are written instead.

Findings (SE3, 26-nov-2026):
- swe_calc_ut(jd, ipl, SEFLG_SPEED, ...) returns 256, SE2 returns 258:
  without an ephemeris flag in iflag, SE3 does not set SEFLG_SWIEPH in the
  return value (swephprg3.md 3.5: the return code contains the flag bits of
  the computation done). The .exp values (rc: 256) record this state.
  Cause: "iflag |= SEFLG_SWIEPH" in swe_calc_ut() is commented out
  ("deactivated by Dieter 20-oct-2026"), and swe_calc() removes the
  ephemeris bit if none was given. Side effect: swe_calc_ut() then always
  calls swe_deltat_ex() and swe_calc() a second time. Fixed on 27-nov-2026
  (f6a674e), as Dieter preferred: the line is active again (rc 258); no
  position in setest changed with it.
- swe_get_astro_models() wrote *sdet = '\0' before testing sdet != NULL (crash
  with sdet NULL), and with samod NULL its hint printed "-amod(null)+".
  Fixed in SE3 on 26-nov-2026; 13.4 calls it with sdet NULL. SE2 unchanged.

13.7 (added 27-nov-2026): nutation, mean obliquity and sidereal time vs the
reference values of the IAU SOFA library, as copied into ERFA's test
program t_erfa_c.c (github.com/liberfa/erfa; /udn/test3x/erfa), 13 values
at MJD 53736.0 and 54388.0, UT1 = TT. Agree within 0.0002 mas (tolerance
0.001 mas): IAU 2000A vs Nut06a (SE includes the IAU 2006 adjustments), IAU
1980 vs Nut80, mean obliquity IAU 2006 vs Obl06 and IAU 1976 vs Obl80,
swe_sidtime0() without nutation vs Gmst06 + Eect00 (with the IERS 2010
model swe_sidtime0() adds the complementary terms itself), IAU 1976
sidereal time vs Gmst82. Recorded (sofa_conv_mas):
- FINDING: IAU 2000B, SE's default nutation, vs Nut00b: dpsi +0.133 mas,
  deps -0.388 mas. SE lacks the fixed offsets -0.135 mas (dpsi) and
  +0.388 mas (deps) that IAU 2000B uses in lieu of the planetary nutation
  (ERFA nut00b.c lines 134-138, Note 7). Open; option patch
  /udn/test3x/setest_fixes/nut2000b_offsets_OPTION.diff (with it -0.0021,
  -0.0002 mas; it moves all apparent positions by up to 0.39 mas).
- Gst06a vs swe_sidtime() with IAU 2000A: +0.032 mas. swe_sidtime() passes
  the true obliquity to swe_sidtime0() for the equation of the equinoxes,
  SOFA uses the mean one (ee00.c Note 2 and line 73); dpsi * (cos(eps +
  deps) - cos(eps)) is +0.032 mas on this date. Not a defect.
- Gst00b vs swe_sidtime() (defaults): +0.084 mas = the missing 2000B
  offsets (+0.122 mas) + GMST of IAU 2006 instead of IAU 2000 (Gmst06 -
  Gmst00 = -0.070 mas) + the obliquity as above (+0.032 mas).
- Gst94 vs swe_sidtime() with IAU 1976 sidereal time and IAU 1980
  nutation: -0.400 mas. SE's IAU 1976 sidereal time has no complementary
  terms of the equation of the equinoxes (eqeq94.c line 78: 0.00264" sin(Om)
  + 0.000063" sin(2 Om), 0.432 mas on this date). Old model, no change
  proposed.

13.8 (added 27-nov-2026): the whole chain frame bias - precession -
nutation vs the SOFA matrices of t_erfa_c.c at TT = MJD 50123.9999. SE
has no matrix function; the matrix is applied to SE's geometric ICRS
vector of a body (SEFLG_TRUEPOS, J2000 frame for the IAU 1976 models,
which have no bias) and compared with SE's vector of date (SEFLG_NONUT
for the bias-precession matrices); largest angle of Sun, Moon, Mars,
Jupiter, Saturn, Neptune, Pluto. Pnm80, Pmat76, Pmat00 exact (0.0000
mas), Pnm06a and Pmat06 within 0.0010 mas, Pnm00a 0.0045 mas: SE adds the
IAU 2006 adjustments of the nutation (swephlib.c, "changes required by
adoption of P03 precession") also with the IAU 2000 precession (tolerance
0.01 mas). Pnm00b recorded: 0.407 mas, the missing fixed offsets of IAU
2000B (13.7); with the option patch 0.0017 mas.


# Suite 14: angle and centisecond utilities (2026-11-26)

swe_degnorm(), swe_radnorm(), swe_difdegn(), swe_difdeg2n(),
swe_difrad2n(), swe_deg_midp(), swe_rad_midp(), swe_csnorm(),
swe_difcsn(), swe_difcs2n(), swe_csroundsec(), swe_d2l(), swe_split_deg()
(7 combinations of round flags, zodiacal, nakshatra, keep sign/degree),
swe_cs2timestr(), swe_cs2lonlatstr(), swe_cs2degstr(). Tolerance 1e-12.

Findings (SE2 and SE3, same code):
- swe_cs2timestr() with a negative time returned garbage (e.g. "//:+':+'"
  for -64800000), because it used % on a negative value. Fixed in SE3 on
  26-nov-2026: negative times wrap into 0 .. 24h like times >= 24h
  (-64800000 -> 12:00:00, -51 -> 23:59:59); 14.5.12-17 test it. SE2 unchanged.
- swe_cs2degstr() with a negative value gave wrong strings: -8639999 ->
  "-23°-59'-59", -50 -> " 0°00'00" (sign lost). Fixed in SE3 on
  26-nov-2026: the result is the position within the sign (0 .. 30 degrees),
  negative values wrap like values >= 30 degrees (-1 degree -> 29°00'00,
  -50 cs -> 29°59'59, seconds truncated as before). SE2 unchanged.
- swe_cs2degstr() truncated the seconds (4999 cs -> " 0°00'49"), while
  swe_cs2timestr() and swe_cs2lonlatstr() round them (-> 00:00:50). Fixed in
  SE3 on 26-nov-2026: it rounds too, but a value below a multiple of 30
  degrees is never rounded up to it, i.e. never to the next sign
  (29°59'59.50 -> 29°59'59, -1 cs -> 29°59'59; like swe_csroundsec());
  14.5.18-22 test it.
  SE2 unchanged.


# Suite 15: ephemeris files, overlaps, time limits, version (2026-11-26)

swe_get_current_file_data() (file name without directory, range, DE
number) for the first and last file, around 1 BCE/1 CE and in the file
overlaps; time limits of Chiron, Pholus, Ceres, Vesta and of all files
(0.5 day inside and outside, error messages); swe_version(),
swe_get_denum(), swe_get_library_path().

Test case 15.2 (history independence in the file overlaps sepl_12/sepl_18
and sepl_18/sepl_24: same result after a date in the earlier or in the
later file, 10 bodies, 6 dates) needs the SE3 segfix
(/hm/segfix_se3_20261122b.diff), applied in /home/se3work on 26-nov-2026
(one hunk by hand, without the "#if 1" wrapper removed by the cleanup);
without it 57 of 60 iterations fail (0.1 - 0.3 mas).
The segfix also changed suite 11.1 at JD 2816788.0 (1.1.3000 12h, the
first day of sepl_30): by the SE2 rule this date is now computed from
sepl_24 (differences up to 1.4e-7 degrees = 0.5 mas, 42 iterations).

Test case 15.5 (added 29-nov-2026 after the report of James, groups.io
#13627, against SE2 2.10.04): true node, osculating apogee, topocentric
Moon and Sun, all with speed, stepped in 0.7 days over 400 days on both
sides of -4800 after one swe_close(), each result bit-identical to the one
with swe_close() before the call. A file opened by an evaluation within a
day of the swe_calc() date but not at it (lunar_osc_elem() at tjd -
NODE_CALC_INTV, topocentric speed at tjd -+ 0.0001) got tnom1 = 0, because
sweph() compared tjd_nom with tjd instead of tsel: before JD 0 the results
depended on the call history (7 of 1143 dates in each iteration; true node
19.9 mas, apogee 25.5 mas), after JD 0 the file was reopened at every call
(topocentric chart after swe_close(): 36 file opens instead of 4). Fixed in
sweph.c together with James' second point: the previous file is no longer
opened to see whether it exists each time a file is opened. 45900 results
(every file boundary -5400 .. 5400 +- 3 days, 200 random dates, 17 bodies, 4
flag sets; fresh, forward and backward) bit-identical before and after.


# Suite 16: fixed star magnitudes, lapse rate, heliacal helpers (2026-11-26)

swe_fixstar2_mag() = swe_fixstar_mag() (traditional name, Bayer
designation, unknown star), swe_set_lapse_rate() (it changes only the dip
of the horizon: tested with swe_rise_trans_true_hor(), horhgt -100;
swe_azalt() does not depend on it), swe_heliacal_angle(),
swe_topo_arcus_visionis(). swe_close() does not reset the lapse rate;
TEARDOWN sets it back to 0.0065.


# Suite 17: houses at polar latitudes (2026-11-26)

swe_houses_armc_ex2() with 8 ARMC values at latitudes 66.0, 66.56, 66.57
(polar circle 66.5607), 70, 80, 89.9, -70 for P K R C B O T, and at 66.0,
66.57, 80, -70 for U Y G E W M X H. P, K and G switch to Porphyry from
66.57 (rc -1, "within polar circle, switched to Porphyry"). For P K R C B
O T, where they compute, cusp 1 = ascendant and cusp 10 = MC is checked.


# Suite 18: invariants of swe_calc() (2026-11-26)

Self-checks that do not depend on the expected values in t.exp:
18.1 speed = derivative of the positions (4 points, 1/256 day, exact steps
in double; until 27-nov-2026 central difference over 0.001 day), 17 bodies,
7 dates, flags 0, TRUEPOS, J2000+NONUT, EQUATORIAL, HELCTR, BARYCTR;
18.2 SEFLG_XYZ = polar converted to cartesian (position and speed),
SEFLG_RADIANS = degrees converted; 18.3 SEFLG_EQUATORIAL = ecliptic rotated
by the true obliquity (positions; speeds only for J2000+NONUT), and true
obliquity = mean obliquity + nutation in obliquity (SE_ECL_NUT);
18.4 barycentric = barycentric Sun + heliocentric, heliocentric Earth =
- geocentric Sun (geometric, J2000, cartesian); 18.5 sidereal longitude =
tropical - ayanamsa (Fagan/Bradley, Lahiri, True Citra; with and without
nutation), same latitude. Bodies outside their range (interpolated apsides
after 3003) check only the error.

Measured maxima (tolerances.c, suite 18): conversions and flag relations
18.2 - 18.5 agree to 1.1e-13 degrees and 2.6e-14 AU (radians and
heliocentric Earth exactly). Speeds vs derivative of the positions
(27-nov-2026; with the central difference over 0.001 day the TRUEPOS
values were larger, e.g. Moon 2.7e-6, because the JD t +- 0.001 is rounded
to 4.7e-10 day):

| | apparent | SEFLG_TRUEPOS |
|---|---|---|
| longitude, deg/day | 1.6e-4 (Mercury heliocentric), Moon 5.1e-5 | 5.9e-6 (osculating apogee), Moon 6.3e-7 |
| latitude, deg/day | 1.3e-5 | 1.3e-5 |
| distance speed / distance, 1/day | 1.9e-6 | 1.3e-8 |

Findings (SE3; the code in question is the same in SE2), not changed.
"Off by" means: the speed returned by swe_calc() differs from the time
derivative of the positions returned by swe_calc() itself. It is a consistency check, not a comparison
with an external reference (JPL Horizons).
- Moon, apparent: longitude speed off by up to 5.3e-5 deg/day (0.19
  arcsec/day; with TRUEPOS 2.7e-6, with NOABERR still 5.3e-5, so it comes
  from the light-time; remeasured 27-nov-2026 with exact steps and the
  second light-time pass: 5.1e-5, TRUEPOS 6.3e-7). app_pos_etc_plan() corrects the speed for the change
  of the light-time ("Apparent speed is influenced by the fact that dt
  changes with time"), app_pos_etc_moon() has no such correction.
  The geocentric astrometric Moon velocity (no aberration) equals the JPL
  Horizons velocity (VEC_CORR=LT) to 0.00003 arcsec/day, i.e. the same
  convention as Horizons (see the heliocentric finding below).
- Moon light-time (found 26-nov-2026 from the speed comparison; SE2 same
  code): app_pos_etc_moon() computes the light-time once, from the
  geometric distance at t, without a second pass (the planets have one).
  At 2000-01-01 the light-time is then 113 microseconds too long; the Moon
  moves about 30 km/s relative to the barycentre, so the astrometric and
  apparent Moon is wrong by up to 3.3 m, 1.2 mas. In addition the JD
  t - light-time is rounded to the double precision of a JD (40
  microseconds near JD 2.45e6), so the Moon jumps by up to 0.6 m (0.3
  mas) every 1 - 2 hours; that explains the differences of the position
  derivatives (0.02 - 0.17 arcsec/day). Compared with JPL Horizons over 2
  days in 2000 (401 samples, DE441): SE 0.99 mas mean, 1.24 max; with a
  second light-time pass (/udn/test3x/helspeed/moon_lt_iter.diff, tested
  in a copy) 0.11 mean, 0.23 max (rounding only); the same computation
  from SE geometric positions without the rounding: 0.02 mean, 0.04 max.
  Probably also the cause of the open "Moon 2 mas" in the Horizons suite.
  FIXED in SE3 on 26-nov-2026 (second light-time pass, commit see git log;
  t.exp regenerated: Moon positions changed by up to 3e-7 deg = 1.1 mas,
  occultation attributes 8.6/8.7 by up to 8e-5 deg). The rounding jumps
  remain (27-nov: cause and tested patch moon_lt_rounding.diff, 49.2).
  SE2 unchanged.
  At 2016-10-25 a further 0.8 mas along the orbit remain even for the
  exact computation, about 1.5 ms in time; possibly TDB - TT (SE uses TT
  as TDB), not verified. VERIFIED 27-nov-2026 (49.5): SE evaluates the
  ephemerides with TT as TDB (sweph.c:1843); de441.eph at TT + (TDB - TT)
  agrees with Horizons within 0.24 mas, 0.015 mas with moon_lt_rounding.diff.
- Apparent distance speed of the outer planets: aberration does not change
  the distance (Pluto 2000: equal to 1e-16), but it changes the distance
  speed (Pluto 2000: -7.914e-3, with NOABERR -7.962e-3 AU/day); error up
  to 1.8e-6 x distance per day.
- Heliocentric (and barycentric) apparent longitude speed of Mercury differs
  from the derivative of its positions by up to 1.6e-4 deg/day (0.57
  arcsec/day; with TRUEPOS 4.7e-7); already before the heliocentric
  light-time fix 8178d0a (SE2 built before it: 1.56e-4). NOT AN ERROR
  compared with JPL Horizons (/udn/test3x/helspeed, hel_speed.pl,
  results_261126.txt; DE441, VEC_CORR=LT from 500@10): the SE velocity
  equals the Horizons velocity to 0.00001 arcsec/day, and the Horizons
  velocity differs from the derivative of the Horizons positions by the
  same 0.56 arcsec/day. Both give the velocity of the light-time corrected
  state without the change of the light-time (factor 1 - d(tau)/dt).
  Geocentric planets in SE include that change (Mercury: SE velocity =
  derivative of the positions to 0.03 arcsec/day, but differs from the
  Horizons velocity by up to 0.40 arcsec/day); the geocentric Moon does
  not (SE velocity = Horizons velocity to 0.00003 arcsec/day). So SE uses
  two conventions for the speed.
- Latitude speed with nutation off by up to 1.3e-5 deg/day (0.047
  arcsec/day), also with TRUEPOS; with SEFLG_NONUT 3.5e-7. Probably the
  change of the true obliquity is not taken into account when the speed is
  rotated from the equator to the ecliptic (not verified in the code).

# Suite 19: invariants of rise/transit, house positions, phenomena, calendar (2026-11-26)

Self-checks: 19.1 swe_rise_trans() rise and set of the centre without
refraction (SE_BIT_DISC_CENTER | SE_BIT_NO_REFRACTION, fast method and
SE_BIT_FORCE_SLOW_METHOD): the true topocentric altitude at the returned
time is 0, checked as time (altitude / its rate over 1 s); 19.2 upper and
lower transit: topocentric hour angle 0 or 180 degrees, as time (19.6 the
same for fixed stars); 19.3
swe_house_pos() of each cusp of swe_houses_armc() = its house number, 25
house systems; 19.4 swe_pheno(): phase = (1 + cos(phase angle)) / 2,
elongation = angle between Sun and body from swe_calc(); 19.5
swe_julday(swe_revjul(jd)) = jd in both calendars from -13000 to +17000,
swe_get_ayanamsa_ut(jd) = swe_get_ayanamsa(jd + Delta T).

Measured maxima: 19.3 house position 3.0e-8, 19.4 and 19.5 exact (7e-14).
Rise/set and transit as time:

| | Sun, Mars, Jupiter | Moon |
|---|---|---|
| rise/set, fast method, \|lat\| < 60 | 0.002 s | 0.012 s |
| rise/set, fast method, lat 60 | 0.006 s | 0.43 s |
| rise/set, slow method | 0.007 s | 0.007 s |
| transit (since the fix below) | 0.00002 s | 0.00002 s |

Findings:
- Moon rise/set with the fast method (not changed) (rise_set_fast(), used up to
  latitude 60, Sun 65) has a fixed number of iterations (nloop = 4 for
  the Moon); at latitude 60 the returned time is up to 0.43 s off (slow
  method: 0.007 s).
- Moon transit: calc_mer_trans() made 4 iterations with the step
  mdd / 361 degrees per day, i.e. it neglected the Moon's own motion in
  right ascension (about 13 degrees per day); the returned time was up to
  0.79 s off (Sun, planets 0.00003 s). FIXED in SE3 on 26-nov-2026: step
  mdd / (360.985647 - speed in right ascension); now 0.00002 s; t.exp: the
  Moon transit times of 19.2 changed by up to 0.84 s. SE2 unchanged.
- Fixed star transits: calc_mer_trans() did not recompute the star's
  position in the iteration, so the change of its apparent right ascension
  in up to a day (aberration, nutation) was neglected: Polaris up to 1.8 s
  off, Sirius 0.03 s. FIXED in SE3 on 26-nov-2026; now 0.00002 s; tested
  in 19.6 (5 stars, upper and lower transit); t.exp: Regulus lower transit
  in suite 9 changed by 8 ms. SE2 unchanged.

# Suite 20: invariants of orbital elements, houses, Gauquelin sectors, eclipses (2026-11-26)

Self-checks: 20.1 swe_get_orbital_elements(): q = a(1 - e), Q = a(1 + e),
perihelion = node + argument of perihelion, mean longitude = perihelion +
mean anomaly, Kepler's equation, true anomaly from the eccentric anomaly;
swe_orbit_max_min_true_distance(): dmin <= dtrue <= dmax; 20.2
swe_houses_ex() = swe_houses_armc() with ARMC = swe_sidtime() * 15 +
longitude and the true obliquity (24 systems, not Sunshine 'I', which
needs the Sun's declination); 20.3 swe_gauquelin_sector() method 0 =
swe_house_pos() with 'G'; 20.4 swe_lun_eclipse_when(): maximum = least
distance between the Moon and the antisolar point (geocentric apparent),
and swe_lun_eclipse_how() at the maximum gives the same eclipse type;
20.5 swe_sol_eclipse_how() at the place of the maximum from
swe_sol_eclipse_where() = its attributes 0 - 2.

Measured maxima: all exact (0) except the true anomaly (7.5e-10 deg) and
the lunar eclipse maximum (0.02 s since the fix below, before 5.7 s).

Finding: the maximum of swe_lun_eclipse_when() was the
maximum of "angle at the Moon between Sun and Earth minus the apparent
radii of Earth and Sun" (swecl.c, dc[i] -= (rearth + rsun)). The radii
change with the Moon's distance, so this time differs from the least
distance to the shadow axis by up to 5.7 s (penumbral 2005-04-24), most
for penumbral and partial eclipses. NASA's "greatest eclipse"
(eclipse.gsfc.nasa.gov/LEcat5, TD, 1 s) agrees with the least distance:
2001-07-05 NASA 14:56:23, least distance 14:56:23.0, SE 14:56:20.3;
2002-11-20 NASA 01:47:40, 01:47:40.7, SE 01:47:44.5; 2005-04-24 NASA
09:55:55, 09:55:54.4, SE 09:56:00.1; the other 7 eclipses 2003 - 2007
within 0.5 s of NASA. Without the radii in the search (tested in a copy),
SE gives the least distance (0.2 s) for all 12 eclipses 2000 - 2007.
FIXED in SE3 on 26-nov-2026 (radii removed from the search); setest 20.4
now 0.02 s; t.exp: lunar eclipse maxima changed by up to 6.8 s (8.8,
20.4), the local attributes of 8.9 (Moon azimuth, altitude at the
maximum) by up to 0.011 deg. SE2 unchanged.

# Suite 21: maxima of solar eclipses and lunar occultations (2026-11-27)

Self-checks of the time of maximum, as a time offset in seconds (parabola
through 3 points 0.0005 day apart): 21.1 swe_sol_eclipse_when_glob(): the
shadow axis (line Sun - Moon) passes closest to the Earth's centre (NASA's
definition of greatest eclipse, eclipse.gsfc.nasa.gov/SEcat5/SEcatkey.html),
including 1991-07-11 (axis 0.004 Earth radii from the centre); 21.2
swe_sol_eclipse_when_loc(): least topocentric distance Sun - Moon at 3
places, only where the maximum is visible (otherwise tret[0] is the moment
when the Sun touches the horizon, swephprg3.md); 21.3
swe_lun_occult_when_glob(): the line body - Moon passes closest to the
Earth's centre (Venus, Mars, Jupiter, Regulus, Aldebaran, Spica); 21.4
swe_lun_occult_when_loc(): least topocentric distance body - Moon for 12
occultations of 21.3, starting half a day before the maximum at the place
of the global maximum and 5 degrees north and south of it (searches from
arbitrary dates and places took several minutes).

Measured maxima (since the fixes below): 21.1 0.012 s, 21.2 0.15 s (code
unchanged), 21.3 0.012 s, 21.4 0.013 s.

Findings, FIXED in SE3 on 27-nov-2026 (SE2 unchanged):
- Global maximum of solar eclipses and occultations: the search minimized
  the geocentric angle between the edges of the Sun (or body) and the Moon,
  i.e. the angle between the centres minus the apparent radii, which
  change with the distances: up to 4.9 s off in 21.1 (7.0 s in suite 8.1),
  occultations 6.1 s. Removing only the radii is not enough for solar
  eclipses (tested: up to 6.2 s), because the geocentric angle is not the
  distance of the shadow axis from the Earth's centre. Now the search
  minimizes the square of that distance (the square, because the distance
  itself has a sharp minimum for near-central eclipses: 1991-07-11 was
  0.4 s off with the distance). NASA SEcat5 2001-2004 (8 eclipses, TD,
  whole seconds) agree to the second now; before e.g. 2004-04-19 NASA
  13:35:05, SE 13:35:09.3, now 13:35:05.2; 2004-10-14 NASA 03:00:23, SE
  03:00:19.1, now 03:00:23.0.
- Local maximum of occultations: the radii were subtracted as well: up to
  1.1 s off at 34 places; now 0.013 s.
- Lunar eclipse (suite 20.4): the search now uses 1 + cos(angle) instead
  of the angle, for the same reason as the square above: 2000-07-16 (Moon
  0.03 Earth radii from the shadow axis) was 0.2 s off, now 0.00 s.
- t.exp: solar eclipse maxima (8.1, 20.5) changed by up to 7.0 s,
  occultation maxima (8.5) by up to 6.1 s, local occultation maxima (8.7)
  by up to 1.8 s, with them the attributes at the local maximum
  (obscuration of a planet's disc up to 0.03, azimuth up to 0.009 deg,
  altitude 0.003 deg). All events and eclipse types are the same.


# Suite 22: speeds of houses and nodes, ayanamsa, sidereal houses, Gauquelin sectors, planetocentric (2026-11-27)

Self-checks between functions:
22.1 swe_houses_ex2(): speeds of the cusps and ascmc = derivative of the
positions (24 systems, not W, whose cusps jump by 30 degrees);
22.2 swe_nod_aps(): speeds = derivative of the positions (Moon, Mercury,
Mars, Jupiter, Pluto, Chiron; mean, osculating, barycentric osculating,
focal point; geocentric, heliocentric, geometric), and the geometric
heliocentric osculating nodes lie in the ecliptic of date;
22.3 swe_get_ayanamsa_ex() with nutation - without nutation = nutation in
longitude (SE_ECL_NUT);
22.4 sidereal house cusps = tropical cusps - ayanamsa with nutation (23
systems; not W and N, which are defined in the sidereal zodiac);
22.5 swe_gauquelin_sector() methods 2 - 5 = linear interpolation of the time
between rising and setting from swe_rise_trans() with the flags of the
method (1 + 18 f above the horizon, 19 + 18 f below);
22.6 swe_calc_pctr() with the Earth as centre = geocentric swe_calc().

Numerical derivatives: 4-point formula with h = 1/4096 day at dates on whole
or half days, so that t +- h and t +- 2h are exact in double. A JD near
2.45e6 has a resolution of 4.7e-10 day; with a step of 1e-5 day this
alone gave an error of 0.003 deg/day in the house speeds, with 1e-3 day
still 2.3e-7 of the speed (suite 18 uses 1e-3).

Measured maxima: 22.1 cusps 1.5e-4, ascmc 1.3e-4 deg/day (speeds up to
1800 deg/day); 22.2 longitude 7.7e-5, latitude 1.8e-5 (nutation, as in
suite 18), distance speed / distance 1.8e-6 per day (aberration, as in
suite 18), node latitude 1.4e-14 deg; 22.3 3e-15 deg; 22.4 exact;
22.5 4.2e-6 sector (0.01 s); 22.6 without nutation exact, distance 1.4e-15.

Findings (not changed; SE2 and /se3 have the same code):
- swe_nod_aps(), mean apsides (SE_NODBIT_MEAN, perihelion and aphelion,
  Moon to Neptune): the latitude speed is wrong. The code computes an
  auxiliary position one day later in xpe[3..5] and turns longitude and
  distance into speeds ("xpe[3] = swe_degnorm(xpe[3] - xpe[0])", xpe[5]),
  but not the latitude: xpe[4] returns the latitude one day later. Moon
  (mean apogee and perigee): 4.84 "deg/day" instead of 0.005; planets 1 -
  4 deg/day. For geocentric positions the wrong z velocity also spoils the
  longitude speed (up to 0.2 deg/day, Venus) and the distance speed (0.5 %).
  Fix tested in a copy: "xpe[4] -= xpe[1];" after the longitude speed
  (/udn/test3x/setest_fixes/mean_apsides_latspeed.diff); then all
  speeds agree as for the nodes. 22.2 does not check the mean apsides
  until then.
- Sunshine houses (I): cusp speeds up to 0.33 deg/day off at latitude 60
  (2000-01-01 12h, cusp 12: 1378.511 deg/day, derivative 1378.179 with h =
  1/1024 ... 1/65536). Cause (27-nov): the speeds hold the solar declination fixed
  (swehouse.c, comment on the speeds); with it and the obliquity fixed the
  derivative agrees within 2e-4 deg/day (latitude 60, 2000 - 2020; the
  total d/dt differs by up to 0.70). Kept (Alois, 27-nov), documented in
  swephprg3.md (swe_houses_ex2()); 22.1 keeps its tolerance of 0.5 deg/day.
- swe_calc_pctr() with the Earth as centre differs from swe_calc() only
  when nutation is applied: up to 0.29 mas (TRUEPOS, varies with the
  date), apparent up to 1 mas (Pluto); with SEFLG_NONUT or SEFLG_J2000
  and TRUEPOS exact. Not investigated further.
- Heliocentric osculating nodes with light-time are not exactly in the
  ecliptic: up to 4e-8 deg, Jupiter's descending node 3.0e-6 deg (11 mas);
  geometric (TRUEPOS) 1e-14.


# Suite 23: contacts of eclipses and occultations, eclipse types (2026-11-27)

Self-checks of the contact times, as time offsets in seconds:
23.1 lunar eclipses 2000 - 2006: at the contacts, the magnitudes of
swe_lun_eclipse_how() are 0 (penumbral and partial phase) or 1 (totality),
extrapolated linearly from 2 points inside the phase, 30 s apart;
23.2 local solar eclipses (14 central eclipses 2001 - 2009 at the place of
the maximum, and Zurich): at the visible contacts the distance between the
topocentric centres is r_sun + r_moon (1st, 4th) or |r_sun - 0.99916
r_moon| (2nd, 3rd), with the radii of swecl.c (diameters 1392000 km and
3476.3 km; the factor 0.99916 as in eclipse_when_loc(), "gives better
accuracy for 2nd/3rd contacts"); 23.3 the same for 6 occultations of
Regulus and Aldebaran at 3 places each (a star has radius 0, and SE gives
its 1st contact = 2nd, 4th = 3rd); 23.4 swe_sol_eclipse_when_glob() and
swe_lun_eclipse_when() return an eclipse of a type that was asked for
(single types and the combinations recommended in swephprg3.md).

Measured maxima: 23.1 0.48 s, and 1.5 s at the begin and end of the short
totality of 2003-11-09 (the magnitude changes slowly there); 23.2 0.001 s;
23.3 0.067 s.

Findings (not changed; SE2 and /se3 have the same code):
- swe_sol_eclipse_when_glob() with a combination of eclipse types without
  SE_ECL_CENTRAL or SE_ECL_NONCENTRAL, e.g. SE_ECL_TOTAL | SE_ECL_ANNULAR or
  SE_ECL_TOTAL | SE_ECL_PARTIAL: no eclipse is found; the search runs for
  30 s to the end of the ephemeris and returns ERR with the message
  "planets eph. file (sepl_168.se3): JD 7929235.715052 ... > upper limit".
  The code adds SE_ECL_CENTRAL | SE_ECL_NONCENTRAL only if ifltype is
  exactly one type ("if (ifltype == SE_ECL_TOTAL || ..."); with a
  combination every eclipse is rejected as central or non-central. The
  values recommended in swephprg3.md contain both bits and work; the
  lunar function and the combinations with both bits work. Fix tested in
  a copy: add the bits if neither is given
  (/udn/test3x/setest_fixes/eclipse_types.diff); single
  types give the same results as before. 23.4 uses only documented
  combinations until then.
- Local solar eclipses: swe_sol_eclipse_how() computes the magnitude with
  the full lunar radius, the contact search for the 2nd and 3rd contact
  with 0.99916 of it. For total eclipses how() reaches magnitude 1 up to
  2.6 s before the returned 2nd contact and after the 3rd; for annular
  eclipses the other way round (up to 3.1 s). The contacts themselves
  agree with their geometry to 0.001 s (23.2). Not changed. Since
  28-nov-2026 (NASA's convention, Dieter) the type of how() uses the
  radius of the umbra too and changes at the returned contacts (0.000 s;
  before 2.2 - 2.4 s off); attr[0] keeps the full radius.


23.7 (added later the same night): moonrise and moonset of
swe_lun_eclipse_when_loc() (tret[8], tret[9], "time of moonrise/moonset, if it
occurs during the eclipse", swephprg3.md:3218) are those of the lower limb
(SE_BIT_DISC_BOTTOM; equal to swe_rise_trans() with that bit, 0.00 s), 2.0 -
3.2 min from the default (upper limb) rising and setting (2025-03-14, six
places). The history (swephprg3.md:8066) says an eclipse counts as visible
only when the whole disc is above the horizon; the function description
does not say it (doc). 23.8: swe_sol_eclipse_when_loc() sets tret[5] and
tret[6] (sunrise and sunset between first and fourth contact, also of the
lower limb: 0.00 s with SE_BIT_DISC_BOTTOM) only if they occur; otherwise
the caller's values remained until 5e23d60 (with an array filled with
12345: one or both untouched); now 0 (checked). The other
eclipse and occultation functions clear their arrays.

# Suite 24: fixed stars, asteroid numbers, refraction (2026-11-27)

Self-checks: 24.1 a fixed star by its traditional name = by its Bayer
designation (e.g. ",alTau"), swe_fixstar2() = swe_fixstar(),
swe_fixstar_ut(jd) = swe_fixstar(jd + Delta T) (6 stars, 3 flag sets);
24.2 star speeds = 4-point derivative of the positions (1/256 day; Barnard's
star with its large proper motion included); 24.3 SE_CERES, SE_PALLAS,
SE_JUNO, SE_VESTA, SE_CHIRON, SE_PHOLUS = SE_AST_OFFSET + 1, 2, 3, 4, 2060,
5145; 24.4 refraction: swe_refrac_extended() true -> apparent -> true at
0, 400 and 3000 m; at sea level swe_refrac() true -> apparent -> true, the
sign of the refraction of swe_refrac(), and swe_refrac() vs
swe_refrac_extended().

Measured maxima: 24.1 exact; 24.2 longitude 2.7e-6, latitude 1.3e-5
deg/day (nutation, as for the planets in suite 18; since frame_speeds.diff,
27-nov-2026: 5.8e-8 / 4.4e-9, tolerance 2e-7); 24.3 Ceres - Vesta
exact; 24.4 swe_refrac_extended() round trip 4.8e-7 deg (0.002 arcsec).

Findings (not changed):
- SE_CHIRON and SE_PHOLUS come from sepl_18.se3, SE_AST_OFFSET + 2060 and
  + 5145 from ast2/se02060.se1 and ast5/se05145.se1 (swe_get_current_file_data):
  they differ by up to 7.2e-6 deg (26 mas, Chiron in 1800), 2000 - 2025 by
  0.2 - 0.7e-6 deg (0.6 - 2.6 mas). Ceres - Vesta give the same values
  both ways. Since 17-dec-2026 Pholus has its own tolerance, see "Suite
  24.3: new Pholus file" below.
- swe_refrac(): the two directions are separate approximation formulas;
  true -> apparent -> true is off by up to 6 arcsec (2 deg altitude).
  Apparent -> true near the zenith gives a true altitude above the
  apparent one: 89 deg +1.25 arcsec, 89.9 deg +1.5 arcsec (the correction
  term "refr -= 0.06 * sin(14.7 * refr + 13)" is negative there; C sin()
  takes radians). At sea level swe_refrac() and swe_refrac_extended()
  differ by up to 7.8 arcsec (true -> apparent, 0.5 deg). swe_refrac()
  returns the input unchanged when the result would be below 0 (apparent
  altitude 0 -> true 0; swe_refrac_extended(): -0.56 deg), as the comment
  of swe_refrac_extended() says: "for swe_refrac(), negative apparent
  heights do not exist".

24.5 (added 27-nov-2026): the test star of the IAU SOFA tests (ERFA
t_erfa_c.c: RA 2.71, Dec 0.174 rad, proper motion 1e-5 (dRA/dt) and 5e-6
rad/yr, parallax 0.1 arcsec, rv 55 km/s) at TDB 2456165.5 + 0.401182685,
read from setest/data/stars/sefstars.txt (made by
/udn/test3x/erfa/mk_sofa_star.pl), which the test puts before the normal
ephemeris path (swe_close() first: the star list is freed only there;
afterwards swe_close() and the normal path again; does not work if
SE_EPHE_PATH is set in the environment, which has priority). Models IAU
2006 / 2000A. Astrometric place (J2000, ICRS, no aberration, no deflection)
vs eraAtcc13: +0.032 mas in RA cos(Dec), +0.017 mas in Dec; apparent place
vs eraAtci13 (RA = ri - eo, atci13.c Note 5): +0.034, +0.014 mas. Cause:
SOFA applies the Roemer effect to the proper motion (pmpx.c: "Proper motion
time interval (y) including Roemer effect", dt = pmt + p.pob * AULTY), SE
moves the star by t * velocity (sweph.c fixstar_calc_from_struct). The
test computes that term (-0.0324, -0.0165 mas here) and checks SE plus it
against SOFA: astrometric 0.0001 mas, apparent 0.0011 / -0.0024 mas
(tolerance 0.005 mas: SOFA's own Earth ephemeris eraEpv00 can contribute
0.005 mas, atci13.c Note 4). No finding: the term is at most about 0.016 mas
per arcsec/yr of proper motion, 0.17 mas for Barnard's star (10.36"/yr, the
largest proper motion in sefstars.txt).

24.6 (added 27-nov-2026): the stars built into sweph.c (get_builtin_star(),
for the star-based ayanamsas; they have priority over sefstars.txt for
certain names) vs the same stars by a name that reaches the star file
(astrometric, J2000, ICRS; 3 dates): Spica / Citra, ",deCnc" / Asellus
Australis, ",laSco" / Shaula identical; Revati has no other name in
sefstars.txt (not compared). FINDING: the galactic centre ",SgrA*" vs
"Galactic Center": 34.008 mas. The built-in record has the numbers of
sefstars.txt, which marks them ICRS ("according to Simbad database"), but
epoch 2000, so SE converts them from FK5 to the ICRS. Used by the
ayanamsas SE_SIDM_GALCENT_0SAG, _RGILBRAND, _MULA_WILHELM, _COCHRANE (20 -
23 mas). Same in SE2 and /se3. Fix tested:
/udn/test3x/setest_fixes/sgra_builtin_icrs.diff (changes only these four
ayanamsas).

24.7 (added 27-nov-2026): names with several records of different data in
sefstars.txt (13 names; 9 tested: Virgo Cluster, Proxima Centauri, Menkar,
Algedi, Kuma, Ukdah, Tabit, Jabhat al Akrab, Mabsuthat). Recorded: the
record found (name, RA, Dec). swe_fixstar2() finds names with qsort() and
bsearch(); among equal keys C leaves the order and the element found
unspecified, so the result depends on the C library and on unrelated lines
of the file (removing two lines made "Menkar" flip from alpha to lambda Cet).
FINDINGS (data): "Virgo Cluster" has a stale second record (old NED, 1.1 deg
away; commented out above the 2021 record, but active at line 1546), and by
name SE returns it, by ",VC" the new one; "Proxima Centauri,alCen" carries
the data of alpha Centauri. Fixes tested:
/udn/test3x/setest_fixes/sefstars_duplicates.diff (data) together with
fixstar_equal_keys.diff (always the first record of the file).
FIXED 27-nov-2026 (option a of /udn/test3x/setest_fixes/INSTALL_fixstars_se2.md):
the data fix is installed in /home/ephe, patch 3 in SE2 (as80, wwx, 17:34)
and SE3. swe_fixstar() always took the first record of the file, so the two
functions disagreed before (Algedi alpha 1 / alpha 2 Cap, Jabhat al Akrab,
Kuma, Ukdah); 24.7 now also checks that both return the same record. New
records: Virgo Cluster 2021 position, Algedi al-1Cap, Kuma nu-1Dra, Ukdah
ta-1Hya, Jabhat al Akrab ome-1Sco.

24.8 (added 30-nov-2026): distance speed of fixed stars (Sirius, Aldebaran,
Spica, Polaris, Rigel, Barnard's star; 1800, 2000, 2025; ecliptic,
equatorial, topocentric). xx[5] = 4-point derivative of the distance
(h 0.5 day; not topocentric: there the distance changes with the rotation
of the Earth within a day); xx[5] the same with SEFLG_NOABERR, NOGDEFL,
TRUEPOS, J2000, ICRS, NONUT; swe_fixstar2() = swe_fixstar(); xx[5]
recorded. Measured: derivative 2.7e-8 AU/day (tolerance 1e-7), flags
1.3e-14 AU/day, topocentric with SEFLG_ICRS 1.7e-11 AU/day (tolerance
1e-10; consistent with the frame bias of 23 mas applied to the velocity of
the observer, about 2e-11 AU/day at Zurich; not traced in the code).
With the library before se3work 8d76f00 (7dbb8a2) all 54 iterations fail:
derivative up to 1.2e-2 AU/day, flags 1.3e-2 AU/day (rounding noise of
the numerical speeds of light deflection and aberration; fixed in
8d76f00, see /hm/se3_pyswisseph3_fixes_dieter_20261130.md). Names:
swe_fixstar2() needs the complete name or '%' ("barnard%" finds Barnard's
star); swe_fixstar() does not accept '%' ("star barnard% not found"; the
old functions treat each search string as ending with a wildcard, manual
on swe_fixstar2()). 24.2 uses "Barnard" with swe_fixstar().


# Suite 25: topocentric observer, ascendant and MC formulas, user ayanamsa (2026-11-27)

Self-checks: 25.1 the observer vector = geocentric - topocentric position
(geometric, equatorial of date, cartesian) is the same for the Moon, Mars
and the Sun (0.1 mm), its length is the distance from the geocentre on the
ellipsoid of sweph.h (EARTH_RADIUS 6378136.6 m, EARTH_OBLATENESS
1/298.25642) plus the height (0.06 mm), and its direction is right
ascension = apparent sidereal time + longitude, declination = geocentric
latitude (4 places, 5 dates); 25.2 ascendant, MC and equatorial ascendant
of swe_houses_armc() = the closed formulas (ascendant not inside the polar
circle, where SE has its own convention; 1e-10 deg near ARMC 270 at
latitude 66, a singular point of the formula); 25.3 a user-defined
ayanamsa (SE_SIDM_USER, also with SE_SIDBIT_ECL_T0, SE_SIDBIT_SSY_PLANE)
returns ayan_t0 at t0 (TT; UT version at t0 - Delta T), and with nutation
the nutation in longitude more.

FINDING (not changed; SE2 and /se3 have the same code): the direction of
the observer vector is wrong by up to 8.5 arcsec. All calls of
swi_get_observer() in sweph.c pass "iflag | SEFLG_NONUT", so the observer
is placed at mean sidereal time on the mean equator, and then rotated into
the true equator with the nutation matrix like a direction in space. But
the observer is fixed to the true pole: in the true equator of date its
declination must be the geocentric latitude and its right ascension the
apparent sidereal time + longitude. With SEFLG_NONUT the vector is exactly
mean sidereal time + longitude on the mean equator, i.e. the error is the
nutation (up to 9 arcsec). For the Moon this moves the topocentric
position by up to about 0.16 arcsec. Evidence with JPL Horizons (quantity
2, topocentric Moon at Jerusalem, DE441, SEFLG_JPLHOR_APPROX, 65 dates
1962 - 2026 with EOP data; cached Horizons answer
/udn/test3x/horizons/cache/t10_moon_topocentric.txt): SE now 86 mas mean,
163 mas max; with the observer vector replaced by the correct one 4.2 mas
mean, 10.6 mas max. This explains the topocentric Moon difference of the
Horizons comparison of 19-nov-2026 (88 / 164 mas, then thought to be Delta
T). Simply passing iflag without SEFLG_NONUT is wrong (the nutation branch
of swi_get_observer() then gives errors of 400 arcsec); a tested fix
(/udn/test3x/setest_fixes/observer_nutation.diff): swi_get_observer()
always computes the observer at apparent sidereal time on the true equator
with a locally computed nutation and rotates it with the inverse nutation
matrix to the mean equator of date (then to J2000 as before). Result:
observer direction 0.02 arcsec, topocentric Moon vs Horizons 4.1 mas mean,
10.2 mas max. With it, these setest values change: topocentric positions
(1.3) up to 94 mas, local eclipse and occultation times up to 0.64 s and
their attributes, transit times 7.6 ms (list:
/udn/test3x/setest_fixes/observer_nutation_setest_changes.txt); all
self-checks of suites 19 - 23 still hold. With SEFLG_NONUT the fix keeps
the observer at its physical place (true pole), which also changes
topocentric positions with SEFLG_NONUT. Tools in /udn/test3x/setest_fixes/tools
(topomoon.c, obsnut.c, obsdir.c). 25.1 has a tolerance of 12 arcsec for
the direction until the fix is decided.

25.4 (added 27-nov-2026): the observer vs JPL Horizons. Horizons prints for
a site given by geodetic coordinates its "Center cylindric" coordinates,
distance from the axis Dxy and from the equator Dz (km, 5 decimals), with
its Earth radii 6378.137 / 6356.752 km (WGS84; all 10 sites within 5 mm of
the WGS84 formulas). 10 sites (latitudes -89 to 89, altitudes 0 to 4.2 km;
/udn/test3x/horizons/cache/site_*.txt, setest/data/horizons_sites.inc), 3
dates. SE's observer of date = geocentric - topocentric Moon (geometric,
true equator of date). Recorded (tolerance 1 mm):
- obs_r_m, the distance from the geocentre, independent of any rotation:
  SE's ellipsoid (sweph.h:264-266, a = 6378136.6 m, 1/f = 298.25642, "AA
  2006 K6"; WGS84 is commented out there) vs WGS84: -0.40 m at the equator
  to -0.46 m at the poles; topocentric Moon up to 0.27 mas. Question
  (docs): 03_positions.md:27 does not name the ellipsoid; GPS coordinates
  refer to WGS84.
- obs_dxy_m, obs_dz_m: the tilt of the observer by the nutation (above):
  up to 290 m. With observer_nutation.diff 0.74 m, still varying with the
  date: FINDING, swi_get_observer() neglects the frame bias ("neglect frame
  bias (displacement of 45cm)", sweph.c:7162), but the observer is added to
  the Earth in the ICRS (sweph.c:2541), and the bias is applied only
  afterwards (sweph.c:2734). The bias turns by 23.1 mas, up to 0.72 m at
  the surface, topocentric Moon up to 0.4 mas. Tested fix
  /udn/test3x/setest_fixes/observer_frame_bias.diff; with both patches
  Dxy and Dz are constant over the dates within 0.1 mm and equal the
  ellipsoid difference (Zurich -0.2465 / -0.3552 m).
- 27-nov-2026: SE uses WGS84 (sweph.h: a = 6378137 m, 1/f = 298.257223563;
  swehel.c Ra 6378137 m): obs_r_m, obs_dxy_m, obs_dz_m now within 4.5 mm
  of the Horizons sites and checked against 0 (tolerance 6 mm). swecl.c
  used its own a = 6378.140 km for the eclipse geometry: since 27-nov-2026
  EARTH_RADIUS, WGS84 too (Alois); eclipse times change by up to 0.017 s,
  central line positions by 1.7 m.

25.5 (added 27-nov-2026): azimuth and altitude (swe_azalt(), true
altitude) of the topocentric Sun and Moon vs JPL Horizons airless
azimuth/elevation, 48 times each on 2025-05-05, Zurich (8.55 E, 47.37 N, 0
m; /udn/test3x/horizons/cache/azel_*_AIRLESS.txt, rows made by
/udn/test3x/horizons/mk_azel_rows.pl, setest/data/horizons_azel.inc).
Recorded (tolerance 0.0001 arcsec): azel_se_arcsec, SE as it is: Sun 0.32,
Moon 0.43 arcsec (SE's Delta T 52 ms off on that day, no polar motion);
azel_iers_arcsec, with the IERS 20 C04 UT1 (swe_set_delta_t_userdef()) and
the site moved by the polar motion (x 0.0889, y 0.4212 arcsec: dphi =
+0.025, dlon = +0.467 arcsec, first order of the polar motion matrix of
IAU SOFA / ERFA pom00.c, rx.c, ry.c): Sun 0.029, Moon 0.169 arcsec.
FINDING: the Moon's 0.17 arcsec is the observer tilted by the nutation
(25.1); with observer_nutation.diff 0.029 arcsec for both. The remaining
0.03 arcsec are a tilt of the zenith by about 0.027 arcsec, mostly
north-south (elevation -0.028 at azimuth 199, +0.025 at azimuth 11);
without the latitude part of the polar motion shift 0.013 arcsec, with the
opposite sign 0.029 arcsec. Cause not determined (Horizons' header names
its Earth pole ITRF93; the C04 values are consistent with ITRF 2020).


# Suite 26: planetocentric symmetry, frame bias, centre bodies (2026-11-27)

Self-checks: 26.1 swe_calc_pctr(): A seen from B = - (B seen from A),
geometric (TRUEPOS), cartesian, J2000 equatorial and ecliptic of date,
with speeds (2.6e-14 relative); 26.2 SEFLG_ICRS: the J2000 position is
the ICRS position rotated by the frame bias matrix of swephlib.c (IAU 2006,
J2000 = rb^T * ICRS), position and speed, exact for the bodies; 26.3
geocentric Earth = 0, heliocentric Sun = 0, swe_calc_pctr() with ipl =
iplctr = error.

Observations (not changed):
- Apparent planetocentric positions are not symmetric (light-time,
  aberration; up to 35 arcsec), as expected; 26.1 checks geometric ones.
- SEFLG_ICRS has no effect on the mean node, the mean apogee and the
  interpolated apsides (0 mas: computed from mean elements in the ecliptic
  of date); the true node moves by 60 mas and the osculating apogee by 15 mas,
  which is not the frame bias rotation (a node depends on the reference
  plane). 26.2 checks the bodies only.
- Five error messages end with a newline, unlike the others:
  "ipl and iplctr (= %d) must not be identical\n" (sweph.c),
  "annular occulation do not exist for object %d %s\n" (swecl.c, also a
  typo: occultation), "error in swe_get_orbital_elements(): object %d not
  valid\n" (swecl.c), "swe_house_pos(): using simplified algorithm for
  system %c\n" (swehouse.c), "heliacal event not found within maxlength
  %f\n" (swehel.c). 26.3 replaces the newline by '|' for t.exp.

26.4 (added 27-nov-2026): swe_calc_pctr() vs JPL Horizons. Quantity 1
(astrometric RA/Dec, ICRF, TT) of Sun, Earth, Moon, Venus, Saturn seen
from the Mars and the Jupiter barycentres (CENTER 500@4, 500@5; SE_MARS,
SE_JUPITER are the barycentres), 5 dates 1801 - 2054
(/udn/test3x/horizons/cache/pctr_q1_*.txt, rows made by
/udn/test3x/horizons/mk_pctr_rows.pl, setest/data/horizons_pctr.inc). SE
astrometric (J2000, ICRS, no aberration, no deflection): with the JPL file
DE441 within 0.033 mas (tolerance 0.05 mas): light-time and frames of the
planetocentric positions agree with Horizons. With the compressed files
recorded: up to 0.34 mas from Mars, 0.59 mas from Jupiter, the
compression error of the planet files (suite 32). No finding.


# Suite 27: invalid input (2026-11-27)

The library must return an error or a documented fallback, and must not
crash, also with serr = NULL. Error messages that contain the ephemeris
path are only checked for being present. 27.1 invalid and unusual body
numbers (-2, 23, 24, 39, 99, 100, 1000, 10000, asteroid 99999999 give ERR
with a message; -1 SE_ECL_NUT, 40 - 60 fictitious, 9599/9999 centre of
body work); 27.2 unknown house letters and latitudes 90, 91, -91, 180;
27.3 dates outside the ephemeris; 27.4 JD = NaN; 27.5 invalid sidereal
modes; 27.6 no rising (Sun at latitude 80 in June: -2 with a message),
swe_julday() and swe_date_conversion() with invalid dates.

Observations (not changed, perhaps worth documenting in swephprg):
- swe_houses() with an unknown house letter (e.g. 'Z', '0', '@') computes
  Placidus without an error (rc 0), and swe_house_name() returns
  "Placidus" for it; lowercase letters are the uppercase systems, except
  'i' (Sunshine, alternative).
- swe_houses() at latitude >= 90 returns ERR (-1) but still fills the
  cusps for 91 and 180 with numbers.
- swe_set_sid_mode() with an invalid mode (-5, 999, 256): the ayanamsa of
  the default Fagan/Bradley, without an error.
- swe_date_conversion() with an invalid calendar letter ('x'): OK and the
  Julian calendar.
- swe_calc() with JD = NaN: ERR with the message "SwissEph file
  'seplm21474840.se3' not found" (the file name is computed from the
  date); with JD 1e10 "sepl_273738.se3 not found".
- swe_calc() with ipl 99 or 100: the message names line 96 of seorbel.txt
  and "planet 59/60" (fictitious body number - 40).


# Suite 28: independence from earlier calls (2026-11-27)

A result must be the same right after swe_close() and after other calls
("disturbances", fixture key disturb 1 - 17: other date, flags, sidereal
mode set and reset, fixed star, houses, tidal acceleration and user Delta
T set and reset, JPL file, nodes/apsides, orbital elements, global eclipse
search, rising, local eclipse, lunar eclipse how and swe_azalt at another
place, Gauquelin sector from rising, topocentric at another place and
back). 28.1 geocentric, equatorial, sidereal (5 bodies, 2 dates): exact
after every disturbance; 28.2 topocentric: exact, if the observer is set
again with swe_set_topo(); 28.3 records whether the topocentric observer
was changed.

FINDING (not changed; SE2 has the same code): these functions call
swe_set_topo() internally with their own geopos and do not restore the
observer of the application: swe_sol_eclipse_how(),
swe_sol_eclipse_when_glob() (through eclipse_how()),
swe_sol_eclipse_when_loc(), swe_lun_occult_when_loc(),
swe_lun_eclipse_how() with geopos, swe_rise_trans(),
swe_rise_trans_true_hor() (and swe_gauquelin_sector() methods 2 - 5
through them), swe_vis_limit_mag(), swe_heliacal_pheno_ut(),
swe_heliacal_ut() (swecl.c 898, 938, 2023, 2068, 2344, 3058, 4033, 4090,
4229; swehel.c 1072, 1399, 1791, 3124). After such a call, swe_calc() with
SEFLG_TOPOCTR silently uses the last place of the eclipse or rising call
(28.3: disturbances 11 - 14 and 16). swephprg3.md does not mention it
(its rising example calls swe_set_topo() itself). Either the functions
restore the previous observer, or the documentation says that the
application must call swe_set_topo() again. Decided 28-nov-2026 (Alois):
documented in swephprg3.md section 11 ("Functions that change the
geographic position"), no code change.


28.4 (added later the same night): one call of swe_set_sid_mode() with
SE_SIDBIT_PREC_ORIG for Lahiri, Fagan/Bradley or Lahiri ICRC, then
swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY) without the bit: the Fagan/Bradley
ayanamsha at B1950 changes by -0.149 or +0.413 arcsec and the tropical Sun
in -3000 by +33.3 or +72.1 arcsec. FINDING: the bit sets swed.astro_models
(precession, nutation) and nothing restores them (sweph.c, swe_set_sid_mode);
the test case calls swe_close() in TEARDOWN, so later suites are not
affected. Fixed in e2af43c, now checked (exactly 0). Related check
(scratchpad aya_t0.c): every predefined mode returns its own table value
(sweph.h ayanamsa[]) at its epoch t0, except those with a precession offset
(Fagan/Bradley -0.41, Lahiri +0.13, Raman, Krishnamurti, Lahiri 1940
-0.83, Lahiri ICRC -0.36 arcsec, mean), as intended by get_aya_correction()
("ayanamsha values change depending on the precession model used, but
sidereal planetary positions remain the same"); with SE_SIDBIT_PREC_ORIG
Lahiri gives 23d15'00.658" at its epoch, as documented (10f_ayanamshas.md).

28.5 (added later the same night): swe_set_astro_models() of "SE1.80",
"SE1.70", "SE2.00", "SE2.06", then swe_set_astro_models(""). FINDING: the
versions before 2.00 also set their tidal acceleration (swephlib.c,
swe_set_tid_acc(SE_TIDAL_DE406) or -25.7376), which "" does not set back:
tidal acceleration +0.110 / +0.198, Delta T in -3000 -246 / -444 s (1700:
-0.65 s), the Moon at a UT in -3000 136 arcsec off; "SE2.00" and "SE2.06"
change nothing (with DE441 files). The test case sets the tidal acceleration
back itself. Fixed in 87e4ca0, now checked (exactly 0).

28.6 (2026-12-11): heliocentric fixed stars (Rigil Kentaurus, Sirius,
Spica; swe_fixstar2() and swe_fixstar(); 1800 and 2023) after Aldebaran
geocentric 10 years later and each disturbance 1 - 17 must equal the
result right after the same star geocentric at the same date: exact.
FINDING (3.00.01 and before): with
SEFLG_HELCTR, fixstar_calc_from_struct() and
swi_fixstar_calc_from_record() (sweph.c) did not compute the barycentric
Sun, but used the one of an earlier call (static variables) for the
parallax, or 0 (the barycentre) in a new program or thread: Rigil
Kentaurus heliocentric in 2023 alone 7.6 mas, after a geocentric Spica in
1968 11.7 mas off in longitude. The library of 11 dec 2026 before the fix
fails all 204 iterations. Fixed 11 dec 2026.

28.7 (2026-12-11): swe_set_tid_acc(-20), then swe_set_ephe_path(NULL)
(idx 0) or swe_set_jpl_file("de441.eph") (idx 1): the tidal acceleration
must stay -20 (manual 10.3: a value set with swe_set_tid_acc() stays until
swe_set_tid_acc(SE_TIDAL_AUTOMATIC)); after SE_TIDAL_AUTOMATIC and the
same call it must be SE_TIDAL_DE441. FINDING (3.00.01 and before):
swi_close_keep_topo_etc() (sweph.c), called by both functions, set it
back to automatic (-25.936 with DE441). The library before the fix fails
both iterations. Fixed 11 dec 2026.


# Suite 29: speeds of topocentric, sidereal and planetocentric positions (2026-11-27)

Speed = 4-point derivative of the positions (1/256 day, exact steps), as in
suite 18.1, for the flags 18.1 does not cover: topocentric (8.55 E, 47.38
N, 400 m; also equatorial and TRUEPOS), sidereal (Lahiri; also equatorial
and TRUEPOS), planetocentric from Mars and Jupiter (also TRUEPOS); 7
bodies, 4 dates.

Measured maxima: sidereal and planetocentric as in suite 18 (longitude
4.8e-5 deg/day, the light-time convention of the apparent Moon; latitude
1.3e-5, nutation; distance speed / distance 1.9e-6 per day); topocentric
planets within these values.

Finding (not changed; SE2 has the same code): the topocentric speed of the Moon
differs from the derivative of the topocentric positions by up to 1.3e-3
deg/day in longitude (4.7 arcsec/day), 5.6e-4 in latitude and 1.8e-5 per
day in distance speed / distance, also with TRUEPOS, without nutation and
in J2000 (2000-01-01 12h, Zurich: 9.64e-4 deg/day at steps of 1/64 to
1/4096 day, converged). The true node, which SE places at the distance of
the Moon, gets the same parallax and the same kind of difference. The
internal swi_get_observer() is consistent (its speed = derivative of its
position to 1.2 m/day); the velocity implied by geocentric minus
topocentric speed differs from the derivative of geocentric minus
topocentric position by 8135 m/day for the Moon (13507, 16542, 37220 m/day
for the Sun, Mars, Jupiter, there only 3e-6 deg/day). 29.1 has tolerances
of 1.5e-3, 7e-4, 2.5e-5 for the topocentric Moon and true node.
CAUSE (found later the same night): with SEFLG_TOPOCTR (without
SEFLG_NOABERR) and with SEFLG_SPEED3, swe_calc() computes the speed from
three positions at t - dt, t, t + dt (dt = 4.32 s for the Moon), and
calc_speed() returns (2 * a + b) / dt, the derivative of the parabola at
t + dt instead of at t (b / dt): the error is the second derivative x dt,
for the diurnal parallax of the Moon up to 1.3e-3 deg/day. Also, t +- dt
are rounded to 4.7e-10 day (9e-6 of dt). Fix tested in a copy
(/udn/test3x/setest_fixes/calc_speed_middle.diff: b / dt with the step
actually used): topocentric Moon TRUEPOS 2e-8 deg/day; apparent 2e-4
(the 0.3 mas rounding jumps of the Moon's light-time over 8.6 s). Values
that change: topocentric speeds up to 1.1e-3 deg/day (1.3, 29.1),
SEFLG_SPEED3 speeds in 1.1 up to 2e-7, local occultation contact times up
to 12 ms (8.7, 23.3); list in
/udn/test3x/setest_fixes/calc_speed_middle_setest_changes.txt.

29.2 (added 27-nov-2026): the topocentric Moon, apparent, speed minus
4-point derivative (h = 1/256 day), maximum over 48 times of 2025-01-01, at
latitudes 0, 47.37, 60: longitude 1.42e-3, 1.67e-3, 1.45e-3 deg/day (up to
6 arcsec/day), latitude 4 - 5e-5. FINDING (recorded): with SEFLG_TOPOCTR and
aberration swe_calc() takes the speed from three positions at t +-
MOON_SPEED_INTV (0.00005 day), and the apparent Moon jumps by up to 0.6 mas
where the light-time epoch t - dt is rounded to the resolution of a JD
(found on 26-nov, left as it is). Geometric speed 1e-7. 29.1 samples only
harmless times (2.07e-4). Tested patch
/udn/test3x/setest_fixes/topo_moon_speed_intv.diff (step 0.001 day for
the topocentric Moon): 1.15e-4 deg/day at most.


# Suite 30: heliacal events (2026-11-27)

swe_heliacal_ut() returns the start, optimum and end of visibility
(dret[0..2], swephprg3.md). Checks for Venus, Mercury (events 1 - 4),
Mars, Jupiter, Saturn, Sirius, Aldebaran, Regulus (events 1, 2), from 2000
and 2025, at latitudes 47.38 and 30: the three times are in order; at them
the Sun is below the horizon and the object above it (apparent altitudes);
in the morning events (1 heliacal rising, 4 morning last) the Sun rises
from start to end, in the evening events (2, 3) it sinks; with
SE_HELFLAG_NO_DETAILS the date lies in the visibility window [start, end]
(within 1e-4 day). All 80 events found, all checks hold.

Note: the first version of suite 30 read GET_D(jd) twice per iteration;
this produced 18215 iterations instead of 80 (more than 10 minutes). Fixed
in setest (multivalues.c): a second GET in the same iteration returns the
same value.


# Suite 31: star-based ayanamsas, all sidereal modes (2026-11-27)

31.1 The "true" and galactic ayanamsas are defined by a reference star (or
the galactic pole) at a fixed sidereal longitude (sweph.c,
swi_get_ayanamsa_ex()): True Citra (Spica 180), True Revati (zeta Psc
359.8333333333), True Pushya (delta Cnc 106), Sheoran (delta Cnc
103.49264221625), True Mula (lambda Sco 240), Galactic Centre 0 Sag
(SgrA* 240), Cochrane (SgrA* 270), Gil Brand (SgrA* 210 + 90 x
0.3819660113), Galactic Equator IAU1958 / true / mid-Mula (galactic pole
150, 150, 156.6666666667). In that mode, swe_fixstar() with SEFLG_SIDEREAL
gives the star exactly at this longitude (0 deg difference), also with
SEFLG_TRUEPOS, SEFLG_NOABERR, SEFLG_NOGDEFL, SEFLG_NONUT, SEFLG_SPEED, as
the comment in the code says. The galactic pole modes are computed with
SEFLG_TRUEPOS and are exact with it; with apparent positions the pole is
0.004 deg away (aberration), as designed. Not tested: Wilhelm (right
ascension projected onto the ecliptic). 31.2 records name and value at
J2000 of all 47 predefined modes.

31.3 (added 27-nov-2026): the constant precession corrections of the
ayanamshas defined with an older precession model (get_aya_correction(),
switched off with SE_SIDBIT_NO_PREC_OFFSET) vs the table "corrected since
version 2.09" of /udn/doc/se3doc/10g_precession.md:76-82, 3 dates:
Fagan-Bradley 0.41258" (docs 0.41256"), Lahiri -0.13036" (-0.13036"),
Raman, Krishnamurti, mode 43 0.82795" (0.82800"); tolerance 0.0001". Docs
items: mode 43 is "Lahiri (1967)" in the table, SE_SIDM_LAHIRI_1940 "Lahiri
1940" in the library; mode 46 (Lahiri ICRC) is corrected by 0.36113"
(recorded), not listed. SE2 gives the same corrections.


# Suite 32: compressed ephemeris vs JPL DE441 (2026-11-27)

The compressed files sepl*.se3 against de441.eph (both with swe_calc(),
cartesian, angle from the cross product), Sun to Pluto, Moon, Earth,
geocentric apparent and barycentric geometric, at 40 dates from 13000 BCE
to 17000 CE (every 739 years) and 5 recent ones. The deviation must not
exceed the largest value documented in /udn/doc/se3doc/02_ephemerides.md
("Precision of the compressed ephemeris"; e.g. Moon geocentric 1.71 mas);
the barycentric Sun is not checked (the documentation says an angle is not
meaningful). Measured maxima at these dates: geocentric 0.13 (Sun) - 0.52
mas (Uranus), Moon 0.43; barycentric 0.06 - 0.51 mas. Needs de441.eph.
Note: until 27-nov-2026 a fixture range could not start with a negative
number (is_multivalue() took "-3000000.3-7800000:270000.13" for a single
value); fixed in multivalues.c, which also no longer takes the minus of an
exponent (1e-5) for a range.

# Suite 33: Delta T continuity, tidal correction, JPL Horizons (2026-11-27)

33.1 scans Delta T of each model (first number of the swe_set_astro_models()
string, 1 - 6) day by day from JD -3000000.5 to 7900000.5 (12.9 million
calls per model, 0.8 s) and records the largest deviation of a daily step
from the mean of its neighbour steps (value jump J: J; change of slope S:
at most S/2), its date, and the number of places above 0.2 ms; it also
checks that the deviation stays below the measured maximum of the model:

| model | largest step deviation | where |
|---|---|---|
| 1 Stephenson/Morrison 1984 + Borkowski (SE 1.00 - 1.63) | 62.4 s | 1620 (also 11.9 s at 948) |
| 2 Stephenson 1997 | 7.3 ms | 1620 |
| 3 Stephenson/Morrison 2004 | 0.47 s | -1000 |
| 4 Espenak/Meeus 2006 | 0.25 s | 1600 |
| 5 Stephenson et al. 2016 | 3.4 ms | -720 |
| 6 Morrison et al. 2021 (default) | 1.05 ms | -720 |

Models 1 - 4 use the yearly table from 1620 on; its interpolation changes
the slope at every year (up to 1.5 ms). 33.2 measures, for the default
model, the value jump J = f(tb) - f(tb - 1e-5 day) and the change of the
daily step at the 38 spline knots from -100 to 1959 (dtcf20 in
swephlib.c) and at the transitions: J is 0 or 1.0 ms at the knots
(coefficients with 3 decimals), 0.82 ms at -720 (parabola/spline), 0.08
ms at 1962 (spline + blend/table); the slope changes by 5e-6 s/day at the
knots, by -0.47 ms/day at -720, +0.38 ms/day at the start of the linear
blend (1959-04-07), -0.34 ms/day at the table end (2033) and -2.05
ms/day at 2500 (cubic 4.0 s/year, parabola 3.25 s/year; the values meet
at 855.0 s). A file swe_deltat.txt or sedeltat.txt in the ephemeris path
would change the table.

33.3 sets the tidal acceleration n with swe_set_tid_acc() and checks the
correction -0.000091072 (n - n0) (Y - 1955.5)^2 s (formula from
https://webspace.science.uu.nl/~gent0113/deltat/deltat_modern.htm,
"0.91072 (n' + 26.0) u^2", u in centuries from 1955.5); the default model
applies it up to 1962 (also to the parabola before -720, as Horizons
does), later dates do not change. Agreement 6.8e-12 s.

33.4 compares with JPL Horizons TDB-UT (API, quantity 30, 0h UT, 9 dates
from -3000 to 1900, retrieved 25-nov-2026, values in the suite source):
largest difference 0.77 ms (-721), tolerance 2 ms (TDB - TT is up to 1.7
ms).

33.5 (added later the same night) compares with the IERS EOP 20 C04 series
(hpiers.obspm.fr, UT1 - UTC at 0h UTC) and Leap_Second.dat: TT - UT1 =
32.184 s + (TAI - UTC) - (UT1 - UTC), 64 dates (Jan 1 of 1973 - 2026, the
1st of every 3rd month from 2024 on, 2026-10-27), rows in the suite source
(/udn/test3x/nasa_tools/mk_iers_dt_rows.pl, data in /udn/test3x/iers).
Jan 1 within 3.5 ms (1977), the quarters of 2024 within 28 ms (the table
has one value per year; UT1 has seasonal terms of this size). FINDINGS
(data): the table value for 2023.0 is 69.2093, USNO deltat.data and C04
give 69.2039 (digits transposed; 5.4 ms); from 2025 on the table follows
the prediction of 2022 (deltat.preds, not updated since; 2026.0: 69.05,
IERS 69.1099), so Delta T is 0.06 s off on 2026-01-01 and 0.12 s on
2026-10-27 (1.8 arcsec of Earth rotation: ARMC, house cusps, rising
times). The IERS Bulletin A (finals2000A.all, 27-nov-2026) predicts
UT1 - UTC = -0.1227 s for 2027-01-01, i.e. TT - UT1 = 69.31 s; the table
has 69.14. Tested patch /udn/test3x/setest_fixes/deltat_table_2023_2026.diff
(2023.0 and 2026.0 only; predictions for 2027.0 and later left to the
maintainers). The documented user remedy is swe_deltat.txt
(swephprg3.md 10.5).

Cross-check with JPL Horizons, airless azimuth and elevation (quantity 4)
of Sun and Moon at 48 times on 2025-05-05, Zurich (8.55 E, 47.37 N, 0 m):
SE up to 0.44 arcsec off. With the IERS UT1 (SE's Delta T is 52 ms off
on that day: 0.78 arcsec) and the IERS polar motion of the day (x 0.0889,
y 0.4212 arcsec, applied as a shift of the site by 0.025 arcsec in latitude
and 0.467 arcsec in longitude; SE does not model polar motion, Horizons
does: manual "polar motion is included") the difference is 0.03 arcsec
with the observer nutation patch 1, 0.17 arcsec without it (Moon).
Refraction (Horizons: Saemundsson, 10 C, 1010 mb; swe_azalt(): Sinclair via
swe_refrac_extended()) differs by up to 8.2 arcsec at 10 deg altitude and
1.7 arcsec at 59 deg (formula differences, both within a few arcsec of a
standard atmosphere); below the horizon Horizons adds the horizon
refraction (0.647 deg) to all altitudes, SE none. The airless comparison is
setest 25.5 since 27-nov-2026 (Horizons answers
/udn/test3x/horizons/cache/azel_*.txt).

# Suite 34: sidereal time seams, dependence on Delta T (2026-11-27)

Before 1 Jan 1850 and after 1 Jan 2050 swe_sidtime0() uses
sidtime_long_term() minus constant offsets (SIDT_LTERM_OFS0, OFS1, last
changed in SE 2.02), in between the IERS expression. 34.1 measures the jump
at both dates (e = 1e-5 day around the date, minus the advance of a mean
sidereal clock): -0.0070 s at 1850, -0.1250 s (1.9 arcsec) at 2050; fixed in
d3e75d9: 3.4e-5 s now (tolerance 1e-4 s). Cause:
sidtime_long_term() evaluates the mean Sun at TT and changes by 0.002738 s
per second of Delta T (34.2, at -3000, 1000, 1800, 2100, 2400); the
offsets fit Delta T 6.9 s at 1850 and 121.0 s at 2050, the current model
gives 9.456 s and 75.381 s. The IERS expression changes by at most 2.2e-5
s per 100 s of Delta T (precession and nutation at TT; 34.2 at 1900, 2000,
2025). JPL Horizons (quantity 7, Greenwich, UT1 before 1962) is smooth at
both dates (/udn/test3x/horizons/cache/sidtime_q7_greenwich.txt). 34.3
scans the daily steps of mean sidereal time 1800 - 2100: only the two
seams deviate by more than 0.1 ms.

Note on suite 6: test cases 6.4 and 6.9 compute ARMC = swe_sidtime() +
geolon without the factor 15, i.e. an arbitrary ARMC, not the one of the
date; left unchanged (comment added) so that t.exp stays comparable with
the SE2 setest; the ARMC of the date is tested in 20.2.

# Suite 35: precession blend, speeds in the ecliptic of date (2026-11-27)

The default precession SEMOD_PREC_VONDRAK_OWEN uses Vondrak 2011 from J0000
(JD 1721059.5) to J4000 (JD 3182029.5), Owen 1990 before J0000 - 200 years
and after J4000 + 200 years, and a linear blend in between (swi_precess(),
swi_epsiln()). 35.1: no jump at the four boundaries (obliquity 4e-15 deg,
precession in longitude 1.1e-12 deg, Sun latitude of date 1.4e-9 deg); the
obliquity rate changes by up to 3.2e-9 deg/day (linear blend). 35.2: speed
minus 4-point derivative (h = 1/64 day) for Sun, Moon, Mars, Jupiter at 14
dates from -9900 to 5301, geometric without nutation: J2000 frame 5.4e-11
deg/day, ecliptic of date 4.1e-8 (longitude) and 4.2e-7 (latitude, all
bodies and dates, also 2000). Causes (checked with patched libraries):
swi_precess_speed() adds only the rate of the precession in longitude
(Vondrak, also where the positions use Owen or the blend) and not the
motion of the ecliptic; the rotation of the speed vector into the ecliptic
lacks the rate of the obliquity (with nutation also of the nutation in
obliquity: the 0.047 arcsec/day of 18.1). Tested patch
/udn/test3x/setest_fixes/frame_speeds.diff: 5.4e-11 / 6.9e-11 deg/day.
This closes the open item "continuity at the blend boundaries,
swi_precess_speed consistency" of the Horizons comparison (22-nov).
35.3: cartesian speeds (SEFLG_XYZ) of date, heliocentric geometric, vs the
derivative of the positions: up to 6.85e-6 AU/day (Pluto, z; 0.76 %), so
that an orbital plane from r x v tilts by 0.085 deg in the node; with
frame_speeds.diff 1e-12. (swe_nod_aps() and swe_get_orbital_elements() use
rotation-only velocities and are right.)
Ayanamsa scan (all 47 modes, -12900 to 16900, yearly, SEFLG_NONUT): smooth
except at the four blend boundaries, where the rate of the precession
changes by up to 0.023 arcsec/year (linear blend; the C1 cosine variant in
blend_weight() is commented out); true-star modes additionally show the
annual aberration (tools/ayascan*.c in /udn/test3x/setest_fixes).

# Suite 36: interpolated nutation (2026-11-27)

swe_set_interpolate_nut(TRUE): swi_nutation() interpolates quadratically
through t - 1, t, t + 1 day around the date of the call that left the
previous interval (code comment: "maximum error is about 3 mas"). 36.1
scans 5000 dates (step 0.137 day) from 2000, -3000, 1600, 5000 once with
and once without interpolation: dpsi 2.90 mas, deps 1.29 mas, Moon
longitude 2.90 mas, Moon speed 13.2 mas/day (10 years from 2000: 2.95,
1.27, 2.95, 13.6). 36.2: the result at a date depends on the previous call
(1.2 mas). 36.3 FINDING: after swe_set_interpolate_nut(FALSE) the Moon at a
date computed before with interpolation is returned from the cache: 4.0e-7
deg (1.45 mas) off; fixed in
52ddb26: exact now (tolerance 1e-10).

# Suite 37: no stale cached results after changing a setting (2026-11-27)

For each setting: compute at date t with setting A, switch to B, compute
at t again, compare with a fresh computation with B (after swe_close()).
37.3: swe_set_topo(), swe_set_sid_mode(), swe_set_tid_acc(),
swe_set_delta_t_userdef(), SWIEPH -> JPLEPH, SEFLG_ICRS: exactly 0.
FINDINGS: 37.1 swe_set_astro_models() (SE1.00, SE1.80, SE2.06) does not
reset the caches: Sun at the same date 95.6 mas off (1600, SE1.00); the
obliquity of J2000 is computed once (swi_check_ecliptic()), SEFLG_J2000
positions of other dates keep it (Mars latitude 35.9 mas). 37.2 obliquity
and nutation are cached by date only, SEFLG_JPLHOR_APPROX toggled at the
same date: 54.3 mas. The same effect is in t.exp: 1.1.213 (JPLEPH +
JPLHOR, Ceres 1998) was recorded after 1.1.212 (same date, JPLHOR dropped
with SWIEPH); `./setest -s 1.1.213 t` alone fails (40 mas). Fixed in
ea9c432: all exact now (tolerance 1e-9), and 1.1.213 has its standalone
value.

# Suite 38: jumps at the boundaries of the 600-year files (2026-11-27)

The file is chosen by the date (segfix); it changes on 1 Jan of the years
k * 600 (Julian before 1600, Gregorian from 1600; gen_filename_range()).
Jump = geometric geocentric J2000 position at tb minus the position at tb -
1e-7 day, corrected with the speeds, for Sun to Pluto, Moon, Chiron,
Pholus, Ceres - Vesta at all 50 boundaries (800 iterations; bodies outside
their range give rc < 0). Files of one build run join exactly (planets
0.000 mas; Moon 0.005 mas before 7200, up to 0.019 after). FINDING: the
two files rebuilt singly on 22-nov (-nf1) do not: -12600 (seplm132.se3):
Sun 0.02, Moon 0.20, Jupiter 0.23, Saturn 0.38, Pluto 0.71 mas; -4200
(seplm42.se3): Moon 0.17, Jupiter 0.36, Saturn 0.53, Pluto 0.64, Ceres
0.35, Pallas 2.24, Vesta 1.78 mas. Within the compression precision of
the planets (02_ephemerides.md), but avoidable by building them together
with seplm126.se3 and seplm48.se3. Decided 28-nov-2026 (Alois): left as
it is (no rebuild). Tolerances: planets 1.0, Moon 0.3,
asteroids 2.5 mas. Depends on the installed files.

38.2 (added later the same night) reads every body of the planet files
(17, including SE_EARTH) in steps of 1000 days over -12999 to 16997 and
counts read errors other than range messages: none. A scan in steps of 1
day (Moon, 11.0 million calls) and 5 days (other bodies, 2.2 million each)
found none either (scratchpad, plscan.c), unlike the planetary moon files
(48.1).

# Suite 39: house cusps, continuity (2026-11-27)

39.1: swe_houses_armc() for ARMC 0 - 360 in steps of 0.05 deg, 26 systems
(all except W) at latitudes 0, 23, 45, 62, -40: no jump (a change of more
than 1 deg is refined in 0.001 deg substeps; a jump would be a substep
change of more than 10 deg). Steepest continuous change: H at latitude 23
(near |lat| = eps), up to 1 deg per 0.001 deg of ARMC. 39.2: W jumps by
exactly 30 deg, 144 times per turn. 39.3 FINDING (question): H puts cusp 1
in the western half (hour angle 0 - 180) for 50 % of ARMC at the equator,
36.7 % at 10 deg, 18.3 % at 20 deg, 0 % outside the tropics, although
06_houses.md says "located precisely in the east". Forcing east (proposal
in /udn/test3x/setest_fixes, README) makes cusp 1 jump by 180 deg whenever
the ecliptic passes through the zenith. Exploratory scans with 0.01 deg
steps (tools/housescan*.c): over ARMC only W jumps; over the latitude
-66 - 66 only H jumps (at the equator and at -eps for ARMC 270).
39.4: Munkasey co-ascendant ascmc[6] ("the Ascendant computed for the natal
ARMC and a latitude which has the value 90 - birth_latitude", 06_houses.md:269)
is the setting point (western half) for the same shares as cusp 1 of H:
50 % at the equator, 36.7 % at 10, 18.3 % at 20 deg, 0 % outside the
tropics. Same cause: Asc1() with a polar height above 90 - eps returns the
western intersection for part of the ARMC range; swe_houses() corrects
this for real polar latitudes (polar rule), the co-ascendant and H do not.
Koch co-ascendant and polar ascendant agree exactly with their definitions
(06_houses.md:267, 271); the Vertex with its geometric definition (1e-13 deg).

# Suite 40: eclipse and occultation searches, requested types (2026-11-27)

swephprg3.md: swe_lun_occult_when_glob() has the "same declaration as
swe_sol_eclipse_when_glob()". 40.1: SE_ECL_CENTRAL alone and
SE_ECL_NONCENTRAL alone (no eclipse type), eclipse and occultation of
Venus, started in 16972 CE (from 2024 the search takes 30 s for eclipses,
60 s for occultations): rc -1, "planets eph. file (sepl_168.se3): ... >
upper limit" (recorded). 40.2: occultations of Venus from 2024, 6 each:
TOTAL | CENTRAL gives 2 non-central, TOTAL | NONCENTRAL 4 central
(n_mismatch recorded); the occultation search adds both bits whenever a
type is given (swecl.c:1549), so its filter code (1670, 1681) never acts.
Tested patch /udn/test3x/setest_fixes/eclipse_types.diff: CENTRAL alone
finds the total eclipse of 8 Apr 2024, 0 mismatches; t.exp of 40 then
changes.

# Suite 41: solar eclipse geography (2026-11-27)

41.1: swe_sol_eclipse_where() vs NASA's central line (path tables of
2017-08-21 and 2024-04-08, 3 rows each, NASA's Delta T 68.4 and 70.6 s set
with swe_set_delta_t_userdef(); rows in
/udn/test3x/horizons/cache/nasa_central_line_2017_2024.txt): 4.2, 1.3,
23.8 km (2024), 45.2, 1.6, 6.0 km (2017). 41.2: along the central line of
6 eclipses (21 points from tret[6] to tret[7]), the topocentric elongation
Sun - Moon (swe_sol_eclipse_how() attr[7]; equal to the separation of
swe_calc() topocentric positions) at the place of
swe_sol_eclipse_where(): up to 4.32 arcsec, largest towards the ends.
Cause: eclipse_where() intersects the shadow axis with the Earth scaled to
a sphere (z / (1 - f)) and takes the latitude of the scaled point, with an
iterated scale factor. Tested patch
/udn/test3x/setest_fixes/eclipse_where_position.diff (exact intersection
with the ellipsoid for the returned position only): NASA 0.08, 0.02, 0.16
km (2017), 3.1, 0.65, 1.56 km (2024), elongation 0.17 arcsec (then
limited by the topocentric observer, patch 1). Fixed in c2a6016;
tolerances now 5 km, 0.1 arcsec (measured 3.09 km in 2024, 0.048 arcsec).

41.3 - 41.5, independent geometry (apparent geocentric positions as in
eclipse_where(), ellipsoid a = 6378.137 km, f = 1/298.257223563 (WGS84 since
27-nov-2026, before 6378.140 km, 1/298.25642), radii of
swecl.c): central line begin/end (tret[6], tret[7]) vs the exact tangency
of the shadow axis with the ellipsoid: up to 12.95 s (1860-01-23; patch:
0.07 - 0.18 s); first/last contact of the penumbra (tret[2], tret[3]) vs
the instant when the minimum over the ellipsoid of the topocentric
separation minus the radii crosses 0: up to 15.8 s (patch: 6.2 s, rest
from the shadow cone in the scaled frame); umbra (tret[4], tret[5]; minus
the difference of the radii): up to 6.8 s (patch: 0.35 s); occultation of Jupiter on
2001-05-21: overlap 4.16 arcsec somewhere on the Earth, the search from
2001-05-08 returns the June event (patch: found, partial). Cause: the
second pass of eclipse_where() with a latitude-dependent scale factor.
Fixed in c2a6016; tolerances now 0.5 s (central line), 10 s (P1/P4: 6.2
s remain), 0.5 s (U1/U4).
41.6, NASA Saros catalog (SEsaros139, 145, 144.html; Delta T of the tables):
2024-04-08 total, 2017-08-21 total, 2024-10-02 annular: greatest eclipse
within 0.41 s, place within 0.05 deg, central duration within 0.18 s,
Saros series and member equal; attr[8] ("magnitude acc. to NASA", =
attr[1] for total and annular eclipses as documented) is 0.0008 - 0.0009
larger: NASA's magnitude = SE's ratio * 0.99916, the smaller lunar radius
that SE uses for the 2nd and 3rd contacts (question: keep attr[8] =
attr[1], or apply the factor to match NASA). Decided 28-nov-2026 (Dieter:
make attr[8] agree with NASA): attr[1] and attr[8] with the radius of the
umbra, 41.6 now 0.00001.

41.7 (added later the same night): 2024-04-08 vs EclipseWise (Espenak),
www.eclipsewise.com/solar/SEprime/2001-2100/SE2024Apr08Tprime.html (read
27-nov-2026; JPL DE405, Delta T 71.5 s, "k (penumbra) 0.2725076",
"k (umbra) 0.2722810"), with the same Delta T: greatest eclipse 0.01 s,
place 0.8 km (with patch 10 0.04 km; the page gives 0.1 arcmin = 0.18 km),
Sun altitude and azimuth 0.03 deg, central duration -0.10 s. The first and
last contact of the umbra (U1, U4: tret[4], tret[5]) differ by -1.14 and
-4.25 s, with patch 10 by -1.56 and +1.36 s, i.e. SE's umbra is larger: SE
uses the lunar radius of DMOON (k = 0.27252) for the umbral cone, EclipseWise
0.2722810. The ratio 0.2722810 / 0.2725076 = 0.999168 is the factor 0.99916
that SE uses only for local 2nd/3rd contacts (23.2) and that reproduces
NASA's magnitudes (41.6) and types at the annular/total limit (47): this is
the source for the convention question. Since 28-nov-2026 the umbra uses
this radius (swecl.c MOON_UMBRA_FACTOR): U1 -0.04 s, U4 -0.16 s, checked
since then (0.25 s).


# Suite 42: planetary magnitudes and phase angles vs JPL Horizons (2026-11-27)

Horizons API, geocentric, quantities 9 (APmag) and 24 (phase angle), 8
planets at 5 TT dates (2000, 2010, 2020, 2025-01-01, 2025-05-04), values in
the suite source (answers in /udn/test3x/horizons/cache/mag_q9_*.txt).
Phase angles equal within 1e-4 deg. Magnitudes: Mercury, Venus, Jupiter,
Neptune within 0.001; Mars up to 0.051 and Uranus 0.026 (simplifications
stated in the code: 0.1 and 0.03); Saturn up to 0.034 on 2025-05-04 (code
comment: < 0.02), because B is the mean of the signed tilts instead of 0
when Sun and Earth are on opposite sides of the ring plane (fixed in
8e9b9ea: 0.000 there; it moved
the heliacal rising of Saturn in April 2025 at latitude 30 by one day,
30.1.54); Pluto -0.011 to -0.066, proportional to the phase angle (no
phase term in SE). Tolerances per body in tolerances.c. Decided 27-nov-2026 (Alois): Pluto stays without a phase term; no
published coefficient found (Mallama and Hilton 2018 has no Pluto, the Horizons
manual gives no formula).

42.2 (quantities 10, 13, 23, and 9 for the Moon; 9 bodies, 5 dates):
illuminated fraction within 0.0043 %, elongation within 6e-5 deg; apparent
diameter: SE from the mean radius (sweph.h pla_diam), Horizons the
equatorial width: Jupiter -2.2 %, Saturn -3.4 %, Uranus -0.8 %, Neptune
-0.6 % (swephprg3.md says only "apparent diameter of disc"); Moon
magnitude within 0.002 below phase angle 147.1 deg (Allen's formula, as
Horizons); above, SE uses the formula of Samaha et al. (thin crescent,
phase angle 166 deg: SE -4.27, Horizons -5.42), a model choice.

# Suite 43: swe_rise_trans() fast method, grazing sunsets (2026-11-27)

swe_rise_trans() uses a fast method for the Sun up to latitude 65, for the
Moon and the planets up to 60 (swecl.c), otherwise the slow method (forced
with SE_BIT_FORCE_SLOW_METHOD); swephprg3.md describes neither. 43.1: fast
vs slow, risings and settings on 30 days from 2025-06-10 (Sun) or
2025-07-01 (Moon): Sun 0.06 s (55), 0.19 (60), 0.45 (62), 2.2 (64), 13.3 s
(65); Moon 0.08 (50), 0.16 (55), 1.8 (58), 6.0 s (60) and one differing
event at 60 (moonset of 2025-07-10 missed by the fast method). 43.2: the
slow method vs a brute-force scan with its own criterion (true height of
the upper limb, refraction via swe_azalt_rev()/swe_azalt()) at grazing
sunsets near the polar circle (65.8, 66.2, 66.4 at the edges of the
midnight sun period): 0.0034 s, no event missed. Note: a criterion with
the refracted centre plus the semidiameter differs by about 0.05 deg and
then by minutes at grazing sunsets; swe_rise_trans() refracts the limb
point itself. Option patch /udn/test3x/setest_fixes/rise_fast_limits_OPTION.diff
(limits 62/55; the slow method costs 3 ms instead of 0.1 - 0.2 ms per call).
43.3: end of evening twilight (civil at 59, nautical at 54, astronomical at
48, 5 days from 2025-06-17, grazing) vs brute force of the true altitude
of the centre: within 0.007 s, no event missed (also tools/twilight.c, 30
days, 5 cases).

# Suite 44: true lunar node, osculating apogee vs JPL Horizons vectors (2026-11-27)

Horizons geometric state vectors of the Moon (geocentre, ecliptic of J2000
with the obliquity 84381.448 arcsec, 5 dates 2000 - 2025, in the suite
source; /udn/test3x/horizons/cache/moon_vec_ecl_j2000.txt), rotated to
the mean ecliptic of date with the library's precession; node from r x v,
apogee from the eccentricity vector (GM of Earth + Moon). SE_TRUE_NODE
within 0.24 arcsec, SE_OSCU_APOG within 0.08 arcsec (frame bias not
applied). With SEFLG_J2000 the node of date is given in J2000
coordinates (J2000 latitude up to 9 arcsec), as documented since 1.50
(swephprg3.md, history); the node on the J2000 ecliptic differs by up to
99 arcsec (2020). No finding.

# Suite 45: eclipse and occultation attributes vs disc geometry (2026-11-27)

From attr[1] (ratio of the diameters; for solar eclipses since 28-nov-2026
with the radius of the umbra, the full radius is attr[1] / 0.99916), attr[7]
(distance of the centres) and the topocentric radius of the Sun: magnitude (rs + rm - d) / 2rs and
obscuration = overlap of two discs / solar disc. 45.1 at 19 times of the
local eclipses 2024-04-08 (total, -104, 25.3), 2024-10-02 (annular), 2025-03-29
(partial): magnitude equal (3e-16); obscuration equal for the annular and
partial cases, but 1.118 during totality (should be 1). 45.2 total
occultations (Venus, Jupiter, as in 8.7): attr[2] = 33486 and 3118. Cause:
for SE_ECL_TOTAL the code gives (rm / rs)^2. Fixed in
514da09: 1, and attr[2] = overlap of the discs everywhere (checked).

45.3: 21 lunar eclipses of Saros 123 and 136 from 1087 to 2960 (11
penumbral, 4 partial, 6 total) vs the NASA catalog by Espenak and Meeus
(eclipse.gsfc.nasa.gov/LEsaros/LEsaros123.html, 136.html; VSOP87,
ELP-2000/82, n-dot -25.858), with the Delta T of the table set via
swe_set_delta_t_userdef(). Type, Saros series and member: all equal. Gamma
(distance of the Moon from the anti-Sun axis through the geocentre in
Earth radii, from swe_calc() at the time of greatest eclipse): within
0.0001. Penumbral and umbral magnitude within 0.0006 (attr[0] is 0 for
penumbral eclipses, NASA gives the negative umbral magnitude). Durations
within 0.27 min (NASA 0.1 min; largest for the short partial phase of 2563,
umbral magnitude 0.07). Time of greatest eclipse (TD) within 0.4 s from
1800 to 2200, 1.9 s back to 1087, 3.6 s up to 2400, 12 s in 2942 and 2960
(Delta T 4000 s); the cause was not examined (NASA: ELP-2000/82, SE:
DE441). SE scales umbra and penumbra by 0.99405 and 0.98813 "for better
agreement with NASA" (swecl.c:3149-3151) after the enlargement by 1/50;
d0 and D0 are divided twice by cosf1 and cosf2 (swecl.c:3144-3148, 1e-5
relative, no effect at this precision). No finding.

# Suite 46: orbital elements vs JPL Horizons (2026-11-27)

Horizons osculating elements (heliocentric, ecliptic J2000, TDB) of
Mercury, Mars and the Jupiter barycentre (the body centre 599 moves with
the moons: up to 327 arcsec in the argument of perihelion) at 2000 and
2025, values in the suite source. Semimajor axis and eccentricity within
3.6e-8, mean longitude within 0.012 arcsec. Inclination, node and argument
of perihelion differ by the frame (Horizons: J2000 ecliptic with the
obliquity 84381.448 arcsec; node and argument in opposite directions, up
to 1.8 arcsec for Jupiter with its small inclination); recorded. Horizons
uses GM(Sun) + GM(planet) as SE without SEFLG_ORBEL_AA. No finding.

46.2 and 46.3 (added later the same night): swe_nod_aps() with
SE_NODBIT_OSCU, SEFLG_HELCTR | SEFLG_J2000. FINDING: the osculating
perihelion differs from Horizons (46.2, elements rotated from the ecliptic
84381.448 to 84381.406) by 13.9 - 14.0 arcsec at J2000.0 and 2.9 - 11.4 in
2025, and from SE's own swe_get_orbital_elements() (46.3, 1000 - 3000) by up
to 466 arcsec: (1) with SEFLG_J2000 the nutation is added (swe_calc() sets
SEFLG_NONUT with SEFLG_J2000 in plaus_iflag(), swe_nod_aps() does not),
(2) the points, in the ecliptic of date at that stage, are turned to the
equator with the J2000 obliquity (swecl.c, oe = &swed.oec2000) and then
precessed from date to J2000: latitude errors of (eps(t) - eps(J2000)) *
sin(lon). Fixed in ad954ca, now checked: 0.003 - 0.139 arcsec from
Horizons, 0.013 from swe_get_orbital_elements(). Perihelion distance within
4e-8 (relative).
A remaining 0.011 - 0.022 arcsec in latitude (with patch 15) is the frame bias,
applied twice in the osculating path of swe_nod_aps() (swe_calc() positions
in J2000 passed to swi_plan_for_osc_elem() without SEFLG_ICRS): fixed in
c0849b4; with both fixes the
J2000 perihelion agrees with an independent eccentricity vector within
0.0001 arcsec in latitude, 0.009 in longitude.

46.4: output flags of swe_nod_aps() (Moon, Mercury, Mars, Jupiter, mean and
osculating, 2025): equatorial = ecliptic turned by the true obliquity, XYZ
= polar, J2000 equatorial = J2000 ecliptic turned by the J2000 obliquity, all
within 1e-6 arcsec; FINDING: SEFLG_SIDEREAL gives tropical - ayanamsa +
nutation in longitude (0.198 arcsec on 2025-01-01, -13.93 at J2000.0,
13.98 on 2009-06-18), swe_calc() exactly tropical - ayanamsa; the patch sets
SEFLG_NONUT with SEFLG_SIDEREAL too (as plaus_iflag()): 0.

# Suite 47: all eclipses 2001 - 2100 vs NASA catalogs (2026-11-27)

NASA Five Millennium Catalogs (Espenak, Meeus): SEcat5/SE2001-2100.html
(224 solar eclipses), LEcat5/LE2001-2100.html (228 lunar), downloaded
27-nov-2026 to /udn/test3x/nasa_cat, rows in the suite source (made by
/udn/test3x/nasa_tools/mk_nasa_rows.pl), Delta T of the catalog via
swe_set_delta_t_userdef(). Results (with all 12 patches in parentheses):

- type: all 224 solar (P, A, T, H; central or not; partial eclipses come
  with SE_ECL_NONCENTRAL) and all 228 lunar (N, P, T) equal; Saros series
  all equal (the catalog has no member numbers);
- solar: time of greatest eclipse 0.55 s (NASA: whole seconds), gamma
  (from swe_calc() at that time) 0.00006 Earth radii, magnitude attr[8]
  0.0004 for partial and 0.0010 for central eclipses (the factor 0.99916 of
  41.6; since 28-nov-2026 0.00011 and 0.00008), place of greatest eclipse 0.96 deg at 2003-05-31 (gamma 0.996;
  0.51), central duration at that place 1.64 s at 2032-05-09 (0.72);
- lunar: time 1.00 s for partial and total eclipses, 2.32 s for penumbral
  ones (gamma 1.0 - 1.6; the least apparent geocentric angle between the
  Moon and the anti-Sun point gives the same times, the least distance from
  the shadow axis in km up to 11 s), gamma 0.00012, magnitudes 0.0008,
  durations 0.28 min where the magnitude is more than 0.05 beyond the
  contact (else very sensitive: 2027-07-18, penumbral magnitude 0.0014,
  1.3 min).

FINDING (question): for the 3 non-central total or annular eclipses of the
century the catalog magnitude is the fraction of the solar diameter
covered (attr[0]: 0.0003), not the ratio of the diameters, which
swe_sol_eclipse_where() returns as attr[8] "magnitude acc. to NASA"
(2043-04-09 T+: 1.0418 vs NASA 1.0095). The same in all 13 non-central
eclipses 1901 - 2200 (SE1901-2000, SE2101-2200: attr[0] within 0.0007,
attr[1] up to 0.044 off, 1928-05-19). The key (SEcatkey.html) says "For
annular, total and hybrid eclipses, this value is actually the diameter
ratio of Moon/Sun". Fixed 28-nov-2026 (Dieter: make attr[8] agree with
NASA): for a non-central eclipse attr[8] is NASA's fraction of the
diameter, (L1 - m) / (L1 + L2) of the Besselian elements with the penumbra
of the full and the umbra of the reduced lunar radius (swecl.c
nasa_magnitude(); attr[0] is 0.0004 - 0.0005 larger); the same formula
gives NASA's magnitudes of partial eclipses (2001 - 2100: mean 0.00002,
max 0.00011; attr[0] 0.00045). 47.1 checks attr[8] (0.00005).

Lunar shadow model: SE reproduces NASA's Five Millennium catalog (above;
swecl.c enlarges by 1/50 and scales umbra and penumbra by 0.99405, 0.98813
"for better agreement with NASA"). Espenak's newer EclipseWise pages use the
Herald/Sinnott model (elliptical shadows with the Earth's oblateness, "Shadow
Enlargement 1.000", JPL DE430; LE2025Mar14Tprime.html, read 27-nov-2026): for
2025-03-14 umbral magnitude 1.18038, penumbral 2.26146, durations 363.37,
218.93, 66.06 min, while SE (and NASA's catalog) give 1.17806 (1.1784),
2.25973 (2.2595), 362.75 (362.6), 218.25 (218.3), 65.33 (65.4) min; the
greatest eclipse agrees (06:59:56.2 TD). Not tested (convention).

Not comparable: the path width of the catalog (on the ground, across the
path) and attr[3] "diameter of core shadow in km" (diameter of the shadow
cone at the place, perpendicular to the axis, swecl.c:821; negative for
total eclipses, not documented): ratio 0.86 - 1.08 with the Sun above 80
deg, 0.20 at 11 deg. Runtime 1.6 s. The fixture parser allowed 200 values
per key; SETEST_MAX_MULTIVALUES (multivalues.h) is now 1000.

23.6 (setest.md note in suite 47 context): swe_lun_occult_when_loc() has the
same mixed radii: across the southern limit of the occultation of Venus on
2023-03-24 (59.27 E, -13.030 to -13.056) durations of 118, 91, 56, 5, -92,
-653, 4640, 278, 136, 54, -23, -131, -490 s (recorded); with the extended
patch eclipse_loc_contacts_radius.diff 117, 88, 43 s, then no 2nd/3rd contact.
The same inconsistency biases the start values for normal occultations of
stars: 23.3 0.067 s -> 0.011 s, Regulus (8.7) 0.14 s -> 0.002 s.

Also checked (scratchpad, not in setest): the catalogs 1901 - 2000 (228
solar, 229 lunar) and 2101 - 2200 (235, 238). Saros all equal, lunar types
all equal, lunar maxima within 3.1 s (penumbral), solar maxima within
0.78 s. Five solar types differ, all at a limit:

- 1948-05-09, 2146-03-12, 2191-04-23: NASA annular, SE hybrid; along the
  central line SE's ratio of the diameters reaches 1.00079, 1.00030,
  1.00018;
- 2172-10-17: NASA hybrid (H3, begins annular), SE total: SE's ratio at
  the start of the central line 1.00050;
- 2185-07-26: NASA central total without southern limit (gamma -0.9967),
  SE non-central; with patch 10 (exact ellipsoid) SE says central too.

With SE's ratio * 0.99916 (the factor that reproduces NASA's magnitudes,
41.6) the four hybrid/annular/total cases come out as in NASA's catalogs
(1948: 1.00079 -> 0.99995 < 1, 2172: 1.00050 -> 0.99966 at the start,
1.00189 -> 1.00105 at the end). Question (convention): use the factor for
all umbral quantities (type, ratio attr[1], attr[8], core shadow)? At such
places swe_sol_eclipse_when_loc() gave nonsense 2nd/3rd contacts (23.5,
patch 14). Decided 28-nov-2026 (Dieter: "I agree"): swecl.c
MOON_UMBRA_FACTOR; all 687 eclipses 1901 - 2200 now have NASA's type.


# Suite 48: planetary moons and centres of body (2026-11-27)

Bodies 9000 + Horizons number, files /home/ephe/sat/sepm*.se1 (32 files,
dated 27 - 31 Mar 2026; ranges by swe_get_current_file_data(): 1800 -
2199, Phobos 1899-12-27 - 2047-12-31, Proteus 1800-12-27 - 2099-12-31,
Pluto system 1801-01-01 - 2198-12-29).

48.1 reads each file in steps of 100 days over its range (1.2 s for all).
FINDING (data): sepm9402.se1 (Deimos), sepm9601.se1 (Mimas) and
sepm9808.se1 (Proteus) contain segments with more coefficients than the
order of the file allows (sweph.c:4393 rejects them, e.g. "error in
ephemeris file ...: 48 coefficients instead of 38"; seen in the first
errors of each file: Deimos 41 - 51 instead of 40, Mimas and Proteus 39 -
55 instead of 38); a scan in steps of 0.05 or 0.25 days: Deimos
from 2142-04-12 (3.7 % of the dates up to 2199), Mimas from 2127-05-02
(6.7 %), Proteus from 2037-10-23 (6.2 %); all other 29 files read without
error. The files were written by chopt3 (choptlog.txt in sat/ shows only
the Deimos run of 27-mar-2026: -p19402 -makeph -whole -o39 -segopt1).
CAUSE (found 27-nov evening): not the coefficients. The segment index of a
.se1 file holds 3 bytes per segment (chopt3.c pack_coefficients(),
sweph.c:4400), so a file can address only 16777215 bytes. These three were
the only moon files larger (19.5, 20.5, 21.1 MB; the next is Phobos, 15.5
MB); beyond 16 MiB the pointers wrap, the reader reads at wrong positions:
mostly an error ("N coefficients instead of M"), otherwise wrong positions
(Deimos 2150: 1899 of 2000 calls failed, 93 jumps in the rest). The first
bad dates match the 16 MiB point. FIXED: chopt3 stops beyond 16 MiB (/udn
a52d0c3); rebuilt from the Horizons texts /sat/sat<NNN>.txt (jplhor4chopt
-ast9NNN) with shorter ranges, Deimos and Mimas 1800 - 2099, Proteus 1900 -
2099 (14.1 - 15.3 MB, 0 errors in 0.01-day steps, equal to the old files
within 2 - 123 m); installed in /home/ephe/sat (as80, wwx; wwx got the whole
March 2026 set) and in SE2 git (3bd355b). 48.1 now also checks the size.

48.2 compares the position relative to the system barycentre (SE: body
minus planet, both geometric barycentric ICRS) with Horizons VECTORS (body
relative to its barycentre, ICRF, TDB) at 1960, 2000, 2020, 2040: all
within 0.05 km (Neptune's centre 0.07 km) except Triton 66 - 340 km and
Nereid 61 - 365 km, varying smoothly with the orbital period (a 6-hour scan
of Triton in 2020: 40 - 234 km), Proteus 0.6 - 2.9 km: the Neptune moon
files follow another solution than Horizons' nep098: they were made from
Horizons in March 2026, when it served nep097_merged (Triton, Proteus,
Neptune centre) and nep105_merged (Nereid) (headers of /sat/sat801.txt,
sat802.txt, sat808.txt, sat899.txt); since then Horizons serves
nep098_merged for all. Seen from Earth at most 0.017 arcsec (Proteus 0.13
mas); seen from Neptune's centre (the 4 dates of 48.2) Triton 27 - 197 arcsec,
Nereid 2 - 11, Proteus 0.8 - 5. Decided 28-nov-2026 (Alois): keep the files as they are.

48.3 compares geocentric astrometric positions (SEFLG_J2000 | SEFLG_ICRS |
SEFLG_NOABERR | SEFLG_NOGDEFL) with Horizons quantity 1: Mars, Jupiter,
Saturn, Pluto systems within 0.57 mas. Uranus and Neptune systems differ by
up to 0.21 and 0.03 arcsec, the same vector for all bodies of a system:
Horizons' observer tables for 7xx and 8xx use the barycentres of its
satellite ephemerides ura184 and nep098, which differ from DE441's
barycentres 7 and 8 (Horizons 799 minus 7 in 2040: 0.21 arcsec, while its
vector 799 relative to 7 is 36 km); SE uses DE441's barycentre plus the
relative vector, like its planets (SE_URANUS, SE_NEPTUNE vs Horizons 7, 8:
0.5 mas). SE's own light-time for 9799 checked with an independent
iteration: 0.00 mas. Recorded.

Docs: 02_ephemerides.md:295 says the moon files cover "the years 1900 to
2047"; now 1800 - 2199 except Phobos (1899 - 2047), Proteus (to 2099),
Pluto system (1801 - 2198).

The numbered asteroid files (921737 in /home/ephe/ast*: 25802 long, 895935
short) were checked by a random sample of 3827 asteroids, each file found
at J2000 read in steps of 20 days over its range (124 million calls, 32
processes, 3.7 min): no read error. A full scan would take about 15 hours.


# Suite 49: apparent speeds vs JPL Horizons (2026-11-27)

JPL Horizons API, observer tables, geocentric, TT, quantities 45 (apparent
RA/Dec in the ICRF) and 46 (their rates dRA*cosD and dDEC/dt, arcsec/hour);
SE: apparent, SEFLG_EQUATORIAL | SEFLG_J2000 | SEFLG_ICRS | SEFLG_SPEED.
Answers fetched 27-nov-2026 to /udn/test3x/horizons/cache/rates_q45_46_*.txt,
rows in data/horizons_rates.inc and data/horizons_rates_1min.inc. The footer
of Horizons' answer defines quantity 46 as "The angular rate of change in
the targets' ICRF inertial reference-frame apparent RA and DEC, with
light-time, gravitational light deflection, and stellar aberrations."

49.2 compares SE's speed at t, and Horizons' rate at t, with the derivative
of Horizons' positions (central difference over t - 1 min and t + 1 min;
with 9 decimals of a degree the resolution of this derivative is 1.1e-4
arcsec/hour). dRA*cosD / dDEC/dt, arcsec/hour:

| body, date (0h TT) | SE speed minus derivative | Horizons' rate minus derivative |
|---|---|---|
| Sun 2025-11-21 | -0.00001 / +0.00007 | +0.00001 / +0.00002 |
| Mercury 2009-06-18 | 0.00000 / -0.00003 | +0.02162 / +0.00678 |
| Mars 2023-02-25 | +0.00001 / -0.00007 | +0.01238 / +0.00108 |
| Jupiter barycentre 2000-01-01 12h | -0.00003 / -0.00006 | +0.01359 / +0.00534 |
| Moon 2023-02-25 | -0.00561 / -0.00181 | -0.14988 / -0.06786 |

SE's apparent speeds are the derivative of Horizons' apparent positions;
Horizons' rates (quantity 46) are not, except for the Sun. The Moon's 0.006
arcsec/hour (3e-6 of its rate) is the same with SEFLG_JPLEPH and
de441.eph. Cause (found 11:08): app_pos_etc_moon() takes the Moon's speed
at t - dt without the factor 1 - d(dt)/dt, the convention of the
heliocentric planets and of Horizons' vectors with VEC_CORR=LT; the
geocentric planets use the derivative (convention question); tested patch
moon_lt_speed.diff (/udn/test3x/setest_fixes, 27):
0.00003. Besides, SE's Moon positions jump by up to 0.3 mas where the
light-time epoch t - dt is rounded to a double (40 microseconds), so the
derivative of SE's own positions scatters by 0.006 arcsec/hour (over 2
min); tested patch moon_lt_rounding.diff (26). Checked: SE minus derivative
(Sun and planets within 3e-4, the Moon within 0.01 arcsec/hour; with both
patches the Moon can be checked with 0.001); recorded: Horizons' rate minus
derivative.

49.1 compares SE's speed with quantity 46 at 5 dates (2000-01-01 12h,
2009-06-18, 2023-02-25, 2025-01-01, 2025-11-21) for the Sun, the Moon,
Mercury, Mars and the Jupiter and Saturn barycentres. The Sun is checked
(within 2e-4, measured 4.8e-5 arcsec/hour; quantity 46 has 4 decimals);
the others are recorded: the Moon up to 0.145, the planets up to 0.022
arcsec/hour, as Horizons' rates differ from the derivative of its positions
(49.2). The positions (quantity 45) agree within 0.5 mas.

49.3 does the same as 49.2 for the topocentric Moon (Horizons site 8.55 E,
47.37 N, 0 km; 8 times on 2025-01-01 every 3 hours, each with t -+ 1 min).
The derivative of SE's own topocentric positions agrees with the derivative
of Horizons' positions within 0.0053 arcsec/hour (checked, 0.01); SE's speed
differs by up to 0.21 arcsec/hour (1.4e-3 deg/day), the finding of 29.2,
recorded; with the tested patch topo_moon_speed_intv.diff (step 0.001 day)
within 0.0088 arcsec/hour, with moon_lt_rounding.diff (the cause) 0.0022.
Horizons' rate differs from the derivative of its positions by up to 0.11
arcsec/hour (recorded).

49.4 compares the topocentric Moon position at the same 8 times with
Horizons: up to 4.4 mas, varying with the hour (recorded). SE applies no
polar motion (there is no code for it; swecl.c:502 lists polar motion as an
error source of the eclipse geography). With the site turned by the polar
motion of IERS 20 C04 (2025-01-01 xp 0.144115, yp 0.305105 arcsec,
2025-01-02 0.142956, 0.305005, linear; as ERFA eraPom00(): V(ITRS) =
Rx(-yp) Ry(-xp) V(TIRS), s' neglected), i.e. latitude +0.097 and
longitude +0.351 arcsec, given to swe_set_topo(): within 0.70 mas
(checked, 1 mas). The remaining 0.7 mas: with also de441.eph, TT + (TDB -
TT) (49.5), Delta T = IERS TT - UT1 (SE's 69.1376 s, IERS 69.1377 s;
Horizons used data-based EOP for this date) and moon_lt_rounding.diff 0.55
mas (/udn/test3x/setest_fixes/tools/topo_all.c); the ellipsoid (25.4) accounts for up to 0.27 mas,
the rest is not investigated.

49.5 compares the geocentric apparent Moon from de441.eph (SEFLG_JPLEPH,
ICRF) with Horizons quantity 45 at the 8 Moon rows of 49.1 and 49.2. SE
evaluates the ephemerides with TT as TDB (sweph.c:1843: "we assume Teph ~=
TDB ~= TT. The maximum error is < 0.002 sec, corresponding to an ephemeris
error < 0.001 arcsec for the moon"): up to 0.84 mas (recorded). At TT +
(TDB - TT), with the three-term formula commented out at sweph.c:1847
(which divides seconds by 8640.0; 86400 is right): within 0.24 mas
(checked, 0.3); with the tested patch moon_lt_rounding.diff 0.015 mas
(scratch build). So SE's apparent place of the Moon (light-time,
deflection, aberration, frame bias) reproduces Horizons to 0.015 mas, and
the 0.8 mas left over in the night's Moon analysis of 2016-10-25 is TDB -
TT.

49.6 does the same for the Sun, Mercury, Mars and the Jupiter and Saturn
barycentres at the 5 dates of 49.1: at TT up to 0.088 mas (recorded), at
TT + (TDB - TT) within 0.0058 mas (checked, 0.01), the resolution of
Horizons' output (9 decimals of a degree, 3.6 microarcseconds).


# Documentation examples: docs_examples.pl (since 2026-11-27)

`make docs-check` runs the three checks of this section on the SE3 manuals
(variable DOCS, default /udn/doc); each script exits with 1 if anything
differs.

`./docs_examples.pl [-v] [-s swetest] file.md ...` runs the swetest examples
of the documentation (a line "swetest ..." with output lines below it,
indented by 4 blanks as in the SE3 chapters or inside a ``` block as in
the SE2 docs) with ../swetest (or -s) and compares the output: lines are
matched by their text without the numbers, the numbers must agree within
1.5 units of the last decimal printed. Remarks added to an output line in
the documentation are allowed; examples without -b/-bj are skipped, and so
is an example whose text says it was made with a special swetest (skip list
in the script). Exit code 1 if an example differs.

State 27-nov-2026, 08:07:
- SE3 (/udn/doc/se3doc/*.md, swephprg3.md, with /home/se3work/swetest): 31
  examples, 28 agree, 1 skipped (10f_ayanamshas.md:271, Newcomb swetest),
  2 differ: 10_appendices.md:771 and :778 (21.3.-3000, -sidbit8192 with and
  without): Delta T now 73306.699288 s instead of 73306.651185, so TT and
  the Sun (21 22 53.5452 instead of 53.5432) differ, and swetest now writes
  the date as "21.03.-3000j". The ayanamshas agree.
- SE2 (/udn/doc/swisseph.md, swephprg.md, with /ulb/swetest 2.10.04): 15
  examples, all agree. Not checked: swisseph.md:4330-4352 has the output of
  the same -3000 examples outside the ``` block, still of version 2.09.01
  (Delta T 75045.869961 s, Sun 21 24 5.8667; now 73306.699288 s, 21 22
  53.5452).

`./docs_defines.pl ../swephexp.h file.md ...` (since 2026-11-27) compares
the `#define SE...` constants quoted in the documentation with the header
(numeric values evaluated, other SE constants resolved). State 08:11: SE3
(swephprg3.md, se3doc) 168 defines, SE2 (swephprg.md, swisseph.md with
/home/swehome/swephexp.h) 167; in both 2 differ: SE_SIDM_GALCENT_RGBRAND
(swephprg3.md:4583, 4643, 7693; swephprg.md:2887, 2946, 5531), the header
name is SE_SIDM_GALCENT_RGILBRAND (all three headers; 02_ephemerides.md:401
has it right); SE_AUNIT_TO_LIGHTYEAR (1.0/63241.077088071) (swephprg3.md:2394,
7329; swephprg.md:1094, 5357), the header (1.0/63241.07708427) = c times the
Julian year / au.

`./docs_prototypes.pl ../swephexp.h file.md ...` (since 2026-11-27) compares
the function prototypes quoted in the documentation with the header (number
and types of the parameters; AS_BOOL = int). State 08:13: swephprg3.md 115
prototypes, 9 differ; SE2 swephprg.md 120, the same 9 places: missing comma
after "double *geopos" (swe_sol_eclipse_how(), swephprg3.md:2852); the
comment of geopos closed after its first line, the following comment lines
stand as code (swe_sol_eclipse_when_loc(), _how(), _where(),
swe_lun_eclipse_how(): 5639, 5668, 5683, 5781); swe_set_topo() (4502): the
comment opened before the parameters encloses them; swe_utc_timezone()
(6022) instead of swe_utc_time_zone(); swe_jdut1_to_utc() (6065):
"gregflag" without a type; 9201 is the old swe_houses() of the history
section (not a defect).

# Data files (setest/data, since 2026-11-27)

Generated rows of external references are kept in setest/data/*.inc and
included by the suites (47: NASA eclipse catalogs, 33.5: IERS TT - UT1, 48:
JPL Horizons moons, 49: JPL Horizons rates); data/README names the
generator script of each file.
The Makefile makes the generated suite objects depend on data/*.inc. To
update e.g. the IERS values: run the generator, then make setest,
./setest -g t, ./setest t.

# Tolerance log: tollog.pl (since 2026-11-27)

With the environment variable SETEST_TOLLOG set to a file name, every
comparison (checkpoints.c, check_equals_d_internal()) writes a line "suite.
testcase name |deviation| tolerance". `./tollog.pl [-f factor] file` lists
per test case and quantity the largest deviation and the tolerance where
the deviation is greater than 0 and smaller than tolerance / factor
(default 30): tolerances that could be tightened. Recorded values compared
with an unchanged t.exp show only the 1e-21 of the 20-decimal round trip.
Example: `SETEST_TOLLOG=/tmp/tol.log ./setest t; ./tollog.pl /tmp/tol.log`.
First use 27-nov-2026 11:39 (437187 comparisons): tightened after the fixes
of 26/27-nov TOL_TRANSIT_SEC (new, 19.2/19.6 transits: 1e-3 s, measured
2e-5), TOL_GLOB_MAX_SEC 0.5 -> 0.05 s (measured 0.0116), TOL_CT_SEC 0.05
-> 5e-3 s (0.00123), TOL_CT_SEC_STAR 0.1 -> 0.05 s (0.0106), and
TOL_STAR_SPEED 5e-5 -> 2e-7 deg/day (5.8e-8). Left: the crossing functions
(10.x, documented precision 1 mas), round trips of swe_azalt() (11.x,
general angle tolerance 0.1 mas, measured 8e-13 deg), TOL_TIME_SEC (12.2),
TOL_LOC_MAX_SEC (21.2 still 0.149 s).

Compilers (27-nov-2026 11:44, after the tightening): t.exp, made with the
build of the Makefiles (gcc 11, no -O), also passes with -O2 for library and
setest and with clang 22 for both (0 failures each, scratch copies).

# Differences between two releases (since 2026-11-22)

setest_diff_report.pl groups the failures of a setest run by cause and
test case. To compare SE3 with SE2, run the SE3 setest against the SE2
t.exp (both made from the same t.fix) and give the report both files:

    cd /home/swe3home/setest
    ./setest /home/swehome/setest/t > se2_se3.out
    perl setest_diff_report.pl /home/swehome/setest/t.exp se2_se3.out

Each failing iteration goes into the first class that fits: SEFLG_MOSEPH
(Moshier in SE2, Swiss Ephemeris in SE3), ayanamshas 9-15 (t0 before
year 0), date before -1500, date after 2900, other. Per test case the
report gives the failing iterations, the largest difference per quantity,
and the dates, bodies and ayanamshas. The classes are what the failing
iterations have in common, not verified causes.

Result on 2026-11-22 (SE3 e5e0f1f against SE2.10.04 d9bce31): 1595
failures in 659 of 18919 iterations, all in the first four classes;
report in /home/dieter/sweph3/se2_se3_diffs.txt.


# History
---------------
## 25-jan-21 Dieter

Test cases added for:
  - Jupiter center of body, geocentric, apparent positions
  - Io geocentric, apparent positions

For new function swe_calc_pctr() (planetocentric positions):
  - Mars Jupiter-centric, apparent
  - Io Jupiter-centric, apparent

For new functions with cusp speeds:
  - swe_houses_ex2()
  - swe_houses_armc_ex2()

For the new function swe_calc_pctr() I had to add 
TESTCASE(5,"swe_calc_pctr( ) - planetocentic position") ... 
in "suite_01_calc.c"

For the new functions swe_calc_houses_ex2() and swe_calc_houses_armc_ex2(),
TESTCASE(8,... and TEXTCASE(9,... in suite_06_houses.c.
In addition, globals_suite.c required the following new functions:
check_swehouses_ex2_results(), check_swehouses_armc_ex2_results().

For the new SEFLG_CENTER_BODY, I had to add "SEFLG_CENTER_BODY"
in the list of seflgs in constants.c.
In addition, I had to run generate_prepare_fix_m4.pl.

Then, in t.fix, for the additions in suite_01_calc.c, I searched 
TESTSUITE with section-id:1 and added TESTCASE with section-id:5 
for the planetocentric calculations.

Analogously, for the additions in suite_06_houses.c, I searched
for TESTSUITE with section-id:6 and added TESTCASES with section-id
8 and 9.

## 3-aug-21 Alois

added suite_10_solcross.c for the new swe_solcross function group




# Suite 50: thread safety (2026-11-27)

The state of the library is thread-local (sweodef.h: TLS = __thread). 50.1:
4, 16 and 64 threads compute the same mix at the same time (Sun - Pluto,
true node, Chiron with speed; the same topocentric equatorial; Spica and
Aldebaran with swe_fixstar2(); Placidus cusps with speeds; 20 dates 1800 -
2200; 3600 values per thread). 50.2: every thread has its own sidereal mode
and observer. In both, every thread must give bit-identical results to the
same work done in one thread: 0 differences. Negative test: the library
built with -DTLSOFF (one shared state) crashes in 50 (core dump), so the
suite detects shared state. Runtime about 38 s.

50.3 (2026-12-11): a setting made by the very first call of a new thread
(fresh library state, like a new program) must be kept: swe_set_tid_acc(-20),
swe_set_delta_t_userdef(0.001 day), swe_set_interpolate_nut(1). Each is
followed by swe_set_topo(0, 0, 0), which initialises the library state, and
the result (Delta T in 1000 BCE and the tidal acceleration; Delta T after
swe_calc(); Moon speed with interpolated nutation) must be bit-identical to
the same setting made after swe_set_topo(0, 0, 0), and differ from the
result without the setting. Until 11 dec 2026 these three setters did not
initialise the library state, and its first initialisation
(swi_init_swed_if_start(), sweph.c) erased the setting: the library of
10 dec 2026 fails all 3 iterations. Not with swe_set_ephe_path() as the
initialising call: it resets the tidal acceleration to automatic
(swi_close_keep_topo_etc(), sweph.c).

50.4 (2026-12-11): swe_fixstar2(), swe_fixstar(), swe_fixstar2_mag() and
swe_fixstar_mag() for Zaurak (not built in, read from sefstars.txt) as the
very first call of a new thread must find the star and give the same
result as after swe_set_ephe_path(NULL). Until 11 dec 2026 these
functions read the star file before the library state was initialised,
with an empty path, so only the current directory was searched (setest
runs in setest/, without sefstars.txt: star not found, also in all later
calls of a program that calls only fixed-star functions); with the file
in the current directory, the first initialisation, later in the same
call, lost the stars read (swe_fixstar2(): 397 KB, valgrind "definitely
lost") and left the file open. The library before the fix fails all 4
iterations.

# Suite 51: missing files and invalid star names (2026-11-28)

Suggested by the tests of pyswisseph and php-sweph (/home/projects/pyclone,
/home/alois/php-sweph): they test every function once, but setest had never
run with a wrong ephemeris path. 51.1: with a wrong path SE3 uses its
built-in data from 1200 to 2400 CE, bit-identical to the files; outside
ERR naming sepl_06.se3 / sepl_24.se3. FINDING (fixed in the manual):
swephprg3.md said "1000 CE -- 2400 CE" in one place. 51.2: a missing
asteroid file and a missing JPL file give ERR with the file name (no
fallback). 51.3: unknown, over-long (59 characters) and empty star names
give ERR, the star string stays unchanged; the message of swe_fixstar2()
named "swe_fixstar()" (fixed). 51.4: swe_fixstar() finds the beginning of a
name ("Barnard"), swe_fixstar2() only with a trailing % (documented).

# Suite 52: Delta T file swe_deltat.txt in the ephemeris path (2026-12-01)

init_dt() (swephlib.c) reads swe_deltat.txt or sedeltat.txt once, at the
first computation of Delta T. FINDING (fixed): if the ephemeris path had not
been set yet, it searched only the current directory, and a file in the
ephemeris path was ignored for the whole process. This happened when the
first call of a program was swe_calc_ut() (it computes Delta T before
swe_calc() sets the default path), swe_deltat() or, in SE3, a house
function before 1850 (long-term sidereal time). Fix: init_dt() then uses the
path that swe_set_ephe_path(NULL) will set (SE_EPHE_PATH from the
environment, or the default), via the new swi_choose_ephe_path() (sweph.c),
which swe_set_ephe_path() uses as well. 52.1: each iteration starts a new
thread (fresh thread-local library state, like a new program) with
SE_EPHE_PATH set to a temporary directory holding swe_deltat.txt
(2027 80.0); after the first call given by idx (path set, swe_calc(),
swe_calc_ut(), swe_deltat(), swe_houses() for 1700), Delta T at 2027.0 must
be 80.0 s. Negative test: setest linked with the library before the fix
fails in 52.1.3-5 (69.3067 s, the built-in value).

# Suite 9.3.9-11: latitude limit of swe_heliacal_ut() (2026-12-09)

Sciolo's list report of 8-dec-2026: the VR heliacal search (helflag
SE_HELFLAG_AVKIND_VR) computes with tret = 0 (JD 1.6) above the polar
circles, where the Sun does not rise or set. Decided by Dieter Koch and
Victor Reijs (9-dec-2026): heliacal events need a sunrise or sunset, so
swe_heliacal_ut() returns ERR for |lat| >= 90 - obliquity - 0.6 deg (both
models; the VR model is an undocumented test feature). For the suite's jd
2415020.6 (1900) the limit is 65.95. 9.3.9: Venus heliacal rising at
65.9 N (found); 9.3.10 and 9.3.11: 66 N and 66 S, ERR (xxtret unchanged
from 9.3.9). Background tests in /log/home/se3_sunlimit_261209: with
1013.25 hPa and 15 C the centre of the Sun stops setting 0.04 deg beyond
the limit (2026 N and S, -2500, 3000); in colder air below it (0 C 65.953,
-20 C 65.865), which affects only the VR model (the default model skips
days without sunrise or sunset, swehel.c "sun does not rise: try next day").

# Suite 53: state outside swe_calc(), threads and earlier calls (2026-12-11)

Baseline for the state-free library (branch v31). Suite 50 covers
swe_calc() with the Swiss Ephemeris, fixed stars and houses; suite 53 covers
the other state: mean node, mean apogee, interpolated apogee and perigee
(swemmoon.c; SE3 has no Moshier Moon, SEFLG_MOSEPH = SEFLG_SWIEPH), JPL file
(swejpl.c), heliacal caches (swehel.c), the asteroid diameter used by
swe_pheno_ut() (swed.ast_diam), Sunshine houses (saved Sun declination),
star magnitudes, sunrise with the dip of the horizon (horhgt -100, depends
on the lapse rate), a local lunar eclipse and swe_azalt() at the horizon;
10 targets, 112 values. 53.1: 4 and 16 threads do the same work at the same
time; 53.2: every thread has its own dates, places and lapse rate; both
must be bit-identical to the same work done in one thread. 53.3: each
target computed right after swe_close() and after one of 9 other calls
(settings reset as an application would do); depends_on_earlier_call = 1
if the result differs. Result for 3.00.01: 0 in all 100 combinations; the
values of the targets are in the .exp file. Negative test: the library
built with const_lapse_rate without TLS (swecl.c:75) fails in 53.2 (3 of 4
and 15 of 16 threads differ). Runtime about 1 s.

# Suite 54: context API, all functions swe_ctx_X() (2026-12-11)

Branch v31 (version 3.01.00), Phase 4. A context (swe_ctx, swephexp.h) is one
state of the library (struct swe_data, 34464 bytes, the only thread-local
variable of the library); swe_ctx_new() creates one with the settings of
the default state of a new thread after its first call, swe_ctx_free()
closes its files and frees it. The suite calls all 81 functions of the
context API (swephexp.h: swe_ctx_new(), swe_ctx_free() and the 79 context
versions swe_ctx_X(ctx, ...) of the functions swe_X() that use the state);
&swed (sweph.h) is the default state of the calling thread. The work: 6
dates x 14 calls (planets, Moon, nodes and apsides, Chiron, Eros, Moon seen
from Mars, fixed stars, houses Placidus, Sunshine, Koch, Regiomontanus,
Campanus, Sunshine from the ARMC with the declination of the Sun saved in
the state (ascmc[9] = 99), house position, ayanamsa, Delta T, sidereal
time, nakshatra, UTC, equation of time, local mean and apparent time,
phenomena, refraction, horizon coordinates both ways, rise and set, lunar
eclipses, solar eclipse (when, where, how, local), occultations of Venus
and Regulus, heliacal rising, heliacal phenomena, limiting magnitude,
arcus visionis, heliacal angle, crossings of Sun, Moon, Moon node and
heliocentric Mars, Gauquelin sector, planet name, file data, astronomical
models), 3187 values; slow searches on 1-3 dates only; settings k = 0
none, 1 observer + Lahiri + lapse rate, 2 JPL file (with the EOP nutation
corrections) + tidal acceleration + Delta T by the user, 3 ephemeris path
+ user ayanamsa + interpolated nutation + true positions + astronomical
models of SE 2.06.
54.1: a new context with settings k is bit-identical to the default state of
a new thread with settings k, and so is the same context after
swe_ctx_close() with the settings again (nerr = calls with return code
< 0: 2-4, all swe_vis_limit_mag() -2, Venus below the horizon). 54.2: one
thread uses its default state (settings 1) and 4 contexts (settings 0-3) in
turn, call by call; each state is bit-identical to its settings alone in a
new thread; the main thread creates and frees the contexts. 54.3: 4 and 16
parallel threads with a context each. 54.4: after 2 cycles of 4 contexts
with the work, the heap has the same bytes in use (glibc mallinfo2(),
uordblks + hblkhd) and the process the same open files (/proc/self/fd);
the cycles run in a new thread, because blocks in glibc's thread cache
(tcache) count as in use: in the main thread the bytes in use after a cycle
changed by up to 16 KB, depending on the earlier calls.
Negative tests (changed libraries, 11-dec-2026). First version of the suite
(12 calls per date, 1920 values): one shared state for all contexts fails
54.1 (2 of 4), 54.2 (4 of 5 states differ) and crashes in 54.3;
swe_ctx_free() without swe_ctx_close() leaves 4578336 bytes and 24 files,
swe_ctx_close() without closing the JPL file 47616 bytes and 2 files.
This version: swe_houses_armc_ex2() reading the saved declination of the
Sun from the default state of the thread instead of the context fails 54.1
(4 of 4, also after swe_ctx_close()), 54.2 (2 of 5 states differ) and 54.3
(4 of 4 and 16 of 16 threads). valgrind memcheck of 54.4 (first version)
and of 54.1 (this version, all 81 functions): no lost bytes, no errors.
Runtime about 6 s (first version 2 s).

# Suite 24.3: new Pholus file (2026-12-17)

ast5/se05145.se1 and se05145s.se1 in /home/ephe were replaced on
16-dec-2026 09:31 with a newer orbit of Pholus. 24.3 compares SE_PHOLUS
(from sepl_18.se3, the old orbit) with SE_AST_OFFSET + 5145 (from the
asteroid file); with the new file 4 of 4 Pholus iterations failed the
tolerance TOL_AST_FILES = 2e-5 deg (native and WebAssembly, the same
values):

    24.3.21  5.1.1800   lon 4.97e-3  lat 9.74e-4 deg
    24.3.22  1.1.2000   lon 3.57e-5
    24.3.23  1.1.2025   lon 4.50e-5  lat 2.79e-5 deg
    24.3.24  5.1.2400   lon 4.85e-4  lat 3.29e-4 deg

t.exp is not affected: 24.3 stores no expected values of these
comparisons (setest -g t with the new file gives the same t.exp except
the header lines localtime, shared-lib-fname and shared-lib-sha1).
Change: Pholus is compared as pholus_lon_files and pholus_lat_files, with
its own tolerance TOL_AST_FILES_PHOLUS = 1e-2 deg; Chiron keeps
ast_lon_files, ast_lat_files and TOL_AST_FILES. When the planet files are made with the new orbit, the tolerance can
return to TOL_AST_FILES.
