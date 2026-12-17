# utest: unit tests of internal functions

The unit tests call internal functions of the Swiss Ephemeris (precession,
nutation, frames, house systems, eclipse and rise/set searches, fixed stars,
the ephemeris file reader, apparent positions) and print all results, doubles
exactly with `%a`. `make utest` (in the top directory) compares the output
with `expected.txt` bit by bit; `make utest.exp` writes `expected.txt` anew,
which should be done only from a checked state.

The tests are meant for changes of the source code: a change that must not
alter results has to leave the output identical.

## Data files

The tests use the default ephemeris path (`SE_EPHE_PATH` in swephexp.h, on
Linux and macOS `.:/home/ephe/:ephe/`). `make utest` runs in the folder
`utest`, so the files must be in `/home/ephe`, in `utest` or in `utest/ephe`;
the folder `ephe` of the repository is not searched. `expected.txt` was
generated with these files, which are not all in the repository:

- the planet files `sepl_*.se3` and `seplm*.se3`, `sefstars.txt`,
  `seasnam.txt`, `seorbel.txt` (folder `ephe`);
- `de441.eph` (JPL DE441);
- `eop_1962_today.txt` and `eop_finals.txt` (Earth orientation parameters,
  for `SEFLG_JPLHOR`);
- the asteroid files `ast0/se00005.se1`, `ast0/se00433.se1`,
  `ast1/se01181.se1`, `ast3/se03753s.se1`, `ast10/se10000.se1`,
  `ast136/s136199.se1`, `ast895/s895910s.se1`;
- the planetary moon files `sat/sepm9401.se1`, `sepm9501`, `sepm9502`,
  `sepm9599`, `sepm9601`, `sepm9699`, `sepm9701`, `sepm9799`, `sepm9801`,
  `sepm9899`, `sepm9901`, `sepm9999` (`.se1`).

Without them, the groups `files`, `calc` and `derived` report differences.
A single group can be run with `./utest <group>` in this folder, e.g.
`./utest swehouse`; the groups are swephlib_frames, swehouse, swecl_eclipse,
swecl_rise, fixstar, files, calc and derived.
