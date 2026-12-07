# Swiss Ephemeris asteroid data: names, theme lists, discovery and naming notes

This folder contains the data behind the asteroid selection of
www.astro.com (chart drawing, "Additional objects"): the lists of all
named asteroids, sorted A-Z and by theme, and the short notes on the
discovery and the naming of each asteroid. Software using the Swiss
Ephemeris can use them to offer the same selection and information.

The data covers all named asteroids (26664 in December 2026). It is updated
when new names are published.

## Files

| File | Content |
|---|---|
| `asteroids.tsv` | one line per named asteroid: number, name, list letter, themes, who computed its ephemeris file and the years covered |
| `themes.tsv` | the 22 theme lists in 5 groups: key, group, label, title, number of asteroids |
| `discovery.tsv` | discovery note of each asteroid (date, discoverer, place) with its source |
| `naming.tsv` | naming note of each asteroid (what or whom the name refers to) with its source and licence |

## Format

- Text files in UTF-8, columns separated by a TAB character.
- Lines starting with `#` are comments (file description, version, copyright).
- The first line after the comments holds the column names.
- The data lines are sorted by asteroid number. The asteroid number is the
  key that links the files.
- Empty columns are empty strings.

### asteroids.tsv

| Column | Content |
|---|---|
| `number` | asteroid number, e.g. `433` |
| `name` | name, e.g. `Eros` |
| `list` | letter A-Z of the alphabetical list in which the name appears |
| `themes` | keys of the theme lists the asteroid belongs to, separated by commas (empty for most asteroids); an asteroid can be in several themes |
| `computed_by` | who computed the positions in the Swiss Ephemeris file of the asteroid: `NASA JPL`, `Astrodienst from astorb.dat` or `Astrodienst from MPCORB.DAT` |
| `year_from`, `year_to` | the whole years covered by that file, in astronomical year numbering (year 0 = 1 BCE, year -1 = 2 BCE) |

Example lines:

    1	Ceres	C	mythgr	NASA JPL	-7800	8400
    433	Eros	E	mythgr,nea	NASA JPL	-3000	3000

Ceres, Pallas, Juno and Vesta have no file of their own; their positions are
in the planetary files sepl*.se3. How the asteroid files are named and found
is described in the chapter on asteroids of the Swiss Ephemeris manual.

### themes.tsv

| Column | Content |
|---|---|
| `key` | theme key as used in `asteroids.tsv`, e.g. `mythgr` |
| `group` | group of the theme: Mythology, Orbits, People, Places, Nature |
| `label` | short label, e.g. `Greek/Roman myth` |
| `title` | title of the list, e.g. `Asteroids named from Greek and Roman mythology` |
| `count` | number of asteroids in the theme |

The orbit themes are computed from the orbits of the Minor Planet Center:
near-Earth asteroids (MPC orbit types Atira, Aten, Apollo, Amor), centaurs
(semi-major axis from 5.5 AU to less than 30.07 AU, not Jupiter trojans),
trans-Neptunian objects (semi-major axis 30.07 AU or more). All other themes
were assigned by reading the naming notes.

### discovery.tsv

| Column | Content |
|---|---|
| `number`, `name` | as above |
| `discovery` | e.g. `Discovered 1987 Aug. 23 by E. F. Helin at Palomar.` (5000 IAU) |
| `source` | `MPC 19342 (1991-11-21)` (Minor Planet Circular and its date) or `JPL SBDB` (JPL Small-Body Database) |

### naming.tsv

| Column | Content |
|---|---|
| `number`, `name` | as above |
| `naming` | what or whom the name refers to |
| `source` | source of the text, e.g. `MPC 34632 (1999-05-04)`, `MPC (SBN citation search)`, `WGSBN Bull. 2, #14, 12`, `Wikipedia, 18 Melpomene` |
| `licence` | licence of the text, see below |
| `meaning` | for some names of unknown origin: the general meaning of the name, e.g. for (285) Regina: Regina is a Late Latin feminine name meaning "queen" ... |
| `meaning_source` | source of the meaning |

The source of each text must be shown with it, as on www.astro.com.

## Use

The files can be read by any program or spreadsheet. Examples with
standard tools:

    # all notes of asteroid 433
    grep -h -P '^433\t' asteroids.tsv discovery.tsv naming.tsv

    # number and name of all trans-Neptunian objects
    awk -F'\t' '!/^#/ && $4 ~ /(^|,)tno(,|$)/ {print $1, $2}' asteroids.tsv

    # the themes with their number of asteroids
    grep -v '^#' themes.tsv | cut -f1,3,5

To compute the positions of an asteroid with the Swiss Ephemeris, use its
number as described in the manual.

## Licence

`asteroids.tsv`, `themes.tsv`, `discovery.tsv` and the compilation and
layout of `naming.tsv` are part of Swiss Ephemeris, Copyright (C) 2026
Astrodienst AG, Switzerland, under the Swiss Ephemeris dual license (GNU
Affero General Public License or Swiss Ephemeris Professional License), see
the file LICENSE of the Swiss Ephemeris.

The naming texts in `naming.tsv` are **not** covered by the Swiss Ephemeris
license. Their copyright stays with their sources; column `licence` says
which applies:

| `licence` | Source of the text | Terms |
|---|---|---|
| `MPC` | Minor Planet Circulars, from the name and citation database of the IAU Minor Planet Center | "Data from the MPC's database is made freely available to the public" (https://docs.minorplanetcenter.net/mpc-ops-docs/faqs/); name the Minor Planet Center as the source |
| `CC-BY-4.0` | WGSBN Bulletin of the IAU Working Group Small Bodies Nomenclature, published on iau.org | Creative Commons Attribution 4.0 (https://creativecommons.org/licenses/by/4.0/); keep the source |
| `CC-BY-SA-4.0` | English Wikipedia, article named in `source`; the texts were shortened and edited by Astrodienst | Creative Commons Attribution-ShareAlike 4.0 (https://creativecommons.org/licenses/by-sa/4.0/); keep the source, changes must stay under the same licence |
| `JPL` | text as served by the JPL Small-Body Database | keep the source |
| `SE` | own text of Astrodienst | Swiss Ephemeris dual license |

The meanings of names (columns `meaning`, `meaning_source`) are taken from
English Wikipedia and are under CC BY-SA 4.0.
