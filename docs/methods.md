# mircx_pycal — Methods

How `mircx_pycal` calibrates MIRC-X/MYSTIC OIFITS data: squared visibilities (V2)
and closure phases/amplitudes (T3). The method follows the IDL pipeline
`mircx_cal.script` (J. Monnier and collaborators, 2012 onward). Each section names
the IDL routines it reproduces. Where Python deliberately differs from IDL, the
difference sits behind a named option and is listed under *Departures from IDL*.

Status: written section by section as the port proceeds. Sections marked
*(pending)* are not yet ported.

## Overview

1. Input discovery and target identification
2. Instrument setups and merging per star
3. Data conditioning: deep cleaning, wavelength purging *(pending)*
4. Assembling the night's data set *(pending)*
5. Target and calibrator selection; calibrator diameters *(pending)*
6. Calibrator visibility models *(pending)*
7. Transfer function *(pending)*
8. Block averaging *(pending)*
9. Calibration of SPLIT and AVG products *(pending)*

## 1. Input discovery and target identification

*IDL: `mircx_cal.script` lines 1–197; `mircx_aliascheck.pro`.*

**Input.** A directory of reduced, uncalibrated OIFITS files from the MIRC-X
reduction pipeline (`*_oifits.fits`). Also recognised: legacy MIRC files
(`MIRC_L1.*.oifits`) and PIONIER files (`PION*.fits`), tried in that order.
Only the top directory is searched, not subdirectories.

**Output directory.** Products go to `<input>/MIFRINGES_PYCAL/`. If the chosen directory
is already such an output directory, the merged files in it are reused and merging and
cleaning are skipped.

**Target name per file.** Taken from the first of these that is present:
1. FITS header keyword `HIERARCH ESO OBS TARG NAME`;
2. FITS header keyword `OBJECT`;
3. `TARGET` column of the file's OI_TARGET table (text before any `(`).

**Canonical name (alias).**
The same star can appear under different names. Each distinct name is resolved to
one canonical alias:
1. The name (spaces → underscores) is resolved with SIMBAD to its main identifier.
   If SIMBAD fails, the name is used with underscores turned back into spaces.
2. That identifier is looked up in the alias database (IDL: `mircx_aliasfile.txt`,
   lines of `identifier,alias`; Python: `aliases.json`, see below). A unique match
   gives the alias.
3. If there is no match, the user is asked for an alias (no `*`), and it is
   appended to the alias table.

Legacy MIRC files skip alias resolution (already done upstream).

**Why.** Observers name the same star in many ways (HD number, Bayer name, HIP,
common name). Output file names and the calibration database are keyed on the star
name, so every name must map to one canonical alias; otherwise one star could be
hidden under two names. Resolving through SIMBAD first means a new spelling of a known
star still lands on its existing alias.

The header keyword `HIERARCH ESO OBS TARG NAME` is preferred because `OBJECT` and the
OI_TARGET name can be truncated.

**Notes.** The alias depends on SIMBAD's current main identifier, so results can
change if SIMBAD renames an object or cannot be reached.

**Alias database.** `aliases.json` lists each canonical star with every name known to
map to it. Internal light sources (`STS`, `STS E` with the etalon) are marked
`internal`. It was converted from `mircx_aliasfile.txt` (2026-10-24): duplicate
lines and a header row were dropped, names trimmed, and two inconsistencies merged
(`HR 452` into `HD 9712`; `HD_30739` into `HD 30739`; `STS-E` into `STS E`); the
`junktest` entry was removed.

**Robust resolution (option).** More tolerant of SIMBAD changes and observer typos:
1. The observer's name (also with `_` read as space) is matched directly; each
   canonical name also matches itself.
2. Every SIMBAD identifier of the object is matched, not only the main one, so a
   SIMBAD renaming does not create a second name for a known star.
3. Preference: SIMBAD main identifier, then the name itself, then other identifiers.
4. Internal sources skip SIMBAD. If SIMBAD is unreachable, the database alone is used.
5. SIMBAD answers are cached locally, so re-runs are offline and repeatable.

Warnings (processing continues):
- **Ambiguous:** the name and SIMBAD identifiers point to different stars.
- **Position:** the header RA/Dec differs from SIMBAD's by more than 2″. Header
  coordinates are catalog values, not telescope pointing, so this tests whether the
  name and coordinates agree (catches typos such as a wrong HD number).
- **Neighbour:** another SIMBAD object with V no more than 5 mag fainter lies within
  5″ (e.g. components of a close binary). Faint objects without V are ignored.

## 2. Instrument setups and merging per star

*IDL: `mircx_cal.script` lines 198–387; `mircx_mjd2sec.pro`, `get_fluordate.pro`.*

**Setups.** All input files are first surveyed and grouped by their OI_WAVELENGTH table:
same number of channels, and EFF_WAVE and EFF_BAND equal to within 0.1% of the channel
width. Each setup is named after the header `INSMODE` (e.g. `H_PRISM50`) and calibrated
separately, because only data with the same wavelengths can be calibrated together. A
setup with targets but no calibrators is reported and not calibrated.

**Merging.** Within a setup, all files of one star (same canonical alias) are merged into
one L1 file `MIRCX_L1.<YYYYMonDD>.<alias>.ALL.oifits`, the date being the UT DATE-OBS of
the first file. OI_ARRAY, OI_TARGET (target name set to the alias) and OI_WAVELENGTH come
from the first file; OI_VIS, OI_VIS2, OI_T3 and OI_FLUX rows are concatenated in file
order. A telescope position (OI_ARRAY STAXYZ) differing by more than 1 cm from the first
file is reported.

**Time.** OIFITS 2 requires the TIME column to be zero; MJD (the mean time of each
measurement, computed per baseline by the reduction pipeline) is used throughout.
Where a step needs seconds since 0h UT, it is computed from MJD and DATE-OBS. The
reduction pipeline gives rows without valid data MJD = `MJD-OBS` (file start) and
INT_TIME = NaN.

**Fluxes.** The per-telescope OI_FLUX table (`CALSTAT='U'`) is kept in the L1 file. Later
steps use a per-file summary: the median MJD and each telescope's median flux over the
channels (IDL `MEDIAN` convention: NaNs ignored, upper middle value for even counts).

**Delay lines (`NS_MI_AIRPATH`).** One row per telescope per input file: TARGET_ID, MJD,
INT_TIME = 0, STA_INDEX, CART_POS [m]. The cart positions are a snapshot from the file
header (CHARA `CARTPOS` keywords) at the file start `MJD-OBS`. Used later for differential
air paths in VIS calibration. Header values may be off by up to ~20 cm.

## Departures from IDL

- Output is OIFITS 2 only, so target names are not limited to 16 characters
  (IDL enforces the OIFITS 1 limit).
- Output directory is `MIFRINGES_PYCAL/` (IDL: `MIRCX_IDL/`).
- Alias table is JSON (`aliases.json`) instead of `mircx_aliasfile.txt`.
- Optional robust alias resolution with position, ambiguity and neighbour warnings.
- Files are merged per canonical star, not per header name (IDL could overwrite an L1 file
  when one star had two header names).
- Several instrument setups in one night are split and calibrated separately (IDL stopped).
- L1 files are OIFITS 2 with TIME = 0 and include OI_FLUX and `NS_MI_AIRPATH` (IDL wrote
  separate `MIRCX_OIFLUX*` and `MIRCX_AIRPATHS` FITS files). Airpath times are `MJD-OBS`
  for every file (IDL mixed start and mid-file times).
