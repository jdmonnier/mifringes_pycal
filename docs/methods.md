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
2. Merging per source *(pending)*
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

## Departures from IDL

- Output is OIFITS 2 only, so target names are not limited to 16 characters
  (IDL enforces the OIFITS 1 limit).
- Output directory is `MIFRINGES_PYCAL/` (IDL: `MIRCX_IDL/`).
- Alias table is JSON (`aliases.json`) instead of `mircx_aliasfile.txt`.
- Optional robust alias resolution with position, ambiguity and neighbour warnings.
