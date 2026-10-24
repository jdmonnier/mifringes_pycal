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
3. Data cleaning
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

## 3. Data cleaning

*IDL: `deepclean_oifits.pro`, `oidata_robust_smooth.pro`, `mircx_gdt.pro`,
`purge_oiwavelength.pro` (`mircx_cal.script` lines 388–449).*

The reduction pipeline already removes most bad data; this step catches what remains.
It works per star, on whole rows (one baseline or triangle in one file); single spectral
channels are never removed by these tests, to avoid a checkerboard of flags.

**Running reference.** Each test compares a row with a Gaussian-weighted running median
over time (FWHM 20 min; 5 min for fluxes), so slow changes during the night are followed.
For phases the comparison is circular (−179° and +179° are neighbours).

**Tests, in order:**
1. **Flux dropouts.** Each telescope on its own, in log flux, within blocks of files
   separated by gaps longer than twice the usual file spacing (so level changes between
   blocks, e.g. clouds, are allowed). A file is a dropout if its flux lies more than 5×
   that telescope's file-to-file scatter below its running median. All baselines and
   triangles using that telescope in that file are removed: on Shepard their V² sits a
   median 0.8 error bars low, so dropouts bias V², they do not only add noise.
2. **Fringe-tracking loss.** The group delay of each OI_VIS row (FFT across channels)
   is compared with its running median (4.5σ). A failure also removes the V² row.
3. **Broken error bars.** A row is removed only if its error is more than 3× the local
   median error. Larger errors are information, not defects: a 2× error simply gives
   the point 4× less weight. A T3AMP error outlier invalidates only T3AMP (set to NaN,
   as OIFITS 2 allows); the closure phase is kept.
4. **Jumps in value** (V², VISAMP, VISPHI, T3AMP, T3PHI): a row is an outlier if it is
   more than 5 × √(error² + scatter²) from its running median, where scatter is the robust
   local scatter. A T3AMP outlier invalidates only T3AMP.
5. Closure phases are not removed because a baseline's V² or VIS failed: they are robust
   to baseline-based errors.

Row summaries use unflagged channels only (median; circular mean for phases).

**Result on 2023Jul26 (Shepard).** Rows removed, excluding rows the pipeline left empty:
V² 11.1% (IDL 27.0%), closure phases 11.2% (IDL 22.6%). All but 1–2% are flux dropouts.

**IDL behaviour (`--legacy-quirks`).** Two-sided 3σ tests on per-row medians over all
channels; error tests on relative errors with row-count windows; the real and imaginary
parts of the bispectrum instead of T3AMP and T3PHI (wrap-free, but mixes amplitude and
phase problems); any OI_VIS failure also removes the V² row; rows are deleted; the first
and last spectral channel are always removed.

## Departures from IDL

- Output is OIFITS 2 only, so target names are not limited to 16 characters
  (IDL enforces the OIFITS 1 limit).
- Output directory is `MIFRINGES_PYCAL/` (IDL: `MIRCX_IDL/`).
- Alias table is JSON (`aliases.json`) instead of `mircx_aliasfile.txt`.
- Optional robust alias resolution with position, ambiguity and neighbour warnings.
- Data cleaning redesigned (section 3); the IDL algorithm is kept as `--legacy-quirks`.
- Files are merged per canonical star, not per header name (IDL could overwrite an L1 file
  when one star had two header names).
- Several instrument setups in one night are split and calibrated separately (IDL stopped).
- L1 files are OIFITS 2 with TIME = 0 and include OI_FLUX and `NS_MI_AIRPATH` (IDL wrote
  separate `MIRCX_OIFLUX*` and `MIRCX_AIRPATHS` FITS files). Airpath times are `MJD-OBS`
  for every file (IDL mixed start and mid-file times).
