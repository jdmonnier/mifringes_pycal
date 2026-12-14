# mircx_pycal — Methods

How `mircx_pycal` calibrates MIRC-X/MYSTIC OIFITS data: squared visibilities (V2)
and closure phases/amplitudes (T3). The method follows the IDL pipeline
`mircx_cal.script` (J. Monnier and collaborators, 2012 onward). Each section names
the IDL routines it reproduces. Where Python deliberately differs from IDL, the
difference is listed under *Departures from IDL*; the IDL behaviour stays available
with `--legacy-quirks` (until the port is validated end to end).

Status: written section by section as the port proceeds. Sections marked
*(pending)* are not yet ported; items marked *(planned)* are agreed but not yet coded.

## Overview

1. Input discovery and target identification
2. Instrument setups and merging per star
3. Data cleaning
4. Assembling the night's data set
5. Target and calibrator selection; calibrator diameters
6. Calibrator visibility models
7. Transfer function
8. Block averaging
9. Calibration of SPLIT and AVG products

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
   lines of `identifier,alias`; Python: `mifringes_aliases.json`, see below). A unique match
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

**Alias database.** `mifringes_aliases.json` lists each canonical star with every name known to
map to it. Internal light sources (`STS`, `STS E` with the etalon) are marked
`internal`. It was converted from `mircx_aliasfile.txt` (2026-10-24): duplicate
lines and a header row were dropped, names trimmed, and two inconsistencies merged
(`HR 452` into `HD 9712`; `HD_30739` into `HD 30739`; `STS-E` into `STS E`); the
`junktest` entry was removed.

**Robust resolution (default; `--legacy-quirks` uses the IDL lookup above).** More
tolerant of SIMBAD changes and observer typos:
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
one L1 file `<INSTR>_L1.<YYYYMonDD>.<alias>.ALL.oifits` (INSTR = `MIRCX`, `MYSTIC`, …;
IDL always wrote `MIRCX_L1`), the date being the UT DATE-OBS of the first file. OI_ARRAY, OI_TARGET (target name set to the alias) and OI_WAVELENGTH come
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

**Philosophy.** Keep all good data, not only the excellent. Data are removed only when
their *values* are wrong; a larger error bar is information, not a defect, and already
down-weights the point.

**Tests, in order:**
1. **Flux dropouts.** Each telescope on its own, in log flux, within blocks of files
   separated by gaps longer than twice the usual file spacing (so level changes between
   blocks, e.g. clouds, are allowed). A file is a dropout if its flux lies more than 5×
   that telescope's file-to-file scatter below its running median. On Shepard, data from
   dropout files are biased in amplitude but not in closure phase (residuals in units of
   their errors: V² −0.8, T3AMP +4.1, closure phase −0.07). So a dropout removes the V²
   and VIS rows using that telescope, but in OI_T3 only T3AMP is invalidated (set to NaN,
   as OIFITS 2 allows) and the closure phase is kept.
2. **No group-delay test.** Fringe-tracking quality is handled by the reduction pipeline.
   (IDL's test, `mircx_gdt`, is kept only in the legacy path: the header's tracking
   information describes the main instrument, while another instrument may be tracking.)
3. **Outliers in value** (V², VISAMP, VISPHI, T3AMP, T3PHI): a row is an outlier if it is
   more than 5 × max(error, local scatter) from its running median. The local scatter
   already contains the measurement noise, so the two are not added; the error acts as a
   floor where few rows are available. Each test iterates: the reference is recomputed
   without the rows already failed (at most 3 passes). A T3AMP outlier invalidates only T3AMP.
4. **Large errors.** Keep all good data, not only the excellent: an error removes a row
   only when it is both above a usefulness floor (0.1 for V², VISAMP, T3AMP; 20° for
   phases) and more than 3× the local median. A T3AMP error failure invalidates only
   T3AMP. Each cut is also printed as a `## WARNING` line. Invalid errors (NaN, ≤ 0) make
   the quantity invalid.
4b. **Lost fringes in closure phases.** A record whose closure phases scatter across the
   channels (circular standard deviation, at least 4 channels) by more than 40° and more
   than 3× its neighbours in time is removed. When the fringes are lost the pipeline's
   errors are noise themselves (W Ser 2023Jul26: 0.9° beside 70° in one record), so
   neither the error test nor the value test can be relied on. A phase slope or structure
   common to the neighbouring records does not trigger it.
5. Closure phases are not removed because a baseline's V² or VIS failed: they are robust
   to baseline-based errors.

Row summaries use unflagged channels only: median for values, circular mean for phases,
mean for errors (a median would hide a row's large errors behind its small ones).

**Spectral channels.** No channel is removed by default (IDL always deleted the first
and last). *(Planned)* channels whose flux is below 0.3 of the median channel are
flagged per star.

**Input validity, per quantity (built 2026-10-27).** Before the tests, every input point
is judged quantity by quantity and channel by channel: VISAMP, VISPHI, T3AMP, T3PHI and
V² are invalid where the value or its error is not finite or the error is ≤ 0. One
quantity of a pair invalid (VISAMP or VISPHI; T3AMP) is set to NaN with its error and
the point stays unflagged for the other; both invalid, or V², or T3PHI (the closure
phase is the record), flag the point. IDL flagged the whole point on any NaN (closure
phases only when T3PHIERR > 10⁻⁵ and T3AMPERR > 0) and never looked at zero errors. The
log reports the counts per star and quantity.

**Output.** *(Planned)* nothing is deleted: removed rows are flagged, invalidated
quantities set to NaN, and every change recorded with its reason in a table
`NS_MI_CLEANLOG` inside the L1 file, with per-test totals in the header and a night
summary `deepclean_summary.csv`. The `## WARNING` report of suspected pipeline problems
is also planned.

**Result on 2023Jul26 (Shepard).** Rows removed, excluding rows the pipeline left empty:
V² 9.3% (IDL 27.0%), almost all flux dropouts; closure phases 0.0% (IDL 22.6%), with
T3AMP invalidated on 10.2% of rows.

**IDL behaviour (`--legacy-quirks`).** Two-sided 3σ tests on per-row medians over all
channels; error tests on relative errors with row-count windows; the real and imaginary
parts of the bispectrum instead of T3AMP and T3PHI (wrap-free, but mixes amplitude and
phase problems); any OI_VIS failure also removes the V² row; rows are deleted; the first
and last spectral channel are always removed.

## 4. Assembling the night's data set

*IDL: `mircx_cal.script` lines 449–556; `extract_vis2data_fast.pro`,
`extract_t3data_fast.pro`, `extract_visdata_fast.pro`, `ri2at.pro`, `chara_hor.pro`.*

The cleaned data of all stars of a setup are combined into flat tables with one record
per measurement and spectral channel (V², closure phase/T3 amplitude, VIS), sorted by
time. Each record carries the target, its catalog position, MJD, seconds since 0h UT,
integration time, wavelength and bandwidth, (u, v) in metres and in units of the
wavelength, projected baseline length and position angle (east of north), the data,
errors and flag. Cleaned data stay in the tables, flagged.

Telescope altitude, azimuth and hour angle are computed for each record at the CHARA
position (apparent place, no refraction); they are only used to measure sky distances
when weighting calibrators, so arcminute precision is ample (IDL's Astrolib `eq2hor`
includes refraction; the two agree to 0.03° on Shepard).

**Instrument.** For MIRC-X/MYSTIC the header keyword `BEAMCOMB` (`MIRC` or `MYSTIC`)
identifies the combiner (`INSTRUME` reads `MIRCX` for both), cross-checked with the
band; this sets the file prefixes (`MIRCX_L1/L2.` or `MYSTIC_L1/L2.`). Header
conventions differ between instruments and are handled per instrument.

## 5. Targets, calibrators and calibrator models

*IDL: `mircx_cal.script` lines 557–783; `searchcalinfo.pro`, `readcalinfo.pro`.*

**Catalogue information.** For each star (except internal sources) the pipeline looks
up, by position within 5″ and with a local cache:
- **JSDC v2** (Chelli et al. 2016; Bourges et al. 2017; VizieR II/346): uniform-disk (UD)
  diameters per band (`UDDH`, `UDDK`, …), the limb-darkened diameter and its error, the
  spectral type, and the JMMC calibrator flag `CalFlag` (0 = no known problem);
- **Mérand et al. 2005** (A&A 433, 1155): precise UD diameters per band for 948 bright
  stars (a copy is bundled with the package);
- **Kervella et al. 2021** (A&A 657, A7): a binarity indicator from the proper-motion
  anomaly (`snrPMaH2EG3b`);
- the **SIMBAD object type**.

**Pre-filled guess.** A star is proposed as calibrator if it is in the user's calibrator
database, or if JSDC lists it with `CalFlag = 0`, Kervella's indicator is ≤ 3 and SIMBAD
does not classify it as variable, binary or emission-line. Internal sources are neither
targets nor calibrators. The guess is shown in a checklist to accept or edit (the
default); `--auto` accepts it, `--calibrators`/`--targets` override it. All stars,
calibrators included, are calibrated as targets; each calibrator is calibrated by the
*other* calibrators to check the assumed diameters *(planned, with the calibration steps)*.

**Calibrator models.** The calibrator database (`mifringes_calibrators.json`, JSON) holds any number of entries per
star, each for one band, with a model (`ud`; *planned:* `ellipse`, `binary`, …), its
parameters and errors, a source and a reference. The entry used is chosen by source —
user > CHARA catalogue (future) > Mérand > JSDC — then newest, for the band of the data
(H for MIRC-X, K for MYSTIC). Error of a JSDC UD diameter: the UD diameter times the
fractional error of the limb-darkened diameter. The database ships with the diameters of
the IDL calibrator file (H band): hand-derived values as `user` entries, catalogue
look-ups kept for the record only. Every entry carries free-text notes on how it was
derived, an author, and a status (published, internal, caution); a star can hold entries
from several people, and one marked caution is not proposed as a calibrator.

**Shared databases** *(planned)*. The alias and calibrator databases will live in a public
GitHub data repository, read by the pipeline over HTTPS with a local cache; the version
(commit) used is recorded in every output, changes are made through reviewed pull
requests, and releases are archived on Zenodo with a DOI. Precedence: the user's local
file, then the shared file, then the copy shipped with the package.

**Results.** 2023Jul26: the guess selects HD 189462, HD 199693, HD 225172, SAO 52164,
as used in the IDL reduction. MYSTIC 2022Aug21: HD 236430, HD 333533, TIC 216880966,
sao 11438, sao 68616; the IDL calibrator file additionally made the Cepheid DL Cas
(`CalFlag = 4`) and sao 11350 (Kervella indicator 10.3) calibrators.

**IDL behaviour (`--legacy-quirks`).** Diameters from `mircx_calibrators.txt` (H-band UD,
one per star, also for K-band data); catalogue lookups by name within 1′.

## 6. Calibrator visibility models

*IDL: `mircx_calibmodels.pro`, `uv_uniform_ellipse.pro`, `uniform_ellipse_*data.pro`.*

Each calibrator's expected V², closure phase and T3 amplitude are computed from its model
(so far a uniform disk) at the (u, v) of every measurement. The model uncertainty is the
standard deviation over 100 draws of the model parameters within their errors (draw 0 is
the nominal model); for closure phases, of the angular differences from the nominal value.

## 7. Transfer function

*IDL: `mircx_transferfunction.pro` with `mircx_calc_syserr`, `mircx_v2_calchunkavg`,
`mircx_t3_calchunkavg`, `mircxblocksplitter`, `caltables_vis2_v2(_fast)`,
`caltables_t3_v2(_fast)`, `mircx_smartgroups`, `mircx_complex_avg`.*

Done separately for each baseline (V²) or triangle (closure phase, T3 amplitude) and each
spectral channel.

1. **Systematic error per calibrator:** the extra error (searched on a grid of 0–200% of
   the weighted mean, interpolated) that brings that calibrator's measured/model values to
   a reduced χ² of 1.
2. **Calibrator chunks:** each calibrator visit (new visit after a 20-minute gap or a change
   of star) is split into at most three pieces, each averaged with error weights (complex
   averaging with Monte-Carlo errors for T3).
3. **Transfer function at each measurement:** a weighted mean of the chunks' measured/model
   values (complex for T3). Weights: Gaussian in time (scale 2 h for V², 3 h for T3),
   Gaussian in angular distance on the sky computed from altitude/azimuth (20°, 30°), and
   1/error² (error floors 0.025 in V², 0.05 in T3 amplitude); no weight below e⁻⁹.
4. **Uncertainty:** bootstrap over the calibrator chunks (20 draws), each draw also
   perturbing the values by their measurement, model and systematic errors.
5. **Stars that are both target and calibrator** are recalibrated without themselves
   (leave-one-out), with doubled scales; with no other calibrator their errors are set to
   zero (marking them unusable).
6. Points of a baseline/triangle and channel without any calibrator are flagged.

**Computation per cell (default path).** Each (quantity, baseline or triangle, channel)
is computed on its own, from its own records and a random generator seeded from the
night's seed and the cell's name, so recomputing one cell after an edit (a flagged
calibrator point, a changed diameter or scale) gives exactly what a full run gives. The
night's seed is printed in the log (`--seed` repeats a run). The bootstrap covers all the
target points of a cell at once. A T3 record whose amplitude is invalid (NaN T3AMP, e.g.
from the flux-dropout test) keeps its closure phase: it counts for the phase and is left
out of the amplitude, which is NaN only where no calibrator amplitude is left.

*IDL behaviour (`--legacy-quirks`, reproduced exactly):* targets evaluated in groups of
up to 15 minutes, each with its own draws; one diameter
draw shared by all calibrators; a record with a non-finite T3 amplitude flagged; closure phases weighted also by T3-amplitude errors; when
the median closure-phase error exceeds 10°, scales switch to 10 h / 90° for all later
triangles and channels; T3 systematic computed on raw T3 amplitudes; the χ² search uses
unfloored errors.

**Calibrator diameters as a correlated error (default path).** A wrong calibrator
diameter shifts every point that calibrator helps calibrate, in the same direction. So the
default path leaves the diameter out of the bootstrap (which gives the random part) and
works it out directly. Suppose calibrator c's diameter is off by one standard deviation.
Each of its points then has value/model off by its fractional model error p_k (the
Monte-Carlo spread of its model). The transfer function T at a target point moves by
the weighted sum of those shifts:

  f_c = Σ_{k∈c} w_k v_k p_k (1 − 2(v_k − T)/v_k) / (Σ_k w_k · T)    (V²)

The bracket accounts for the weights moving with the values, since errors scale with v
above the 0.025 floor. For T3 amplitudes each term is projected on the mean phase,
cos(φ_k − φ̄), because the transfer function is a complex mean. Uniform-disk closure-phase
models carry no diameter error. Each calibrator is independent; each calibrated point
gets components s_c = |value| f_c.

*Checked:* shifting one calibrator's diameter and rerunning the transfer function moves
it as predicted, to within the ~7% noise of the 100-draw Monte-Carlo model errors.
Indirect effects (systematics and model errors recomputed with the new diameter) are
second order and left out.

*(Still planned for the default path, see decisions.md: a larger bootstrap, analytic
model errors, automatic per-night scale tuning.)*

## 8. Block averaging groups

*IDL: `mircx_blockavg.pro`, `mircx_smartgroups.pro`.*

For each target and baseline (or triangle), the times of good measurements are grouped
into blocks spanning at most the averaging time (each file counted with its integration
time); blocks much smaller than the typical block are rebalanced with their neighbour.

## 9. Calibrated products

*IDL: `mircx_cal.script` lines 1068–1544.*

**SPLIT** (one row per measurement): V² = V²/transfer function, closure phase = closure
phase − transfer phase, T3 amplitude = T3 amplitude/transfer amplitude; errors combine
the measurement and transfer-function fractional errors (phases: in quadrature). Points
that are flagged, or that had no usable calibrator, are set to NaN and flagged; rows with
no good channel are dropped. OI_VIS is copied uncalibrated.

**AVG** (one row per block): V² is the error-weighted mean of the calibrated values
(errors floored at their median for more than two points, inflated by √χ² when χ² > 1.25);
closure phases and T3 amplitudes are averaged as complex numbers with Monte-Carlo errors.
In the default path the closure-phase average is robust (not IDL): unit phasors weighted
by 1/error², errors floored at the block's median, and with four or more points those
further than 4 × max(error, block scatter) from the median phasor are left out; the
amplitude is the modulus of the mean complex number over the points kept.
The transfer function's mean fractional error is then added in quadrature without
averaging it down (it varies slowly, so it is shared by the block's points). Coordinates
and time are block means; the integration time spans the block. OI_VIS rows are copied
unaveraged (IDL).

**Calibrator-diameter errors (default path).** In IDL the transfer-function error
includes the diameters. In the default path it is the random part only, and the diameter
components s_c (section 7) are carried separately:
- SPLIT: s_c is computed per point.
- AVG: s_c is the block mean of f_c times |average|. These are systematic, so they are not
  averaged down.

Each error column is then √(random² + Σ_c s_c²). The correlations they cause go into the
files:
- `OI_CORR` (OIFITS 2; AVG files only): one correlation matrix over all VIS2DATA, then all
  T3AMP values, with ρ_ij = Σ_c s_ic s_jc / (σ_i σ_j). Pairs with |ρ| ≥ 10⁻⁴ are kept,
  matrices above 5 million pairs are skipped, and `CORRINDX_*` columns and `CORRNAME = DIAM`
  link the data tables to it.
- `NS_MI_DIAMERR` (SPLIT and AVG): the components s_c themselves, one row per data row
  and calibrator. The full covariance Σ_c s_c s_cᵀ can be rebuilt from it at any size.
  SPLIT files are too large for `OI_CORR`: about 6 million pairs per star on the
  2023Jul26 night. `--split-corr` writes it anyway.

The covariance is low-rank plus diagonal, so χ² with the full covariance is computed with
the Woodbury identity (`covariance.chi2`), in O(N·k²) for N data and k calibrators:

  C⁻¹ = D⁻¹ − D⁻¹S(I + SᵀD⁻¹S)⁻¹SᵀD⁻¹

This is equivalent to fitting each calibrator's diameter offset with a unit Gaussian
prior.

On 2023Jul26 the diameter part is up to ~70% of the variance for stars calibrated mainly
by the large, poorly known HD 199693 (0.87 ± 0.056 mas). Including the correlations
moves a uniform-disk fit to W Ser from 0.425 to 0.510 mas. The fit is poor in both cases.

**Cleaning log.** Hand decisions are overrides on top of the automatic flags. Each one
acts on one point (record × channel), either on the whole record (`FLAG`) or on one
quantity, which becomes NaN with its error (T3AMP, VISAMP, VISPHI). The effective state
is:
- KEEP wins over every automatic layer, input flags included;
- otherwise a manual BAD;
- otherwise the automatic layers.

A V2 flag also invalidates VISAMP on that baseline and T3AMP on every triangle containing
it, at the same time and channel ("linked"); phases are never touched. `--decisions`
applies the decisions to each star's cleaned tables before the night is assembled
(section 4), so the transfer function and the products see them. Each SPLIT and AVG file
has `NS_MI_CLEANLOG`: one row per decision for that star (DATATYPE, MJD, STA_INDEX,
EFF_WAVE, LAYER, ACTION, REASON, SCOPE, UTC, USER, PARENT for linked rows), and header
counts NINPUT, NAUTOCL, NAUTONAN, NAUTOPL (points flagged or invalidated by the input
files, the automatic cleaning and the transfer function), NMANUAL, NLINKED and NKEEPIN
(decisions, KEEPs of input flags).

**Calibrator summary.** For each target, a `CALINFO` text file and an `NS_MI_CALINFO`
table in its SPLIT and AVG files list every calibrator. Columns:
- sky distance: the angle between the medians of the target's and the calibrator's
  altitude/azimuth (as IDL);
- time separation: between the two stars' median times *(added)*;
- diameter model, diameter and error, and reference;
- typical weight *(added)*: how much the calibrator counted in this target's transfer
  function. At each target point, the share of the total weight (time × sky ×
  1/error²) carried by that calibrator's points is computed; the column is the mean of
  that share over the target's points, separately for V² and T3.

A star that is both target and calibrator gets 0 for itself (leave-one-out).

## 10. VIS calibration *(built 2026-10-27; design in `docs/gui_plan.md` §8.6)*

*Not in IDL: `mircx_cvis_transferfunction.pro` is skipped by the script (`goto, skipcvis`).*

**Amplitudes (default path, built).** VISAMP is calibrated exactly like V² (section 7),
baseline by baseline and channel by channel, with the calibrator model |V| = √(V² model)
from the same diameter draws, the same time and sky scales, and error floors halved
(0.0125 on the transfer function, 0.005 on the systematic search), since the fractional
error of an amplitude is half that of V². The calibrated amplitude's error combines the
measurement, transfer-function and calibrator-diameter terms as for V²; the diameter
components go to `NS_MI_DIAMERR` and `OI_CORR` with the V² and T3 ones. An amplitude
that cannot be calibrated (invalid input, no calibrator) is NaN. In the AVG products the
amplitudes are averaged like V² within the V² blocks.

**Air refractivity (`airindex.py`, built).** Source: Colavita, Swain, Akeson, Koresko &
Hill 2004, PASP 116, 876 (`docs/references/Colavita2004_PASP116_876.pdf`). The infrared
water-vapour refractivity has no closed form; the paper tabulates it (Table 1, a HITRAN
line-by-line sum averaged over 10 nm, 1.16–13.5 µm with gaps at the absorption bands)
and gives the scaling with density (eqs. 3–4). At fixed total pressure P (mbar),
temperature T (K) and water-vapour density Q (g m⁻³):

    N(λ) = n − 1 = N_d(λ)·(P/1013.25)·(293.16/T) + N_Q(λ)·Q/3,

with N_d, N_Q the Table 1 columns (dry air at 1013.25 mbar, 293.16 K, 450 ppm CO₂;
water vapour displacing air for Q = 3 g m⁻³), interpolated by a cubic spline in
wavenumber within each band. The table has no entries between 1.75 and 2.00 µm (the
1.9 µm water band), so a channel just outside a band, up to 0.05 µm, takes that band's
spline continued past its edge: MYSTIC K starts at 1.998 µm in most modes and at
1.970 µm with the R≈981 grism. Channels further into a gap are refused. Q comes from the relative humidity through Buck's
saturation pressure and Q = 216.6 p_w/T. The phase of a differential air path L is
φ(σ) = 2π σ N L; the group delay (linear in σ) and the offset are removed, and the
curvature remains. Checks against the paper's own numbers (`tests/test_airindex.py`):
dry air agrees with Ciddor (1996) to 2×10⁻⁴ over 1.5–2.4 µm; the Table 4 dispersion
factors (d_T = 0.0024, d_Q = −0.442 at 2.2 µm); the PTI group-minus-phase rate of
0.59–0.76 µm per metre of air for 25–75% humidity; the 60 nm rms K-band curvature for
100 m of air with Q = 3 g m⁻³ (§3.3). In-band line structure (≈10⁻⁹ ripple) is not in
the table and is ignored.

Orders of magnitude at CHARA (820 mbar, 290 K): the curvature after group-delay
removal is ≈0.5° rms per metre of differential air path in H (1.4° at the band edge),
mostly from dry air; humidity changes it by about 0.6% per g m⁻³. Cart differences of
tens of metres give tens of degrees of curvature on the calibrators, with a humidity
signature of a few degrees, so humidity is fittable from the calibrators.

**Air paths and the laboratory air (`instruments.py`).** What depends on the combiner
sits in one instrument profile, chosen from OI_ARRAY.ARRNAME, not in case statements
through the code. CHARA (MIRC-X, MYSTIC): the differential air path of a record is
2 × (cart_B − cart_A) in metres from the header CARTPOS keywords (`NS_MI_AIRPATH`, one
snapshot per file, interpolated in time; the IDL took the nearest file, line 547); the
long pipes and the PoPs are in vacuum. The STS (internal source) bypasses the delay
lines, so its records have equal air paths whatever the carts read. The air that matters
is the laboratory's, nearly constant through a night (JDM): pressure and temperature are
per-night constants (defaults 820 mbar and 290 K, `--air-pressure`, `--air-temp`) and
the water-vapour density Q is the one free air parameter, fitted on the calibrators. For
an unknown array the air term is zero. The sign of the air phase in the pipeline's VISPHI
convention is part of the profile (CHARA: −1; checked on 2023Jul26 below).

**The model (`dispersion.py`).** For one OI_VIS record on baseline (i, j) with
differential air path ΔL, at channel k of wavenumber σ_k (x_k = σ_k − σ₀), in degrees:

    φ_k = s (ΔL + L₀(tel_j) − L₀(tel_i)) D_k + s ΔL Q V_k
          + Σ_j (f_j(tel_j) − f_j(tel_i)) F_jk + a + b x_k

D_k and V_k are the curvature of 2π σ N(σ) L per metre of air, dry part at (P, T) and
water-vapour part per g m⁻³, after removing their value and slope on the channel grid;
ΔL = ΔL_lab + ΔL_atm: the delay-line air (2 × the cart difference, `NS_MI_AIRPATH`
interpolated in time) plus the atmospheric column (h_i − h_j)/sin(alt), h the station
heights (the z of `OI_ARRAY.STAXYZ`: W1 10.8 m and E1 5.9 m below S1) and alt the star's
altitude. The light to the lower telescope crosses a deeper column of ground air; the
delay lines compensate that extra optical path with laboratory air, and both airs are
taken to disperse alike (same P, T and Q, constant over the night; the term is at most
11 m × sec z against up to 90 m of cart air, so a few per cent of outdoor density
change is a few tenths of a metre). Internal-source rows have ΔL = 0.
L₀(tel) is a fixed air path per telescope (metres, one reference) between the sky beam
and the STS beam in the laboratory, fitted on the calibrators when the fibre term comes
from the STS (its water-vapour part is neglected; without STS the fibre polynomial
absorbs it); F_jk is x^j (j = 2, 3; fewer with fewer than 4 channels) orthogonalised to
{1, x}; f_j(tel) is the fibre dispersion term of each telescope's beam (one telescope is
the reference, f = 0; a baseline sees only the difference); a and b are the record's
offset and residual group delay (τ = b/360 µm). Everything is linear in the parameters;
the fit is a Gauss–Newton on angle differences (the circular least squares of
`mpfit_dphase_wavenumber.pro`), weights 1/VISPHIERR² (floor 0.2°), with a and b of every
record eliminated analytically, so a night of thousands of records with Q, 5 air paths
and 10 fibre coefficients solves in a fraction of a second. The law fit is robust: a
record's weight falls as (2 s/rms)² once its residual rms exceeds twice the median s
over records, and is zero beyond 6 s (such records, typically poorly tracked fringes with
tens of degrees of structure, stay in the data but not in the law).

**Order of operations (JDM).** (1) The fibre polynomial is fitted on the STS records
(ΔL = 0, so they carry the fibre term alone), when the night has them for every
telescope; otherwise on the calibrators together with Q. (2) Q and the fixed air paths
L₀ are fitted on the calibrators (uniform disks: model phase 0) with the fibre term
fixed. A calibrator-only fit of the fibre polynomial is always made beside, and the PDF
compares it with the STS fibre term plus the fixed air paths (the whole sky-beam term).
(3) The law is removed from every star with the star's own ΔL. (4) Then, per record,
only the offset and the residual group delay are fitted and removed (`NS_MI_GDT`: ΔL, τ
and its error, offset and its error, χ², channels used, method); stars named in
`--no-gd-cleanup` (binaries, whose photocentre shift is a slope) keep their slope and
lose the offset only. A calibrator record whose residual exceeds its errors has its
VISPHIERR inflated by √(χ²/dof), as the block averages do, so it weighs less in the
transfer phase; targets keep their errors (their residual may be signal).
A target never gets a free curvature term, so 2nd-order and higher structure that
survives in a target's phase was never fitted out. (5) What remains on the calibrators,
the transfer phase, goes through the cell engine like T3PHI ("vphi" cells with unit
amplitude, the T3 scales and the 10 h/90° fallback) and is subtracted from the targets
in SPLIT, errors in quadrature; AVG averages the calibrated phases circularly in the V²
blocks with the mean transfer-phase error added in quadrature, as for T3PHI. Every removed
quantity is recorded: the law in the header (`NS_MIDSP` version, `NS_MIP`, `NS_MIT`,
`NS_MIQ`/`NS_MIQER`, `NS_MISG0`, `NS_MIFSR` STS/CALS/NONE, `NS_MIFOR`, `NS_MIATM`
HEIGHT/NONE, `NS_MF<tel>_<j>` coefficients, `NS_ML0_<tel>` fixed air paths, `NS_MIGDT`
mean |τ| of the target) and the per-record part in `NS_MI_GDT` (AIRPATH and AIRATM),
so a reader rebuilds the raw phases. The errors of the law and of the per-record cleanup
are not propagated into VISPHIERR (follow-up: analytic model errors).

**Validation (`DISPERSION.<night>.pdf`, written with the products).** Page 1: the law,
the air check (the measured curvature per metre of air path on the calibrator records
used, beside the model's), the fixed air paths, per baseline the rms of the calibrator
and STS phases after the group delay, after the air term and after the fibre term, χ²;
the fibre terms per station from the STS and from the calibrators. Then per baseline:
the x² coefficient of a polynomial fitted to each calibrator record (JDM's proxy for the
air delay; records left out of the law in grey) against ΔL with the law and the rms
about it; the residual phases against wavelength after the full model (mean ± rms per
channel); the group delay removed against time for every star; and the sky-beam term
per station over the band (STS fibre, plus fixed air path, against the calibrators'
own polynomial).

**Result on 2023Jul26 (Shepard, MIRC-X H, 8 channels, 10 STS files).** The measured
curvature per metre of air path on the calibrator records used is −838 ± 2 deg/µm⁻²
against −828 from the dry-air table at 820 mbar, 290 K: the size agrees to 1%, and the
sign (opposite to 2π σ N ΔL with ΔL = 2 (cart_B − cart_A)) fixes the profile's phase
sign. Without the fixed air paths the calibrator visits sat off the law by up to ±20° at
the band edge on some baselines, and the misfits decomposed per telescope (rms 11.8° to
2.0°). Fitted per visit, those air paths then changed with the star: W1 +17.9, E1 +9.8,
E2 +4.8 m for HD 189462 at 35° altitude against +9.0, +6.4, +2.5 m for the stars near
the zenith, every difference carrying the dry-air spectral shape (misfit ≤ 0.4°) and
equal to −h_tel × Δ(sec z) for the five telescopes: that is the atmospheric column term
above, which has no free parameter. With it the per-visit air paths of the stars at sec z
1.0–1.7 agree to ~1 m and the night's L₀ are −2.7, +0.2, −0.4, −2.0, −1.6 m (S2, E1, E2,
W1, W2 vs S1; errors 0.1 m), Q = 1.13 ± 0.10 g m⁻³ (about 8% relative humidity at
17 °C). The law uses 1043 of 1059 calibrator records (the four database calibrators);
after the fibre term their phases have 0.8–2.4° rms per baseline (STS 1.1°). What is
left, from the residual dissection of 2026-10-27 (every calibrator-like star, 1952
records): rms 1.8° over the records used against a median VISPHIERR of 0.8°, i.e. about
twice the pipeline error, uniformly over the channels on the STS and worst at the band
edges and at 1.57 µm on sky; a per-telescope curvature wandering by 1–3° at the band
edge on a timescale of minutes (lag-1 correlation 0.5 between files 36 s apart), larger
on the fainter stars and not of the water-vapour shape; a static +1.2° step at the
1.57 µm channel common to all sky baselines (absent on the STS, 40% correlated with the
group delay, i.e. a 1–2 nm wavelength-table effect), which the transfer phase removes;
and SAO 52164 (H = 6.3) sitting 1–3 m of air off the other stars at the same airmass.
HD 166126 (H = 6.1, τ₀ 5–12 ms in the headers) has 25–75° of structure per record and
is left out of the law. Calibrated target phases (HD 198288): channel means within
±0.3°, rms 1.9° per point against a median error of 0.8°.

**Result on 2022Aug21 (MYSTIC K, 10 channels, 36 STS files).** Q = 4.80 ± 0.03 g m⁻³,
fixed air paths −13.1, −13.5, −12.7, −4.3, −6.1 m (S2, E1, E2, W1, W2 vs S1; a different
beam train from MIRC-X), 986 of 1036 calibrator records used, air check −368 ± 2 against
−357 deg/µm⁻² per metre. The calibrators all sit at sec z 1.02–1.18, so the atmospheric
term has no lever arm there (≤ 1.6 m on W1) and the visits still sit 2–5 m apart per
telescope (E1 −7.8 to −12.1 m across four visits, four PoP configurations; not ordered by
airmass): open. Calibrated target phases (DL Cas, SU Cyg, two calibrators as targets)
scatter 1.6–2.3° per point against errors of 1.1–1.8°, channel means within 0.2–1.2°,
1–2 µm of group delay removed per record.

**Known K-band limit: water-vapour seeing (planned).** After the law, MYSTIC K phases keep a
per-telescope curvature that wanders on 5-10 min timescales; its difference between telescopes
grows with their separation as a Kolmogorov structure function (index 0.6-0.9 on three nights) and
it is absent in H, i.e. differential atmospheric water vapour over the array (25-40 g/m^2 rms at
300 m). It cancels in closure phases, cannot be removed with calibrators, and is a floor of a few
degrees at the K band edge per record; a per-record per-telescope vapour-column self-calibration
(5 parameters per file, vapour spectral shape) removes about a third of the residual variance at
the cost of the object's telescope-based chromatic phase projection. Offered as an explicit option
*(planned)*; otherwise the K phase errors are inflated to the calibrator scatter *(planned)*.

## Validation

Each step is compared with the IDL pipeline run on the same data (`idl_oracle/`), with
`--legacy-quirks`, on two nights: MIRC-X 2023Jul26 (H band, 8 channels, 180 files)
and MYSTIC 2022Aug21 (K band, 10 channels, 243 files). For both nights the IDL run
reproduces the stored 2024 products bit for bit; Python matches the IDL to the
tolerances in `docs/decisions.md` (sections 1–4: exactly, except single-precision
baseline lengths and the refraction-free altitude, see section 4). For the Monte-Carlo
steps (sections 6–7) the IDL run reads its random numbers from a shared file, so the
Python reproduces the same draws: transfer functions and their bootstrap errors agree to
10⁻⁵ (closure phases to 10⁻⁵ degree), and every calibrated SPLIT and AVG file agrees
with IDL's (AVG closure phases to 10⁻⁴ degree, single-precision averaging).

Against the stored 2024 products (made with older IDL code and interactive choices),
re-running with the 2024 targets, calibrators (from the CALINFO files) and hand flags
(BADFLAG files) gives identical rows; values agree to 0.01–1.5% (median V², MIRC-X) and
0.3–4.5% (MYSTIC), closure phases to 0.05–1.1°. The remaining differences come from IDL
changes since 2024 (e.g. `mircx_calibmodels.pro`, September 2024).

End to end, `pycal --legacy-quirks` run on the raw files of each night (with the
oracle's random draws, `--rng-stream`) writes the same L2 files as IDL: OI_VIS, OI_VIS2,
OI_T3, OI_WAVELENGTH, OI_ARRAY and targets agree for every SPLIT and AVG file. TIME is
zero in our files, as OIFITS 2 requires (IDL fills it); MJD carries the time.

The PDF summaries reproduce IDL's pages (`mircx_reduce_ps.pro`) and its time-block
titles exactly (layout, colours and per-panel y scaling are our own; see
`docs/decisions.md`); the best-fit uniform disk follows the same model and error floors but
uses a different optimiser, so it can differ slightly where χ² is flat (W Ser: 0.32
against IDL's 0.34 mas, Δχ² ≈ 1).

## Departures from IDL

- Output is OIFITS 2 only, so target names are not limited to 16 characters
  (IDL enforces the OIFITS 1 limit).
- Output directory is `MIFRINGES_PYCAL/` (IDL: `MIRCX_IDL/`).
- Alias table is JSON (`mifringes_aliases.json`) instead of `mircx_aliasfile.txt`.
- Robust alias resolution by default, with position, ambiguity and neighbour warnings.
- L1/L2 file names use the instrument (`MYSTIC_L1`, …); IDL named MYSTIC L1 files `MIRCX_L1`.
- Calibrators: catalogue-based guess, JSON database with per-band models and sources,
  lookups by position within 5″ (IDL: text file, H band only, names within 1′).
- Data cleaning redesigned (section 3); the IDL algorithm is kept as `--legacy-quirks`.
- Calibrator-diameter errors are a separate, correlated component (`OI_CORR`,
  `NS_MI_DIAMERR`), independent per calibrator; IDL draws one diameter offset shared by all
  calibrators and folds it into the transfer-function error.
- Files are merged per canonical star, not per header name (IDL could overwrite an L1 file
  when one star had two header names).
- Several instrument setups in one night are split and calibrated separately (IDL stopped).
- L1 files are OIFITS 2 with TIME = 0 and include OI_FLUX and `NS_MI_AIRPATH` (IDL wrote
  separate `MIRCX_OIFLUX*` and `MIRCX_AIRPATHS` FITS files). Airpath times are `MJD-OBS`
  for every file (IDL mixed start and mid-file times).
