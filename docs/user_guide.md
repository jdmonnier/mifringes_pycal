# mircx_pycal — User Guide

How to calibrate a night of MIRC-X/MYSTIC data with `mircx_pycal`. For what the
calibration does and why, see [methods.md](methods.md).

Status: draft, grown as the port proceeds. Commands are placeholders until the
corresponding step is ported.

## What you need

- Python ≥ 3.11 with NumPy, SciPy, Astropy and astroquery (e.g. the `mifringes` conda
  environment), and the package installed: `pip install -e .` in the repository.
- A directory of reduced MIRC-X or MYSTIC OIFITS files (`*_oifits.fits`) for one night.
- The alias database `mifringes_aliases.json` and the calibrator database
  `mifringes_calibrators.json` (both ship with the package; `--alias-db` and
  `--calibrator-db` to use your own). The calibrator database holds the hand-derived
  H-band diameters of the IDL calibrator file; catalogue diameters (Mérand, JSDC) are
  used for other stars and other bands. Each entry has `notes`, `author` and `status`
  fields: write there how a diameter was obtained, especially for unpublished work.
- Internet access for SIMBAD name lookups, or a filled `--simbad-cache` file. pycal asks
  CDS first and the Harvard mirror second, 30 s each; when neither answers it stops with
  `SimbadUnavailable` and tells you to rerun with the cache. Catalogue lookups (VizieR) use
  the same two sites, or a filled `--catalog-cache` file.

## Quick start (automatic mode)

```
pycal /path/to/night/oifits_dir            # or: python -m mircx_pycal.cli ...
```

Automatic mode asks no questions and opens no windows. It runs every step and writes calibrated OIFITS 2 files,
`<INSTR>_L2.<date>.<star>.MIFRINGES_PYCAL.<id>.SPLIT.oifits` and `...AVG<n>m.oifits`, to
`<night>/MIFRINGES_PYCAL/` (or `--out-dir`), each with a PDF summary of the same name
(see *Reading the PDF summaries*). The files hold calibrated V², closure quantities,
visibility amplitudes and differential phases (OI_VIS VISAMP and VISPHI; the phases
through the dispersion model, see *Differential phases*). A third file per target,
`...XFER.oifits`, holds the transfer function at the target's own points (what the
SPLIT values were divided by, or had subtracted), and one `DISPERSION.<date>...pdf` per
night shows the dispersion model on the calibrators. `--legacy-quirks` reproduces the IDL pipeline
exactly instead (no OI_VIS calibration, no XFER files). *(Some planned improvements to
the default calibration are still to come; see the methods.)*

Useful options:

| Option | Effect |
|---|---|
| `-q` | warnings only |
| *(default)* | one line per step and star (files, setups, rows removed by each test, timing) |
| `-v` | details of each test and decision |
| `-vv` | everything, including per-row detail |
| `--log-file run.log` | also write the log (at least `-v` detail) to a file |
| `--simbad-cache cache.json` | keep SIMBAD answers, so re-runs work offline and are repeatable (both paths) |
| `--alias-db mifringes_aliases.json` | use your own alias database |
| `--legacy-quirks` | reproduce the IDL pipeline exactly, known bugs included |
| `--timing-json t.json` | write the time taken by each step |
| `--out-dir DIR` | where to write the calibrated files (default `<night>/MIFRINGES_PYCAL/`) |
| `--seed N` | the night's random seed (Monte-Carlo errors); without it one is drawn and printed in the log, so any run can be repeated |
| `--workers N` | compute the transfer function's cells in N processes (high spectral resolution) |
| `--no-pdf` | skip the PDF summaries (about 5–10 s per file) |
| `--rng-stream N U` | validation only, with `--legacy-quirks`: read the random draws from the IDL oracle's files |
| `--decisions pycal_decisions.json` | apply saved review decisions and settings (see *Review decisions*) |
| `--air-pressure MBAR`, `--air-temp K` | the laboratory air for the dispersion model (defaults from the instrument: CHARA 820 mbar, 290 K); humidity is always fitted |
| `--fibre-source auto\|sts\|cals\|none` | where the fibre dispersion term comes from: the STS when the night has it (auto), the calibrators, or no fibre term |
| `--no-gd-cleanup STAR1,STAR2` | keep the slope of these stars' differential phases (binaries: a photocentre shift is a slope); the offset is still removed |
| `--no-xfer-files` | do not write the XFER files |

Lines starting with `## WARNING` point to suspected problems in the reduction pipeline's
output (e.g. infinite values, rows cut for error bars far larger than usual); they never
stop the run. On the default path a row is cut when its error is above a floor (20° for
phases, 0.1 for amplitudes) and more than 3× typical for its neighbours in time, and a
closure-phase record is cut when its phases are scattered across channels (fringes
lost); the log gives the counts per star and per rule. AVG closure phases are
error-weighted with outlier rejection. See methods.md.

## Step by step

### 1. Choose the night's directory

Point the pipeline at the directory holding the `*_oifits.fits` files. Output is
written to a new `MIFRINGES_PYCAL/` subdirectory; your input files are never modified.

**Re-calibrating a night.** To redo the calibration (for example with a different
averaging time), point the pipeline at the existing `MIFRINGES_PYCAL/` directory
instead. The merged, cleaned files there are reused, which skips the slow merging and
cleaning steps.

### 2. Check the instrument setups

The pipeline first lists the setups it found in the directory (e.g. `H_PRISM50`), with
the number of files, targets and calibrators in each. Normally there is one. If the
configuration changed during the night, each setup is calibrated on its own and written
to `MIFRINGES_PYCAL_<setup>/`; use `--setup <name>` to process only one. A setup with no
calibrators is reported and skipped.

### 3. Check target names

Each file's target is mapped to a canonical name through SIMBAD and the alias
database `mifringes_aliases.json`, so the same star always gets the same name whatever the
observer called it. If a target is unknown, you are asked for a canonical name
(spaces rather than underscores, no `*`); it is added to the database for future nights.

With robust name resolution, the pipeline warns but carries on when:
- a name could belong to two different stars in the database;
- the file's RA/Dec is more than 2″ from SIMBAD's position for that name (often a
  typo in the target name);
- a similarly bright star lies within 5″ (a close binary whose components might be confused).

Internal sources (`STS`, `STS E`/`STS_E`) need no SIMBAD lookup.

### 4. Choose targets and calibrators

The pipeline proposes which stars are calibrators, from the catalogues (JSDC diameter and
quality flag, Kervella binarity indicator, SIMBAD type) and your calibrator database, and
shows a table:

```
  #  star             cal        UD_H (mas)  source  SpType       Kervella  why
  0  HD 189462        [x]       0.385±0.010  jsdc    K3(III)             -  JSDC CalFlag=0
  1  HD 198288        [ ]       0.415±0.011  jsdc    A3Ibep           12.9  JSDC CalFlag=6
```

All questions are asked together in one form: the run settings (averaging time,
identifier, re-use of earlier hand flags) above the star table. Type `avg 15`, `id JDM`,
or the numbers of stars to toggle as calibrators, then Enter to accept everything. Every
star is also calibrated as a target. Options:

| Option | Effect |
|---|---|
| `--auto` | accept the proposed calibrators and settings without asking |
| `--avg-time 15` | maximum averaging time of the averaged (AVG) products, minutes (default 10) |
| `--id JDM` | identifier of this calibration run (appears in output names) |
| `--calibrators "HD 189462,SAO 52164"` | use exactly these calibrators |
| `--targets "W Ser,HIP 101341"` | calibrate only these targets |
| `--calibrator-db mycals.json` | your calibrator database (several models per star and band) |
| `--catalog-cache cats.json` | keep catalogue answers for offline, repeatable re-runs |

Check the Kervella column: a large value (> 3) suggests an unseen companion.

### Sharing alias and calibrator databases *(planned)*

The databases will be shared through a public GitHub repository: the pipeline downloads
the current version automatically (no account needed) and keeps a local copy for offline
use; each output records which version was used. To add or correct a calibrator or an
alias, propose the change as a pull request (the pipeline will be able to draft it for
you); a maintainer reviews it before it reaches everyone. Your own local file
(`--calibrator-db`, `--alias-db`) always takes precedence.

## Which calibrators were used

`CALINFO.<date>.<star>.MIFRINGES_PYCAL.<id>.txt`, next to the calibrated files, lists
for each calibrator:
- its distance from the target, on the sky (degrees) and in time (hours);
- its diameter and error, and the reference;
- `V2wt%` and `T3wt%`: its typical share of the weight in this target's calibration.

A calibrator with a share near 0 played almost no part. One with most of the weight
deserves a careful look: if it is a binary or wrongly sized, the target's calibration
inherits the problem. The same table is in each SPLIT and AVG file as the extension
`NS_MI_CALINFO` (weights as fractions, 0–1).

## Calibrator-diameter errors and OI_CORR

Every error bar includes the uncertainty from the calibrator diameters. This part is
systematic: a wrong calibrator diameter moves all the points it calibrates together, so
it does not average down. The files say so explicitly:
- **AVG files** contain an `OI_CORR` table. This is the OIFITS 2 correlation matrix
  between all V² and T3 amplitude values, linked by the `CORRINDX_VIS2DATA` and
  `CORRINDX_T3AMP` columns. Model-fitting codes that read `OI_CORR` will use the full
  covariance. Codes that don't will still get correct error bars per point, but will
  treat them as independent, so fitted diameters will look more precise than they are.
- **SPLIT and AVG files** contain `NS_MI_DIAMERR`: for each data row and calibrator, the
  error component that calibrator's diameter causes. The covariance is the sum over
  calibrators of σ_c σ_cᵀ; use this table where `OI_CORR` would be too large (SPLIT).

This applies to the default path only. With `--legacy-quirks`, the errors are IDL's and
neither table is written. `--split-corr` also writes `OI_CORR` into SPLIT files (tens of
MB per star for MIRC-X; impossible at high spectral resolution).

**Using the full covariance in Python.** The covariance is C = D + S Sᵀ: D holds the
random variances, and S has one column per calibrator. The helper reads it from any
calibrated file and computes χ² cheaply, in O(N·k²), so it also works for very large
files:

```python
from mircx_pycal import covariance
lr = covariance.lowrank("MIRCX_L2....AVG15m.oifits")  # values, errors, D, S, good mask
chi2 = covariance.chi2(lr, model)          # model: same order as lr["value"]
C = covariance.full_covariance(lr)         # dense matrix, for small files only
```

`lr["value"]` holds every VIS2DATA value (row by row, all channels), then every T3AMP
value; `lr["index"]` says which table, row and channel each one is. The same χ² is
obtained by fitting one extra parameter per calibrator (its diameter offset, in units of
its error) with a unit Gaussian prior.

## Review decisions

Hand decisions (flag a point, keep a point the automatic cleaning removed, invalidate one
quantity) are stored in `MIFRINGES_PYCAL/pycal_decisions.json`, never in the data. The
review GUI writes this file *(planned, phase G2)*; it holds:
- the run settings (targets, calibrators and their diameters, transfer-function scales,
  averaging time, identifier);
- one entry per decision: the point (data type, star, MJD, stations, wavelength), the
  action (`BAD`, `KEEP`, `NAN_T3AMP`, ...), the reason, how it was made, who (user and
  host) and when (UTC).

Replay a review without the GUI:

```
pycal /path/to/night --auto --decisions pycal_decisions.json
```

This gives the same products as the GUI session. Settings in the file are used unless you
give the option on the command line. A relative file name is looked for in the current
directory, then in the output directory. `--decisions` works on the default path only, not
with `--legacy-quirks`.

The file is plain JSON in a fixed order, so `diff` shows what changed between two
reviews. Decisions are re-checked against the current automatic flags on loading: a BAD
on a point that is now flagged anyway is dropped, and so is a KEEP on a point that is no
longer flagged (the log says so).

**IDL hand flags.** `BADFLAG_L1.*.oifits` files from the IDL pipeline can be imported as
decisions (reason "imported from <file>"); the points are matched as the IDL did (same
MJD, wavelength and u, v). The import is a GUI action *(planned, phase G2)*.

**In the products.** Every SPLIT and AVG file (default path) has an `NS_MI_CLEANLOG`
table: one row per decision for that star, and header counts of the points flagged by
each layer (input files, automatic cleaning, transfer function, manual, linked).

## Reading the PDF summaries

Each calibrated file `X.oifits` comes with `X.pdf`, laid out like the IDL pipeline's
summaries (`mircx_reduce_ps`), in portrait. Each baseline or triangle has its own colour
and symbol (keyed on the first two pages and named on every panel). Each panel (on the time-block pages: each row, over the
blocks on that page) is scaled to its well-measured points; noisier points beyond the range show as open arrows at the
edge.

1. (u,v) coverage, in metres and in millions of wavelengths, with the main axes and
   range circles (every 50 m; a round step in Mλ);
2. visibility against baseline, with uniform-disk curves for 1–4 mas and the best-fit
   uniform disk (diameter and zero-baseline visibility fitted, as in IDL);
3. V² against spatial frequency, one panel per baseline;
4. closure phase, then T3 amplitude, against wavelength, one panel per triangle;
5. V², closure phase and T3 amplitude against wavelength, one row per baseline or
   triangle and one column per time block (observations within max(half the median
   integration time, 45 s) of each other); titles give the block's mean UT.

Any number of telescopes works: rows (at most 15) and time blocks (at most 5) are spread
evenly over as many pages as needed.

## Differential phases

VISPHI is calibrated by the dispersion model (methods §10): per night, the air
dispersion of the delay lines plus the atmospheric column from the station heights and
the star's altitude (pressure and temperature fixed, humidity fitted on the
calibrators) and a fixed fibre term per telescope (from the STS records when the night
has them, else from the calibrators) are removed from every star; then each record loses
its offset and its residual group delay; then the calibrators' remaining phase, the
transfer phase, is subtracted as for closure phases. What was removed is in the file:
the law in the primary header (`NS_MIQ` humidity, `NS_MIP`, `NS_MIT`, `NS_MIFSR` STS or
CALS, `NS_MIATM` HEIGHT when the atmospheric column is in, `NS_MF<station>_<order>`
fibre terms, `NS_ML0_<station>` fixed air paths in metres, `NS_MIGDT` mean group delay
removed) and the per-record part in the `NS_MI_GDT` table (AIRPATH delay-line air and
AIRATM atmospheric air in metres, GD in microns, OFFSET in degrees, with errors and χ²). The night's `DISPERSION.<date>.MIFRINGES_PYCAL.<id>.pdf`
is the check to read before trusting the phases: page 1 gives the fitted humidity, the
measured-against-model air curvature (they should agree to a few per cent), and per
baseline the rms of the calibrator phases after each step; the following pages show the
curvature of every calibrator record against its air path with the law (records the
law left out in grey), the residuals against wavelength, the group delays removed
against time, and the fibre terms. Records with poorly tracked fringes carry phase
structure the model does not describe; they are left out of the law and, if they are
calibrator records, get their phase errors inflated so they weigh little in the
transfer phase.

For a binary or any target whose signal is a phase slope, run with `--no-gd-cleanup
STAR`: its records keep their slope. The STS use and the cart-based air paths are
CHARA (MIRC-X, MYSTIC) facts held in `instruments.py`; another array gets no air term
and the fibre term from its calibrators.

## Troubleshooting

- **Unexpected or duplicated target names:** check `mifringes_aliases.json`. Each name may
  belong to only one star; the pipeline refuses a database that breaks this.
