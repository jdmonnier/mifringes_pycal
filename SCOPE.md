# MIFRINGES_PYCAL_CLAUDE — Scope of work

Restart of the `mircx_cal.script` IDL → Python port. The earlier attempt in
`../MIFRINGES_PYCAL` is reference material only (quirk analysis, `write_oidata`
schemas, deep-clean notes); no code is imported from it without review.

## Decisions (2026-10-24, science lead)

1. **Acceptance = current checked-out IDL, exactly.** Python must reproduce the
   IDL in `/Users/monnier/Subversion` (read-only) on stage-by-stage
   intermediates, within the dtype-based tolerances in `docs/decisions.md`
   (1e-10 for IDL double, ~1e-5 for IDL float; flags exact), legacy bugs included.
   Stored 2024 `MIRCX_IDL/` products are a sanity check, not the acceptance test.
   **Bugs (revised 2026-10-24):** confirmed IDL bugs are fixed by default;
   `--legacy-quirks` (`legacy_quirks=True`) reproduces IDL exactly and is what the
   oracle tests use. Confirmed design choices are not bugs and are the same in both
   paths. At milestone 1, Shepard is run both ways and each fix's effect documented;
   then the legacy path is removed and oracle tests become regression tests.
2. **IDL is the oracle.** Driver `.pro` files in `idl_oracle/` call the
   unmodified IDL routines in batch mode and `SAVE` inputs/outputs per stage.
   Random draws (`RANDOMN`/`RANDOMU`) are captured or seeded and injected into
   the Python so Monte Carlo errors are testable too.
3. **Milestone 1 = headless 2023Jul26 Shepard night end-to-end.**
   Corpus: `/Volumes/MYSTICRAID6/DATA/MIRCX_MYSTIC_REDUCED/MIRCX/2023Jul26/oifits_jdm_normal_2024Mar14`
   (180 root `*_oifits.fits`; calibrators HD 189462, HD 199693, HD 225172,
   SAO 52164; targets HD 198288, HD 218393, HIP 101341, W Ser), `auto=1`,
   `xfer_plot=1` (IDL XFER PDFs kept as visual reference; IDL windows go to Xvfb).
4. **Auto mode is headless.** Python never opens windows in auto mode; it writes
   PDF summary files instead. Interactive GUIs are a separate, later mode.
5. **Instrument-generic goal.** PYCAL should calibrate a list of OIFITS files from any
   interferometric instrument. Milestone 1 validates on MIRC-X against IDL, but code keeps
   instrument specifics (file discovery, header keywords, array geometry, cleaning
   defaults) in small per-instrument pieces; the calibration core sees generic OIFITS.
   Known per-instrument differences (design later): array geometry, OIFITS 1 vs 2 input,
   header keywords, VIS calibration, dispersion and group-delay (GDT) corrections,
   phase type (PHITYP/AMPTYP; check GRAVITY and PIONIER files).
6. **OIFITS 2 output only.** Output directory `<input>/MIFRINGES_PYCAL/` (IDL: `MIRCX_IDL/`).

## Work plan

Step through `mircx_cal.script` section by section, in run order. No one-shot port.
For each section: (1) read the IDL together and flag bugs/questionable choices;
(2) extend the IDL driver to stop at the section end and SAVE state; (3) port that
section; (4) pytest against the dump; (5) review results with the science lead
before moving on; (6) log improvements in `docs/decisions.md` (switches, default = IDL).
(7) update `docs/methods.md` (methods reference) and `docs/user_guide.md` (HOW-TO);
both are public-facing for the eventual GitHub release.

| # | Script lines | Section |
|---|---|---|
| A | 1–~200 | Setup, file discovery, read raw OIFITS, alias check |
| B | ~200–380 | Merge per source, write merged L1 files |
| C | 380–449 | `deepclean_oifits`, `purge_oiwavelength` |
| D | 451–~560 | Re-read L1, merge all, extract V2/T3 arrays + headers |
| E | ~564–700 | Target/calibrator selection, calibrator diameters |
| F | ~700–890 | Calibrator models, avg time, previous badflags |
| G | 895 | `mircx_transferfunction` (split into sub-steps) |
| H | 925 | `mircx_blockavg` |
| I | 947–1065 | BADFLAG files (mostly skipped in auto) |
| J | 1068–1270 | Calibrate + write SPLIT |
| K | 1271–1539 | Calibrate + write AVG (`mircx_complex_avg`) |

Then: end-to-end Shepard run vs IDL batch run; report vs stored 2024 products.

Per routine: Python function docstring names IDL file + line range; a pytest
loads the IDL dump and asserts agreement. `docs/idl_inventory.md` tracks status.

## Roadmap (after milestone 1)

- **Closure amplitudes** saved as a bespoke OIFITS 2 table (`NS_MI_CLAMP`; OIFITS 2 forbids
  custom EXTNAMEs starting with `OI_`). Starting
  point: `Libraries/OI-Fitting/form_clamps.pro` (+ `clamp_helper.pro`), which forms them
  from V2 for every 4-station set at matched times; not on the `mircx_cal.script` path.
  Notes (science lead): form from calibrated data (calibrating with the internal STS
  source instead of sky calibrators is TBD); support both V2 and VISAMP inputs when
  available; probably store all closure amplitudes, not just an independent set (TBD).

- **Shared alias and calibrator files:** a public GitHub data repository holding
  `mifringes_aliases.json` and `mifringes_calibrators.json`; the pipeline reads it over
  HTTPS with a local cache and records the version (commit) used; changes only via
  reviewed pull requests (optionally `pycal` drafts the PR/issue); releases archived on
  Zenodo for a citable DOI. Precedence: local file > shared (cached) > packaged copy.
  Files are JSON only, schema-validated, never code. Until then they ship in this repo.
- **Automatic transfer-function tuning:** choose the time/sky smoothing scales per night
  from the calibrators (leave-one-calibrator-out prediction), replacing fixed defaults.
- **Internal calibration with STS** (also for closure amplitudes): explore.
- **Astropy instead of IDL astronomy ports:** after the legacy path is retired (milestone 1),
  replace exact ports of Astrolib routines (eq2hor and its chain: precess, nutate,
  co_aberration, co_refract, ct2lst, ...) with astropy (AltAz etc.). The fixed path
  already uses astropy for alt/az; exact ports exist only to validate against IDL.
- **Performance:** profile the full pipeline after section K and optimise where time goes
  (expected: transfer function). Known: B reads each file several times; D computes alt/az
  for every record (could be per file). Fix earlier only if a night becomes slow to iterate on.

## Deferred (explicitly out of milestone 1)

- Interactive transfer-function/QC plots, BADFLAG editing, dialogs. These will be
  redesigned as richer interactive Python GUIs (not 1:1 IDL copies) after design
  discussions with the science lead, who can demo the IDL GUIs. Toolkit (2026-10-25):
  Qt desktop app (PySide6 + pyqtgraph), one window - science lead finds browser GUIs
  fussy (many tabs). GUI only calls pipeline functions (set calibrators, flag points,
  each logged with a reason), so auto mode and GUI share code. Auto-mode PDF summaries
  stay matplotlib. Known Qt limitation: slow over ssh -X.
  Design and phases (G0–G7), decisions of 2026-10-26: `docs/gui_plan.md`.
  Inherit the science lead's MIFRINGES-style reviewer patterns
  (~/PYTHON/MIRCX_JDM_DEVELOP/mircx_pipeline/bin/mircx_beamcheck_mifringes.py): stacked
  panels with shared time axis and PREV/NEXT pages; MARK vs HIDE modes, point vs range
  selection, ALL-panels toggle; undo, reset view, per-page remembered zoom, scroll-zoom,
  drag-pan; SAVE+CLOSE vs CLOSE NO SAVE; decisions stored as overrides with reason and
  UTC time, automatic flags active until cleared; non-destructive; same drawing code for
  pages and PDF. Qt adds: toolbar + shortcuts, hover tooltips, side tables, linked views,
  multi-step undo, pyqtgraph speed.
- Calibrator-diameter errors as correlated errors (`OI_CORR`, `NS_MI_DIAMERR`): done for
  the default path (2026-10-26).
- PDF summaries: `mircx_reduce_ps` pages done (`report.py`); XFER plots still to do —
  content compared by eye against the IDL PDFs, not pixel-matched. Known issue to
  revisit: XFER plots are very slow at high spectral resolution, so they may need a
  lighter design or to be optional there.
- Calibrated OI_VIS (new science; `mircx_cvis_transferfunction` is an unfinished placeholder, never run by the script, and is not ported). Design: `docs/gui_plan.md` §8.6 (dispersion module, `NS_MI_GDT`) *(planned)*.
- Archive upload, calibrator-registry governance.
- **moifits** (`jdmonnier/moifits`, the Michigan OIFITS analysis library; clone at
  `~/AI/moifits`, to be installed editable without its torch/finufft dependencies in the
  `mifringes` env): the repositories stay separate (pycal public at
  `jdmonnier/mifringes_pycal`, BSD-3), but generic routines move to moifits and pycal
  depends on it. Candidates out of pycal: `covariance` (low-rank covariance, Woodbury
  chi2, OI_CORR expansion), OIFITS 2 reading/writing with custom `NS_*` tables
  (`merge.read_tables`, `calibrate.write_l2`), `airindex`, `report.panel_range`,
  `fit_ud`. Duplicates to resolve by using moifits' version: `visibility_ud`
  (pycal `report.ud_visibility`), `mod360`, the OIFITS reader. Rule: instrument- and
  pipeline-specific code stays in pycal; anything a model fitter or any OIFITS user would
  want goes to moifits, with its tests. Until ground rules are agreed with Rohan
  (moifits developer), such routines are written in `src/moifits_helpers/` (README
  there), ready to lift. Scope from moifits; code conventions from JDM's MIFRINGES design
  brief (`~/PYTHON/MIFRINGES/mifringes/docs/mifringes_design_brief.md`).
- 2021Aug08 corpus (second validation night after milestone 1).

## Ground rules

- IDL tree and data volumes are read-only; outputs go to an explicit directory outside the repo.
- Phases compared circularly; flags, NaNs and removed rows kept distinct.
- Explicit RNG passed to every Monte Carlo routine.
- Plain functions + NumPy arrays; no framework layers.
