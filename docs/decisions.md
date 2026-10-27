# Decisions and legacy quirks

See SCOPE.md for the 2026-10-24 scope decisions. Add quirks as they are confirmed against the IDL oracle.

## Numerical precision (2026-10-24, science lead)

Bit-level agreement is not attainable: transcendentals differ by libm, and IDL
`TOTAL` (float accumulation, possibly threaded) sums in a different order than
NumPy's pairwise sum. Policy:

1. **Dtype-faithful port.** Where IDL stores float (`fltarr`, `float()`,
   `randomn`/`randomu`), Python casts to `float32` at the same point; elsewhere `float64`.
2. **RNG draws replayed bit-exact** from the oracle's float32 stream.
3. **Tolerances keyed on the dtype IDL saved** (test helper reads it from the `.sav`):

| IDL dtype | Check |
|---|---|
| double | `rtol=1e-10` |
| float | `rtol=1e-5` plus a per-quantity `atol` floor near zero |
| phases | circular difference, `atol` in degrees matching the above |
| flags, row counts, removed rows | exact |

4. **Breaches are investigated, never loosened.** Typical cause: threshold flips
   (sigma clips, `deepclean` cuts) where a value sits on the cut. Document each as a
   known boundary case here.

## OIFITS 2 rules we rely on (Duvert, Young & Hummel 2017, A&A 597, A8)

- Custom tables are allowed; their EXTNAME must not begin with `OI_`. Non-standard
  keywords/columns should use a prefix such as `NS_`.
- TIME columns must be zero; time is MJD (+ DATE-OBS). IDL `mircx_mjd2sec` refills TIME
  (seconds since 0h UT of DATE-OBS) because later steps use it; Python derives that from
  MJD internally and writes TIME = 0.
- OI_FLUX (rev 1) is standard: `CALSTAT='U'` requires ARRNAME and STA_INDEX, no FOV.

## Departures from IDL agreed with the science lead

Compared on intermediates, so these do not affect acceptance.

- Output written as OIFITS 2 only; target names not limited to 16 characters.
- L1 files keep the OI_FLUX table and add a custom delay-line table, replacing the
  separate `MIRCX_OIFLUX*` and `MIRCX_AIRPATHS` FITS files.
- Custom tables are named `NS_MI_<NAME>` (NS = non-standard per OIFITS 2; MI = MIFRINGES).
- `NS_MI_AIRPATH`: one row per station per input file; columns TARGET_ID, MJD, INT_TIME,
  STA_INDEX, CART_POS [m]; keyword ARRNAME. MJD = header `MJD-OBS` with INT_TIME = 0,
  since header cart positions are a per-file snapshot. (IDL mixed MJD-OBS for each star's
  first file with median OI_VIS MJD for the rest; that median is the start time for files
  whose rows are mostly empty, because the pipeline gives empty rows MJD-OBS and
  INT_TIME = NaN.)
- Output directory `MIFRINGES_PYCAL/` instead of `MIRCX_IDL/`.
- Alias table converted to JSON `src/mircx_pycal/data/mifringes_aliases.json` (fixes: header row
  and 20 duplicate lines dropped; `HR 452` -> `HD 9712`; `HD_30739` -> `HD 30739`; `STS-E` -> `STS E`; `junktest` dropped).
  The IDL lookup run on the JSON still reproduces the Shepard IDL aliases.
- Target aliases (switch; default = IDL; implemented in `aliases.resolve_alias_robust`): also try the alias file directly, match any
  SIMBAD identifier (not only the main one), cache SIMBAD answers, and warn (never stop)
  if the file position is > 2" from SIMBAD's or the match is ambiguous (several alias
  lines, or another SIMBAD object within a few arcsec, e.g. close binary components).
  Header RA/Dec are catalog values (not telescope pointing; offsets can be large), so the
  2" check tests name-vs-catalog-coordinates consistency. Possible later check: header
  az/el (real pointing) vs az/el predicted from SIMBAD + time + site, loose tolerance.

## Instrument setups (section B; agreed 2026-10-24)

- Survey all inputs first and group files into setups by OI_WAVELENGTH: same NWAVE and
  EFF_WAVE/EFF_BAND within 0.1% of the channel width (warn when joining files that are not
  exactly equal; MIRC-X should not change wavelengths within a night). The merged file
  uses the first file's table.
- One setup: output in `MIFRINGES_PYCAL/`. Several: each setup calibrated separately in
  `MIFRINGES_PYCAL_<INSMODE>/` (`_2`, `_3` appended if INSMODE repeats); warn and skip
  calibration for a setup with targets but no calibrators; `--setup` selects one.
- Replaces IDL's interactive stops: a wavelength mismatch now means "other setup"; an
  OI_ARRAY STAXYZ change > 1 cm within a star is a warning (IDL: stop, then merge anyway).

## Section C (deepclean) design choices confirmed by the science lead

- Bad VIS/VIS2 rows do not remove the closure phases on that baseline (non-`/strict`
  default resets the T3 purge list to the flux-based one): closure phases are robust to
  baseline-based errors. `/strict` removes them too.
- Phase type: OI_VIS `PHITYP`/`AMPTYP` (OIFITS 2; default "absolute" when absent; differential
  requires VISREFMAP) are honoured when present; otherwise the instrument piece supplies a
  default (MIRC-X/MYSTIC: absolute; GRAVITY/PIONIER to check later). PYCAL writes both
  keywords explicitly. deepclean VISPHI test, fixed path: absolute -> remove the row's
  group-delay slope, then circular median over channels and circular differences in time;
  differential -> circular statistics directly. (IDL takes a linear median: 382/2467 Shepard
  VIS rows span >180 deg across channels.)
- deepclean V2 error test, fixed path: absolute `median(VIS2ERR)` instead of
  `median(VIS2ERR/VIS2DATA)`. The ratio flips sign and blows up at low V2 (W Ser: 13 rows
  negative, 5 with |ratio| > 1), so resolved baselines were cut and V2 biased upward.
- Validity rule (fixed path; OIFITS 2 sec. 6.3/6.4: FLAG covers both quantities of a pair,
  NULL/NaN with FLAG false invalidates one): per quantity (VISAMP, VISPHI, T3AMP, T3PHI,
  VIS2DATA), value or error NaN, or error <= 0, makes it invalid. One of a pair invalid ->
  set it and its error to NaN, FLAG stays false; both, or V2 -> FLAG. Logged in
  NS_MI_CLEANLOG with the original value. Later steps treat NaN as missing for that
  quantity only. (IDL flags NaN T3 only if T3PHIERR > 1e-5 and T3AMPERR > 0.)
- Suspected reduction-pipeline bugs (e.g. unflagged NaN, error <= 0; Shepard: W Ser OI_T3
  rows 580/582/585 have T3PHIERR = 0, T3AMP ~ 6) are printed as `## WARNING` lines in the
  run log with file, table, row and channel, and summarised at the end of the run, so they
  can be reported upstream.
- Edge channels (fixed path; replaces `purge_oiwavelength,/edge`, which deletes the first
  and last channel regardless): data-driven per star using OI_FLUX, which does not depend on
  baseline or resolution. A channel whose flux (summed over telescopes, median over the
  star's files) is < 1/3 of the median channel's is flagged for that star and logged;
  nothing deleted. Low V2 on resolved baselines therefore never removes channels.
  Threshold tunable; per-telescope refinement possible later. Legacy path keeps the purge.
  Revised: Shepard edge channels carry 0.45-0.70 of median flux (the reduction pipeline
  already cuts at ~0.2), so the starting threshold is 0.3. The edge purge was a workaround
  for the reduction pipeline keeping too many channels; the real fix belongs upstream. At
  section G, compare per-channel calibrator scatter to decide whether edges need a
  calibration-based test.
- deepclean output (Python): one L1 file per star holds merged data, OI_FLUX, NS_MI_AIRPATH,
  cleaning flags/NaNs and NS_MI_CLEANLOG; the uncleaned state is recoverable from the log
  (no ORIGINAL/ copies). Re-running deepclean first undoes logged changes (idempotent).
  IDL overwrote L1 in place and dropped OI_FLUX.
- deepclean parameters become settings with IDL defaults, recorded in the file: time window
  20 min (script; routine default 60), nsig 3, GDT nsig 4.5, error-test window
  max(rows/5, 10) rows, strict T3 off. `diam` is unused in IDL.
- deepclean fixed path, step 1 (done): only fringe-lock (GDT) OI_VIS failures remove the
  OI_VIS2 row (IDL: any OI_VIS failure, e.g. VISAMPERR, VISPHI). Shepard V2 rows removed
  (excluding rows already empty): 27.0% legacy -> 17.6%. T3 unchanged (22.6%).
- Science lead: V2 is normalised by fluxes measured simultaneously, so a flux dip makes V2
  noisier (reflected in VIS2ERR), not biased. Flux test (next step) should only catch extreme
  dropouts (~< 25% of local median) instead of 3 sigma. Target overall removal: 1-5%.
- deepclean fixed path, flux test (done; chosen with the science lead from figures): each
  telescope independent; log flux; blocks split at gaps > 2x the median file spacing;
  reference = 5-min running median within the block; scatter = robust spread of
  consecutive-file differences / sqrt(2) (floor 2%); dropout if > 5 scatters below.
  Downward only. A dropout still removes the affected baselines/triangles (as IDL).
  Shepard: 74 telescope-files flagged (IDL 66); V2 removed 17.6% -> 17.1%, T3 22.6% -> 21.6%.
  Noisy telescopes (e.g. W2, 13-32% scatter) keep moderate dips (judgement call, accepted).
- deepclean fixed path, step 2 (done): row summaries over unflagged channels; time windows
  for all tests; error tests one-sided on absolute errors; T3AMP error outliers NaN T3AMP
  only. Shepard: V2 17.8%, T3 20.7% removed (+1.5% T3 rows with T3AMP NaN). Did not reduce
  cuts: error tests at 3 sigma of the error's own scatter cut rows whose errors are only
  1.3-2x typical (V2: median 1.58x, 67% < 2x; T3PHI: median 1.89x). Next: factor threshold.
- Flux dropouts do bias V2: Shepard V2 points from dropout files sit a median 0.77 error
  bars below their baseline/block neighbours (normal files +0.01; same width 1.5). So a
  dropout keeps removing the affected baselines (option a). Note the residual width of 1.5
  error bars for normal files: pipeline errors (or short-term variations) ~1.5x too small.
- Error tests (science lead): larger errors are information, not defects (2x error = 4x less
  weight, still useful). Fixed path removes a row only if its error exceeds 3x the local
  running-median error (VISAMPERR, VISPHIERR, VIS2ERR, T3PHIERR; T3AMPERR -> NaN T3AMP only),
  regardless of how unusual. Shepard now: V2 13.6% removed (flux 9.0, V2 value 2.6, GDT 1.4,
  error 0.6), T3 17.0% (flux 10.0, bispectrum real/imag 5.9, T3PHIERR 1.2), VIS 17.6%.
  Diagnostic: `deepclean(..., trace={})` records each test's statistic, median, scale, decision.
- deepclean fixed path LOCKED as v1 (2026-10-24): value tests use 5 x sqrt(err^2 + scatter^2)
  (V2, VISAMP, VISPHI circular, T3AMP -> NaN amp, T3PHI circular); T3 tests use T3AMP/T3PHI
  instead of IDL's bispectrum Re/Im. Shepard: V2 11.1%, T3 11.2% removed (IDL 27.0 / 22.6),
  of which flux 9.0 / 10.0; T3AMP-only NaN 1.7%. Regression test in tests/test_section_c.py.
  Still to implement: flag+NS_MI_CLEANLOG output, per-quantity validity rule + ## WARNING
  log, flux-based edge-channel flags (legacy edge purge until then), VISPHI slope removal.
- deepclean v1 FINAL (2026-10-24, validated with the science lead on figures): errors never
  remove data ("keep all good data, not only the excellent"); only value outliers
  (5 x max(error, scatter), iterated), flux dropouts and GDT fringe-lock loss do. Flux
  dropouts: V2/VIS removed, OI_T3 only T3AMP NaN (Shepard residuals/error: V2 -0.77,
  T3AMP +4.12, T3PHI -0.07). Error summaries use the mean over channels. Errors > 10x
  typical and above usefulness floors (0.1; 20 deg) are warnings only. Shepard: V2 10.8%,
  closure phases 0.0% removed (IDL 27.0 / 22.6); T3AMP-only NaN 10.2%.
  Side findings: pipeline errors look ~1.5x too small for V2, ~2x for T3AMP, ~1.5x too
  large for T3PHI (residual widths); T3AMP jumps 2-4x in dropout files (report upstream).
  Planned outputs: FITS header totals per test + NS_MI_CLEANLOG + deepclean_summary.csv.
- No GDT test in the fixed path (science lead, 2026-10-24): fringe tracking is the reduction
  pipeline's job; the header tracking keyword only describes the main instrument while a
  second instrument may do the group-delay tracking. Legacy path keeps mircx_gdt (with its
  -1 bug). Shepard V2 removed: 10.8% -> 9.3%.
- Python flags instead of deleting: rows deepclean would remove keep their data with
  FLAG set on all channels, and each cut is logged with its reason in a custom table
  `NS_MI_CLEANLOG` (table, row, test, details). Option `--delete-cleaned-rows` gives the
  IDL compact file. Later sections must treat a fully flagged row exactly like a removed
  one (checked against the oracle). Enables before/after comparison, per-test toggles,
  cut statistics, and later GUI hand-flagging as one more logged reason.

## Section D (assembling the night's data)

- MYSTIC vs MIRC-X: INSTRUME='MIRCX' and INSNAME='MIRCX' in both, but BEAMCOMB='MYSTIC'
  vs 'MIRC' tells them apart (checked MYSTIC/2021Nov14 and MIRCX/2023Jul26). Instrument
  piece: BEAMCOMB first, cross-checked with the band (median EFF_WAVE > 1.9 um as IDL;
  INSMODE K_* vs H_*); warn on disagreement. `HIERARCH MIRC MIRC-X-AND-MYSTIC` flags
  simultaneous observing. Upstream suggestion: also set INSTRUME/INSNAME to MYSTIC.
- Telescope alt/az (`chara_hor` -> Astrolib eq2hor) only feeds plots and the sky-distance
  weighting of the transfer function, so precision is not critical (science lead). Fixed
  path uses astropy AltAz. Legacy path `flatten.chara_hor_legacy` uses `astrolib.py`, a
  port of the Astrolib eq2hor chain (precess, nutate, aberration, ct2lst, refraction),
  matching IDL to ~2e-13 deg; this needs IDL's FLOAT literals (e.g. 23.4392911, k=20.49552,
  refraction constants, chara_hor's 33.3065/25.6858) rounded to float32 (~1e-9 deg if not).
- Flat per-channel tables (IDL extract_*_fast) are built in memory (IDL writes .temp.oifits
  into the current directory, i.e. the SVN MIRCX_files dir); cleaned rows stay in, flagged.
- Dead code: lines 535-549 test an undefined `dd`, so differential air paths are never
  computed (only needed for VIS calibration, skipped). merge_oidata: `oit3.extver` update
  should be `oit30` (harmless); renames INSNAME per merged file (MIRCX, MIRCX_v1, ...).

## Section E: targets, calibrators, diameters (agreed 2026-10-25)

- Calibrators are also calibrated as targets, each by the *other* calibrators
  (leave-one-out), to check the database (out-of-date diameters, binaries, variables).
  Done in the calibration steps (G-J).
- Selection is interactive by default (judging calibrators needs a human): the pipeline
  pre-fills its guess from the catalogues (JMMC diameter, Kervella binarity flag, presence
  in the calibrator database); `--auto` accepts the guess. Until a GUI exists, a terminal
  checklist is used. Kervella et al. 2021 binarity indicator kept as a warning.
- New calibrator database (JSON), built fresh; `mircx_calibrators.txt` is read only by
  the legacy path for IDL validation. Several entries per star, each with band, model
  (ud, ellipse, binary, ...; any parameters with errors), reference/source, date.
  Models are per band. Entry choice: user choice > CHARA catalogue (future) > Merand >
  JSDC; within a source, matching band, then newest. Choice recorded in the output.
- Merand et al. 2005 (A&A 433, 1155; VizieR J/A+A/433/1155/calib): 948 bright stars
  (K 2.0-4.8, UD 0.5-1.8 mas) with UD per band J/H/Ks + error, var/mult flags. Saved
  unchanged in src/mircx_pycal/data/catalogs/merand2005_calib.csv (published reference
  table, not observing data). None of the Shepard/MYSTIC-2022Aug21 stars are in it.
- JSDC v2 (II/346/jsdc_v2): UDDH/UDDK/... per band and CalFlag (0 = no known problem).
  mircx_calibrators.txt values equal JSDC UDDH (e.g. HD 189462 0.385), i.e. H band.
  Pre-filled calibrator guess: in the DB, or JSDC CalFlag = 0 and not a Kervella binary
  candidate and SIMBAD type not variable/binary/emission-line.
- Found while validating E: IDL's JSDC/Kervella lookups are by name within 1'. On MYSTIC
  2022Aug21 JSDC returned two stars for DL Cas and sao 68616 with the *wrong* (neighbour)
  star listed first at IDL's `read` prompt (oracle answers '1'); for SU Cyg (not in JSDC)
  IDL took an A0 neighbour's 0.028 mas. Python: by position within 5", nearest, retry once.
  IDL's name-based Kervella queries found nothing on either night; by position several
  stars have entries. mircx_calibrators.txt contains the Cepheid DL Cas (CalFlag=4) and
  sao 11350 (Kervella 10.3), so IDL's default made them calibrators.
- IDL quirks: second SIMBAD alias pass per L1 file (redundant); JSDC UDDH used even for
  MYSTIC (K band); multiple catalogue matches and the alternative-model question stop at
  `read` (hang in auto); unknown calibrators appended to mircx_calibrators.txt (SVN dir);
  '#' lines in that file are read as names; 37 And orbit hard-coded.

## Section G: transfer function (agreed 2026-10-25)

IDL method: per baseline/triangle and channel, calibrator models (UD, 100 unseeded MC
draws for the model error), per-calibrator systematic error (chi2=1 search), calibrator
chunks (visits split in <=3, error-weighted), transfer function at each point = weighted
mean of chunk values (Gaussian in time, scale 2 h V2 / 3 h T3; in sky distance, 20 / 30
deg; times 1/err^2; floor exp(-9)), error = bootstrap (20 samples in 'fast' mode,
unseeded). Stars that are target and calibrator are recalibrated without themselves
(2x scales). AVG products keep the full transfer-function fractional error (not
averaged down) on top of the averaged statistical error.

Fixed path:
- Closure phases weighted by phase errors only (IDL: sqrt of T3AMP- and T3PHI-error
  weights; possible reason: unrealistic CP errors near nulls - add a CP error floor if seen).
- The "median CP error > 10 deg -> 10 h / 90 deg" switch is reset per triangle/channel
  (IDL: sticks for all later ones). Roadmap: tune time/sky scales per night from the
  calibrators (e.g. leave-one-calibrator-out prediction) instead of fixed defaults/switch.
- T3 systematic error computed on T3AMP/model as for V2; no closure-phase systematic term.
- mircx_calc_syserr: floored errors used consistently (IDL floors for the mean only).
- Bootstrap: seeded per cell and vectorised (G0, below); more samples still planned.
- Chunk gap honours its setting (IDL hard-codes 20 min); time scales documented in hours.
- Calibrator (diameter/model) errors kept as a separate component (built 2026-10-26).
  The science lead asked for "the systematic into the errors in quadrature", and for
  correlated errors in OI_CORR. Design:
  - analytic per-calibrator sensitivities f_c, not Monte-Carlo, and independent per
    calibrator star (IDL draws one offset shared by all);
  - V2 includes the weight lever 1 - 2(v - T)/v; T3AMP is projected on the mean phase;
  - the diameter term is left out of the bootstrap, so the transfer-function error is
    the random part only;
  - SPLIT/AVG errors = random (+) diameter in quadrature; AVG keeps the block-mean f_c
    (not averaged down).

  Outputs:
  - OI_CORR (CORRNAME DIAM) in AVG files only: SPLIT matrices hold ~6e6 pairs (60 MB) per
    star. CORR_MIN 1e-4: small correlations still matter in aggregate. Cap 5e6 pairs.
  - NS_MI_DIAMERR (SPLIT and AVG) holds the components, from which the covariance can be
    rebuilt at any size. (Replaces the planned NS_*ERR_CAL columns.)

  Verified by finite differences on 2023Jul26 (0.1-sigma steps, systematics and fractional
  model errors frozen): 0.91-0.98 of prediction, limited by the ~7% noise of the 100-draw
  MC model errors. Unit tests check the formulas to 1%.

  Follow-up: analytic model errors (derivatives) would remove that noise.
- SPLIT OI_CORR (2026-10-26): the science lead agreed to keep the information in the NS_
  table and provide a helper rather than write huge OI_CORR tables. `covariance.py` reads
  NS_MI_DIAMERR back as the low-rank form (D from the error columns minus the diameter
  part), with Woodbury chi2, a dense matrix for small files, and expansion to OI_CORR.
  `--split-corr` is opt-in. A low-rank correlation table could be proposed as an OIFITS
  extension.

- Validation notes (G): IDL stores plot scale factors (1, 1/2, 1/3...) in v2_cal/t3_cal of
  target-only stars - cosmetic for the clicking GUI (science lead); excluded from checks,
  idea kept for the new GUI. IDL INTERPOL on the decreasing chi2 curve in calc_syserr
  works via VALUE_LOCATE on decreasing vectors (now in deepclean._interpol). Grouping in
  caltables uses TARGET_ID renumbered by merge_oidata (1, 0, 2, 3, ...), which sets the
  order of random draws. Legacy alt/az uses the exact eq2hor port (astrolib.py).

## G0 engine: the transfer function per cell (2026-10-26)

GUI phase G0 (`docs/gui_plan.md` section 8). Fixed path only; the legacy path is frozen.

- **Legacy frozen.** `src/mircx_pycal/legacy/transfer.py` is the previous module moved
  verbatim (two relative imports deeper). Used by `--legacy-quirks` and the IDL oracle
  tests only, never edited again; `calibrate.average(legacy=True)` takes `wtd_mean` and
  `complex_avg` from it. Removed with the legacy path at milestone 1.
- **Cells.** A cell is (kind, baseline or triangle, channel). `transfer_cell` computes one
  from its own records (`prepare_night` adds ALT, AZ, TYPE once per night; alt/az is
  evaluated once per distinct direction and time, not per 15-minute group as before),
  `transfer_function` loops over cells. A dict cache keyed by a hash of every cell input
  (records, flags, models, calibrator headers, scales, nsamps, seed) makes a recompute
  after an edit identical to a fresh run; the granularity is the cell, so flagging a
  target point recomputes its cell too (cheap; the GUI may refine, plan 7.6). Results
  include shares and dfrac, so CALINFO and NS_MI_DIAMERR stay right. Session cache files
  (plan 5.5, `.npz`) are not built: deferred to G5, where the GUI first needs them.
- **Seeding scheme (fixed-path change).** One night seed (`--seed`, or drawn and logged:
  "night seed N (repeat with --seed N)"). Every cell draws from
  `default_rng([seed, kind, stations..., channel])`, the calibrator models from
  `[seed, 3, blake2b(star)]`, the block averaging (calibrate.average) from `[seed, 4]`.
  So a cell recomputed alone is bit-identical to the same cell in a full run, and results
  do not depend on which other cells are computed or in what order. One bootstrap per
  cell over all its target points (IDL and the previous fixed path: 15-minute target
  groups, each with its own draws), and no second pass redrawing everything when a star
  is both target and calibrator (the previous code recomputed every cell twice). Same
  statistics, a different random realisation: `tests/test_transfer_cells.py` checks the
  previous fixed path against the new one on both reference nights, exact (1e-6) for
  flags, types, models, systematics, V2 transfer functions, shares and sensitivities;
  T3 values within the Monte-Carlo noise of the chunk errors (3% in amplitude, 0.5 deg);
  bootstrap errors equal in distribution (median ratio 1.00).
- **float64 throughout** the fixed path (the previous code kept IDL's single-precision
  casts in places and rounded the transfer values to float32).
- T3 weights are 1/T3PHIERR^2 without IDL's normalisation by the minimum (a common
  factor that cancels in the weighted mean).
- **Amplitude-only invalid T3 (G1 finding, 2026-10-26).** IDL flags a record with a
  non-finite T3AMP (lines 40-46), so deepclean's flux-dropout NaN, or a linked or manual
  amplitude-only invalidation, lost the closure phase in the products. Fixed path: a
  NaN T3AMP/T3AMPERR keeps the record and its T3PHI. In the chunk average and the
  calibrator tables the point counts for the phase with the mean finite amplitude of its
  block (1 if none) and no amplitude noise, and is left out of the amplitude, which is
  NaN when a cell has no finite calibrator amplitude; the systematic error of a star
  comes from its finite points. `calibrate_split`/`average` then calibrate the phase and
  leave the amplitude NaN. Legacy path unchanged. Test: `test_amplitude_only_invalid_t3`.
- **Parallel outer layer.** `--workers N` runs the cells in N processes, 256 cells per
  batch (bounds the pickled inputs); serial by default.
- **Timing ledger (wall clock, this machine).** Legacy transfer function, Shepard: IDL
  about 74 s (section G bracketed by its output timestamps, XFER plots included),
  Python legacy port 84 s (per-point loops, like IDL). Previous fixed path, Shepard: 131 s (210
  cells, astropy alt/az per target group). New: Shepard 2.2 s (1.2 s astropy), MYSTIC
  2022Aug21 2.7 s (280 cells, 7 evaluations per cell because every star is both target
  and calibrator). MIRC-X cell: see `test_cell_timing_budget` (budget 30 ms; measured
  2.5 ms mean, 4.0 ms max). Synthetic 400-channel night (the MYSTIC night's channels tiled 50x, 14000
  cells, 2.0 M rows): preparation 7 s (astropy 1.3 s, the 100-draw UD model Monte-Carlo
  on 2 M rows 5 s), cells 16 s serial / 5 s with 8 workers when calibrators are not
  targets, 55 s / 11 s when every star is both (leave-one-out); totals 23 / 12 s and
  61 / 18 s. Follow-ups: analytic model errors (already listed) would remove the 5 s;
  the chunk Monte-Carlo errors are the remaining per-evaluation cost.

## Sections H-K: block averaging and calibrated products (legacy port done 2026-10-25)

- IDL quirks reproduced: AVG T3 rows matched by u/v only (tautological `t3.mjd eq t3.mjd`);
  OI_VIS copied uncalibrated and unaveraged into SPLIT and AVG (despite the comment about
  t3_groups); one AVG row per group via a used-points mask; MAX/MIN over INT_TIME with NaN
  (nanmax/nanmin in Python). BADFLAG files (section I) are not written in auto mode.
- The 2024 Shepard/MYSTIC runs calibrated only the science targets (calibrators were not
  targets, so no leave-one-out pass), were interactive (hand flags in BADFLAG_L1 files),
  and for MYSTIC did not use DL Cas as calibrator (today's mircx_calibrators.txt does).
  Previous-badflag application is implemented (`calibrate.apply_previous_badflags`).

## CALINFO (agreed 2026-10-26)

- The science lead asked for the typical weight of each calibrator per target, not only
  the distances, and for the information inside the OIFITS file. Weight = mean over the
  target's unflagged points of the calibrator's fraction of the total transfer-function
  weight, taken from the transfer function's main estimate after any time/sky-scale
  switch and leave-one-out pass. V2 and T3 are reported separately.
- Table name `NS_MI_CALINFO` (asked as "NS_CALINFO"; `NS_MI_` prefix as for all our custom
  tables). Columns CALIBRATOR, DIST_SKY (deg), DIST_TIME (h), MODEL, UD, UD_ERR (mas),
  V2_WEIGHT, T3_WEIGHT (fractions), REFERENCE; header TARGET. Written in SPLIT and AVG.
- Text file: full names (IDL cuts them to 10 characters), plus time separation and
  weights in %. IDL's columns match it (distance to 0.05 deg) on both nights.

## Review core, GUI phase G1 (2026-10-26; choices made without JDM, easy to change)

Code: `src/mircx_pycal/gui/` (flags, commands, session, persist, replay; no Qt).
- **Keys:** MJD and EFF_WAVE stored as integer multiples of 1e-7 d and 1e-12 m;
  STA_INDEX in file order. JSON writes them as rounded floats (exact round trip).
- **Slots:** a decision acts on `FLAG` (BAD/KEEP) or on one quantity
  (`NAN_<col>`/`KEEP_<col>`, col = T3AMP, VISAMP, VISPHI). KEEP on the record does not
  restore an automatically NaN'd quantity; `KEEP_<col>` does (values copied back from
  the merged input tables).
- **Layers:** "input" = FLAG in the input files plus unflagged non-finite data (deepclean
  `_nan_flags`); "auto-clean" = rows deepclean removed, plus its T3AMP invalidations;
  "auto-pipeline" = transfer-function flags and leave-one-out failures (error set to 0),
  counted for NS_MI_CLEANLOG only (a KEEP cannot override them: there is no calibrator).
  A KEEP on an input-flagged point is stored with layer "input".
- **Linked:** a V2 BAD spawns NAN_VISAMP/NAN_T3AMP decisions with layer "linked" and the
  parent key, one per parent (a T3AMP spoiled by two V2 flags stays NaN until both are
  cleared). A manual decision on a quantity wins over linked ones. A redundant V2 BAD
  (point already automatically bad) is not stored and spawns nothing. BADFLAG imports do
  not propagate (IDL did not).
- **Minimal overrides:** an action equal to the automatic state removes the override;
  the reload rule (§5.5) is the same function on load and on `--decisions` replay.
- **Merge:** by (point, slot, parent); later UTC wins; a conflict is listed when the two
  actions differ; settings of the base file are kept and differences reported.
- **`--decisions` replay** applies the decisions between sections C and D (per-star
  cleaned tables), so OI_VIS products carry VIS decisions too. CLI options given
  explicitly win over the file's settings (`--avg-time`/`--id` now default to None and
  are filled from the file, else 10 min / XYZ). Calibrator diameters from the file
  (`{"CAL": {"model": "UD", "diam_mas", "err_mas"}}`) replace the catalogue values.
- **NS_MI_CLEANLOG** is written in every default-path SPLIT/AVG file, even with no
  decisions, for its header counts (write_l2 keeps it when empty).
- **Dirty cells (§7.6):** cell = (data type, STA_INDEX, channel); only calibrator points
  dirty cells; VIS dirties nothing until VIS calibration exists (G4b).
- **T3AMP-only invalidation** (linked, manual, or deepclean's flux-dropout NaN) used to
  lose T3PHI in the products (`transfer_function` flagged records with non-finite T3AMP,
  IDL lines 40-46). Fixed in the G0 engine the same day: see "G0 engine", amplitude-only
  invalid T3.

## PDF summaries (`report.py`, port of `mircx_reduce_ps.pro`, 2026-10-25)

- First version (one colour, small dots) rejected by the science lead as far worse than
  IDL's. Second (IDL look: landscape, black, symbols) judged "much better"; asked for
  better colours than IDL, better per-panel y scaling, portrait pages, and more pages
  rather than squeezed time blocks. Now: portrait; data in a colour + symbol pair per
  baseline/triangle (8 colour-blind-checked hues x 12 shapes, unique up to 24, then
  open symbols), models grey/black, colour key on the (u,v) and visibility pages.
- Y scaling departs from IDL ([min, max] of all values): each panel (or block-page row,
  over the blocks on that page, since V2 changes over the night as baselines rotate)
  scales to its points with error <= 3x the panel's median error, plus their median
  error and 8%; closure phase keeps 0 in view, clipped to +-180; points outside are open
  arrows at the edge. Rows and block columns are paginated evenly (<= 15 rows, <= 5
  blocks per page).
- IDL rules kept: per-channel records kept only if value and error finite and unflagged
  (lines 69-75; T3 by T3PHI); block window max(median INT_TIME/2, 45 s) from V2, reused
  for T3 (set once, lines 346/600); block titles = mean time of kept records; y ranges
  from data, not errors (CP +-min(1.2 max|phi|, 180), T3AMP [min, 1.2 max], per-row
  [min, max] on block pages). Block titles match IDL's W Ser AVG PDF exactly.
- UD fit: same model (V0 * UD)^2 and error floors (5%, 0.02) as mpfit_uniform_ellipse,
  scipy least_squares instead of mpfit; W Ser 0.32 vs IDL 0.34 mas (flat chi2).
- Generic: counts from the data, names from OI_ARRAY, 20 triangles per page.
  Image-model overlays (`imfile`) not ported. ~5-10 s per file.

## SIMBAD mirrors and timeouts (2026-10-26)

Both SIMBAD servers (CDS and the Harvard mirror) were unreachable for an afternoon while
VizieR answered; astroquery's default timeout of 1080 s made the test suite hang.
`aliases.simbad_call` now tries CDS then Harvard with a 30 s timeout and raises
`SimbadUnavailable` with a pointer to `--simbad-cache`. The legacy path takes the cache
too (`Simbad.main_id`, key `main:<name>`), and the end-to-end test builds its cache from
the SIMBAD answers recorded from IDL, so it runs offline. A mirror switch cannot change
results: both serve the same database.
Seen the same evening once CDS was back: the Harvard mirror's TAP endpoint answered 504,
so the mirror is a weak backup; the cache is the reliable one.

## Air refractivity for VIS calibration (2026-10-26)

Science lead chose Colavita et al. 2004 (PASP 116, 876) as the source; the paper is kept
in `docs/references/`. It has no closed form for the IR water-vapour term, so
`airindex.py` carries Table 1 as data (10-nm averages; in-band lines ignored), splines it
in wavenumber per band, and applies eqs. (3)–(4) for the density scalings. Buck's
formula converts relative humidity to vapour density. Verified against the paper's own
numbers (tests). Dry air cross-checked against Ciddor 1996 (2×10⁻⁴). Decision: the free
parameter of the dispersion fit is the water-vapour density Q, with P and T from the
night's weather keywords (to be identified in the L1 headers). Design: `gui_plan.md` §8.6.
JDM's own earlier work on this lives in `~/IDLstuff` (MIRC/mirc_dispersion_test.script,
Play/chara_ldc.script, MYSTIC_MIRCx/2024May03_STS_Tests.script, the CHARA PoP table in
CHARA/CHARA_PLAN_V1.1.0/chara_plan.pro); the two-decimal N_d column comes from his CSV.

## Section F: run settings (agreed 2026-10-25)

- Averaging time (`--avg-time`, default 10 min) and run identifier (`--id`); the XFER
  name `<id>_<processing date>` stays as a run identifier (UT date is already in names).
- Previous bad flags: re-applied only within the same reduction directory, so exact
  matching (MJD, wavelength, u, v) as in IDL is fine. In Python they come from the review
  decisions file (`--decisions`, G1); IDL BADFLAG files are imported as decisions
  (`gui.persist.import_badflags`, same matching as `calibrate.apply_previous_badflags`).
- Interactive mode shows ONE setup form for all questions (settings + star table) instead
  of successive prompts; terminal version now, first screen of the future GUI.
- Oracle uses the stored runs' choices: Shepard 15 min/JDM, MYSTIC 2022Aug21 5 min/JDM.

## Output naming (agreed 2026-10-24)

IDL names grew piecemeal: MYSTIC nights get `MIRCX_L1`, `MIRCX_AIRPATHS`, `MIRCX_OIFLUX`
but `MYSTIC_L2` (checked MYSTIC/2022Aug21). Python: both prefixes from the instrument piece,
`<INSTR>_L1.<date>.<star>.ALL.oifits` and `<INSTR>_L2.<date>.<star>.<label>.<id>.<SPLIT|AVGnnm>.oifits`
with INSTR in MIRCX, MYSTIC, PIONIER, GRAVITY...; label `MIFRINGES_PYCAL`; no separate
AIRPATHS/OIFLUX files (both inside L1).

## Second oracle night: MYSTIC 2022Aug21 (oifits_jdm_normal_2024Apr02_coh15)

243 files, K_PRISM49, 10 channels, BEAMCOMB='MYSTIC'. Today's IDL L1 (merged and cleaned)
is bit-identical to the stored 2024 products. Sections A-D pass on both nights.
Found by this night only: IDL MEDIAN ignores NaN but not Inf (sorted as huge); the
pipeline writes flagged +inf VISAMP (e.g. TIC 216880966 OI_VIS row 223) - fixed in
`merge.idl_median`; +inf in data is a candidate `## WARNING` (pipeline output).

## Timing, sections A-D (2026-10-24, wall clock, same machine; seconds)

| Step | Shepard IDL | Py legacy | Py fixed (cached SIMBAD) | MYSTIC IDL | Py legacy | Py fixed (cached) |
|---|---:|---:|---:|---:|---:|---:|
| A names (SIMBAD) | 15.8 | 3.8 | 3.3 (21.2 uncached) | 11.4 | 6.4 | 4.4 (21.6) |
| B merge | 3.8 | 7.0 | 7.1 | 5.0 | 10.8 | 9.3 |
| C clean | 3.5 | 0.9 | 1.1 | 3.9 | 1.1 | 1.2 |
| D flatten | 1.6 | 1.6 | 3.0 | 1.7 | 2.5 | 4.7 |

IDL B and C include writing files; Python does not write yet. Python B reads each file
several times (survey, headers, tables): candidate optimisation. Fixed-path D is larger
(rows kept flagged, all channels) and includes astropy alt/az. Uncached fixed-path A runs
the robust SIMBAD checks (identifiers + neighbours) live.

## IDL bugs fixed in Python (no switch; identical results when the bug is not triggered)

- Section B merges files per header name, not per alias: two header names for one star
  on one night write the same L1 file and the second overwrites the first. Python
  merges per alias.

## Legacy quirks confirmed against the IDL oracle

Section B:
- IDL L1 merge of 2026-10-24 is bit-identical to the 2024 products' pre-deepclean backups
  (`MIRCX_IDL/ORIGINAL/temp_*`); section C later overwrites L1 files in place.
- `mircx_mjd2sec` goes through JD (mjd + 2400000.5), losing ~1e-5 s; Python reproduces
  the same arithmetic exactly.
- Airpath MJD on Shepard: 0 s after MJD-OBS for each star's first file, ~15 s for most
  others, and 0 s for 18 of 30 W Ser files (median over mostly empty rows).

Section A (reproduced in Python):
- `label` is always the output subdir name (`MIRCX_IDL`), not the night; it goes into
  L2 file names. Kept (Python: `MIFRINGES_PYCAL`).
- `mircx_aliascheck`: `str_replace` without `/global` turns only the first space into
  `_` before the SIMBAD query; the underscore retry query is commented out.
- `esopar` matches the keyword as a substring anywhere in a card (value/comment too);
  on several hits it takes the earliest `=` (a card with no `=` wins).
- `mirc_check`/`pionier_check` test the first file's full path, so a directory named
  e.g. `.../PIONIER_tests/` would flag MIRC-X data as PIONIER.

## Known legacy quirks to reproduce (from earlier attempt; unverified here)

- `mircx_gdt.pro`: unchecked `WHERE` returning -1 zeroes the last VIS channel of unflagged rows (confirmed in IDL 9.2: `a[where-empty]=0` sets the last element). Science lead: a bug. `group_delay(legacy=False)` zeroes only bad channels; moot for now since the fixed path no longer uses a group-delay test. Note IDL `hanning(8)` also gives the first channel zero weight.
- `mircx_cal.script`: tautological `t3.mjd eq t3.mjd` in averaged-T3 match.
- `mircx_v2_calchunkavg.pro`: hard-coded 20 min gap ignores `timegap` argument.
- T3 transfer scales switch to 10 h / 90 deg when median phase error > 10 deg and the change persists across later iterations.
