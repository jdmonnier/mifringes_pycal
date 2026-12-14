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
  typical and above usefulness floors (0.1; 20 deg) are warnings only. (Superseded 2026-12-12, see
  "Closure-phase cleaning and averaging".) Shepard: V2 10.8%,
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
- 2026-12-14 (science lead): the database is seeded from `mircx_calibrators.txt` (369
  lines, 368 stars) by `calibrators.import_idl_txt` and stays in this repository for now
  (no separate personal directory yet). Hand-derived lines (53) are source `user`;
  catalogue look-ups (316: Bourges2017/JMMC/SearchCal/Merand, most appended by IDL
  itself) are source `idl-catalogue`, which ranks after every live source, so they are a
  record, not a choice. All are H-band UD: for K data the catalogues still decide.
  Each entry keeps `notes` (how it was derived: data, nights, method), `author`, and
  `status`: published / internal (our unpublished work; 19 so far, from the reference
  text JDM_*, MIRCX*) / caution (4: 37 And, 7 And, HD 19267, HD 183793; never
  pre-selected as calibrators) / empty. A star may hold entries from several people;
  `calibrators.merge_db` appends another file's entries. The status labels of the import
  are a guess from the reference text (Claude), to be reviewed. Still planned: limb-
  darkened, ellipse and binary (with orbit) models, entries for several bands.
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

## G4b step 1: VISAMP calibrated (2026-10-27)

Decision 4 of `docs/gui_plan.md` section 13 ("calibrate OI_VIS now; VISAMP from V2
models; VISPHI through the dispersion module"). Default path only; the legacy path copies
OI_VIS raw, as IDL did.

- **Engine.** VISAMP is a third kind of cell ("vis", seed code 5) through the V2 machinery
  with the V2 scales: model |V| = sqrt(V2 model) from the same diameter draws (so the
  diameter sensitivities are half the V2 ones and correlated with them), systematic error
  per calibrator on VISAMP/model, chunk averages, bootstrap. Floors halved, since the
  fractional errors of an amplitude are half those of V2: transfer-function error floor
  0.0125 (V2 0.025), systematic-search floor 0.005 (V2 0.01). A non-finite VISAMP or
  VISAMPERR excludes the record from the amplitude cells only (FLAG_IN keeps the input
  flag); VISPHI is never touched here.
- **SPLIT.** OI_VIS keeps the input rows (minus those with nothing left), VISAMP divided
  by the transfer function with the error combination of V2 and the diameter components
  (NS_MI_DIAMERR rows for OI_VIS, OI_CORR over VIS2DATA, T3AMP, VISAMP), NaN where the
  amplitude cannot be calibrated; VISPHI, VISPHIERR and FLAG as input.
- **AVG (provisional).** One OI_VIS row per V2 block (VIS records take the group of the V2
  record with the same uv, time and channel): VISAMP averaged like V2; VISPHI as the
  1/err^2-weighted circular mean of the raw phases, error inflated by sqrt(chi2) when
  chi2 > 1.25. Raw differential phases carry a group-delay slope per record, so this
  average is a placeholder: on Shepard the median VISPHIERR of the blocks is ~11 deg
  against 2.5 deg per record. The dispersion module (G4b steps 2-6) replaces it.
- **Checked** on the synthetic night of `tests/test_vis_calibration.py` (VISAMP =
  sqrt(V2) + noise): calibrated VISAMP^2 equals calibrated V2 at the noise level, the
  fractional error ratio is ~0.5, the OI_VIS diameter sensitivities are half the V2 ones,
  a NaN VISAMP keeps its phase. Shepard end to end: 400 cells in 1.7 s.
- `covariance.lowrank` includes OI_VIS only when NS_MI_DIAMERR has OI_VIS rows (legacy
  files: raw VISAMP, left out).
- **Deepclean validity rule, built 2026-10-27 (JDM: "fix this!").** The fixed path now
  judges input data per quantity and channel (`deepclean.invalid_quantities`): VISAMP,
  VISPHI, T3AMP, T3PHI, V2 invalid where the value or error is not finite or the error is
  <= 0; one of a pair invalid -> NaN with its error, record kept; both, V2 or T3PHI
  invalid -> FLAG (T3PHI is the record: the GUI's quantity model has NAN_T3AMP only).
  The result carries `nan_mask` {table: {column: (nrow, nw)}}, applied by `apply_clean`
  and logged per star; `replay.clean_layers` (GUI) still reads only the row sets in
  `nan`, so these input NaNs do not appear in its auto-NaN layer yet (a 3-line change
  for the GUI session). Legacy path unchanged (section C oracle still passes). Shepard:
  W Ser, 1 VISAMP and 9 VISPHI points kept as NaN; MYSTIC 2022Aug21: TIC 216880966, 20
  and 17.

## G4b steps 2-6: differential phases through the dispersion model (2026-10-27)

JDM's answers to the open questions of `docs/gui_plan.md` section 13 (2026-10-27):
1. **T and P:** the relevant air is the laboratory's (delay lines), nearly constant over
   a night; the model is tuned on the calibrators anyway, so precise T and humidity are
   not critical. Decision: per-night constants (CHARA defaults 820 mbar, 290 K;
   `--air-pressure`, `--air-temp`), humidity Q fitted.
2. **STS:** both reference nights do have STS files (2023Jul26: 10, OBJECT set from
   STS_IR_FOLD; 2022Aug21: 36); my earlier statement that they had none was wrong. The STS
   bypasses the delay lines, so its records have equal air paths: dL = 0 whatever the
   carts read. The fibre mismatch is constant all night; it is modelled per telescope
   (one reference), a baseline seeing the difference. Without STS: a polynomial per
   telescope fitted on the calibrators. This STS use is CHARA/MIRC-X/MYSTIC specific;
   other combiners never get it. (JDM: STS may also serve closure phases when the on-sky
   calibration is noisy; not built.)
3. **VISPHI offsets:** closing the offsets on T3PHI is "cool if possible" but not always
   possible (baselines without triangles); for now fit out a differential OPD and record
   what was removed in the header. Decision: offset + residual group delay per record,
   recorded in `NS_MI_GDT` and the header; T3PHI closing left open.
   **XFER product (JDM):** an OIFITS per target holding every reference quantity used
   (V2, VISAMP, T3AMP, T3PHI, VISPHI transfer functions at the target's points): doubles
   the file count but is a tangible record. Built: `...XFER.oifits` (off with
   `--no-xfer-files`).
4. **Group-delay cleanup on binaries:** explained (a photocentre shift puts a slope into
   VISPHI that the per-record delay removal would absorb); per-star switch built
   (`--no-gd-cleanup STARS`, offset only), default on for every star.
5. **Combiner case statements:** JDM expects them in places. Decision: one instrument
   profile (`instruments.py`, from OI_ARRAY.ARRNAME: cart keywords and factor, phase
   sign, internal source and its uses, laboratory air defaults) read by generic code,
   not branches through the code. GENERIC profile: no air term, fibre from calibrators.

Built (`dispersion.py`, `instruments.py`, "vphi" cells in `transfer.py`, SPLIT/AVG/XFER
in `calibrate.py`, `report.make_dispersion_pdf`; methods.md section 10 has the model):
- model per record: s dL (D + Q V) + fibre polynomial per telescope (orders 2, 3;
  fewer with < 4 channels) + offset + slope, all linear; circular Gauss-Newton on angle
  differences with the per-record nuisance eliminated analytically (a night in < 1 s);
  reduced-chi2 outliers (25x median) left out of the law only;
- order of operations as agreed: fibre from STS (when present for every telescope),
  Q from the calibrators with the fibre fixed (plus a calibrator-only fibre fit for
  comparison), law removed from every star with its own dL, then offset + residual
  group delay per record; targets never get a free curvature term;
- transfer phase: the calibrators' residual phase through the cell engine as a fourth
  kind "vphi" (seed code 6; T3PHI machinery with unit amplitude, T3 scales, 10 h/90 deg
  fallback), subtracted in SPLIT, circular mean in AVG with the transfer error in
  quadrature;
- recorded: header cards NS_MIDSP, NS_MIP, NS_MIT, NS_MIQ, NS_MIQER, NS_MISG0, NS_MIFSR,
  NS_MIFOR, NS_MF<tel>_<j>, NS_MIGDT; table NS_MI_GDT (MJD, STA_INDEX, AIRPATH m, GD um,
  GD_ERR, OFFSET deg, OFFSET_ERR, CHI2, NDOF, NVALID, METHOD, USED_IN_LAW);
- `DISPERSION.<night>.MIFRINGES_PYCAL.<id>.pdf`: the law, the air check, per-baseline
  rms after each step and chi2, fibre terms STS vs CALS; curvature vs dL with the law;
  residuals vs wavelength; group delay vs time; fibre terms per station.
- **Air check and phase sign (Shepard).** Measured curvature per metre of air path on
  the calibrators -819 +- 10 deg/um^-2 against +835 from the dry table at 820 mbar,
  290 K: the dry-air model is right to 2%, and the pipeline's VISPHI sign is opposite to
  2 pi sigma N dL with dL = 2 (cart_B - cart_A). Profile `phase_sign` = -1 (CHARA). With
  it Q = 3.3 +- 0.3 g/m3 (23% RH at 17 C); without, the fit had pushed Q to 119 g/m3.
  The check is printed on page 1 of the PDF for every night.
- **JDM's review of the first PDF (2026-10-27): "didn't look good at all; I would
  expect a much better fit"; suggested fitting a 2nd/3rd-degree polynomial per record
  and plotting its x^2 coefficient against the air delay, plus a fixed offset per
  telescope pair.** Done, and it found two things. (a) The calibrator visits sat off the
  STS-based law by up to +-20 deg at the band edge per baseline, and the offsets
  decompose per telescope (rms 11.8 -> 2.0 deg at the edge): a fixed air path per
  telescope between the sky beam and the STS beam, L0 = -3.2, 6.7, 2.7, 9.3, -2.2 m
  (S2, E1, E2, W1, W2 vs S1), now a law parameter fitted on the calibrators with the STS
  fibre fixed (header NS_ML0_<tel>; the water-vapour part of L0 is neglected; without
  STS the fibre polynomial absorbs it). (b) About 18% of the calibrator records carry
  7-15 deg of structure (mostly large negative group delays: poorly tracked fringes);
  the chi2-relative outlier cut (25x a median itself inflated by them) kept most of them
  in the law. Now robust reweighting: a record's weight falls as (2 s/rms)^2 beyond
  twice the median residual rms s and is 0 beyond 6 s; calibrator records get VISPHIERR
  inflated by sqrt(chi2/dof) of their cleanup so they weigh little in the transfer phase
  (targets keep their errors). With both: Q = 1.8 +- 0.1 g/m3, air check -818 +- 2 vs
  -825 (1%), 1652 of 2016 calibrator records used, residual rms 2.2 deg over them (STS
  1.1 deg), per baseline 2-6 deg rms at the band edge about the law. Also fixed on the
  way: the normal matrix is solved on a column-scaled system (the x^3 column is 1e-13
  of the Q column in size; the pseudo-inverse was dropping it), and only exactly
  unconstrained parameters are dropped. The Colavita table is used to 1.970 um (MYSTIC
  K_GRISM981; science lead 2026-12-13: extrapolate) by extrapolating the spline up to
  0.05 um past a band edge (was 0.03, for 1.998 um). W Ser (interacting binary):
  rms 27 deg, real signal. MYSTIC 2022Aug21 (K, 10 channels, 36 STS files): Q = 4.9 +-
  0.03 g/m3, L0 = -13.5, -9.6, -10.7, 3.2, -5.9 m, calibrated phases 1.6-2.3 deg rms
  against 1.1-1.8 deg errors. A PDF failure no longer aborts a run (logged error).
  **For JDM to judge from the two PDFs:** the per-record chi2/dof (3-12 per baseline
  with the pipeline's VISPHIERR), the physical meaning of L0 per beam, and the K-band
  humidity error (0.03 g/m3 is the formal error of a linear fit).
- **JDM, 2026-10-27, on the fixed air paths:** "there is indeed a bit more air in each
  telescope that is fixed compared to STS", of order metres, constant per night; PoPs
  are in vacuum; the double pass of the carts is accounted for (dL = 2 x delta cart; the
  air check confirms the factor). The headers carry the CHARA baseline model per
  telescope: `CHARA <tel>_AIRPATH` (S2 0.57, E1 4.25, E2 3.68, W1 1.84, W2 2.41 m,
  identical on both nights and in every PoP configuration), `_LIGHTPIPE`, `_POPPATH`,
  `_BEAMPATH`; the fitted L0 do not match AIRPATH on either night (the STS path is not
  in that model), so AIRPATH is a prior at best, not used yet. Per-visit fits: on
  Shepard the four visits after UT 7.5 agree to ~0.5 m per telescope; the two before
  (other PoP configuration) give W1 +17.5 and E1 +9.2 instead of +8.7 and +6.0, with
  0.1 m errors. Not the PoPs (vacuum), not the LDCs (LDC_<tel> keywords constant all
  night, zero on MYSTIC; 1 mm of fused silica mimics ~4.4 m of air at H, ~24 m at K,
  so the LDC glass is part of the per-night term). **Resolved the same day (JDM:
  "keep digging"):** the per-visit offsets have the dry-air spectral shape (misfit
  <= 0.4 deg) and equal -h_tel x delta(sec z) for all five telescopes, h the station
  heights (OI_ARRAY STAXYZ z: W1 -10.8, E1 -5.9, E2 -2.8, S2 +0.6, W2 +0.5 m vs S1):
  the light to a lower telescope crosses (h_ref - h_tel) sec z more ground air, which
  the delay lines compensate with laboratory air. Added to dL with no free parameter
  (same P, T, Q as the lab, constant over the night; JDM: outdoor air changes more than
  the lab's but a per-night constant is what we can assume; a free scale came out
  1.10 +- 0.01 and a separate outdoor vapour density did not lower the residual).
  Shepard: per-visit air paths now agree to ~1 m from sec z 1.0 to 1.7, residual rms
  2.23 -> 1.82 deg over the records used, the night's L0 -2.7, +0.2, -0.4, -2.0, -1.6 m,
  Q 1.13 +- 0.10 g/m3 (`NS_MIATM` HEIGHT, `NS_MI_GDT.AIRATM`; model pycal-dispersion-2).
  MYSTIC 2022Aug21: all calibrators at sec z 1.02-1.18, no lever arm; its visits still
  sit 2-5 m apart per telescope across four PoP configurations (open).
- **Residual dissection of the calibrator phases (2026-10-27, JDM: "there still seems
  a lot of residual... keep digging").** After the law (16 global parameters: Q, 10
  fibre coefficients, 5 fixed air paths; offset + slope per record), per-file
  decomposition of the residual into telescope terms, closure on triangles, spectral
  shape tests (dry, vapour, x^2, x^3, free), regression on the group delay, per-star
  and per-visit refits and a header scan gave: (a) the atmospheric height term above
  (the dominant structured residual); (b) HD 166126 (H 6.1, tau0 5-12 ms) is bad data
  (25-75 deg per record), rightly excluded; HIP 101341 a binary; (c) what is left:
  rms 1.8 deg over the records used vs median VISPHIERR 0.8 (STS 1.1 vs 0.45, uniform
  over channels: the pipeline's phase errors are ~2x too small); a per-telescope
  curvature wandering by 1-3 deg at the band edge on minute timescales (lag-1
  correlation 0.5 at 36 s), larger on fainter stars, not of the vapour shape (so not
  atmospheric water vapour); a +1.2 deg static step at the 1.57 um channel on all sky
  baselines (not STS; 40% correlated with the group delay: a 1-2 nm wavelength-table
  effect), removed by the transfer phase anyway; SAO 52164 (H 6.3) 1-3 m of air off the
  others at the same airmass; MYSTIC's visit offsets. Not modelled: a per-channel
  wavelength correction (explains 6% of the residual variance) and per-channel error
  inflation (candidates if JDM wants them).
- **HIP 101341 (Shepard calibrator) is a binary (JDM: "good catch").** Its calibrated
  differential phases show smooth, repeatable +-20-40 deg structure across the H band
  on the long baselines (E1-S1, E1-W1, E1-W2, S1-E2, W1-E2; about one cycle over the
  band at 300 m, i.e. a separation of several mas) and nothing on the short ones; V2
  0.4-0.5 on the long baselines. It should leave the calibrator list (phases and V2);
  not done in the calibrator database yet (JDM's call).
- **Closure-phase (T3PHI) systematics, PRIME:** the spectral-window-smearing memo tests, the
  closure-drift model (per-baseline wavelength offset x smoothed VISPHI group delay), the Gardner
  alt/az comparison and the Shuai polarisation-model work moved to `~/AI/PRIME` (HANDOFF.md) on
  2026-10-27; pycal keeps only the VISPHI calibration. Lesson kept here: never close VISPHI; T3PHI and
  VISPHI share per-file noise (lag test); sky files are `*_oifits.fits` only.
- **Two-combiner night 2023Oct04 (ups And, 9 h, three PoP configurations; 2026-10-27).**
  H (MIRC-X H_GRISM190, 34 ch): red chi2 1.17 over 7895 records, L0 constant to 0.4 m across
  the PoP changes (PoPs are in vacuum and do not matter), air check -830 vs -818, wavelength
  table right to 0.4 nm. K (MYSTIC K_PRISM100, 21 ch): red chi2 8.3; fitted humidity 5.65 vs
  3.15 g/m3 in H for the same lab air (Mathar 2007 and the Colavita table agree in shape to
  1e-4, so this is not the table); a per-file per-telescope curvature term (40% of the K
  variance, lag-1 autocorrelation 0.8 at 30 s, uncorrelated with H file by file, so after the
  dichroic, not atmospheric water-vapour seeing and not lab T/P/RH drift, which the hourly Q
  and the white per-file air scale exclude); and a static sky-vs-STS term of +7 to +11 m of
  K-air equivalent on every S1 baseline that is absent in H. Air is excluded by H; fused
  silica/BK7 fit worse than air in K; a CaF2-like material (weak H dispersion, strong K
  dispersion, K/H air-equivalent ratio 17) of ~1.5 mm in the S1 sky path fits both bands.
  JDM's list of sky-only per-beam glass: switchyard vis/IR dichroic, lab-AO dichroic,
  telescope WFS dichroic (IR dichroic normally, 50/50 when SPICA runs), possibly the LDC
  (used with SPICA, not always in the headers). STST (Six Telescope Star Tracker, 4%
  beamsplitter per beam, installed mid-Aug 2022; header `MIRC STEPPER STST_IR_FOLD POS`
  3000000 = in) is in during the STS and out on sky on 2023Jul26 and 2023Oct04, in for both on
  2022Aug21; not the L0 cause (2022Aug21 offsets are the largest). Beam order identical on
  the two MYSTIC nights. Open: which upstream element is CaF2-like and per beam; whether the
  K per-telescope minute-scale term is in MYSTIC's warm optics. Scripts: ~/AI/PRIME/scripts/.
- **Wollaston night 2022Oct21 (ups And, both polarisations reduced separately, both combiners;
  2026-10-27).** The K per-telescope per-file curvature term is the same in each polarisation
  alone (per-file correlation 0.6-0.9, difference rms 1 m vs 2.4-3.9 m signal, autocorr 0.5-0.7)
  and as large as in natural light, so it is not a polarisation-mix / fibre-birefringence effect
  (fibre thermo-optic and length-mismatch temperature effects are also negligible: 0.1 m and
  1e-4 relative for 5 K). It is weakly shared with H (per-file corr 0.1-0.3, slope ~1 m/m on
  S1, S2; H term 0.6-1.3 m), so a minor achromatic part may be real air and the rest is K-only.
  The static sky-vs-STS K term is the same a year apart and in both polarisations (S2 -12.8,
  E1 -5 to -8, E2 -8 to -10, W1 -5 to -7, W2 -6 to -7 m vs S1; i.e. S1 +7 and S2 -6 relative to
  the E/W four), absent in H, with LDC headers zero on 2022Oct21/2022Aug21 and nonzero constant
  on 2023Oct04 (so not the LDC as recorded) and identical beam order: a permanent per-beam
  K-dispersive element on the S1 and S2 trains (candidate: their telescope/WFS dichroics or
  windows being a different substrate, CaF2-like). The K "humidity" is 5.65, 5.65, 5.73 g/m3 on
  three K datasets a year apart while H gives 1.1-3.4: the K vapour term absorbs a constant
  air-path-proportional dispersion, not humidity. Per-polarisation static differences are 1-2 m
  (K) and 2-4 m (H), handled by the per-polarisation transfer function. Scripts: ~/AI/PRIME/scripts/pol_test.py.
- **Closure-phase bias trick on ups And 2023Oct04, both combiners (2026-10-27).** T3PHI after
  a static per-(triangle, channel) transfer: H 2.3 deg rms (34 ch, R=190, median error 2.75,
  white in time, channel errors fully correlated so the per-record offset scatter equals the
  per-channel error), K 0.79 deg (21 ch, error 0.56). K has a real slow component: per-record
  offsets binned to 20 min have rms 0.42 deg against 0.14 expected (3x), lag-1 autocorrelation
  0.55, and are correlated between triangles whether or not they share a baseline (+0.27 /
  +0.17), i.e. largely common-mode. None of the VISPHI-derived predictors explains it: the memo
  terms (K*O, S*mO, S*D, exact R at S=0.25, per-channel K_c, S_c) remove <= 3% of the variance,
  the closure of the smooth VISPHI fit nothing, the closure of the group delays nothing for the
  offsets (slope series corr +0.25 in K, 3% of variance), and the three telescopes' VISPHI
  curvature wander 6% (K) / 1% (H). The predicted memo bias at S=0.25 is 0.02-0.15 deg on this
  bright, well-tracked star, an order of magnitude below the T3PHI noise and drift, so the
  trick has nothing to correct here; the K closure drift of ~0.4 deg on 20-min scales is a
  separate, common-mode effect (cf. Shuai et al. on pipeline/detector closure biases). Scripts:
  scratchpad dig/t3_upsand.py, t3_analysis.py; figure dig/t3_upsand.png.
- **K wander: correlation hunt (ups And 2023Oct04, 2026-10-27).** The per-file per-telescope
  curvature term (2.5 m air-equivalent, 3.2 deg at the K band edge, decorrelation 5-10 min, so
  not removable by calibrator interpolation; per-telescope self-calibration at the record's own
  time removes 40% of the K residual variance, 10% in H) was correlated, after removing hour-scale
  trends from both sides, with OI_FLUX level and spectral slope per telescope, header seeing and r0
  per telescope, the group delays, VISAMP and VIS2 of its baselines, the pipeline coherence times,
  the lab and dewar temperatures (which vary by < 1 K / 0.02 K): nothing above |r| 0.33, no dominant
  correlate. Cross-talk between fringe peaks: correlations with the amplitudes of fringe-frequency
  neighbours (MYSTIC v-groove positions 4, 6, 13, 18, 24, 28) are lower (median |r| 0.06) than with
  non-neighbours (0.13), so no cross-talk signature. The per-baseline fast scatter scales with
  1/VISAMP (r 0.83), i.e. is measurement noise; the weak 0.2-0.4 correlations of several baselines
  with the E1 long-baseline amplitudes are a common fringe-quality (seeing) proxy with
  baseline-dependent sign, the only lead left. Without an STS the static term per telescope fitted
  from the calibrators does as well or better (H 2.48 vs 2.56 deg, K 2.23 vs 2.31). Scripts:
  ~/AI/PRIME/scripts/k_correlates.py.
- **The K per-telescope curvature wander is atmospheric water-vapour seeing (2026-10-27, JDM's
  question "some kind of water vapor on the mountain?"); this RETRACTS the earlier "not atmospheric
  water vapour" statements above.** The slow (5-30 min) part of the wander difference between two
  telescopes grows with their physical separation as a power law: index +0.87 (log-log corr 0.98)
  on 2023Oct04 K, +0.54 (0.88) on 2022Aug21 K, +0.69 / +0.62 (0.98) on 2022Oct21 K pol1/pol2;
  Kolmogorov gives +0.83. From 0.6 m of air-equivalent at 34 m (S1-S2) to 4.8 m at 331 m (S1-E1)
  on 2023Oct04; telescopes 34-66 m apart wander together (r 0.9). In H the slow part is zero on
  every pair on every night (index ~0.1), as expected since a vapour column disperses 11x less in H
  in air-equivalent metres; that is also why the H-vs-K file-by-file correlation (0.1-0.3) was
  consistent with full sharing at H's noise and did not exclude vapour, which I had mis-read. The
  differential column at 300 m is 25-40 g/m2 rms (0.03-0.04 mm of precipitable water), a few
  degrees at the K band edge per record, decorrelating in 5-10 min. Being telescope-based it
  cancels in closure phases, cannot be calibrated by calibrators (decorrelation faster than any
  cadence) and is the K differential-phase floor per record unless self-calibrated: fitting one
  vapour column per telescope per record (5 params/file, Colavita vapour spectral shape) removes
  31% of the K residual variance (2.30 -> 1.92 deg), the dry shape 22%, free x2+x3 per telescope
  47% (2.30 -> 1.68). Cost of the self-calibration: the object's own chromatic phase loses its
  telescope-based projection at those shapes (5 of 15 baseline dof). Decision proposal: offer it as
  an explicit K option in the dispersion step ("wet-seeing self-calibration", vapour shape), off by
  default; document the floor and inflate K VISPHIERR otherwise. Scripts: ~/AI/PRIME/scripts/
  (structure-function test in the pycal decisions thread; k_correlates.py).
- **Correction on the K "humidity" (2026-10-27, late).** Across twelve ups And K data sets (2021Oct
  17/18/20/21, 2022Aug21, 2022Oct21 pol1/pol2, 2023Oct03-07) the fitted Q ranges 2.6-6.3 g/m3 and the
  water-vapour-seeing amplitude at 331 m tracks it (r = +0.83 over nine long nights). So Q does measure
  the night's humidity after all; the three equal values (5.65) were the same season. The K air term
  still needs the per-night empirical shape for the residual the tables do not reproduce, but the
  vapour amplitude itself is physical. The wet-seeing structure function appears on every night with
  Q >= 3.5 and is absent on the two driest. Full analysis: ~/AI/2026Water_Vapor_Seeing (paper project).
- **K humidity Q is the outdoor vapour density (2026-10-28).** ERA5 reanalysis 2 m dew point at Mount Wilson
  (no station archive covers 2021-2023: NWS KMWS has a 2016-2023 gap in NOAA, the observatory stations keep no
  public history) averaged over each night's observing window gives 0.9-8.1 g/m3; the fitted lab Q follows it
  at r = +0.91 over nine ups And nights, the wet-seeing amplitude at r = +0.73; with the Mount Harvard station
  1 km from the array (summit-equivalent to 0.6 g/m3) the two become r = +0.94 and +0.89. So Q is physical and could be
  seeded from a weather record when a night has too few calibrators to fit it. Details:
  ~/AI/2026Water_Vapor_Seeing (README, memo §10, `scripts/weather_vs_amplitude.py`).

- **Not propagated:** the errors of the law and of the per-record cleanup (follow-up,
  analytic model errors); dispersion view in the GUI (G4b item 7, with the GUI session).
- Timing: the dispersion step is ~4 s on Shepard (2700 records); the XFER files add
  ~1 s per target; the 20 s per target of a full run is the SPLIT/AVG PDF plotting.

## Closure-phase cleaning and averaging, default path (2026-12-12, science lead)

Found on W Ser (Shepard): AVG T3PHIERR twice IDL's (median 11.8 against 7.3 deg) and phases
pulled, although per-record SPLIT errors were identical to IDL's. Cause: deepclean v1 kept
66 T3 records IDL removed (lost-fringe records, phases random across channels, erratic
errors), and the average (mircx_complex_avg) is not error-weighted.
- Error rule restored to what was agreed 2026-10-25: cut when the error is above its floor
  (0.1; 20 deg) AND more than 3x typical (`ERR_FACTOR = 3`). The "warnings only, 10x" rule
  of the v1 summary was never agreed. T3AMPERR failures NaN only T3AMP.
- New test `t3coherence`: circular scatter of T3PHI across channels > 40 deg and > 3x the
  local median removes the record (>= 4 channels).
- AVG T3 (default path): `transfer.complex_avg_robust` replaces the port of
  mircx_complex_avg: phase from unit phasors weighted by 1/err^2, errors floored at the
  block median (as the V2 average), 4-sigma clip from the median phasor when >= 4 points;
  amplitude as before over the kept points. Calibrator chunk averages unchanged.
- Shepard after the change: removed V2 9.6%, T3 1.0% (W Ser T3 27/188; calibrators 0, HD
  218393 5). W Ser AVG median T3PHIERR 4.9 deg (IDL 7.3), T3AMP 1.134 (IDL 1.144); other
  targets within 0.1 deg and 2% of before. Legacy path untouched.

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
VizieR lookups (JSDC, Kervella) use the same order, CDS then `vizier.cfa.harvard.edu`
(2026-12-13: CDS VizieR returned 404 while Harvard answered).

## Air refractivity for VIS calibration (2026-10-26)

Science lead chose Colavita et al. 2004 (PASP 116, 876) as the source; the paper is kept
in `docs/references/`. It has no closed form for the IR water-vapour term, so
`airindex.py` carries Table 1 as data (10-nm averages; in-band lines ignored), splines it
in wavenumber per band, and applies eqs. (3)–(4) for the density scalings. Buck's
formula converts relative humidity to vapour density. Verified against the paper's own
numbers (tests). Dry air cross-checked against Ciddor 1996 (2×10⁻⁴). Decision: the free
parameter of the dispersion fit is the water-vapour density Q, with P and T from the
night's weather keywords (to be identified in the L1 headers). Design: `gui_plan.md` §8.6.
Band edges (science lead, 2026-12-13: extrapolate). Table 1 has a gap from 1.75 to
2.00 um (1.9 um water band) and no formula for the vapour term, so channels below 2.00 um
have no coefficients. MYSTIC K_GRISM981 reaches 1.970 um (13 channels); they take the
K-band spline continued up to 0.05 um past its first point (`airindex.BAND_PAD`, was 0.03
for 1.998 um). Dry air is safe there (Ciddor to 2.5 um); the vapour term changes slowly at
the edge but in-band lines, ignored by the table, grow toward 1.9 um. Only VISPHI is
affected. Alternative checked 2026-12-13 and not adopted: Mathar 2007 (J. Opt. A 9, 470;
arXiv physics/0610256 v2, Table I), one 5th-order polynomial in wavenumber over 1.3-2.5 um,
so no gap, but it is a smooth fit through the 1.4 and 1.9 um bands, not data inside them.
At 820 mbar, 290 K, Q = 3 g m^-3 it agrees with Colavita on dry air (1e-4 in N; curvature
within 0.5% in H, 6% in K) but its water-vapour curvature in K is 1.8x Colavita's (0.20
against 0.11 deg per metre rms over 2.0-2.4 um). The two cannot both be right; adopting
Mathar would rescale every fitted Q by ~0.55. Open test: fitted Q against a measured lab
humidity. A HITRAN line sum of our own would settle the 1.97-2.00 um channels.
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
