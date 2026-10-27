# moifits_helpers

Routines written in this repository that belong, in the end, in
[moifits](https://github.com/jdmonnier/moifits) (Michigan OI-FITS Tools; JDM with Rohan).
They live here, ready to lift, until ground rules with the moifits developers are agreed.

## Scope (what goes here) — the scope of moifits

Anything repeatable, general purpose and useful to an interferometrist, not only to this
pipeline: OIFITS readers and writers (OIFITS 2, custom `NS_*` tables, `OI_CORR`); OIFITS
tools (merging, filtering, covariance expansion, uv utilities); plotting tools (a tidy
PDF or figure from any OIFITS file, robust axis ranges, colour and marker conventions);
physical models (air refractivity, uniform-disc and other visibility functions and their
derivatives); fitting utilities. **Not** here: instrument specifics (CHARA geometry,
MIRC-X header keywords), pipeline state, IDL legacy behaviour, the calibrator database or
the alias table.

Each time a function could go either way, the agent asks JDM "moifits_helper or pycal?"
before writing it, so it is written the right way from the start.

## Conventions — JDM's MIFRINGES design brief, not moifits' current code

The rules are `~/PYTHON/MIFRINGES/mifringes/docs/mifringes_design_brief.md` (with
`AGENTS.md` and `docs/development_workflow.md` beside it). The points that apply to a
helper library:

- **Functional, data-oriented.** Explicit inputs and outputs; no hidden mutable state,
  deep inheritance, mixins, large stateful objects or clever opaque interfaces.
  Dataclasses only as transparent containers for results, configuration or metadata.
- **Module organisation.** A small number of coherent modules grouped by scientific
  role, each holding several related functions. No giant file, no one file per tiny
  helper. Extract a helper only when it is reused, has independent scientific meaning,
  simplifies testing, hides messy I/O, or makes a long function much clearer. Readable,
  linear scientific code with comments beats a maze of one-line helpers.
- **I/O separate from computation.** Pure numerical functions take arrays or astropy
  Tables and return values; reading and writing files happens in separate functions.
- **Paths.** Never assume the working directory; no machine-specific paths in code.
- **Large data.** Process one unit at a time (file, target, wavelength block); never
  require a whole night in memory. `process_one_*` separate from `process_many_*`
  orchestration; serial and correct first, parallel later as an outer layer.
- **Durable formats.** FITS/OIFITS for astronomy products, JSON for summaries and
  provenance, CSV for human tables, YAML for configuration, NPZ for small test arrays.
  No pickle.
- **Plotting.** Numerical modules never call plotting libraries. Plot functions take
  arrays and return a figure or write a report; Matplotlib with `PdfPages` is the
  contained batch backend; never from multiple threads.
- **Tests.** Unit tests for pure functions with explicit numerical tolerances;
  characterisation tests against frozen golden outputs where a reference exists. No
  scientific behaviour change without a test.
- **Dependencies.** numpy, scipy, astropy, matplotlib. Nothing from `mircx_pycal`.
- **Documentation.** Markdown for operational notes; method text that may become paper
  text goes to Quarto later. Keep docs minimal and expand on need.

## Candidates already in pycal (to migrate when agreed)

| pycal location | helper | notes |
|---|---|---|
| `covariance.py` | low-rank covariance, Woodbury χ², `OI_CORR` expansion | moifits `oichi2` should use it for correlated errors |
| `merge.read_tables`, `calibrate.write_l2` | OIFITS 2 read/write with custom tables | moifits `readoifits`/`writeoifits` have no `NS_*`/`OI_CORR` yet |
| `airindex.py` | infrared air refractivity (Colavita 2004) | pure physics; the dispersion module will use it |
| `report.panel_range`, `_colour`, `_marker` | robust ranges, colour-blind palette, markers | any OIFITS PDF |
| `report.ud_visibility`, `fit_ud` | uniform disc and fit | moifits has `visibility_ud`; reconcile |
| `transfer.mod360` | angle wrap | moifits has `mod360`; reconcile |
