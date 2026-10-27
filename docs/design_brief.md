# pycal design brief

The coding rules for this repository. They are JDM's MIFRINGES design brief
(`~/PYTHON/MIFRINGES/mifringes/docs/mifringes_design_brief.md`) applied to a calibration
pipeline, plus the rules pycal's own history showed were missing. Science scope and
acceptance rules are in `SCOPE.md`; this file is about how code is written.

## Style

- **Functional and data-oriented.** Functions with explicit inputs and outputs. No hidden
  mutable state, deep inheritance, mixins or large stateful pipeline objects. Dataclasses
  (or plain dicts of arrays, as pycal's tables are today) only as transparent containers.
- **Modules.** A small number of coherent modules grouped by pipeline role (`merge`,
  `deepclean`, `transfer`, `calibrate`, `report`, …), each with several related
  functions. Split a module near 800 lines or when it takes on a second scientific role.
  No one-file-per-helper.
- **Extract a helper only when it** is reused, has independent scientific meaning,
  simplifies testing, hides messy I/O, or makes a long function much clearer. Readable
  linear code with comments beats a maze of one-line helpers.
- **I/O separate from computation.** Pure numerical functions take arrays or astropy
  Tables and return values; reading and writing happens in separate functions
  (`merge.read_tables`, `calibrate.write_l2`).
- **Type hints on public functions**; optional inside. They are documentation and let the
  editor catch mistakes; they cost nothing.
- **Logging, not printing.** `log = logging.getLogger(__name__)` per module; the CLI sets
  the level. Library code never prints.
- **Paths.** Never assume the working directory. Machine-specific paths come from
  options or configuration, never from code (the IDL-tree paths in tests and the oracle
  runner are the documented exception: they describe where the frozen reference lives).

## Numerics

- **Random numbers:** an explicit RNG object is passed in, never `np.random` globals. On
  the fixed path each unit of work (cell) seeds itself from (night seed, kind, group,
  channel) so a partial recomputation reproduces a full run. The legacy path reads IDL's
  recorded streams.
- **Precision:** float64 everywhere in the fixed path; float32 only where the legacy
  path must reproduce IDL single precision (`F32` in `deepclean`/`transfer`), and tests
  say which. Storage follows the OIFITS column types.
- **Missing data:** OIFITS `FLAG` marks a bad record; NaN in one column marks one bad
  quantity (T3AMP, VISAMP, VISPHI) with the record kept; no sentinels (-1, 0) in new code.
  Legacy sentinels are translated at the boundary.
- **Angles** in degrees in tables and function signatures, wrapped with `mod360`;
  wavenumber in µm⁻¹; units in names when ambiguous (`diam_mas`, `wave_um`).
- **Tolerances are explicit** in every numerical test, with the reason (single
  precision, Monte-Carlo noise, interpolation).

## Legacy boundary

Port the science, not the code. The IDL pipeline is a frozen oracle (`idl_oracle/`,
read-only tree), matched bit for bit behind `--legacy-quirks`; confirmed bugs are fixed
on the default path and recorded in `docs/decisions.md`. Every ported function cites its
IDL file and line range. The legacy path is frozen in `mircx_pycal/legacy/` (GUI phase
G0, 2026-10-26) so the live engine can change shape without touching it.

## Data and performance

- One unit at a time (file, star, baseline/triangle, channel); never a whole night in
  memory when avoidable. `process_one_*` separate from `process_many_*`; serial and
  correct first, parallel later as an outer layer with explicit memory limits.
- Measure before optimising: the timing ledger in `docs/decisions.md` (from the
  `timed()` context manager) says where the time goes.
- Durable formats: OIFITS 2 for products and checkpoints, JSON for decisions and
  provenance, CSV for human tables, YAML for configuration, NPZ for small test arrays.
  No pickle.

## Contracts and provenance (recorded, never enforced)

Two different things, kept apart:

- **The interface contract** is what a stage needs from its input to compute something
  valid: table names, columns, dtypes, units, shapes, and the few invariants without
  which the calculation is immediately wrong (identical wavelength tables before a
  merge; a calibrator model for every channel). It is checked once, at the boundary, in
  one place per stage, with an error naming exactly what is missing or inconsistent.
  Anything that satisfies the contract is accepted, whatever made it: another
  instrument's pipeline, a hand-edited file, yesterday's code.
- **Provenance** is how the input came to be: code version (git hash), parameters,
  upstream files. It is written into every product (header keywords plus the `NS_MI_*`
  tables: CALINFO, DIAMERR, CLEANLOG, GDT, AIRPATH), so a reader can rebuild what was
  done from the file alone, and it is reported. It is **never** a reason to refuse work.
  A provenance mismatch is a diagnostic (a logged warning, a line in the summary), not
  a gate. No checksum, cache-identity or "same version upstream" checks; if a method
  changes, use a fresh output directory.

Lesson from MIFRINGES (JDM, 2026-10-26): code that gated on provenance broke constantly
although the data interface was unchanged. An internal change that keeps inputs and
outputs the same, in variables and types, must not require the input data to be
regenerated.

## Plotting

Numerical modules never import a plotting library. Plot functions take arrays or tables
and return a figure or write a report. Matplotlib with `PdfPages` is the batch backend
(`report.py`); pyqtgraph is the interactive one (GUI). No plotting abstraction layer
between them, and never Matplotlib from multiple threads.

## Tests

- Unit tests for pure functions; oracle tests against the IDL dumps for every ported
  function; property tests where an invariant exists (serial = parallel, incremental =
  full recompute, weights sum to one).
- No scientific behaviour change without a test, and no test that needs the network:
  SIMBAD answers come from recorded caches in `tests/fixtures/`.
- Large reference data stays out of git (`idl_oracle/dumps/`, 266 MB) and is archived
  separately with a checksum.
- **Fast by default.** `pytest` runs the unit, property and fixed-path tests (about a
  minute). Tests that run the frozen legacy path (the section G and K oracles, the
  end-to-end run; minutes per night) are marked `slow` and run only on request:
  `pytest -m slow` is the gate before committing a change to `legacy/` or to code both
  paths share (`merge`, `deepclean`, `flatten`, `calibrate`, `cli`). The live engine is
  never compared with the legacy path by re-running it in tests: at milestone 1 the two
  are compared once on stored products (SCOPE decision 1).

## Shared code

Routines of general use to interferometrists go in `src/moifits_helpers/` (the scope of
`jdmonnier/moifits`, these conventions, no `mircx_pycal` imports), ready to move. When a
function could go either way, ask JDM first.

## Documentation

`SCOPE.md` (scope, rules, roadmap), this file, `docs/decisions.md` (science choices,
quirks, ledgers), `docs/methods.md` (methods), `docs/user_guide.md` (HOW-TO),
`docs/idl_inventory.md` (status), `docs/gui_plan.md`. Audited at every commit. Keep
them short; expand on need.
