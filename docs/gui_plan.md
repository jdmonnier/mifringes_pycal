# pycal GUI — design and implementation plan

Status: plan, 2026-10-26. Written with the science lead (JDM) for implementation in
phases. Each phase ends with working, tested code and a demo to JDM before the next starts
(same rhythm as the port: no one-shot builds).

## 1. Goal

One desktop application (Qt) that does everything the IDL clicking does, and more:

- review the transfer function and calibrated data for **V2**, **T3** (amplitude +
  closure phase, two panels) and **VIS** (VISAMP + VISPHI, the same two-panel layout);
- flag and unflag data: single points, time ranges, boxes. Scope can be one channel or all
  wavelengths, this baseline or all baselines at those times, the record or one quantity
  only;
- see all wavelengths at once, coloured by wavelength, or one channel at a time;
- show bad data as X marks, hide it to judge quality, or show only the bad data;
- unlimited undo/redo; every decision carries a reason and a UTC time;
- choose targets, calibrators, diameters and settings in one form (replaces the IDL
  dialogs), and change transfer-function scales with a live recompute;
- the GUI and the automatic mode share the pipeline code. Decisions are saved, reapplied
  on re-runs, and written into the products (`NS_MI_CLEANLOG`).

Non-goals (for now): editing raw-level data (beamcheck already does that), image
reconstruction or model fitting, a web interface.

## 2. What we are replacing or inheriting

### 2.1 IDL (`MIRCX/DRS/mircx_transferfunction.pro`, `mircx_xfer_*_figure.pro`, `mircx_cal.script`)

- **One window per baseline (V2) or triangle (T3), one wavelength at a time.**
  - x: UT hours. y: data / calibrator model.
  - The transfer function is a shaded ±1σ band with a thick line.
  - Calibrator visits get shaded blocks.
  - Star names are written vertically at the top of each visit. Targets get a cosmetic
    "×N" display factor so they sit near the transfer function.
  - Targets are filled circles, calibrators open squares. Flagged points are not drawn.
- **T3: two stacked panels** (T3AMP above T3PHI). A click flags the nearest point in
  either panel, as the whole row (all wavelengths).
- **Click regions (no buttons; instructions are printed in the terminal):**
  - left of the axis: next baseline;
  - inside the plot: flag the nearest point at all wavelengths (no undo);
  - above the plot: next wavelength;
  - right of the plot: dialogs for time/sky scale, then recompute;
  - two clicks below the axis: "detailed inspection" window.
- **Detailed inspection:** one row per time stamp, value vs channel (T3: amplitude and
  phase columns).
  - a click flags one channel;
  - below the axis: "NUCLEAR OPTION", flag everything in the range after a terminal
    confirmation;
  - left of the axis: back.
- **Recompute:** the transfer function is only recomputed when leaving a baseline, or on
  a scale change.
- **Script dialogs:**
  - night directory;
  - target checklist and calibrator checklist;
  - per-calibrator diameter, error and reference;
  - averaging time and save name;
  - "use previous badflags?" and which BADFLAG files.
- **No VIS view:** OI_VIS is copied uncalibrated.

### 2.2 `mircx_beamcheck_mifringes.py` (JDM's MIFRINGES-style reviewer)

A Matplotlib raw-file reviewer (6 beam panels, x = file index). Its patterns carry over;
its data model does not.

**Keep:**
- **Flag-state model:**
  - automatic flags stay active;
  - the user stores only minimal overrides (BAD, or KEEP to clear an automatic flag);
  - the final state is derived from both;
  - on reload, overrides are re-derived against the current automatic flags, so decisions
    survive threshold changes.
- **One human-readable decisions file per night.** Writes are atomic and deterministic,
  rows are merged by key, and rows outside the current scope are preserved.
- **Atomic undo groups:** a range or ALL action undoes as one step.
- **Navigation:**
  - a 5 px threshold separates a click from a drag;
  - scroll zooms around the cursor, clamped to the data;
  - the view is remembered per page;
  - stacked panels share the x axis.
- **Display:** MARK/HIDE is display only. Manual BAD looks different from automatic BAD
  (X plus square). Labels avoid colliding, and there are separators between visits.
- **Safety:** nothing is destructive without explicit confirmation.

**Fix:**
- every click triggered a full re-render (slow);
- the GUI and PDF drawing code had drifted apart;
- hidden points were still clickable;
- cached hit positions went stale after a resize;
- range mode could only mark bad, and had no marker for its anchor;
- KEEP overrides were invisible;
- there was no reason entry;
- there were no keyboard shortcuts, and `q` quit without saving;
- there was no unsaved-changes prompt;
- zoom worked on x only;
- there was no redo.

## 3. Principles

1. **The core is Qt-free.** Session, flags, decisions and recompute live in plain Python
   modules with unit tests. The Qt layer only draws, and turns gestures into commands.
2. **Pipeline functions only.** The GUI calls the same functions as `pycal --auto`
   (`transfer`, `calibrate`, `deepclean`, `calibrators`). A decision made in the GUI and
   replayed in auto mode gives identical products.
3. **Non-destructive.** Inputs are never modified. Decisions are overrides on top of the
   automatic flags, and every one can be undone or cleared.
4. **Every decision is explained.** It records its reason, the scope it was applied with,
   who made it and the UTC time. Reasons come from presets plus free text, and the current
   reason is sticky.
5. **Fast enough to feel direct.** Redraws are incremental, the recompute runs in a
   background thread, and the target is under 100 ms from click to visible change (§9).
6. **Generic.** Nothing assumes 6 telescopes, 8 channels or MIRC-X: counts and names come
   from the data. MYSTIC at R ≈ 500 (100+ channels) must stay usable, which is the reason
   for the waterfall view (§6.3).
7. **Default (fixed) path only.** The legacy path keeps a sticky switch that couples
   baselines and a shared random stream, so it stays batch-only, for validation.

## 4. Architecture

```
src/mircx_pycal/gui/
  __init__.py
  session.py      # Qt-free: loads a night, holds data, flags, decisions, undo stack
  flags.py        # Qt-free: point keys, flag layers, effective state, decision records
  commands.py     # Qt-free: Command objects (flag/unflag/keep/invalidate/setting) + UndoStack
  engine.py       # Qt-free: incremental transfer-function recompute per cell, caching
  persist.py      # Qt-free: decisions file (read/merge/write atomically), autosave, cache
  app.py          # QApplication, MainWindow, menus, toolbar, status bar, actions/shortcuts
  worker.py       # QThread wrapper around engine (queue, debounce, cancel, progress)
  views/
    xfer_view.py      # transfer-function view (1 or 2 linked panels)
    detail_view.py    # spectral detail (value vs channel per time stamp)
    waterfall_view.py # time x channel image with box selection
    overview_view.py  # small multiples of all baselines/triangles
    calcheck_view.py  # calibrator leave-one-out check
    setup_view.py     # setup form (targets, calibrators, diameters, settings)
    log_view.py       # decisions table
    uv_view.py        # (later) uv plane / spatial frequency, linked selection
  widgets/
    navigator.py      # data-type tabs, baseline/triangle list with quality badges, star list
    inspector.py      # hover/selection details, reason box, weight lens summary
    colorbar.py       # wavelength colour bar (click = solo channel)
    style.py          # palette, markers, sizes (shared with report.py where sensible)
tests/gui/            # core tests (no Qt) + pytest-qt smoke tests (offscreen)
```

**Entry points:**
- `pycal --gui <night>` runs steps A–E, opens the setup form, then the reviewer. SAVE
  writes the decisions and runs G–K plus the products.
- `pycal-review <night>/MIFRINGES_PYCAL` reopens a saved session from its cache, without
  re-running A–E.
- `pycal --auto --decisions <file>` replays saved decisions without a GUI. This is the
  same as auto mode, plus the overrides.

**Dependencies:** PySide6, pyqtgraph, pytest-qt. They are not installed. **Ask JDM before
installing into the `mifringes` environment** (CLAUDE.md). The GUI module is imported
lazily, so `pycal --auto` never needs Qt.

**Threading:** the engine runs in one worker `QThread` with a job queue. The UI never
blocks: stale curves are drawn dashed and the status bar shows "recomputing 3/15 cells…".
Jobs are coalesced: a newer job for the same cell supersedes the queued one.

## 5. Data model (Qt-free)

### 5.1 Point identity

Flags must survive re-runs, so points are keyed by physical identity, not array index:

- V2: `(star, round(MJD, 1e-7 d), sta_index tuple, round(EFF_WAVE, 1e-12 m))`;
- T3: `(star, MJD, sta_index triple, EFF_WAVE)`;
- VIS: `(star, MJD, sta_index pair, EFF_WAVE)`.

Rounding absorbs float noise. `apply_previous_badflags` already matches IDL BADFLAG files
by MJD, EFF_WAVE and u,v; keep it as an importer. The session also holds fast integer
indices (record → row) for drawing.

### 5.2 Flag layers and effective state

For each record (and, where relevant, each quantity):

| layer | source | example reason |
|---|---|---|
| input | FLAG already set in the input files | "input flag" |
| auto-clean | `deepclean` (value outlier, flux dropout, …) | "value outlier 6.1σ (V2)" |
| auto-pipeline | no calibrator for this baseline/channel; leave-one-out impossible | "no calibrator" |
| manual BAD | user | preset or free text |
| manual KEEP | user clears an automatic flag | "outlier is real (binary)" |
| quantity invalidation | user or deepclean NaNs only T3AMP/VISAMP/VISPHI | "T3AMP only: flux dropout" |

**Effective state:**
1. KEEP wins over every automatic layer **and over input flags** (decision 1, §13): the
   reviewer may resurrect data the reduction pipeline flagged. A KEEP on an input flag is
   logged with layer "input" so the log shows it.
2. Otherwise manual BAD.
3. Otherwise any auto layer, then the input layer.

Input-flagged points are hidden by default; the view toggle **"Show L1 flags"** draws
them (grey ✕) so they can be inspected and kept.

OIFITS semantics:
- FLAG covers the whole record (for T3 and VIS that means both amplitude and phase).
- "This quantity only" becomes NaN in that column, as deepclean already does for T3AMP.

### 5.3 Decisions

```python
Decision(key, layer="manual", action="BAD"|"KEEP"|"NAN_T3AMP"|..., reason, scope,
         gesture, user, utc, session_id)
```

- `scope` records how the decision was made ("all λ", "time range 4.12–4.31 h, all
  baselines"), so the log reads like a lab notebook.
- Only minimal overrides are stored, beamcheck rule: setting a point to its automatic
  state removes the override.

### 5.4 Commands and undo

- Every gesture is one `Command` with `apply(session)` and `revert(session)`, which store
  the previous override of each key touched.
- Undo/redo is unlimited, and a range is one step.
- Settings changes (scales, calibrator on/off, diameter edits) are Commands too, so they
  can be undone.
- Undo after save marks the session dirty.

### 5.5 Persistence

- **Decisions file:** `MIFRINGES_PYCAL/pycal_decisions.json`.
  - Schema version; tool version; night; instrument.
  - A list of decisions, plus the settings: targets, calibrators with models, scales,
    averaging time, identifier.
  - Written atomically (temp file + `os.replace`), sorted deterministically, merged by
    key, and preserving entries for stars not loaded.
- **Autosave:** `pycal_decisions.autosave.json` every 30 s while dirty. On open, if an
  autosave newer than the file exists, offer to recover it.
- **Reload rule (beamcheck):** overrides are re-derived against the current automatic
  flags. A saved BAD on a point that is now automatically bad becomes nothing (redundant).
  A saved KEEP on a point no longer automatically bad is dropped, with a log note.
- **In the products:**
  - `NS_MI_CLEANLOG` in the L2 files: one row per decision affecting that star, with
    columns KEY fields, LAYER, ACTION, REASON, UTC.
  - Header totals per layer.
- **Session cache:** `MIFRINGES_PYCAL/.session/`, with the flat tables, models and
  transfer-function cells as `.npz`, so `pycal-review` opens in seconds.
- **Import:** IDL `BADFLAG_L1.*.oifits` files are imported as decisions, with reason
  "imported from <file>". `pycal_decisions.json` files from another reviewer are merged
  by key, later UTC wins, and conflicts are listed in the log view.
- **Resume token:** every session writes `MIFRINGES_PYCAL/.session/<token>.json` (token =
  night + identifier + short hash) holding the open view, current cell, zoom, scope,
  reason and the autosave pointer. `pycal-review --resume <token>` or the "Recent
  sessions" menu reopens a paused review exactly where it stopped (decision 6, §13).
- **Identity:** every decision carries the OS user name and host name (decision 7, §13).

### 5.6 Linked flags across quantities (decision 3, §13)

A bad V2 spoils the amplitudes that depend on it, never the phases, in the same way that
flagging T3AMP leaves T3PHI alone:

| you flag | also flagged (same time, same channels) | left alone |
|---|---|---|
| VIS2DATA | VISAMP on that baseline; T3AMP on every triangle containing it | VISPHI, T3PHI |
| VISAMP | nothing | V2, phases |
| T3AMP | nothing | T3PHI, V2 |
| VISPHI, T3PHI | nothing | everything else |

Propagation is on by default, previewed in the scope panel ("+ 3 T3AMP, 1 VISAMP"), with
a check box to switch it off for a click. The propagated flags are part of the same
Command, so one undo removes them all. Propagated flags are stored as decisions with
`layer="linked"` and the parent key, so unflagging the V2 point removes them.

## 6. Views

### 6.1 Main window

```
┌──────────────────────────────────────────────────────────────────────────────────────┐
│ File  Edit  View  Data  Tools  Help                                                    │
│ [Inspect|Flag|Keep] [Point|Range|Box] [λ: one|ALL] [Scope ▾] [Bad: X|hide|only] [Reason▾]│
├────────────────┬──────────────────────────────────────────────────┬──────────────────┤
│ V2  T3  VIS    │  S1-E2  (baseline 3/15)   λ = 1.62 µm (ch 4/8)     │ Inspector        │
│────────────────│ ┌──────────────────────────────────────────────┐  │ HD 189462 (cal)  │
│ ▸ S1-E2  ●●○   │ │  HD189462   W Ser ×2   HD199693 …  (labels)   │  │ 05:21:04 UT      │
│   S1-W1  ●○○   │ │ ░░░░░▒▒▒▒▒band▒▒▒▒░░░░  ■ □ ● ✕               │  │ V2/model 0.93±.04│
│   S2-E2  ●●●   │ │   calibrator visits shaded                     │  │ flags: none      │
│   …            │ └──────────────────────────────────────────────┘  │ weight in xfer:  │
│ Stars          │ ┌ (T3/VIS: second panel, phase, shared x) ┐        │  HD189462 62%    │
│ ☑ W Ser  tgt   │ └──────────────────────────────────────────────┘  │  HD199693 31% …  │
│ ☑ HD189462 cal │  colour bar  ■■■■■■■■  (click = solo channel)     │ Reason: [cloud ▾]│
│ ☐ SAO 52164    │  ⟵ 1.52 µm                       1.72 µm ⟶        │ [Flag] [Keep]    │
├────────────────┴──────────────────────────────────────────────────┴──────────────────┤
│ 3 manual / 41 auto flags here · undo: 12 · recomputing 2 cells… · unsaved             │
└──────────────────────────────────────────────────────────────────────────────────────┘
```

- **Navigator (left):**
  - tabs per data type;
  - a list of baselines or triangles with quality badges: a three-dot badge for the
    flagged fraction and calibrator χ², plus a ✓ once reviewed;
  - a star list with target/calibrator check boxes and quick info on hover (UD, source,
    Kervella flag).
- **Plot area (centre):** the current view, with a tab bar to switch between the
  Transfer, Detail, Waterfall, Overview and Calibrators views.
- **Inspector (right):**
  - the hovered or selected point: star, role, UT, baseline, channel, value ± error, all
    flag layers with reasons;
  - its transfer-function weight per calibrator (the "weight lens", §6.1.3);
  - the sticky reason box and action buttons.
- **Status bar:** counts, undo depth, recompute progress, saved/unsaved.
- **Docks:** every side panel is a `QDockWidget`, so it can be moved, hidden or floated.
  Layout and settings persist (`QSettings`).

#### 6.1.1 Transfer-function view (the core)

- **One page per baseline (V2) or triangle (T3), or baseline (VIS).**
- **Panels:**
  - V2: one panel.
  - T3: T3AMP above T3PHI.
  - VIS: VISAMP above VISPHI.
  - The panels share the x axis (UT hours), and pan and zoom are linked.
- **Drawn as in IDL:**
  - the transfer-function band (±1σ) and line;
  - shaded calibrator visits, with dashed separators and vertical star labels;
  - targets as filled circles, calibrators as open squares.
- **New:**
  - **Value modes:**
    - *raw ratio* (data / calibrator model; IDL, with the cosmetic "×N" target factor
      shown in the label);
    - *calibrated* (data / transfer function, phase − transfer phase; what the
      products contain);
    - *calibrator residual* (calibrator calibrated by the others, divided by its model;
      should be 1 / 0°).
  - **Channel modes:**
    - *one channel* (slider or ↑/↓);
    - *all channels*, coloured by wavelength with a sequential colour map and colour
      bar, slightly offset in x per channel so they don't overprint;
    - *selected channels* (a range on the colour bar).
    - The transfer-function band follows the solo channel. In all-channel mode the bands
      are drawn faintly in each channel's colour, or off (toggle).
  - **Bad data, three states:**
    - **X** (default): bad points drawn as ✕ in the point's colour, darker. Manual BAD
      gets ✕ plus a square (beamcheck). KEEP overrides get a small green ring, so
      cleared automatic flags are visible.
    - **Hide**: bad points are not drawn and **not clickable**.
    - **Only bad**: good points dimmed to 15% opacity, bad points emphasised, to audit
      what was removed.
  - **Shaded no-calibrator spans** (red hatched): a baseline/channel where the target has
    no calibrator.
  - **Y range** as `report.panel_range`: robust, from the well-measured points, with edge
    arrows for points outside. Ctrl+wheel zooms y. Double-click resets.
  - **VIS specifics (decision 4, §13).** VISAMP is calibrated like V2 with the model
    |V| = √(V2 model), so it gets the same band. VISPHI is calibrated by the dispersion
    module (§8.6): the panel shows the measured phase minus the air-dispersion model,
    fibre polynomial and group delay, with the calibrator transfer phase as a band, the
    same machinery as T3PHI. Until G4b lands the panel shows raw VISPHI without a band.
    Phases are drawn wrapped to ±180°, with a toggle to unwrap per channel. A phase
    against time at one channel hides dispersion; the Spectrum view (§6.1.11) is one key
    away (`S`) and shows the same records against wavenumber.

#### 6.1.2 Hover

- **Tooltip:** star, UT, channel, value ± error, flag layers with reasons.
- **Highlighting:**
  - the same record in the other panel (amplitude ↔ phase);
  - in the detail view;
  - in all other open views (linked brushing).

#### 6.1.3 Weight lens (new; uses `transfer_function`'s `v2_share`)

- **Hold `W` over a target point:** the calibrator points that set its transfer value are
  outlined, with outline width ∝ weight. The inspector lists the share per calibrator
  star.
- **Over a calibrator point:** the target points it influences light up. This answers
  "what happens if I flag this calibrator point?" before you do it.

#### 6.1.4 Detail view (IDL "detailed inspection", improved)

- **Opening it:** select a time range in the transfer view, press `D` or use the context
  menu.
- **Layout:** small multiples, one row per time stamp. x is the channel (λ in µm); y is
  the value, calibrated by default.
  - T3 and VIS get two columns, amplitude and phase.
  - Rows are paginated (12 per page). The transfer function is shown per channel as a
    band.
- **Flagging:**
  - click a channel to flag it;
  - drag to flag several channels;
  - `Shift+click` flags that channel in every row (that time range);
  - "Flag all shown" replaces the NUCLEAR OPTION. It shows its count inline
    ("flag 96 points?") with confirm and cancel buttons, and it can be undone.

#### 6.1.5 Waterfall view (new; needed for MYSTIC high resolution)

- **Layout:** an image with x = time (one column per record, gaps compressed but marked)
  and y = channel. Colour is the calibrated value, or (value − median) / error for
  outliers. Separate tabs for amplitude and phase. Flagged cells are hatched or drawn with
  a ✕ glyph.
- **Flagging:**
  - box-select flags (time × channel);
  - click flags a cell;
  - a row click flags that channel for the whole night on this baseline (with
    confirmation);
  - a column click flags all channels of that record.
- **Profiles:** a spectrum of the hovered column and a time series of the hovered row in
  side strips.

#### 6.1.6 Overview view

- **Small multiples:** all baselines (or triangles) of the current data type in a grid,
  current channel or all-channel median. Each tile is coloured by quality: flagged
  fraction, χ² of the calibrators against the transfer function, and outlier count.
- **Navigation:** click a tile to open it. A "Next unreviewed" button walks through the
  tiles. This replaces paging blindly with PREV/NEXT.

#### 6.1.7 Calibrator check view (new)

- **For each calibrator:**
  - its leave-one-out calibrated values against the model, as V2/model and CP − model
    over time and baselines;
  - a χ² per calibrator;
  - a Kervella/JSDC note;
  - its CALINFO weight in each target.
- **Toggles:** switch a calibrator off or on, or edit its diameter. Either triggers a
  recompute of every cell that calibrator affects.
- **Highlighting:** calibrators that disagree (χ² ≫ 1, or a trend with baseline length,
  typical of a resolved or binary calibrator) are highlighted.
- **Diameter refit (button):** fits the UD diameter from the other calibrators and
  proposes it, with an error, as a new database entry (`mifringes_calibrators.json`,
  source "pycal refit <date>").

#### 6.1.8 Setup view (replaces the IDL dialogs; the terminal form exists today)

One form, showing:
- the night, setups and instrument;
- a star table with columns: target ☑ · calibrator ☑ · UD ± err (band) · source
  (user/chara/merand/jsdc) · SpType · Kervella snr · SIMBAD type · on-sky position and
  alt/az track sparkline · warnings;
- an editable diameter cell, which writes a `user` entry into the calibrator database on
  save;
- settings: averaging time, identifier, time/sky scales, import BADFLAG/decisions files.

"Start review" runs the transfer function and opens the navigator. Settings stay
editable later; the recompute follows.

#### 6.1.9 Log view

- **The decisions table:** time, user, data type, star, baseline, UT range, channels,
  action, reason, scope, layer.
- **Filters:** by data type, layer and reason.
- **Click** a row to jump to it in the plots.
- **Bulk actions:** delete (revert), change reason.
- **Export** to CSV.
- **Auto-flag summary:** counts per test and per star (the planned `deepclean_summary`).

#### 6.1.10 uv / spatial-frequency view (later)

- **Views:** the uv plane, and V2 against spatial frequency.
- **Linked selection:** brushing in either view highlights the same records in the
  others.
- **Use:** finding a bad baseline or time that only stands out in frequency space.

#### 6.1.11 Spectrum view (new; phase against wavelength, block spectra, edge channels)

Two needs (decisions 4 and 5, §13): seeing VISPHI/T3PHI *across* wavelength rather than
at one channel against time, and purging edge channels star by star and block by block.

- **x axis:** wavelength (µm) or wavenumber (µm⁻¹, toggle; dispersion is polynomial in
  σ). **y axis:** the current quantity in the current value mode.
- **Series:** one line + markers per record of the current cell within the selected time
  range (or the whole night), coloured by time with the sequential map and a time colour
  bar; hover highlights one record and the same record in the transfer view. For VISPHI
  the model components are overlaid for the hovered record: air dispersion (dotted),
  fibre polynomial (dashed), group-delay line, and the sum.
- **Block mode** (`B`): instead of records, one series per time block (the
  `report.block_window` blocks, as in the PDF block pages), each the weighted mean over
  the block, with error bars, and a star label. Switching the navigator to "all
  baselines" overlays every baseline of the star in that block, which is what shows a
  dead edge channel: every baseline drops together.
- **Flagging:** click a channel marker to flag that channel of that record; drag over
  channels to flag a channel range. Scope options specific to this view: *this record* ·
  *this block* · *this star, whole night*; *this baseline* · *all baselines*. "Purge edge
  channels" is a button: it proposes the channels whose block mean is below a fraction
  of the median (slider) and shows the count before applying. Everything is one undo.
- **Residual mode:** y = (value − transfer) / error, with ±3 lines, to see channels that
  are systematically off.

#### 6.1.12 Flux view (decision 5, §13)

- **One panel**, all telescopes: OI_FLUX per telescope against UT (one line + markers per
  telescope, the categorical colours, legend by station name), log y by default, the
  per-file medians as larger markers and the per-channel values faint behind them. The
  x axis is linked to the transfer view.
- **Dropouts:** the deepclean flux-dropout flags are drawn as ✕. Clicking a dropout (or
  range-selecting) flags every record using that telescope at those times, across data
  types (scope panel shows the count). This is the fastest way to remove a cloud.
- **Spectrum mode:** the same panel against wavelength for the selected time range, one
  series per telescope, for seeing the channels where one beam has died.

#### 6.1.13 Dispersion view (with §8.6; later)

- The fit of the dispersion model on the calibrators: residual phase against σ per
  baseline after the model, the fitted humidity parameter and its error, the fibre
  polynomial per baseline with the STS value for comparison, and residual against
  differential air path (should be flat).
- The per-record group delay removed (`NS_MI_GDT`) against time per baseline.

## 7. Interaction specification

**Nothing is hidden (decision 9, §13).** Every action is a visible button, check box or
menu item; the keys in §7.4 are accelerators written on those controls. Navigation has
◀ ▶ buttons for baseline/triangle and ▲ ▼ for channel next to the plot title, and the
scope panel is a visible group of radio buttons and check boxes, not a set of modifier
keys to remember. The modifier keys exist for speed and do nothing the panel cannot do.

### 7.1 Tools (toolbar; one active)

| tool | key | left click | left drag | notes |
|---|---|---|---|---|
| Inspect | `I` | select point (inspector) | pan | default when opening |
| Flag | `F` | flag nearest point (scope applies) | select range/box → flag | |
| Keep/Unflag | `K` | remove manual BAD or add KEEP | select → unflag | toggles back |

- Any tool: a click without a drag stays a click (5 px threshold).
- Middle drag always pans. Wheel zooms x about the cursor; `Ctrl+wheel` zooms y;
  double-click resets the view.
- Right click opens a context menu on the point or selection:
  - *Flag* / *Keep* / *Flag this quantity only*;
  - *Flag this time for all baselines*;
  - *Flag triangles/VIS containing this baseline*;
  - *Open detail view* / *Show weight lens*;
  - *Copy key*.

### 7.2 Selection shapes (toolbar or `1`/`2`/`3`)

- **Point:** the nearest point within 12 px, among *visible* points only.
- **Range:** a vertical band over time, drawn live while dragging. The anchor is shown.
  Esc cancels.
- **Box:** a time × value rectangle, to catch outliers in a range without the good
  points.

### 7.3 Scope modifiers (the "apply to" panel, sticky; shown in the status bar)

| scope | options | default |
|---|---|---|
| Wavelength | this channel · **all channels** · selected channels | all (IDL main window) |
| Space | this baseline/triangle · all baselines at these times | this |
| Quantity | whole record (FLAG) · this quantity only (NaN: T3AMP, VISAMP, VISPHI) | record |
| Linked | ☑ propagate V2 flags to VISAMP and T3AMP (§5.6) | on |
| Stars | clicked star · all stars in range | clicked |

Default wavelength scope is **all channels**, as in the IDL main window (decision 2,
§13), except that in the all-channels colour mode the default becomes *this channel*,
because that is what is being looked at; the panel shows the switch.

**Quick modifiers:**
- `Alt+click`: this quantity only.
- `Shift+click`: all channels, whatever the default.
- `Ctrl+click`: all baselines at that time.

The status bar always shows the active scope, e.g. "Flag: all λ · this baseline ·
record". This avoids the IDL surprise where a main-window click removed all wavelengths.

### 7.4 Keyboard

| key | action |
|---|---|
| `N` / `P` or `→` / `←` | next / previous baseline or triangle |
| `Shift+N` | next unreviewed |
| `↑` / `↓` | next / previous channel (one-channel mode) |
| `A` | toggle all-channels colour mode |
| `1` `2` `3` | Point / Range / Box selection |
| `I` `F` `K` | Inspect / Flag / Keep tool |
| `X` | cycle bad-data display: X → hide → only bad |
| `V` | cycle value mode: raw ratio → calibrated → calibrator residual |
| `D` | detail view of the current selection |
| `S` | spectrum view of the current selection |
| `B` | block mode in the spectrum view |
| `L` | show/hide input (L1) flags |
| `W` (hold) | weight lens |
| `R` | reset view |
| `Space` | recompute now (normally automatic) |
| `Ctrl+Z` / `Ctrl+Shift+Z` | undo / redo |
| `Ctrl+S` | save decisions |
| `Ctrl+Enter` | save and run calibration (products) |
| `F1` or `?` | shortcut overlay |
| `Ctrl+1..5` | data type V2 / T3 / VIS / FLUX / overview |

There are no single-key destructive actions, and closing with unsaved changes asks
first. Every key is printed on the button or menu item it accelerates.

### 7.5 Reasons

- **Preset list (editable in preferences):**
  - cloud / low flux;
  - fringe tracking lost;
  - fringe jump / phase wrap;
  - outlier;
  - bad calibrator;
  - instrument problem;
  - delay-line / vibration;
  - other…
- **Use:** the current reason is sticky and shown in the toolbar. `Ctrl+R` edits it.
- **Free-text** reasons are remembered in a recent list.

### 7.6 Recompute behaviour

- **Dependencies:** flagging a calibrator point, changing calibrators, diameters or
  scales, or KEEP on a calibrator point dirties the affected cells (data type, baseline or
  triangle, channel). Flagging a pure target point dirties nothing, except a star that is
  both target and calibrator, which dirties its leave-one-out cells.
- **Scheduling:** dirty cells are queued at once. The current cell comes first, then the
  visible ones, then the rest.
- **While stale:** the band is dashed.
- **Auto-recompute** is on by default, with a toggle for slow cases. `Space` forces it.

### 7.7 Save and products (decision 6, §13)

- **Save decisions** (`Ctrl+S`, toolbar): writes `pycal_decisions.json` and the resume
  token. Fast, always safe, autosaved anyway.
- **Make products** (button, `Ctrl+Enter`): runs G–K in the worker and writes the L2
  files, CALINFO, PDFs to `MIFRINGES_PYCAL/`, with a progress bar and a log pane. It
  saves decisions first. The two are separate so half a night can be reviewed and resumed
  later.
- **Export PDF** (File menu): a diagnostic PDF of the current state through
  `report.make_pdf` (Matplotlib, same style as the auto-mode summaries) plus GUI-only
  pages: decisions log, calibrator check, dispersion fit. The interactive plots are
  pyqtgraph; the PDFs stay Matplotlib.

## 8. Engine (Qt-free) — required refactor of `transfer.py`

The GUI needs the transfer function **per cell** (data type, baseline or triangle,
channel), which the fixed path allows: it has no sticky switch coupling cells.

1. **Extract** `transfer_cell(kind, recs, group, wave, headers, models, scales, rng)` from
   the `one_kind` loop (systematics, chunk averaging, `caltables_*`, leave-one-out pass).
   `transfer_function(..., legacy=False)` becomes a loop over cells, with identical
   results (test).
2. **Random numbers per cell:** seed = hash(night seed, kind, group, channel). An
   incremental recompute then gives exactly what a full run would. **This is a
   fixed-path change; record it in decisions.md.**
3. **Vectorise `caltables_vis2`/`caltables_t3`:**
   - build the weight matrix (targets × calibrator chunks) once;
   - the bootstrap resamples columns by index arrays;
   - no Python loop over target points.
   - Budget: MIRC-X cell < 30 ms; MYSTIC R=500 night < 30 s total.
4. **Cache:** cells keyed by (inputs hash: calibrator flags in the cell, models, scales).
   Results include the value, error, shares and dfrac, so CALINFO and `NS_MI_DIAMERR`
   stay correct after edits.
5. **Models** depend on the calibrator settings only. Cache them per (star, band, model,
   diameter, error).

### 8.6 VIS calibration and the dispersion module (new science; decision 4, §13)

IDL never calibrated OI_VIS: `mircx_cal.script` computes `diff_airpaths = 2 × (cart_B −
cart_A)` (lines 539–547) and then `goto, skipcvis` (line 908) past
`mircx_cvis_transferfunction`. JDM's comment there is the intent: "calibrate cvis amp
with vis2; remove shape of dphase using model from cals; force visphi offsets to match
t3phi; keep the group-delay offsets but remove the 2nd-order term". The new module,
`dispersion.py` (Qt-free, usable by `pycal --auto`), does:

1. **VISAMP:** the V2 machinery with the model |V| = √(V2 model); shares and diameter
   sensitivities as for V2 (sensitivity halves).
2. **Group delay (`NS_MI_GDT`).** Per OI_VIS record, estimate the residual piston
   (differential delay = linear phase in σ) with `deepclean.group_delay` or a fit, and
   subtract 2π σ τ. Store τ per record in `NS_MI_GDT` (TARGET_ID, MJD, STA_INDEX pair,
   GD_UM, GD_ERR, METHOD) and the mean |τ| subtracted per star in the header (`NS_MIGDT`,
   µm); the removal is then reversible and the amount is itself a diagnostic of fringe
   tracking.
3. **Air dispersion.** Differential air path ΔL per record from `NS_MI_AIRPATH`
   (interpolated in time; the header snapshot is good to ~20 cm). Model
   φ_air(σ) = 2π ΔL [σ N(σ; P, T, Q) − group-delay line at σ₀], with N from
   `airindex.py` (**built**: Colavita et al. 2004 Table 1 with the density scalings,
   `docs/methods.md` §10) using the night's pressure and temperature and **the
   water-vapour density Q (humidity) as the free parameter** (decision 4.2, §13); one Q
   per night, or slowly varying if the residuals demand it. Size at CHARA: ≈0.7° rms
   curvature per metre of ΔL in H, ≈0.33°/m in K, of which humidity moves 5–10%.
   **Built (2026-10-27):** ΔL also carries the atmospheric column (h_A − h_B)/sin(alt)
   from the station heights (STAXYZ z); the delay lines compensate the extra ground air
   of the lower telescope with laboratory air, and the fixed air paths of the first
   build were mostly this term at the stars' airmasses (methods §10).
4. **Fibre polynomial.** A fixed per-baseline polynomial in (σ − σ₀), 2nd or 3rd order,
   from differential dispersion in the fibres (decision 4.3, §13). Fitted once per
   night from the calibrators together with Q, and compared with the value from the
   internal source (STS, where ΔL = 0): if STS files are present, the STS polynomial is
   used as a prior or fixed, and the calibrators fit only Q. **Without an STS or
   equivalent** (other combiners, nights with no STS files) the polynomial is trained on
   the calibrators alone, which the night's spread of ΔL makes separable from the air
   term: the fibre term is the same for every record of a baseline, the air term scales
   with ΔL. `NS_MI_*` records which (column FIBRE_SOURCE = STS / CALS), and the
   validation PDF shows the fit's conditioning (ΔL range per baseline).
5. **Offset.** Per record, the channel-mean phase is removed (a differential phase is
   defined up to a constant) and stored with τ. Option (later): choose the offsets so the
   closure of the calibrated VISPHI equals T3PHI, which JDM asked for in the IDL comment.
6. **Transfer phase.** What remains on the calibrators (model phase 0 for a UD, or the
   model for a binary) is interpolated in time like T3PHI and subtracted from the targets.
   Targets get the same φ_air (with their own ΔL), fibre polynomial, group delay and
   offset removal.
7. **Fit quality** is reported per baseline (χ², residual against ΔL) and drawn in the
   dispersion view (§6.1.13). The whole model has few parameters: Q, 15 × (2–3) fibre
   coefficients, and τ + offset per record.
8. **Validation PDF (JDM).** `pycal` writes a separate `DISPERSION.<night>.pdf` (Matplotlib,
   `report.py` style) that proves the model on the night's calibrators: per baseline,
   calibrator VISPHI against σ before and after each correction (group delay, air model,
   fibre polynomial, offset); residual against ΔL and against time; the fitted Q with its
   error and the night's P, T; the fibre polynomials against the STS values; a χ² table
   per baseline; and the expected error of the calibrated target VISPHI (from the
   calibrator residual scatter and the leave-one-out transfer phase), so a reader can
   judge what precision the differential phases carry. Part of G4b's "done when".
9. **Air paths when the headers lack them (JDM).** Not every combiner, and not old MIRC
   data, records cart positions. `airpath.py` is a per-instrument provider with
   fallbacks, each tagged in `NS_MI_AIRPATH` (column SOURCE):
   - *headers*: CHARA `CARTPOS` keywords (MIRC-X, MYSTIC today);
   - *geometry*: the carts must cancel the geometric delay, so cart_i = B_i·ŝ(t) −
     PoP_i − fixed offsets; with the PoP settings known (CHARA PoP lengths are a fixed
     table of ~36.6 m steps) the air path follows from the array geometry and pointing
     already computed for `chara_hor`;
   - *inferred PoPs*: when the PoP settings are not recorded (MIRC), the dispersion
     signature itself identifies them. The curvature is ≈0.7°/m in H, so a free ΔL fitted
     per baseline on the calibrators is good to a few metres, which picks the PoP
     combination (a discrete choice) unambiguously; the continuous part then comes from
     geometry. This needs creativity per data set and is its own small task (§13).
   The model never depends on where ΔL came from; only the uncertainty does, and
   `NS_MI_AIRPATH.SOURCE` says so.
   **CHARA PoP table** (`~/IDLstuff/CHARA/CHARA_PLAN_V1.1.0/chara_plan.pro` lines
   852–895; "Theo found major sign-error bug in how the POP delays are summed" fixed
   there, so use this version): steps of 36.576 m; POP1 = 0 for S1 and E1, −36.576 m for
   S2, −73.152 m for E2 and W1, −146.304 m for W2; POPn = POP1 + (n−1)·36.576 m; the
   fixed delay of a baseline is pop(t2) − pop(t1) in the order the script uses (lines
   898–1030, one block per pair).
   **JDM's prior art** (to port, not reinvent): `~/IDLstuff/MIRC/mirc_dispersion_test.script`
   models a vacuum delay z₀ compensated by an air delay z₁ with phase (z₀ − n(k) z₁)·k,
   z₁ = z₀/(n₀ + k₀ n'₀) (group-delay matched), from the same Colavita table;
   `~/IDLstuff/Play/chara_ldc.script` adds a fused-silica compensator (Sellmeier) and
   finds the air distance minimising the phase rms; `~/IDLstuff/MYSTIC_MIRCx/2024May03_STS_Tests.script`
   fits each STS record's VISPHI with offset + linear + quadratic + cubic in wavenumber
   (`mpfit_dphase_wavenumber.pro`, angle differences), which is exactly the fibre
   polynomial of item 4, with the beam-to-fibre mapping for 2024May03.
10. **Reversible by construction (JDM).** The `NS_MI_*` tables hold every parameter the
   model used: per record ΔL, τ, offset (and the transfer phase subtracted); once per
   file P, T, Q, σ₀, the air-model version and the fibre coefficients per baseline. A
   reader rebuilds the raw VISPHI from the calibrated one with no other input, and can
   re-fit with a different model.

**Order of operations (JDM, 2026-10-26): tune the law on the calibrators, apply it to
the targets, then only a small linear cleanup.** The STS script fitted a full cubic per
record; that is right for characterising the instrument but would fit the science out of
a target. Here:
1. On the calibrators, fit jointly the global law (Q, the fibre polynomials per
   baseline) and, per record, only τ and the offset.
2. On the targets, apply the law with the target's own ΔL; no curvature term is ever
   free on a target.
3. Then the small cleanup per target record: offset and residual differential delay
   (linear in σ) only, both stored in `NS_MI_GDT`.
So any 2nd-order (and higher) structure that survives in a target's differential phase
is believable: it was never a free parameter for that star. The test for G4b: inject a
quadratic phase into a synthetic target among calibrators and check that it comes out
untouched while the calibrators' residuals go flat.

Caveat for the science lead: a binary or a photocentre shift puts a linear and a
sinusoidal term into VISPHI; the step-3 delay cleanup on such a target absorbs part of
the science. The per-record τ in `NS_MI_GDT` makes this reversible, and the GUI should
allow "no delay cleanup for this star".

## 9. Performance budget

| action | target |
|---|---|
| hover tooltip | < 16 ms |
| flag click → marker change | < 50 ms (marker update only, no full redraw) |
| flag on a calibrator → updated band (one cell) | < 300 ms |
| open baseline page (8 ch, MIRC-X night) | < 150 ms |
| all-channels view, MYSTIC R=500 (~1e5 points) | < 500 ms, pans smoothly |
| open a saved session | < 5 s |

**Techniques:**
- pyqtgraph `ScatterPlotItem` with a per-point brush array, updated in place;
- one `ErrorBarItem` per series;
- downsampling or "error bars only on zoom" above 2e4 points;
- `PlotDataItem` for bands;
- hit tests on cached screen positions, refreshed on every view change, including
  resize (the beamcheck bug);
- no full redraw per click.

## 10. Testing

- **Core (no Qt):**
  - key round trips;
  - effective-state rules;
  - undo/redo, including grouped and settings commands;
  - reload re-derivation (the beamcheck rules);
  - atomic writes;
  - BADFLAG import;
  - `transfer_cell` equals `transfer_function` for every cell;
  - incremental recompute equals a full rerun;
  - replaying decisions in `--auto` gives the same products as the GUI session.
- **Qt smoke tests** (pytest-qt, `QT_QPA_PLATFORM=offscreen`):
  - open a small synthetic night;
  - click (simulated) to flag; undo; switch data type; toggle display modes;
  - save → file contents.
- **Seeing the window without a screen (how the implementing agent debugs):** every view
  has `grab()`-based screenshot helpers; a `scripts/gui_snapshot.py <night> <view>
  <out.png>` script opens the app offscreen, drives it with `QTest`, and writes PNGs the
  agent then reads as images. Each phase's demo adds a snapshot script for its new view,
  and the snapshots of the two reference nights are checked by eye (JDM) and kept as a
  visual regression set (`tests/gui_snapshots/`, compared with a loose tolerance).
- **Parity:** IDL BADFLAG files from the 2024 runs, imported, give the same flagged set
  as `apply_previous_badflags`.
- **Manual demo checklist per phase** (JDM): the gestures of §7 on the 2023Jul26 and
  2022Aug21 nights.

## 11. Implementation phases (each: code + tests + docs + demo to JDM before the next)

| phase | content | done when |
|---|---|---|
| **G0 — engine** | `transfer_cell` extraction, per-cell RNG, vectorised caltables, cache; session cache files | full-night results identical to before (new path, same seed scheme); cell timing within budget; tests. *Built 2026-10-26 (`prepare_night`, `transfer_cell`, dict cache, `--workers`; session cache files deferred to G5); decisions.md "G0 engine"* |
| **G1 — core model** | `flags.py`, `commands.py`, `session.py`, `persist.py`, BADFLAG import, `--decisions` replay in auto mode, `NS_MI_CLEANLOG` writer | decisions round trip; auto replay equals session products; no Qt yet |
| **G2 — window + V2** | install PySide6/pyqtgraph (ask first); main window, navigator, inspector, status bar; V2 transfer view, one channel; Point flag/keep; undo/redo; bad-data X/hide/only; keyboard; save/autosave/quit prompt | JDM can review a MIRC-X night's V2 end to end |
| **G3 — wavelengths and ranges** | all-channels colour mode with colour bar, Range and Box selections, scope panel and modifiers, reasons, detail view | JDM demo: range and channel flagging |
| **G3b — spectrum view** | spectrum view with block mode, channel flagging, "purge edge channels"; `L` input-flag display | JDM demo: edge channels purged per star and block |
| **G4 — T3 and VIS** | two-panel views (amp/phase) with linked panels and hover; quantity-only invalidation; linked flagging (§5.6); VISAMP calibrated; VISPHI raw | T3 and VIS reviewed and flagged |
| **G4b — dispersion (engine, Qt-free)** | `dispersion.py`: group delay + `NS_MI_GDT`, air model (`airindex.py`, built) with humidity free, fibre polynomial, STS prior, VISPHI transfer; `--auto` writes calibrated OI_VIS; `DISPERSION.<night>.pdf` validation report; dispersion view | calibrator VISPHI residuals flat within errors on both reference nights; the validation PDF reviewed by JDM; recorded in methods.md. *Steps 1-6 built 2026-10-27 (decisions.md "G4b step 1", "G4b steps 2-6"; XFER product and `instruments.py` added); the dispersion view (§6.1.13) and JDM's review of the PDFs remain* |
| **G5 — recompute, calibrators, flux** | worker thread, dirty cells, stale display; scale controls; weight lens; calibrator check view; setup view (replaces the terminal form); flux view; make-products button; resume token | change scales or calibrators live; leave-one-out check; resume a paused session |
| **G6 — overview, waterfall, log** | overview grid with quality badges and "next unreviewed"; waterfall for high resolution; log view, decisions merge and export | usable on a MYSTIC R≈500 night |
| **G7 — polish** | preferences (reason presets, colours, sizes), help overlay, export PDF (§7.7), uv view, docs (user guide chapter with screenshots) | release candidate |

**Order.** G1–G3 do not depend on G0 (the per-cell engine matters only for the live
recompute of G5), so Opus starts with G1 while Fable does G0 in parallel.

**Which model builds what.** G1–G3, G5–G7 are specified closely enough for Opus to
build from this document. G0 (must leave the legacy path bit-exact) and G4b (new
science, nonlinear fit) deserve Fable, or at least a Fable review before merge. Each
phase ends with a demo to JDM on the 2023Jul26 (MIRC-X) and 2022Aug21 (MYSTIC) nights.

## 12. Visual style: a design system, decided before the first widget

The aim is a GUI that looks designed, not assembled. pyqtgraph's defaults are plain;
the app overrides them once, in one `style.py`, and every view uses it.

**Layout and typography**
- One typeface family throughout (the system UI font: SF on macOS, Segoe on Windows,
  via `QFont` defaults), 13 px UI text, 11 px axis labels, 15 px panel titles, never
  below 10 px. Numbers in tables and the inspector in a tabular-figures font so columns
  align.
- An 8 px spacing grid: margins 16, gutters 8, toolbar height 40. Docks have flat title
  bars (no bevels), plots have no outer frame, panels are separated by whitespace and a
  1 px hairline, not by boxes.
- Toolbars use icons with text labels underneath for the primary tools (Inspect / Flag /
  Keep, Point / Range / Box) and icon-only with tooltips for the rest. Icons from one
  consistent SVG set (Phosphor or Material Symbols, bundled as files; no icon font
  dependency), recoloured for the theme.

**Colour**
- Light and dark themes from one token table (`style.tokens`), applied through a
  generated Qt style sheet and pyqtgraph's `setConfigOptions(background, foreground)`.
  The theme follows the OS and can be fixed in preferences.
- Data colours are the eight colour-blind-checked colours of `report.COLOURS`; targets
  the first, calibrators the second, stations/telescopes in order. Wavelength colouring
  uses one perceptually uniform map (viridis in light theme, cividis in dark), never a
  rainbow. Selection is an orange halo; bad = dark ✕; manual BAD = ✕ in a square; KEEP =
  green ring; stale band = dashed at 50% opacity.
- The transfer band is a translucent fill of the foreground colour at 12%, line at 60%;
  calibrator visits are a pale tint of the calibrator colour at 8%; no-calibrator spans
  are a red hatch at 20%. Grid lines are hairlines at 10%. Nothing is pure black on
  pure white.

**Plots (pyqtgraph, styled once)**
- Antialiasing on; symbol size 7 px (9 px on hover); error bars 1 px at 60% opacity;
  axis spines only left and bottom; tick labels outside; axis titles with units
  ("Time (UT h)", "V²/model"); a thin "data range" indicator under the x axis showing
  where the night's data sit when zoomed in.
- Hover highlights the point with a halo and shows a card-style tooltip (rounded, 8 px
  padding, two columns: label / value) rather than Qt's default yellow box.
- Transitions are short and purposeful: band redraw after recompute fades over 150 ms;
  the stale band pulses once; nothing animates for decoration.

**Chrome**
- Status bar as a row of pill badges (flags · undo depth · recompute · saved) with
  colour only where it means something (unsaved = amber, recomputing = blue).
- Empty states say what to do ("Select a baseline on the left, or press N"), never a
  blank panel.
- Dialogs are rare; confirmations are inline (the "flag 96 points? [Flag] [Cancel]"
  bar), as in §6.1.4.

**Acceptance for looks** (per phase demo): a screenshot of each new view in both themes
goes in `tests/gui_snapshots/` and is compared against the previous phase for
consistency; JDM signs off the style at G2 before more views are built on it, since
restyling later costs more than deciding now.

## 13. Decisions (JDM, 2026-10-26) and what is still open

1. **Input flags:** KEEP may override L1 flags; a view toggle shows or hides L1-flagged
   points (§5.2).
2. **Default scope:** all wavelengths (§7.3).
3. **Linked flagging:** yes, V2 → VISAMP and T3AMP on the containing triangles; phases
   are never propagated, as T3PHI survives a T3AMP flag (§5.6). Can be unlinked later.
4. **VIS:** calibrate OI_VIS now. VISAMP from V2 models; VISPHI through the dispersion
   module (§8.6) built on `NS_MI_AIRPATH`:
   4.1 differential air paths from the saved cart positions;
   4.2 a physical air-dispersion model with humidity as the free parameter;
   4.3 few parameters for all calibrators, plus a fixed per-baseline offset polynomial
       (2nd/3rd order in wavenumber) from fibre dispersion, measurable with the STS;
   4.4 the linear term is a differential delay (residual piston), removed as group
       delay; the mean amount subtracted goes in the header and per record in
       `NS_MI_GDT`.
   The GUI must show phase against wavelength, not only against time: the spectrum view
   (§6.1.11), colour-by-time, and the waterfall.
5. **Flux view:** yes, all telescopes on one panel (§6.1.12); plus the spectrum view in
   block mode to purge edge channels per star and per block (§6.1.11).
6. **Save vs products:** separate; a resume token restarts a paused session (§5.5, §7.7).
7. **Multiple users:** record user and host on decisions; merge decision files (§5.5).
8. **Toolkit:** PySide6 + pyqtgraph. Downsides accepted: plainer default look (house
   style fixes it), weak PDF export (PDFs stay Matplotlib, §7.7), 200 MB install from
   conda-forge into an Anaconda env (ask first; pip inside the env if the solver
   fights), desktop only. Matplotlib was rejected for interactivity: it redraws the
   whole axes on every change, ~0.3–2 s for 10⁵ points, which is the beamcheck pain.
9. **No hidden gestures:** buttons, pull-downs and arrow buttons for everything; keys are
   accelerators printed on the controls (§7).

**Answered 2026-10-27 (JDM; decisions.md "G4b steps 2-6"):** T and P are the
laboratory's, constant per night (defaults, overridable), humidity fitted; the STS has
equal air paths (dL = 0) and trains a per-telescope fibre term, fixed (calibrator-only
fit shown beside it), CHARA-specific; offsets: differential OPD and offset removed per
record and recorded, T3PHI closing left for later; XFER product per target; group-delay
switch per star, default on; combiner facts in one instrument profile.

**Still open (science, for G4b):**
- whether to force the VISPHI offsets to close to T3PHI (when the triangles exist);
- the per-record phase scatter against the pipeline's VISPHIERR (chi2/dof ~13 on
  Shepard): errors or structure;
- air paths for combiners without cart keywords, and the CHARA PoP settings of old MIRC
  data (inferred from the dispersion curvature, §8.6 item 9).

## 14. Where this sits in the roadmap

Before G0, it is worth closing milestone 1:
- elliptical/binary calibrator models;
- header checks;
- the default-path T3AMP error question seen on W Ser.

G0 (engine) also delivers the "seeded, vectorised bootstrap" already planned for the
default path.

Later, independent of the GUI:
- the open dispersion questions of §13 (T3PHI-closed offsets, phase error budget);
- closure amplitudes;
- shared databases;
- automatic transfer-function scale tuning (the calibrator-check view will show the
  effect);
- astropy instead of the Astrolib ports;
- analytic calibrator model errors.
