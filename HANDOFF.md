# pycal: session handoff (2026-10-28)

Written for: the next Claude session on this repo with John Monnier (JDM) as science lead. Read
`CLAUDE.md` and `SCOPE.md` first; then this file for where the last session left things; then
`docs/gui_plan.md` §11 (phase table) and `docs/decisions.md` (dated entries, latest at the end).

## 1. State of the working tree: G4b is built but NOT committed

`git status` shows 16 modified files and 6 untracked ones (`src/mircx_pycal/dispersion.py`,
`instruments.py`, `tests/test_dispersion.py`, `test_vis_calibration.py`, `test_deepclean_validity.py`,
`docs/references/memo_K_water_vapour_seeing.md`), ~1250 lines added. This is GUI phase **G4b**
(dispersion engine: group delay + `NS_MI_GDT`, air model with humidity free, fibre polynomial, STS
prior, VISPHI transfer, calibrated OI_VIS in `--auto`, `DISPERSION.<night>.pdf` report, XFER product,
instrument profiles) plus the deep-clean validity rule and the atmospheric (outdoor column) term. The
fast test suite was green at the last run (123 passed, 4 skipped, ~3 min). **Commit only when JDM says
so** (he had not yet when the session closed); at commit time audit `docs/methods.md`,
`docs/user_guide.md`, `docs/decisions.md`, `docs/idl_inventory.md` against the code (CLAUDE.md rule).
`.claude/` is untracked on purpose; `docs/references/**/*.pdf` is git-ignored.

**Update 2026-12-11.** The paragraph above is stale: G4b was committed as c94771e and the tree is
clean. Checked at that commit: slow legacy oracle gate 22 passed (both nights, 23 min); default path
runs end to end on Shepard (`--auto`, 8 stars: SPLIT, AVG, XFER, CALINFO, PDFs, DISPERSION PDF, 162 s),
V2, T3AMP and T3PHI all calibrated. Fast suite: 1 failure, `test_json_db_matches_old_text_file`
(`KeyError: 'HD 25030'`): the IDL tree changed on 2026-11-05 (`mircx_aliasfile.txt`,
`mircx_calibrators.txt`, `mircx_aliascheck.pro`), so the JSON alias database and the section A oracle
are behind. Milestone 1 is NOT closed (no both-ways comparison written, no default-path regression
baseline, legacy path still present); JDM chose to move on to the GUI (G2) regardless. G2 needs
PySide6 + pyqtgraph in the `mifringes` env (not installed; ask first).

**2026-12-12, uncommitted:** default-path fix for the W Ser closure-phase errors (deepclean error cut
restored to "above floor and 3x typical", new `t3coherence` test, `transfer.complex_avg_robust` for AVG
T3; `docs/decisions.md` "Closure-phase cleaning and averaging"). Fast suite green except the alias-file
test above. Commit on JDM's go-ahead; then G2.

## 2. Where the VISPHI (dispersion) modelling stands

- **H band (MIRC-X)**: the dispersion law reproduces calibrator and STS VISPHI within errors (reduced
  chi2 ~1.2 on the reference nights). Done.
- **K band (MYSTIC)**: after the law, a per-telescope curvature wander remains that is atmospheric
  water-vapour seeing (structure function with baseline, absent in H, follows outdoor humidity). It is
  the K VISPHI floor (~3 deg at the band edge per 30 s record on humid nights) and cannot be removed by
  calibrators. Proposed K handling, agreed in discussion but **not yet built**: (a) static per-telescope
  term from calibrators without STS; (b) per-night empirical air shape option for K (~10% of K
  variance); (c) optional, flagged, per-record per-telescope vapour-column self-calibration on the target
  (removes 31% of the residual variance; free x^2+x^3 per telescope 47%); (d) K VISPHIERR inflation by
  the wet-seeing floor. Build these, update methods/user_guide/decisions, run the fast suite, then the
  G4b commit, on JDM's go-ahead. The science side of this (paper) now lives in
  `~/AI/2026Water_Vapor_Seeing` (own HANDOFF); the discovery trail is in `docs/decisions.md`
  (2026-10-27/28 entries) and `docs/methods.md` ("Known K-band limit: water-vapour seeing (planned)").
- Remaining G4b items per `docs/gui_plan.md`: the dispersion view (§6.1.13) and JDM's review of the
  validation PDFs. Then G5-G7.

## 3. Other open threads

- `docs/gui_plan.md` §11: G0 and G1 are committed (last commits 6a0fa64, b7d5dc1, merged in 2cfab8b);
  G2/G3 status as recorded there.
- Legacy oracle tests are the opt-in slow gate (`fast-tests-default` rule); never re-run them per change.
- moifits_helpers: general routines go to `src/moifits_helpers/`; ask JDM "moifits_helper or pycal?".
- Everything on ups And closure phases, the spectral-window memo and the polarisation model was moved
  to `~/AI/PRIME` (own HANDOFF). This repo is pycal only.

## 4. Rules that bit us (keep)

Never write into `/Users/monnier/Subversion` or `/Volumes/MYSTICRAID6`; never commit data or run
outputs; only `*_oifits.fits` are sky files; do not touch `src/mircx_pycal/gui/` without JDM; do not
install into the mifringes env; SIMBAD/VizieR outages break the CLI name step (loaders can bypass).

## 5. Chat history

`docs/chat_history/chat_history_2026-10-24_to_28.md` (git-ignored): the user/assistant text of the two sessions, tool output omitted, secrets redacted.

**2026-12-13, uncommitted: two more nights against IDL products.** Default path run on
MIRCX 2024Aug02 R600 (iota Peg; calibrators gam Lyr, sig Cyg) and MYSTIC 2024Jul02
K_GRISM981 (VV Cep, Albireo; calibrators HD 192944, HD 206842); IDL L2 from each night's
`MIRCX_IDL/` folder (IDL of 2024, not current). SPLIT closure phases match on every shared
row (0.5-1 deg rms, error ratio 1.00); AVG agrees within errors (pycal/IDL error ratio
0.9-1.07). pycal keeps 15-60% more rows than those IDL runs; not yet traced. Three fixes
found on the way: VizieR falls back to the Harvard mirror (`calibrators.VIZIER_SERVERS`);
`flux_dropouts` skips a block where a telescope has no flux; `airindex.BAND_PAD` 0.03 ->
0.05 um for K_GRISM981 (1.970 um) — extrapolation, science lead to confirm. No tests yet
for these three. Night folders with IDL products: 230, list by
`find <REDUCED> -maxdepth 3 -name "MIRCX_IDL*"`. Some folder names hold control characters
(2024Aug02_R600): use globs.

**2026-12-14:** all of the above committed. Alias database synced with the IDL alias file
(HD 25030, HD 25099 added by JDM on 2026-11-05); fast suite fully green. A 22-night batch
against IDL products was started (driver and `summary.tsv` in the session scratchpad
`batch/`, not kept); next: calibrator-against-calibrator check of the extra rows the
default path keeps, then GUI G2 (PySide6 + pyqtgraph, install needs JDM's yes).

**Batch result (2026-12-14, uncommitted note):** 15 nights ran against their `MIRCX_IDL/`
products (87 star-nights; 5 more failed only because both SIMBAD sites were down, 2 had no
IDL calibration record). Closure phases: SPLIT identical on 99% of IDL rows (error ratio
1.00), AVG within errors on every star (median difference 0.5 of the error). pycal keeps
1.17x (T3) and 1.23x (V2) the IDL rows, every night. V2 is NOT uniformly consistent:
differences above the errors on MIRCX 2021Aug08 (most stars; pycal errors 0.55-0.8x IDL),
2022Sep22, 2022Jun20, 2024May09 AU Mic, MYSTIC 2025Jun11 iot And (pycal error 0.1x IDL),
2024Apr28. Not diagnosed: candidates are calibrator diameters (pycal's database is empty,
so JSDC/Merand values, against the IDL calibrator file), the per-cell transfer function,
and hand edits in the IDL runs. Next: calibrator-against-calibrator test on these nights.
