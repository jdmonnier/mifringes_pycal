# IDL oracle — findings for building the batch driver (2026-10-24)

Goal: run the unmodified `mircx_cal.script` non-interactively on the Shepard
night and SAVE stage-boundary intermediates for the Python tests.

## Environment
- `setup_mircx` = `source ~/.mircx_setup` = `export IDL_STARTUP=~/mircx_idl_startup.pro`.
- `!path` order (same in home and `Subversion/Users/MIRCX_files` copies):
  `.` > `MIRCX/DRS` > `+MIRCX/` > `Libraries/JDM_Misc` > `+Libraries`.
  The data_path/coadd_path/fast_path variables differ between copies but are unused by the script.
- Script normally run from `Subversion/Users/MIRCX_files` (reads `mircx_aliasfile.txt`,
  `mircx_calibrators.txt`, `chara_xyz.txt` from cwd).
- IDL licence = network server `license-idl.dsc.umich.edu:4080`.

## Output hazard
Script writes to `<chosen_dir>/MIRCX_IDL/` (`spawn,'mkdir -p'`). Never point it at the real
corpus dir (would overwrite the stored 2024 products). Use a staging dir of symlinks to the
180 root `*_oifits.fits` under `run_outputs/` (gitignored).

## Interactive inputs to answer (mircx_cal.script line numbers)
| Line | Call | Shepard answer |
|---:|---|---|
| 76 | `dialog_pickfile(/dir)` | staging dir (trailing `/`) |
| 394 | `read,ans_deepclean` | `y` |
| 397 | `read,ans_purge` | `y` |
| 611/629 | `queryvizier` (live VizieR JSDC + Kervella); `read,dummy` if >1 match | stub -> non-struct (udh only seeds diameters of *unknown* cals; all 4 cals are in the catalog file) |
| 680 | `dialog_checklist` TARGETS | HD 198288, HD 218393, HIP 101341, W Ser (confirm vs stored run) |
| 688 | `dialog_checklist` CALIBRATORS | HD 189462, HD 199693, HD 225172, SAO 52164 |
| 741 | `read` alternative cal model, once per cal | `N` x4 |
| 785 | `dialog_input` avg time (min) | 15 |
| 793 | `dialog_input` identifier | JDM |
| 803 | `dialog_checklist` use previous badflags | index 0 (No) |

Calibrator diameters found in `mircx_calibrators.txt` lines 203-206:
HD_189462 0.38500±0.00993, HD_199693 0.87147±0.05599, HD_225172 0.47515±0.01321,
SAO_52164 0.28174±0.00629 (all Bourges2017).

Other possible prompts: `mircx_aliascheck` calls `querysimbad` and may `dialog_input`/`stop`
for unknown aliases (all 8 targets present in alias file lines 678-690);
`mircx_transferfunction` cursor/dialog/read loops are skipped when `scriptmode=auto=1`
(script line 58): `goto,skipv2` at line 371 and `goto,skipt3` at line 879. The
`mircx_xfer_*_figure` calls and `window,0/1/2` run *before* those skips, so auto mode still draws.
`xfer_plot=0` only suppresses the PS/PDF (`make_plot`, line 38). Script line 953 skips the
BADFLAG update in auto mode. CVIS calibration is skipped by `goto,skipcvis` (line 909).

## Display
IDL needs an X display even in auto mode (`window`, `wset`, `device,window_state`; `set_plot,'Z'`
would break these). Use `/opt/X11/bin/Xvfb :99` + `DISPLAY=:99` for headless runs;
`/usr/local/bin/idl` is installed.

## Random numbers
`randomn/randomu(seed,...)` with an undefined *local* `seed` in:
`caltables_vis2_v2.pro:77,80`, `caltables_t3_v2.pro:88,90,93`,
`mircx_calibmodels.pro:20,29,38,46-87`, `mircx_complex_avg.pro:22-23`.
The same scan also found unseeded calls in `caltables_psnorm.pro:73-74` and
`caltables_t3amp.pro:48-49`; neither routine is called (uncommented) from
`mircx_cal.script` or any DRS/OI-data/OI-Fitting routine, so they are outside this path —
patch them too if a later trace shows otherwise.
Every IDL run therefore differs. Plan: patched copies of the four called routines in
`idl_oracle/patched/` (first on !path) that take draws from a seeded generator and append
them to a binary stream; Python replays the stream. Only the RNG source changes.

## Precision
Decided 2026-10-24; see `docs/decisions.md` "Numerical precision". The RNG stream must
store the raw float32 draws so the replay is bit-exact.

## Answering dialogs (tested 2026-10-24)
A user `dialog_pickfile.pro` first on `!path` compiles but does NOT override the IDL
built-in: the call still opens the real dialog. So the driver runs an extracted copy of
the script lines with each dialog call text-substituted by its scripted answer (listed in
the driver), always under Xvfb so nothing reaches the user's screen. Library `.pro`
routines (e.g. `dialog_checklist`, `queryvizier`) can still be shadowed via `!path`.
