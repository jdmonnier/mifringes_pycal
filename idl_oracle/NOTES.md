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
`mircx_transferfunction` has cursor/dialog/read loops (lines ~360-523, ~854-1093) —
verify they are gated by `scriptmode=auto=1`; `xfer_plot=0` suppresses XFER plot.
`mircx_reduce_ps` opens windows 0-7 (needs a display, or redirect).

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

## Precision caveat (needs science-lead decision)
IDL `randomn` returns float32 and many arrays are `fltarr`; bit-level agreement may require
mimicking float32 arithmetic. Expect ~1e-7 relative where IDL computes in single precision.
