# mifringes_pycal

Calibration of optical/infrared interferometry data: from reduced OIFITS files of a
night to calibrated, averaged OIFITS 2 products with correlated errors, calibrator
bookkeeping and PDF summaries.

The program is based on the IDL calibration pipeline `mircx_cal.script`
(`mircx_transferfunction.pro` and companions) developed by John D. Monnier (University of Michigan) for the
CHARA instruments MIRC, MIRC-X and MYSTIC, ported to Python section by section and
verified against it. It is the calibration stage of MIFRINGES (Michigan Interferometric
Fringe Reduction and Next-generation Extraction System).

## Two paths

- `pycal --legacy-quirks` reproduces the IDL pipeline bit for bit on its reference
  nights (MIRC-X 2023Jul26 in H, MYSTIC 2022Aug21 in K), including its known quirks; the
  tag `idl-verified-2026-10-26` marks the verified state.
- `pycal` (default) is the improved path: confirmed IDL bugs fixed, robust target naming
  with SIMBAD and a calibrator database, deeper automatic cleaning, calibrator-diameter
  errors carried as correlated errors (`OI_CORR`, `NS_MI_DIAMERR`), calibrator weights
  (`NS_MI_CALINFO`), and OIFITS 2 output only.

## Install and run

```bash
conda activate mifringes            # numpy, scipy, astropy, astroquery, matplotlib
pip install -e .
pycal /path/to/night/oifits_dir     # products in <night>/MIFRINGES_PYCAL/
pycal --help
```

See [docs/user_guide.md](docs/user_guide.md) for options (`--auto`, `--avg-time`,
`--simbad-cache`, `--split-corr`, …), [docs/methods.md](docs/methods.md) for what each
step computes and why, [docs/decisions.md](docs/decisions.md) for the science choices
and IDL quirks, and [docs/gui_plan.md](docs/gui_plan.md) for the interactive review GUI
under construction.

## Layout

```
src/mircx_pycal/        the pipeline (inputs, aliases, merge, deepclean, transfer, calibrate, report, cli)
src/moifits_helpers/    general-purpose interferometry routines, written to move into moifits
tests/                  unit tests and tests against IDL oracle dumps (the dumps are not in git)
docs/                   user guide, methods, decisions, design brief, GUI plan, IDL inventory
```

## Licence

BSD 3-Clause; see [LICENSE](LICENSE).
