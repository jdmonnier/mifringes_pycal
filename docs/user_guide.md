# mircx_pycal — User Guide

How to calibrate a night of MIRC-X/MYSTIC data with `mircx_pycal`. For what the
calibration does and why, see [methods.md](methods.md).

Status: draft, grown as the port proceeds. Commands are placeholders until the
corresponding step is ported.

## What you need

- Python 3 with NumPy and Astropy *(final requirements pending)*.
- A directory of reduced MIRC-X OIFITS files (`*_oifits.fits`) for one night.
- Support files, kept in the directory you run from:
  - `mircx_aliasfile.txt` — canonical target names (`identifier,alias` per line);
  - `mircx_calibrators.txt` — calibrator diameters;
  - `chara_xyz.txt` — CHARA telescope positions.
- Internet access for SIMBAD name lookups.

## Quick start (automatic mode)

*(pending)* Automatic mode asks no questions and opens no windows. It writes
calibrated OIFITS files and PDF summary plots to `<night>/MIRCX_IDL/`.

## Step by step

### 1. Choose the night's directory

Point the pipeline at the directory holding the `*_oifits.fits` files. Output is
written to a new `MIRCX_IDL/` subdirectory; your input files are never modified.

### 2. Check target names

Each file's target is mapped to a canonical name through SIMBAD and
`mircx_aliasfile.txt`. If a target is not in the alias file, you are asked for a
name: at most 16 characters, use spaces rather than underscores, and no `*`.
Your answer is added to the alias file for future nights.

## Troubleshooting

- **Unexpected or duplicated target names:** check `mircx_aliasfile.txt` for the
  object's SIMBAD main identifier; there must be exactly one matching line.
