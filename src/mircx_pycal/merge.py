"""Setup survey and per-star merge of input OIFITS files (mircx_cal.script section B)."""
import warnings
from datetime import date

import numpy as np
from astropy.io import fits
from astropy.table import Table, vstack

from .inputs import esopar, primary_header_cards

DATA_TABLES = ("OI_VIS", "OI_VIS2", "OI_T3", "OI_FLUX")
WAVE_TOL = 1e-3            # setups match if EFF_WAVE/EFF_BAND agree within this x channel width
ARRAY_TOL_M = 0.01         # script line 277: telescope positions may differ by <= 1 cm

# MIRC-X/CHARA specifics: STA_INDEX 1..6 = S1 S2 E1 E2 W1 W2 (script lines 218-223).
CHARA_CART_KEYS = {1: "HIERARCH CHARA CARTPOSS1 ", 2: "HIERARCH CHARA CARTPOSS2 ",
                   3: "HIERARCH CHARA CARTPOSE1 ", 4: "HIERARCH CHARA CARTPOSE2 ",
                   5: "HIERARCH CHARA CARTPOSW1 ", 6: "HIERARCH CHARA CARTPOSW2 "}


# Header keywords that describe table layout; astropy regenerates them on write.
TABLE_STRUCTURE_KEYS = ("XTENSION", "BITPIX", "NAXIS", "PCOUNT", "GCOUNT", "TFIELDS",
                        "TTYPE", "TFORM", "TUNIT", "TDIM", "TNULL", "TSCAL", "TZERO")


class MergeWarning(UserWarning):
    """Merge succeeded but inputs were not fully consistent."""


def read_tables(path, custom=False):
    """Primary header and OI tables of one file (missing tables are absent); custom=True
    also reads our NS_* tables."""
    tables = {}
    prefixes = ("OI_", "NS_") if custom else ("OI_",)
    with fits.open(path) as hdul:
        header = hdul[0].header.copy()
        for hdu in hdul[1:]:
            if hdu.name.startswith(prefixes):
                meta = {k: v for k, v in hdu.header.items()
                        if not k.startswith(TABLE_STRUCTURE_KEYS)}
                tables[hdu.name] = Table(hdu.data.copy(), meta=meta)
    return header, tables


# --- setup survey -----------------------------------------------------------
def same_wavelengths(w1, w2, tol=WAVE_TOL):
    """True if two OI_WAVELENGTH tables describe the same channels."""
    if len(w1) != len(w2):
        return False
    width = np.abs(np.asarray(w1["EFF_BAND"], float))
    for col in ("EFF_WAVE", "EFF_BAND"):
        if np.any(np.abs(np.asarray(w1[col], float) - np.asarray(w2[col], float)) > tol * width):
            return False
    return True


def survey_setups(files, tol=WAVE_TOL):
    """Group files by instrument setup (OI_WAVELENGTH), in order of first appearance.

    Returns a list of dicts: name (INSMODE, with _2, _3 for repeats), insmode,
    wavelength (first file's table) and files. Warns when files are joined
    whose wavelength tables are close but not identical.
    """
    setups = []
    for path in files:
        with fits.open(path) as hdul:
            wave = Table(hdul["OI_WAVELENGTH"].data)
            insmode = str(hdul[0].header.get("INSMODE", "UNKNOWN")).strip()
        for s in setups:
            if same_wavelengths(s["wavelength"], wave, tol):
                if not same_wavelengths(s["wavelength"], wave, 0.0):
                    warnings.warn(f"{path}: wavelengths differ slightly from setup "
                                  f"{s['name']}; merged anyway", MergeWarning)
                s["files"].append(path)
                break
        else:
            n = sum(s["insmode"] == insmode for s in setups)
            setups.append({"name": insmode + (f"_{n + 1}" if n else ""), "insmode": insmode,
                           "wavelength": wave, "files": [path]})
    return setups


# --- per-file products --------------------------------------------------------
def idl_median(values):
    """IDL MEDIAN without /EVEN: NaNs ignored (Inf kept, sorted as huge); for even counts
    the upper middle value."""
    values = np.asarray(values, float)
    v = np.sort(values[~np.isnan(values)])
    return v[len(v) // 2] if len(v) else np.nan


def flux_summary(oi_flux, stations=range(1, 7)):
    """One file's MIRCX_OIFLUX row (script lines 232-247): [median MJD, median flux per station]."""
    row = [idl_median(oi_flux["MJD"])]
    for sta in stations:
        sel = np.asarray(oi_flux["STA_INDEX"]) == sta
        row.append(idl_median(np.asarray(oi_flux["FLUXDATA"])[sel]))
    return np.array(row)


def airpath_rows(path, target_id, cart_keys=CHARA_CART_KEYS):
    """NS_MI_AIRPATH rows for one file: header cart positions at MJD-OBS (a snapshot)."""
    cards = primary_header_cards(path)
    mjd = float(esopar_number(cards, "MJD-OBS "))
    return [(target_id, mjd, 0.0, sta, float(esopar_number(cards, key)))
            for sta, key in cart_keys.items()]


def esopar_number(cards, parameter):
    """MIRCX/DRS/esopar.pro lines 40-45, numeric branch: value between '=' and '/'."""
    hits = [c for c in cards if parameter in c]
    if not hits:
        return -1.0
    card = min(hits, key=lambda c: c.find("="))
    p1 = card.find("=")
    p2 = card.find("/", p1 + 1)
    return float(card[p1 + 2:p2] if p2 != -1 else card[p1 + 2:])


# --- merge ------------------------------------------------------------------
def merge_star(files, alias):
    """Merge one star's files of one setup (script lines 200-337, per alias).

    Tables OI_ARRAY, OI_TARGET and OI_WAVELENGTH come from the first file, with
    OI_TARGET.TARGET set to `alias`; data tables are concatenated in file order.
    Returns (primary_header, tables, flux_rows) where flux_rows are the per-file
    MIRCX_OIFLUX summaries. Telescope positions differing by more than
    ARRAY_TOL_M from the first file give a MergeWarning (IDL stopped).
    """
    header, first = read_tables(files[0])
    first["OI_TARGET"]["TARGET"] = alias
    target_id = int(first["OI_TARGET"]["TARGET_ID"][0])
    parts = {name: [] for name in DATA_TABLES}
    airpath, flux_rows = [], []
    for path in files:
        tables = first if path == files[0] else read_tables(path)[1]
        shift = np.max(np.abs(np.asarray(tables["OI_ARRAY"]["STAXYZ"])
                              - np.asarray(first["OI_ARRAY"]["STAXYZ"])))
        if shift > ARRAY_TOL_M:
            warnings.warn(f"{path}: telescope positions differ by {shift:.3f} m from "
                          f"{files[0]}", MergeWarning)
        for name in DATA_TABLES:
            if name in tables:
                parts[name].append(tables[name])
        if "OI_FLUX" in tables:
            flux_rows.append(flux_summary(tables["OI_FLUX"]))
        airpath += airpath_rows(path, target_id)
    merged = {k: first[k] for k in ("OI_ARRAY", "OI_TARGET", "OI_WAVELENGTH")}
    for name, tabs in parts.items():
        if tabs:
            merged[name] = vstack(tabs, metadata_conflicts="silent")
            merged[name].meta = dict(tabs[0].meta)
    merged["NS_MI_AIRPATH"] = Table(rows=airpath, names=("TARGET_ID", "MJD", "INT_TIME",
                                                         "STA_INDEX", "CART_POS"),
                                    dtype=("i2", "f8", "f8", "i2", "f8"))
    return header, merged, np.array(flux_rows)


def seconds_since_0h(mjd, date_obs):
    """MIRCX/DRS/mircx_mjd2sec.pro lines 1-19: seconds since 0h UT of each row's DATE-OBS.

    Same arithmetic as IDL, including its precision loss from going through JD
    (~1e-5 s). OIFITS 2 TIME must be zero, so this is computed when needed, not stored.
    """
    mjd = np.atleast_1d(np.asarray(mjd, float))
    dates = np.atleast_1d(date_obs)
    jd1 = np.array([date.fromisoformat(str(d)[:10]).toordinal() + 1721424.5 for d in dates])
    jd0 = mjd + 2400000.5
    return (jd0 - jd1) * 24.0 * 3600.0


def l1_name(alias, date_obs, prefix="MIRCX_L1"):
    """Script lines 340-357: '<prefix>.<YYYYMonDD>.<alias with _>.ALL.oifits'."""
    d = date.fromisoformat(str(date_obs)[:10])
    return f"{prefix}.{d.strftime('%Y%b%d')}.{alias.replace(' ', '_')}.ALL.oifits"


def write_l1(path, header, tables):
    """Write a merged star as OIFITS 2 (TIME columns zeroed, as the standard requires)."""
    hdus = [fits.PrimaryHDU(header=header)]
    for name in ("OI_ARRAY", "OI_TARGET", "OI_WAVELENGTH", "OI_VIS", "OI_VIS2", "OI_T3",
                 "OI_FLUX", "NS_MI_AIRPATH"):
        if name not in tables:
            continue
        tab = tables[name].copy()
        if "TIME" in tab.colnames:
            tab["TIME"] = 0.0
        hdu = fits.BinTableHDU(tab, name=name)
        for k, v in tab.meta.items():
            if k not in hdu.header and k != "EXTNAME":
                hdu.header[k] = v
        if name == "NS_MI_AIRPATH":
            hdu.header["ARRNAME"] = tables["OI_ARRAY"].meta.get("ARRNAME", "")
            hdu.header["TUNIT2"] = "day"
            hdu.header["TUNIT3"] = "s"
            hdu.header["TUNIT5"] = "m"
        hdus.append(hdu)
    fits.HDUList(hdus).writeto(path, overwrite=True)
