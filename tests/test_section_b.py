"""Section B (mircx_cal.script lines 198-387) against the IDL-written L1 files."""
import os
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from conftest import load_dump, oracle_dir, strings

from mircx_pycal import inputs, merge

COMPARE = {  # columns IDL writes, compared exactly (TIME separately)
    "OI_VIS": ["TARGET_ID", "MJD", "INT_TIME", "VISAMP", "VISAMPERR", "VISPHI", "VISPHIERR",
               "UCOORD", "VCOORD", "STA_INDEX", "FLAG"],
    "OI_VIS2": ["TARGET_ID", "MJD", "INT_TIME", "VIS2DATA", "VIS2ERR", "UCOORD", "VCOORD",
                "STA_INDEX", "FLAG"],
    "OI_T3": ["TARGET_ID", "MJD", "INT_TIME", "T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR",
              "U1COORD", "V1COORD", "U2COORD", "V2COORD", "STA_INDEX", "FLAG"],
    "OI_WAVELENGTH": ["EFF_WAVE", "EFF_BAND"],
    "OI_ARRAY": ["TEL_NAME", "STA_NAME", "STA_INDEX", "DIAMETER", "STAXYZ"],
}


@pytest.fixture(scope="module")
def idl(night):
    d = load_dump("B", night)
    d["l1"] = oracle_dir("B", night)
    return d


@pytest.fixture(scope="module")
def merged(idl):
    """Python merge of every star, keyed by L1 file name."""
    files = sorted(Path(idl["dir_l1"]).parent.glob("*_oifits.fits"))  # staged inputs
    files = [str(f) for f in files]
    names = strings(idl["target_string"])
    aliases = strings(idl["alias_string"])
    assert names == [inputs.target_name(f) for f in files]
    (setup,) = merge.survey_setups(files)
    assert setup["files"] == files
    out = {}
    for alias in sorted(set(aliases)):
        star_files = [f for f, a in zip(files, aliases) if a == alias]
        header, tables, flux = merge.merge_star(star_files, alias)
        date_obs = tables["OI_VIS2"]["DATE"][0] if "DATE" in tables["OI_VIS2"].colnames \
            else tables["OI_VIS2"].meta["DATE-OBS"]
        out[merge.l1_name(alias, date_obs)] = (header, tables, flux, star_files)
    return out


def test_same_l1_files(idl, merged):
    idl_names = sorted(p.name for p in idl["l1"].glob("MIRCX_L1*.oifits"))
    assert sorted(merged) == idl_names


def test_tables_match_idl(idl, merged):
    for name, (_, tables, _, _) in merged.items():
        with fits.open(idl["l1"] / name) as ref:
            assert ref["OI_TARGET"].data["TARGET"][0] == tables["OI_TARGET"]["TARGET"][0]
            for ext, cols in COMPARE.items():
                for col in cols:
                    want = ref[ext].data[col]
                    got = np.asarray(tables[ext][col])
                    assert got.shape == want.shape, (name, ext, col)
                    if want.dtype.kind == "f":
                        np.testing.assert_array_equal(got, want, err_msg=f"{name} {ext}.{col}")
                    elif want.dtype.kind in "SU":
                        assert [s.strip() for s in got] == [s.strip() for s in want], (name, ext, col)
                    else:
                        assert np.array_equal(got, want), (name, ext, col)


def test_time_seconds_since_0h(idl, merged):
    # IDL fills TIME via mircx_mjd2sec; Python derives it from MJD and DATE-OBS.
    for name, (_, tables, _, _) in merged.items():
        with fits.open(idl["l1"] / name) as ref:
            for ext in ("OI_VIS", "OI_VIS2", "OI_T3"):
                date_obs = tables[ext].meta["DATE-OBS"]
                got = merge.seconds_since_0h(tables[ext]["MJD"], [date_obs] * len(tables[ext]))
                np.testing.assert_array_equal(got, ref[ext].data["TIME"])


def test_flux_summary_matches_idl(idl, merged):
    for name, (_, _, flux, _) in merged.items():
        star = name.split(".")[2]
        date = name.split(".")[1]
        ref = fits.getdata(idl["l1"] / f"MIRCX_OIFLUX.{date}.{star}.ALL.fits")
        np.testing.assert_array_equal(flux, ref, err_msg=name)  # IDL (7,n) reads as (n,7)


def test_airpath_positions_match_idl(idl, merged):
    # Cart positions agree; MJD is MJD-OBS for every file by design (IDL mixed definitions).
    for name, (_, tables, _, files) in merged.items():
        star = name.split(".")[2]
        date = name.split(".")[1]
        ref = fits.getdata(idl["l1"] / f"MIRCX_AIRPATHS.{date}.{star}.ALL.fits")
        ap = tables["NS_MI_AIRPATH"]
        pos = np.asarray(ap["CART_POS"]).reshape(len(files), 6)
        np.testing.assert_array_equal(pos, ref[:, 1:], err_msg=name)
        assert np.all(ap["INT_TIME"] == 0)
        assert np.all(ap["MJD"].reshape(len(files), 6)[:, 0] ==
                      [fits.getheader(f)["MJD-OBS"] for f in files])


def test_write_l1_roundtrip(merged, tmp_path):
    name, (header, tables, _, _) = next(iter(merged.items()))
    merge.write_l1(tmp_path / name, header, tables)
    with fits.open(tmp_path / name) as h:
        assert h["OI_VIS2"].header["OI_REVN"] == 2
        assert np.all(h["OI_VIS2"].data["TIME"] == 0)
        assert h["OI_FLUX"].header["CALSTAT"] == "U"
        assert h["NS_MI_AIRPATH"].header["ARRNAME"] == h["OI_ARRAY"].header["ARRNAME"]
        np.testing.assert_array_equal(h["OI_VIS2"].data["VIS2DATA"],
                                      np.asarray(tables["OI_VIS2"]["VIS2DATA"]))


def test_survey_splits_setups(tmp_path):
    w = lambda waves: {"EFF_WAVE": np.array(waves), "EFF_BAND": np.full(len(waves), 3e-8)}
    assert merge.same_wavelengths(w([1.6e-6, 1.7e-6]), w([1.6e-6 + 1e-12, 1.7e-6]))
    assert not merge.same_wavelengths(w([1.6e-6, 1.7e-6]), w([1.6e-6 + 1e-9, 1.7e-6]))
    assert not merge.same_wavelengths(w([1.6e-6]), w([1.6e-6, 1.7e-6]))


def test_idl_median_even_takes_upper_middle():
    assert merge.idl_median([4.0, 1.0, 3.0, 2.0]) == 3.0
    assert merge.idl_median([1.0, np.nan, 2.0]) == 2.0
    # Inf is not ignored (MYSTIC 2022Aug21 has flagged +inf VISAMP): sorted as huge
    assert merge.idl_median([1.0, 2.0, 3.0, np.inf, np.inf, 0.5]) == 3.0
