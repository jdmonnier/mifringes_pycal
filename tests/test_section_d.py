"""Section D (mircx_cal.script lines 449-556): flat per-channel night arrays vs IDL."""
import numpy as np
import pytest
from conftest import load_dump, strings

from mircx_pycal import deepclean, flatten, merge

KEYS = ("MJD", "STA_INDEX", "WAVE_ID")
COLS = {
    "v2": ["EFF_WAVE", "EFF_BAND", "WAVE_ID", "RA", "DEC", "TIME", "MJD", "INT_TIME",
           "VIS2DATA", "VIS2ERR", "UCOORD", "VCOORD", "U", "V", "SFU", "BASELINE", "PA",
           "STA_INDEX", "FLAG"],
    "t3": ["EFF_WAVE", "WAVE_ID", "TIME", "MJD", "T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR",
           "U1COORD", "V1COORD", "U2COORD", "V2COORD", "U3COORD", "V3COORD", "U1", "V3",
           "BASELINE1", "BASELINE3", "PA1", "PA2", "PA3", "STA_INDEX", "FLAG"],
    "vis": ["EFF_WAVE", "MJD", "VISAMP", "VISAMPERR", "VISPHI", "VISPHIERR", "U", "V",
            "BASELINE", "PA", "STA_INDEX", "FLAG"],
}


@pytest.fixture(scope="module")
def flat(night):
    a = load_dump("A", night)
    files, aliases = strings(a["unmerged_files"]), strings(a["alias_string"])
    stars = []
    for alias in sorted(set(aliases), key=lambda s: s.replace(" ", "_")):
        _, tables, flux = merge.merge_star([f for f, x in zip(files, aliases) if x == alias], alias)
        res = deepclean.deepclean_legacy(tables, flux)
        cleaned = deepclean.apply_clean(tables, res, legacy_quirks=True)
        cleaned["OI_TARGET"] = tables["OI_TARGET"]
        stars.append(cleaned)
    return stars, flatten.flatten_night(stars, legacy_quirks=True), night


def _sta(arr):
    return np.vstack([np.asarray(s) for s in arr["STA_INDEX"]])


def _sorted(arr, names):
    sta = _sta(arr)
    order = np.lexsort([np.asarray(arr["WAVE_ID"])] + [sta[:, k] for k in range(sta.shape[1])][::-1]
                       + [np.asarray(arr["MJD"])])
    return order


@pytest.mark.parametrize("kind", ["v2", "t3", "vis"])
def test_flat_records_match_idl(flat, kind):
    idl = load_dump("D", flat[2])[kind]
    py = flat[1][kind]
    assert len(py) == len(idl)
    oi, op = _sorted(idl, KEYS), _sorted(py, KEYS)
    for col in COLS[kind]:
        want = (_sta(idl) if col == "STA_INDEX" else np.asarray(idl[col]))[oi]
        got = np.asarray(py[col])[op]
        if col == "FLAG":
            want = want == 84
        if want.dtype.kind == "f":
            if col.startswith(("BASELINE", "SFU")):
                np.testing.assert_allclose(got, want, rtol=1e-6, err_msg=f"{kind}.{col}")
            else:
                np.testing.assert_allclose(got, want, rtol=1e-12, atol=1e-9, err_msg=f"{kind}.{col}")
        else:
            assert np.array_equal(got.reshape(want.shape), want), f"{kind}.{col}"
    targets = sorted({s.decode().strip() for s in idl["TARGET"]})
    assert targets == sorted({str(s).strip() for s in py["TARGET"]})


def test_labels_and_prefix(flat):
    d = load_dump("D", flat[2])
    stars = flat[0]
    assert flatten.target_labels(stars) == strings(d["target_string"])
    assert flatten.l2_prefix(stars[0]["OI_WAVELENGTH"]["EFF_WAVE"]) == d["prefix_l2"].strip()
    assert flatten.l2_prefix([2.2e-6], beamcomb="MYSTIC") == "MYSTIC_L2."
    with pytest.raises(ValueError):
        flatten.l2_prefix([2.2e-6], beamcomb="MIRC")


def test_alt_az_close_to_idl(flat):
    d = load_dump("D", flat[2])
    v2 = d["v2"]
    alt, az, ha = flatten.chara_hor(v2["RA"], v2["DEC"], v2["MJD"])
    assert np.max(np.abs(alt - d["tel_alt"])) < 0.2
    assert np.max(np.abs((az - d["tel_az"] + 180) % 360 - 180)) < 0.2
    assert np.max(np.abs((ha - d["tel_ha"] + 180) % 360 - 180)) < 0.05
