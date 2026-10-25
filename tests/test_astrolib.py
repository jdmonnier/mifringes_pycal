"""Astrolib EQ2HOR chain via MIRCX/DRS/chara_hor.pro vs IDL (section D dump)."""
import numpy as np
from conftest import load_dump

from mircx_pycal import flatten


def test_chara_hor_legacy(night):
    d = load_dump("D", night)
    v2 = d["v2"]
    alt, az, ha = flatten.chara_hor_legacy(v2["RA"], v2["DEC"], v2["MJD"])
    for py, key in ((alt, "tel_alt"), (az, "tel_az"), (ha, "tel_ha")):
        assert np.max(np.abs(py - d[key])) < 1e-9, key
