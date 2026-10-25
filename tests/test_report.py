"""PDF summary (report.py, port of MIRCX/DRS/mircx_reduce_ps.pro) vs IDL's PDF for W Ser."""
import numpy as np
import pytest
from conftest import REPO

from mircx_pycal import merge, report

AVG = REPO / "run_outputs/shepard/l1_K/MIRCX_L2.2023Jul26.W_Ser.MIRCX_IDL.JDM.AVG15m.oifits"
# Block titles printed by IDL in MIRCX_L2.2023Jul26.W_Ser.MIRCX_IDL.JDM.AVG15m.pdf (pages 5-6;
# Hershey fonts, so read off the rendered page, not extracted as text)
IDL_V2_TITLES = ["05:13:06 UT", "05:19:05 UT", "05:23:04 UT", "05:26:06 UT"]
IDL_T3_TITLES = ["05:12:26 UT", "05:19:41 UT", "05:23:15 UT", "05:25:57 UT"]


@pytest.fixture(scope="module")
def tables():
    if not AVG.exists():
        pytest.skip("IDL section K products missing")
    return merge.read_tables(AVG)[1]


def _titles(tab, good, dt):
    n = good.sum(axis=1)
    rows = n > 0
    mjd = np.asarray(tab["MJD"], float)[rows]
    blk = report._time_blocks(mjd, dt)
    return [report._ut(np.average(mjd[blk == b], weights=n[rows][blk == b]))
            for b in range(blk.max() + 1)]


def test_time_blocks_match_idl(tables):
    g2 = report._good(tables["OI_VIS2"], "VIS2DATA", "VIS2ERR")
    g3 = report._good(tables["OI_T3"], "T3PHI", "T3PHIERR")
    dt = report.block_window(tables["OI_VIS2"]["INT_TIME"], g2)   # V2 window reused for T3
    assert _titles(tables["OI_VIS2"], g2, dt) == IDL_V2_TITLES
    assert _titles(tables["OI_T3"], g3, dt) == IDL_T3_TITLES


def test_ud_fit_close_to_idl(tables):
    """IDL legend: 0.34 mas (mpfit). The chi2 valley is flat (delta chi2 ~ 1 between 0.32
    and 0.34 mas), so only rough agreement is expected."""
    v2 = tables["OI_VIS2"]
    wave = np.asarray(tables["OI_WAVELENGTH"]["EFF_WAVE"], float)
    sf = np.hypot(v2["UCOORD"], v2["VCOORD"])[:, None] / wave
    ok = report._good(v2, "VIS2DATA", "VIS2ERR")
    d, v0 = report.fit_ud(sf[ok], np.asarray(v2["VIS2DATA"])[ok], np.asarray(v2["VIS2ERR"])[ok])
    assert abs(d - 0.34) < 0.03 and 0.9 < v0 < 1.0


def test_pdf_any_array_size(tables, tmp_path):
    """Nothing hard-wired to 6 telescopes: a 4-telescope subset makes a complete PDF."""
    t = dict(tables)
    keep = set(sorted(int(s) for s in t["OI_ARRAY"]["STA_INDEX"])[:4])
    for k in ("OI_VIS", "OI_VIS2", "OI_T3"):
        m = np.array([set(int(x) for x in s) <= keep for s in t[k]["STA_INDEX"]])
        t[k] = t[k][m]
    out = tmp_path / "sub4.pdf"
    report.make_pdf(out, t, "4T")
    assert out.stat().st_size > 10000
