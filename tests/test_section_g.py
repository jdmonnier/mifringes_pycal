"""Section G (mircx_transferfunction) legacy path vs IDL, same random draws."""
from pathlib import Path

import numpy as np
import pytest
from conftest import DUMPS, REPO, load_dump
from scipy.io import readsav

from mircx_pycal.legacy import transfer

pytestmark = pytest.mark.slow    # legacy transfer function, ~2 min per night; run with `pytest -m slow`

RNG_DIR = REPO / "run_outputs" / "rng"


def _flat(rec, cols):
    out = {}
    for c in cols:
        x = rec[c]
        if c == "STA_INDEX":
            x = np.vstack([np.asarray(s) for s in x])
        elif c == "TARGET":
            x = np.array([s.decode().strip() for s in x])
        elif c == "FLAG":
            x = np.asarray(x) == 84
        out[c] = np.asarray(x)
    return out


@pytest.fixture(scope="module")
def run(night):
    flatten = pytest.importorskip("mircx_pycal.flatten")
    if not hasattr(flatten, "chara_hor_legacy"):
        pytest.skip("chara_hor_legacy not available")
    e = load_dump("E", night)
    g = load_dump("G", night)
    internal = DUMPS / night / "xfer_internal_G.sav"
    if not internal.exists() or not (RNG_DIR / "normal_f32.bin").exists():
        pytest.skip("oracle G internals or RNG streams missing")
    cols2 = ["TARGET", "TARGET_ID", "RA", "DEC", "MJD", "TIME", "WAVE_ID", "U", "V",
             "VIS2DATA", "VIS2ERR", "STA_INDEX", "FLAG"]
    cols3 = ["TARGET", "TARGET_ID", "RA", "DEC", "MJD", "TIME", "WAVE_ID", "U1", "V1", "U2",
             "V2", "U3", "V3", "T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR", "STA_INDEX", "FLAG"]
    v2, t3 = _flat(e["v2"], cols2), _flat(e["t3"], cols3)
    ids = {s: int(i) for s, i in zip(v2["TARGET"], v2["TARGET_ID"])}
    ids.update({s: int(i) for s, i in zip(t3["TARGET"], t3["TARGET_ID"])})
    h = g["headers"]
    headers = [{"source": h["SOURCE"][i].decode().strip(), "calib": int(h["CALIB"][i]),
                "target": int(h["TARGET"][i]), "calsize": float(h["CALSIZE"][i]),
                "calsizeerr": float(h["CALSIZEERR"][i])} for i in range(len(h))]
    rng = transfer.StreamRNG(RNG_DIR / "normal_f32.bin", RNG_DIR / "uniform_f32.bin")
    out = transfer.transfer_function(v2, t3, headers, ids, rng, flatten.chara_hor_legacy,
                                     legacy=True)
    return out, readsav(internal)


def _cmp(got, want, rtol, what):
    want = np.asarray(want, float)
    got = np.asarray(got, float)
    ok = np.isclose(got, want, rtol=rtol, atol=rtol * 1e-3, equal_nan=True)
    assert ok.all(), f"{what}: {np.sum(~ok)}/{len(ok)} differ; worst at {np.flatnonzero(~ok)[:5]}"


def test_types_models_and_systematics(run):
    out, idl = run
    assert np.array_equal(out["v2_type"], idl["v2_type"])
    assert np.array_equal(out["t3_type"], idl["t3_type"])
    # target-only stars (type 1): IDL stores plot scale factors in v2_cal; not science
    c2 = out["v2_type"] >= 2
    _cmp(out["v2_cal"]["VIS2DATA"][c2], idl["v2_cal"]["VIS2DATA"][c2], 1e-5, "v2 model")
    _cmp(out["v2_cal"]["VIS2ERR"][c2], idl["v2_cal"]["VIS2ERR"][c2], 1e-4, "v2 model err")
    _cmp(out["v2_sys"]["VIS2ERR"][c2], idl["v2_sys"]["VIS2ERR"][c2], 1e-4, "v2 sys")


def test_v2_transfer_function(run):
    out, idl = run
    _cmp(out["v2_xfer"]["VIS2DATA"], idl["v2_xfer"]["VIS2DATA"], 1e-5, "v2 xfer")
    _cmp(out["v2_xfer"]["VIS2ERR"], idl["v2_xfer"]["VIS2ERR"], 1e-4, "v2 xfer err")
    assert np.array_equal(out["v2"]["FLAG"], idl["v2"]["FLAG"] == 84)


def test_t3_transfer_function(run):
    out, idl = run
    for c, tol in (("T3AMP", 1e-5), ("T3AMPERR", 1e-4), ("T3PHIERR", 1e-4)):
        _cmp(out["t3_xfer"][c], idl["t3_xfer"][c], tol, f"t3 xfer {c}")
    # phases: circular difference, absolute tolerance in degrees (decisions.md)
    d = transfer.mod360(out["t3_xfer"]["T3PHI"] - idl["t3_xfer"]["T3PHI"])
    assert np.nanmax(np.abs(d)) < 1e-5, f"t3 xfer T3PHI max diff {np.nanmax(np.abs(d))} deg"
    assert np.array_equal(out["t3"]["FLAG"], idl["t3"]["FLAG"] == 84)
