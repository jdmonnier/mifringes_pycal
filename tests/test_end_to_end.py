"""End to end: `pycal --legacy-quirks` from the pipeline files vs IDL's written L2 files.

Same choices as the oracle run (all stars targets, default calibrators, the night's
averaging time and identifier) and the same random-number streams.
"""
import json

import numpy as np
import pytest
from astropy.io import fits
from conftest import FIXTURES, REPO, load_dump, oracle_dir

from mircx_pycal import cli
from mircx_pycal.legacy import transfer

pytestmark = pytest.mark.slow    # whole legacy pipeline with PDFs, ~4-5 min per night; run with `pytest -m slow`

RNG = REPO / "run_outputs" / "rng"
F_ANSWERS = {"shepard": (15, "JDM"), "mystic_2022aug21": (5, "JDM")}
SIMBAD_RECORDED = {"shepard": "simbad_shepard.json", "mystic_2022aug21": "simbad_mystic_2022aug21.json"}
COLS = {"OI_VIS2": ["MJD", "UCOORD", "VCOORD", "INT_TIME", "STA_INDEX", "VIS2DATA", "VIS2ERR",
                    "FLAG"],
        "OI_T3": ["MJD", "U1COORD", "V1COORD", "U2COORD", "V2COORD", "INT_TIME", "STA_INDEX",
                  "T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR", "FLAG"],
        "OI_VIS": ["MJD", "UCOORD", "VCOORD", "STA_INDEX", "VISAMP", "VISAMPERR", "VISPHI",
                   "VISPHIERR", "FLAG"],
        "OI_WAVELENGTH": ["EFF_WAVE", "EFF_BAND"],
        "OI_ARRAY": ["STA_INDEX", "STAXYZ", "DIAMETER"]}


@pytest.fixture(scope="module")
def run(night, tmp_path_factory):
    load_dump("K", night)
    idl_dir = oracle_dir("K", night)
    if not (RNG / "normal_f32.bin").exists():
        pytest.skip("RNG streams missing")
    out = tmp_path_factory.mktemp(f"pycal_{night}")
    avg, ident = F_ANSWERS[night]
    # SIMBAD answers as IDL saw them (section A oracle), so the run needs no network
    recorded = json.loads((FIXTURES / SIMBAD_RECORDED[night]).read_text())
    cache = out / "simbad_cache.json"
    cache.write_text(json.dumps({"main:" + k: v for k, v in recorded.items()
                                 if not k.startswith("_")}))
    rc = cli.main([str(REPO / "run_outputs" / night / "input"), "--legacy-quirks", "-q",
                   "--avg-time", str(avg), "--id", ident, "--out-dir", str(out),
                   "--simbad-cache", str(cache),
                   "--rng-stream", str(RNG / "normal_f32.bin"), str(RNG / "uniform_f32.bin")])
    assert rc == 0
    return idl_dir, out


def test_same_products(run):
    idl_dir, out = run
    idl = sorted(p.name.replace("MIRCX_IDL", "MIFRINGES_PYCAL")
                 for p in idl_dir.glob("*_L2.*.oifits"))
    assert sorted(p.name for p in out.glob("*.oifits")) == idl


def test_products_match_idl(run):
    idl_dir, out = run
    for ref in sorted(idl_dir.glob("*_L2.*.oifits")):
        mine = out / ref.name.replace("MIRCX_IDL", "MIFRINGES_PYCAL")
        with fits.open(ref) as a, fits.open(mine) as b:
            assert a["OI_TARGET"].data["TARGET"][0].strip() == b["OI_TARGET"].data["TARGET"][0].strip()
            for ext, cols in COLS.items():
                da, db = a[ext].data, b[ext].data
                assert len(da) == len(db), (ref.name, ext, len(db), len(da))
                for c in cols:
                    x, y = np.asarray(db[c]), np.asarray(da[c])
                    if c in ("FLAG", "STA_INDEX"):
                        assert np.array_equal(x, y), (ref.name, ext, c)
                    elif c in ("T3PHI", "VISPHI"):
                        d = transfer.mod360(x.astype(float) - y)
                        assert np.nanmax(np.abs(d), initial=0) < 1e-4, (ref.name, ext, c)
                    else:
                        ok = np.isclose(x.astype(float), y, rtol=1e-5, atol=1e-9, equal_nan=True)
                        assert ok.all(), (ref.name, ext, c, int((~ok).sum()))
