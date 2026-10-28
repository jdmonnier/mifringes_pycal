"""VISAMP calibration (GUI phase G4b step 1; not in IDL, no oracle).

On the synthetic night of test_gui_core (VISAMP = sqrt(V2) + noise, CAL a 0.4 mas disk,
TGT at V = sqrt(0.5)): the VISAMP transfer function is the square root of the V2 one, its
diameter sensitivities are half, the SPLIT OI_VIS carries calibrated amplitudes with raw
phases and flags, the AVG OI_VIS has one row per V2 block, and NS_MI_DIAMERR / OI_CORR
include the VISAMP components. A NaN VISAMP keeps its phase.
"""
import numpy as np
import pytest
from astropy.io import fits
from test_gui_core import WAVE, Decision, _write_input, offline, persist, point_key  # noqa: F401

from mircx_pycal import cli, covariance, merge


@pytest.fixture
def products(tmp_path, offline):
    rng = np.random.default_rng(5)
    night = tmp_path / "night"
    night.mkdir()
    for i in range(6):
        for star, radec, dt in (("CAL", (300.0, 30.0), 0.0), ("TGT", (301.0, 31.0), 0.01)):
            _write_input(night / f"{star}_{i}_oifits.fits", star, 60151.2 + 0.02 * i + dt,
                         radec, rng)
    # one target amplitude invalidated by a review decision (a NaN in the input file would
    # flag the whole point in deepclean, as IDL does); phase valid
    ds = [Decision(point_key("VIS", "TGT", 60151.25, (1, 5), WAVE[1]), "NAN_VISAMP", reason="test")]
    dec = persist.write_decisions(tmp_path / "rev.json",
                                  persist.make_document("2023Jul26", "MIRCX",
                                                        {"identifier": "REV", "avg_time": 15.0}, ds))
    out = tmp_path / "out"
    rc = cli.main([str(night), "-q", "--auto", "--no-pdf", "--seed", "1", "--calibrators", "CAL",
                   "--avg-time", "15", "--out-dir", str(out), "--decisions", str(dec)])
    assert rc == 0
    (split,) = out.glob("*TGT*.SPLIT.oifits")
    (avg,) = out.glob("*TGT*.AVG15m.oifits")
    (xfer,) = out.glob("*TGT*.XFER.oifits")
    return split, avg, xfer


def _match_rows(a, b):
    """Row indices of a and b with the same (MJD, STA_INDEX)."""
    key = lambda t: {(round(float(m), 7), tuple(x)): i for i, (m, x) in enumerate(zip(t["MJD"], t["STA_INDEX"]))}
    ka, kb = key(a), key(b)
    both = sorted(set(ka) & set(kb))
    return np.array([ka[k] for k in both]), np.array([kb[k] for k in both])


def test_split_visamp_calibrated(products):
    split, _, _ = products
    with fits.open(split) as h:
        vis, v2 = h["OI_VIS"].data, h["OI_VIS2"].data
        fv, f2 = np.asarray(vis["FLAG"], bool), np.asarray(v2["FLAG"], bool)   # FITS int8
        iv, i2 = _match_rows(vis, v2)
        assert len(iv) > 50 and not fv.all(axis=1).any()      # all-flagged rows dropped
        amp, v2d = vis["VISAMP"][iv], v2["VIS2DATA"][i2]
        ok = np.isfinite(amp) & np.isfinite(v2d) & ~fv[iv] & ~f2[i2]
        assert ok.sum() > 100
        # TGT |V| = sqrt(0.5) calibrated by CAL (VISAMP sqrt(0.8), unresolved 0.4 mas disk)
        assert 0.74 < np.median(amp[ok]) < 0.82
        # consistent with V2: amplitude^2 against VIS2DATA at the 2% noise level
        assert np.median(np.abs(amp[ok] ** 2 / v2d[ok] - 1)) < 0.05
        # errors follow the inputs: fractional 0.02/sqrt(0.5) for VISAMP against 0.02/0.5 for
        # V2 (ratio 0.71), the transfer-function and diameter terms being half of V2's
        ratio = (vis["VISAMPERR"][iv][ok] / amp[ok]) / (v2["VIS2ERR"][i2][ok] / v2d[ok])
        assert abs(np.median(ratio) - 0.707) < 0.1
        # phases calibrated (dispersion cleanup + transfer phase): input noise around 0 with
        # error 1 comes out around 0, the transfer-phase error added in quadrature
        assert np.nanstd(vis["VISPHI"]) < 2.0
        perr = vis["VISPHIERR"][iv][ok]
        assert np.all(perr > 1.0) and np.median(perr) < 1.5
        # the invalid amplitude: NaN, phase kept, not flagged
        bad = np.isnan(vis["VISAMP"])
        assert bad.sum() == 1 and np.isfinite(vis["VISPHI"][bad]).all() and not fv[bad].any()
        # diameter components present for OI_VIS and about half the V2 ones (relative)
        d = h["NS_MI_DIAMERR"].data
        ext = np.char.strip(d["EXTNAME"].astype(str))
        assert (ext == "OI_VIS").any()
        rv = d[ext == "OI_VIS"][0]
        r2 = d[(ext == "OI_VIS2") & (d["ROW"] == i2[iv == rv["ROW"] - 1][0] + 1)][0]
        frac_v = rv["SIGMA"] / vis["VISAMP"][rv["ROW"] - 1]
        frac_2 = r2["SIGMA"] / v2["VIS2DATA"][r2["ROW"] - 1]
        assert np.allclose(frac_v, 0.5 * frac_2, rtol=0.25)


def test_avg_visamp_and_corr(products):
    _, avg, _ = products
    with fits.open(avg) as h:
        vis, v2 = h["OI_VIS"].data, h["OI_VIS2"].data
        iv, i2 = _match_rows(vis, v2)                   # one OI_VIS row per V2 block
        assert len(iv) >= 0.9 * len(v2)
        ok = (~np.asarray(vis["FLAG"], bool)[iv] & ~np.asarray(v2["FLAG"], bool)[i2]
              & np.isfinite(vis["VISAMP"][iv]))
        assert np.median(np.abs(vis["VISAMP"][iv][ok] ** 2 / v2["VIS2DATA"][i2][ok] - 1)) < 0.05
        # one record per block here (files 29 min apart, 15-min blocks): the phase and its
        # error are the input's
        perr = vis["VISPHIERR"][iv][ok]
        assert np.isfinite(vis["VISPHI"][iv][ok]).all() and np.all(perr > 1.0) and np.median(perr) < 1.6
        corr = h["OI_CORR"]
        assert "CORRINDX_VISAMP" in vis.columns.names
        assert corr.header["NDATA"] == v2["VIS2DATA"].size + h["OI_T3"].data["T3AMP"].size + vis["VISAMP"].size
    tables = merge.read_tables(avg, custom=True)[1]
    lr = covariance.lowrank(tables)
    assert any(ext == "OI_VIS" for ext, _, _ in lr["index"])
    model = np.nan_to_num(lr["value"])
    assert np.isfinite(covariance.chi2(lr, model))


def test_dispersion_records_and_xfer_product(products):
    split, _, xfer = products
    with fits.open(split) as h:
        hdr = h[0].header
        assert hdr["NS_MIFSR"] == "CALS" and hdr["NS_MIDSP"].startswith("pycal-dispersion")
        assert hdr["NS_MIP"] > 0 and "NS_MIGDT" in hdr
        gdt = h["NS_MI_GDT"].data
        vis = h["OI_VIS"].data
        # one cleanup record per OI_VIS row of the target
        key = lambda t: {(round(float(m), 7), tuple(int(x) for x in s)) for m, s in zip(t["MJD"], t["STA_INDEX"])}
        assert key(vis) <= key(gdt)
        assert set(np.char.strip(gdt["METHOD"].astype(str))) == {"GD+OFFSET"}
        assert np.all(gdt["AIRPATH"] == 0.0)          # synthetic files: no cart keywords
        assert np.all(np.abs(gdt["GD"]) < 2.0)        # input phases: noise only
    with fits.open(xfer) as h:
        x2, xv = h["OI_VIS2"].data, h["OI_VIS"].data
        ok2 = ~np.asarray(x2["FLAG"], bool)
        # the CAL (V2 0.8, 0.4 mas disk ~ unresolved) transfer function at the target's points
        assert 0.76 < np.median(x2["VIS2DATA"][ok2]) < 0.95 and np.all(x2["VIS2ERR"][ok2] > 0)
        okv = ~np.asarray(xv["FLAG"], bool)
        assert np.abs(np.nanmedian(xv["VISPHI"][okv])) < 1.0 and 0.85 < np.nanmedian(xv["VISAMP"][okv]) < 0.97
        assert "NS_MI_GDT" in h and h[0].header["NS_MIFSR"] == "CALS"
