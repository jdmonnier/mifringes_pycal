"""Calibrator-diameter errors as correlated errors (fixed path; not in IDL, no oracle).

The transfer function's diameter sensitivities are checked against direct perturbation of
the calibrator models; OI_CORR against the covariance built by hand.
"""
import numpy as np
from astropy.table import Table

from mircx_pycal import calibrate, transfer

NCAL, NTG = 60, 10
NAMES = np.array(["A"] * 30 + ["B"] * 30)
PE2 = np.where(NAMES == "A", 0.02, 0.05)
STEP = 0.1


def _records(rng, n):
    return {"TIME": np.sort(rng.uniform(0, 3 * 3600, n)), "RA": np.full(n, 200.0),
            "DEC": np.full(n, 30.0), "MJD": np.full(n, 60000.3)}


def _hor(ra, dec, mjd):
    return np.full(len(ra), 60.0), np.full(len(ra), 100.0), 0


def _ratio(func, cal, tg, model, sysv, scaled, **kw):
    """actual / predicted fractional change of the transfer function when each
    calibrator's value/model rises by STEP x its fractional model error (a small step, so
    the comparison tests the linear sensitivity; fractional model error kept)."""
    out = {}
    for name in ("A", "B"):
        d = []
        r0 = func(tg, cal, model, sysv, 2, 20, transfer.NumpyRNG(1), _hor, nsamps=2, dfrac=d,
                  diam_in_boot=False, **kw)
        m2 = {k: v.copy() for k, v in model.items()}
        sel = NAMES == name
        for c in scaled:
            m2[c][sel] = m2[c][sel] / (1 + STEP * PE2[sel])   # value/model up by STEP x PE2
        r1 = func(tg, cal, m2, sysv, 2, 20, transfer.NumpyRNG(1), _hor, nsamps=2,
                  diam_in_boot=False, **kw)
        out[name] = (r1[0] / r0[0] - 1) / (STEP * np.array([x[name] for x in d]))
    return out


def test_v2_sensitivity_matches_perturbation():
    """Two calibrators that disagree (V2/model 1.1 vs 0.75): the weights move with the
    values, which the sensitivity must include."""
    rng = np.random.default_rng(0)
    cal, tg = _records(rng, NCAL), _records(rng, NTG)
    cal["TARGET"] = NAMES
    cal["VIS2DATA"] = np.where(NAMES == "A", 0.9, 0.6) * rng.uniform(0.95, 1.05, NCAL)
    cal["VIS2ERR"] = np.full(NCAL, 0.04)
    model = {"VIS2DATA": np.full(NCAL, 0.8), "VIS2ERR": 0.8 * PE2}
    sysv = {"VIS2DATA": np.ones(NCAL), "VIS2ERR": np.full(NCAL, 0.03)}
    for name, r in _ratio(transfer.caltables_vis2, cal, tg, model, sysv,
                          ("VIS2DATA", "VIS2ERR")).items():
        assert np.all(np.abs(r - 1) < 0.01), (name, r)


def test_t3amp_sensitivity_matches_perturbation():
    """Scattered closure phases (calibrator B much noisier): the amplitude of the complex
    mean responds through cos(phase - mean phase)."""
    rng = np.random.default_rng(0)
    cal, tg = _records(rng, NCAL), _records(rng, NTG)
    cal["TARGET"] = NAMES
    cal["T3AMP"] = rng.uniform(0.6, 0.9, NCAL)
    cal["T3AMPERR"] = np.full(NCAL, 0.05)
    cal["T3PHI"] = np.where(NAMES == "A", rng.normal(0, 10, NCAL), rng.normal(0, 70, NCAL))
    cal["T3PHIERR"] = np.full(NCAL, 10.0)
    model = {"T3AMP": np.full(NCAL, 0.8), "T3AMPERR": 0.8 * PE2, "T3PHI": np.zeros(NCAL),
             "T3PHIERR": np.zeros(NCAL)}
    sysv = {"T3AMP": np.ones(NCAL), "T3AMPERR": np.zeros(NCAL)}
    for name, r in _ratio(transfer.caltables_t3, cal, tg, model, sysv, ("T3AMP", "T3AMPERR"),
                          legacy=False).items():
        assert np.all(np.abs(r - 1) < 0.01), (name, r)


def _tables():
    v2 = Table({"VIS2DATA": [[0.5, 0.6, 0.7], [0.4, np.nan, 0.3]],
                "VIS2ERR": [[0.02, 0.03, 0.02], [0.02, np.nan, 0.03]]})
    t3 = Table({"T3AMP": [[0.2, 0.25, 0.3]], "T3AMPERR": [[0.01, 0.02, 0.01]]})
    rng = np.random.default_rng(1)
    diam = {"cals": ["A", "B"], "OI_VIS2": rng.uniform(0, 0.01, (2, 3, 2)),
            "OI_T3": rng.uniform(0, 0.005, (1, 3, 2))}
    return {"OI_VIS2": v2, "OI_T3": t3}, diam


def test_oi_corr_indices_and_values():
    tables, diam = _tables()
    corr, n = calibrate.corr_table(tables, diam)
    assert corr.meta["NDATA"] == 9 and corr.meta["CORRNAME"] == "DIAM"
    assert list(tables["OI_VIS2"]["CORRINDX_VIS2DATA"]) == [1, 4]
    assert list(tables["OI_T3"]["CORRINDX_T3AMP"]) == [7]
    assert tables["OI_VIS2"].meta["CORRNAME"] == "DIAM"
    assert np.all(corr["JINDX"] > corr["IINDX"]) and corr["IINDX"].min() >= 1
    s = np.vstack([diam["OI_VIS2"].reshape(6, 2), diam["OI_T3"].reshape(3, 2)])
    err = np.concatenate([np.ravel(tables["OI_VIS2"]["VIS2ERR"]), np.ravel(tables["OI_T3"]["T3AMPERR"])])
    s[~np.isfinite(err)] = 0                     # the NaN channel has no correlations
    want = (s @ s.T) / np.outer(np.where(np.isfinite(err), err, 1), np.where(np.isfinite(err), err, 1))
    got = np.zeros((9, 9))
    got[corr["IINDX"] - 1, corr["JINDX"] - 1] = corr["CORR"]
    iu = np.triu_indices(9, 1)
    keep = np.abs(want[iu]) >= calibrate.CORR_MIN
    assert np.allclose(got[iu][keep], want[iu][keep])
    assert np.all(got[iu][~keep] == 0)
    assert not np.any(got[4, :]) and not np.any(got[:, 4])     # NaN channel (row 2, ch 2)


def test_diamerr_table_rebuilds_covariance():
    tables, diam = _tables()
    tab = calibrate.diamerr_table(tables, diam)
    assert len(tab) == 3 * 2                      # 3 rows x 2 calibrators, all non-zero
    v2rows = tab[tab["EXTNAME"] == "OI_VIS2"]
    a = v2rows[(v2rows["ROW"] == 1) & (v2rows["CALIBRATOR"] == "B")]["SIGMA"][0]
    assert np.allclose(a, diam["OI_VIS2"][0, :, 1])
