"""Fixed-path transfer function per cell (GUI phase G0, docs/gui_plan.md section 8).

Inputs are the IDL section-E dumps of the two reference nights (the fixed path differs
from IDL by design, so there is no IDL comparison here). Checks: the new engine equals
the previous fixed path (frozen in mircx_pycal.legacy) for everything deterministic and
agrees in distribution for the bootstrap errors; transfer_cell alone equals the full run
in every cell; a recompute from the cache after an edit equals a fresh run; timing.
"""
import time

import numpy as np
import pytest
from conftest import load_dump
from test_section_g import _flat

from mircx_pycal import flatten, transfer
from mircx_pycal.legacy import transfer as previous

COLS2 = ["TARGET", "TARGET_ID", "RA", "DEC", "MJD", "TIME", "WAVE_ID", "U", "V", "VIS2DATA",
         "VIS2ERR", "STA_INDEX", "FLAG"]
COLS3 = ["TARGET", "TARGET_ID", "RA", "DEC", "MJD", "TIME", "WAVE_ID", "U1", "V1", "U2", "V2",
         "U3", "V3", "T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR", "STA_INDEX", "FLAG"]
SEED = 1


class TableHor:
    """Altitude/azimuth looked up from one astropy evaluation per distinct direction and
    time: the same values whatever subset is asked for, and fast enough to run the old
    per-group code."""

    def __init__(self, hor, *recs):
        key = np.vstack([np.column_stack([r["RA"], r["DEC"], r["MJD"]]) for r in recs])
        self.u = np.unique(key, axis=0)
        self.alt, self.az, self.ha = hor(self.u[:, 0], self.u[:, 1], self.u[:, 2])
        self.idx = {tuple(k): i for i, k in enumerate(self.u)}

    def __call__(self, ra, dec, mjd):
        i = np.array([self.idx[(a, d, m)] for a, d, m in zip(ra, dec, mjd)], int)
        return self.alt[i], self.az[i], self.ha[i]


class ChainRNG:
    """For the previous code: the new engine's model draws (header order), then a
    sequential generator for everything else."""

    def __init__(self, queue, seed):
        self.q = list(queue)
        self.g = previous.NumpyRNG(seed)

    def randomn(self, n=None):
        return self.q.pop(0) if (self.q and n == 4) else self.g.randomn(n)

    def randomu(self, n):
        return self.g.randomu(n)


@pytest.fixture(scope="module")
def night_inputs(night):
    e, g = load_dump("E", night), load_dump("G", night)
    v2, t3 = _flat(e["v2"], COLS2), _flat(e["t3"], COLS3)
    ids = {s: int(i) for s, i in zip(v2["TARGET"], v2["TARGET_ID"])}
    ids.update({s: int(i) for s, i in zip(t3["TARGET"], t3["TARGET_ID"])})
    h = g["headers"]
    headers = [{"source": h["SOURCE"][i].decode().strip(), "calib": int(h["CALIB"][i]),
                "target": int(h["TARGET"][i]), "calsize": float(h["CALSIZE"][i]),
                "calsizeerr": float(h["CALSIZEERR"][i])} for i in range(len(h))]
    return v2, t3, headers, ids, TableHor(flatten.chara_hor, v2, t3)


@pytest.fixture(scope="module")
def full(night_inputs):
    v2, t3, headers, ids, hor = night_inputs
    cache = {}
    return transfer.transfer_function(v2, t3, headers, ids, SEED, hor, cache=cache), cache


def _same_dicts(a, b, rtol=0.0, atol=0.0):
    """Lists of {calibrator: value} or None: same keys, values within tolerance."""
    for x, y in zip(a, b):
        if x is None or y is None:
            assert x is y, (x, y)
            continue
        assert x.keys() == y.keys()
        for k in x:
            assert abs(x[k] - y[k]) <= atol + rtol * abs(y[k]), (k, x[k], y[k])


def _close(got, want, rtol, what):
    got, want = np.asarray(got, float), np.asarray(want, float)
    ok = np.isclose(got, want, rtol=rtol, atol=0, equal_nan=True)
    assert ok.all(), f"{what}: {np.sum(~ok)}/{len(ok)} differ, worst {np.nanmax(np.abs(got / want - 1))}"


@pytest.mark.slow    # runs the previous fixed path (1-2 min per night); one-off proof of the G0 refactor
def test_matches_previous_fixed_path(night_inputs, full):
    """The previous fixed path (one random stream for the whole night, 15-minute target
    groups) and the per-cell engine agree on everything that does not depend on the random
    draws, given the same calibrator-model draws. Tolerances: the previous code rounded to
    single precision in places (values 1e-6; model and systematic errors 1e-3, the
    single-precision chi2 grid). Bootstrap errors and the T3 values (whose weights carry
    100-draw Monte-Carlo chunk errors) are compared in distribution."""
    v2, t3, headers, ids, hor = night_inputs
    new, _ = full
    queue = []
    for h in headers:
        if h["calib"] == 1:
            queue += list(transfer.model_rng(SEED, h["source"]).randomn((100, 4)))
    old = previous.transfer_function(v2, t3, headers, ids, ChainRNG(queue, 5), hor, legacy=False)
    for kind in ("v2", "t3"):
        assert np.array_equal(new[kind]["FLAG"], old[kind]["FLAG"])
        assert np.array_equal(new[f"{kind}_type"], old[f"{kind}_type"])
    _close(new["v2_cal"]["VIS2DATA"], old["v2_cal"]["VIS2DATA"], 1e-6, "V2 model")
    _close(new["v2_cal"]["VIS2ERR"], old["v2_cal"]["VIS2ERR"], 1e-3, "V2 model err")
    _close(new["t3_cal"]["T3AMP"], old["t3_cal"]["T3AMP"], 1e-6, "T3 model")
    assert np.nanmax(np.abs(transfer.mod360(new["t3_cal"]["T3PHI"] - old["t3_cal"]["T3PHI"]))) < 1e-6
    _close(new["v2_sys"]["VIS2DATA"], old["v2_sys"]["VIS2DATA"], 1e-6, "V2 sys mean")
    _close(new["v2_sys"]["VIS2ERR"], old["v2_sys"]["VIS2ERR"], 1e-3, "V2 sys err")
    _close(new["t3_sys"]["T3AMP"], old["t3_sys"]["T3AMP"], 1e-6, "T3 sys mean")
    _close(new["t3_sys"]["T3AMPERR"], old["t3_sys"]["T3AMPERR"], 1e-3, "T3 sys err")
    _close(new["v2_xfer"]["VIS2DATA"], old["v2_xfer"]["VIS2DATA"], 1e-6, "V2 transfer function")
    _same_dicts(new["v2_share"], old["v2_share"], rtol=1e-5)
    _same_dicts(new["v2_dfrac"], old["v2_dfrac"], rtol=1e-3)
    assert np.array_equal(new["v2"]["VIS2ERR"] == 0, old["v2"]["VIS2ERR"] == 0)
    assert np.array_equal(new["t3"]["T3PHIERR"] == 0, old["t3"]["T3PHIERR"] == 0)
    # T3: chunk errors are Monte-Carlo (100 draws, ~7% noise) and set the weights
    _close(new["t3_xfer"]["T3AMP"], old["t3_xfer"]["T3AMP"], 0.05, "T3 amplitude transfer")
    d = transfer.mod360(new["t3_xfer"]["T3PHI"] - old["t3_xfer"]["T3PHI"])
    assert np.nanmax(np.abs(d)) < 1.0, f"T3 phase transfer differs by {np.nanmax(np.abs(d))} deg"
    # T3 shares and sensitivities follow the same Monte-Carlo weights (and the 10 h / 90 deg
    # switch, decided on a Monte-Carlo median): same keys, loosely the same values
    _same_dicts(new["t3_share"], old["t3_share"], rtol=0.5, atol=0.25)
    _same_dicts(new["t3_dfrac"], old["t3_dfrac"], rtol=1.0, atol=3e-3)
    # bootstrap errors: 20 draws each, so point by point they scatter; same distribution
    for kind, col in (("v2", "VIS2ERR"), ("t3", "T3AMPERR"), ("t3", "T3PHIERR")):
        r = np.asarray(new[f"{kind}_xfer"][col]) / np.asarray(old[f"{kind}_xfer"][col])
        r = r[np.isfinite(r) & (np.asarray(old[f"{kind}_xfer"][col]) > 0)]
        assert abs(np.median(r) - 1) < 0.05, (kind, col, np.median(r))
        assert np.percentile(r, 1) > 0.25 and np.percentile(r, 99) < 4.0, (kind, col)


def test_cell_alone_equals_full_run(night_inputs, full):
    """transfer_cell on a cell's own records, with the cell's generator, gives bit for bit
    what the full run stored for that cell: values, errors, systematics, flags, shares."""
    v2, t3, headers, ids, hor = night_inputs
    xf, _ = full
    prep = transfer.prepare_night(v2, t3, headers, ids, SEED, hor)
    v2p, t3p, cal2, cal3 = prep["v2"], prep["t3"], prep["v2_cal"], prep["t3_cal"]
    for kind, recs, cal, scales in (("v2", v2p, cal2, (2.0, 20.0)), ("t3", t3p, cal3, (3.0, 30.0))):
        cols = transfer.V2_COLS if kind == "v2" else transfer.T3_COLS
        any_cal = bool((recs["TYPE"] >= 2).any())
        err_col = "VIS2ERR" if kind == "v2" else "T3PHIERR"
        for group, wave, idx in xf["cells"][kind]:
            crec = {c: recs[c][idx] for c in transfer.CELL_COLS + cols}
            cmod = {c: cal[c][idx] for c in cols}
            res = transfer.transfer_cell(kind, crec, group, wave, headers, cmod, scales,
                                         transfer.cell_rng(SEED, kind, group, wave),
                                         any_cal=any_cal)
            for c in cols:
                assert np.array_equal(res["xfer"][c], xf[f"{kind}_xfer"][c][idx], equal_nan=True), (kind, group, wave, c)
                assert np.array_equal(res["sys"][c], xf[f"{kind}_sys"][c][idx], equal_nan=True)
            assert np.array_equal(res["flag"], xf[kind]["FLAG"][idx])
            ez = res["err_zero"]
            assert (xf[kind][err_col][idx][ez] == 0).all()
            assert np.array_equal(xf[kind][err_col][idx][~ez], recs[err_col][idx][~ez])
            _same_dicts(res["share"], [xf[f"{kind}_share"][i] for i in idx])
            _same_dicts(res["dfrac"], [xf[f"{kind}_dfrac"][i] for i in idx])


def _assert_same_run(a, b):
    for kind in ("v2", "t3"):
        cols = transfer.V2_COLS if kind == "v2" else transfer.T3_COLS
        assert np.array_equal(a[kind]["FLAG"], b[kind]["FLAG"])
        for c in cols:
            assert np.array_equal(a[kind][c], b[kind][c], equal_nan=True)
            for part in ("xfer", "sys", "cal"):
                assert np.array_equal(a[f"{kind}_{part}"][c], b[f"{kind}_{part}"][c], equal_nan=True), (kind, part, c)
        _same_dicts(a[f"{kind}_share"], b[f"{kind}_share"])
        _same_dicts(a[f"{kind}_dfrac"], b[f"{kind}_dfrac"])


def test_incremental_recompute_equals_full_rerun(night_inputs, full):
    """Flag one calibrator V2 point: from the cache, only that cell is recomputed, and the
    result is identical to a fresh run of the edited night. Then change the V2 scales:
    every V2 cell is recomputed, again identical to a fresh run."""
    v2, t3, headers, ids, hor = night_inputs
    xf0, cache = full
    ncell = {k: len(xf0["cells"][k]) for k in ("v2", "t3")}
    assert xf0["cache_stats"] == {"computed": sum(ncell.values()), "cached": 0}
    v2e = {k: np.array(v) for k, v in v2.items()}
    cal_rows = np.flatnonzero((xf0["v2"]["TYPE"] >= 2) & ~xf0["v2"]["FLAG"])
    v2e["FLAG"][cal_rows[len(cal_rows) // 3]] = True
    fresh = transfer.transfer_function(v2e, t3, headers, ids, SEED, hor)
    inc = transfer.transfer_function(v2e, t3, headers, ids, SEED, hor, cache=cache)
    assert inc["cache_stats"] == {"computed": 1, "cached": ncell["v2"] + ncell["t3"] - 1}
    _assert_same_run(fresh, inc)
    assert not np.array_equal(fresh["v2_xfer"]["VIS2DATA"], xf0["v2_xfer"]["VIS2DATA"])
    fresh2 = transfer.transfer_function(v2e, t3, headers, ids, SEED, hor, v2_scales=(1.0, 10.0))
    inc2 = transfer.transfer_function(v2e, t3, headers, ids, SEED, hor, v2_scales=(1.0, 10.0),
                                      cache=cache)
    assert inc2["cache_stats"] == {"computed": ncell["v2"], "cached": ncell["t3"]}
    _assert_same_run(fresh2, inc2)


def test_seed_scheme(night_inputs):
    """Same seed, same results; a cell's generator depends only on its key; a fresh seed is
    drawn and returned when none is given."""
    v2, t3, headers, ids, hor = night_inputs
    a = transfer.transfer_function(v2, t3, headers, ids, 7, hor)
    b = transfer.transfer_function(v2, t3, headers, ids, 7, hor)
    _assert_same_run(a, b)
    c = transfer.transfer_function(v2, t3, headers, ids, None, hor)
    assert isinstance(c["seed"], int) and c["seed"] != 7
    assert not np.array_equal(a["v2_xfer"]["VIS2ERR"], c["v2_xfer"]["VIS2ERR"])
    g1, g2 = transfer.cell_rng(7, "v2", (1, 2), 3), transfer.cell_rng(7, "v2", (1, 2), 3)
    assert np.array_equal(g1.randomn(5), g2.randomn(5))
    assert not np.array_equal(transfer.cell_rng(7, "t3", (1, 2), 3).randomn(5), g1.randomn(5))


def test_cell_timing_budget(night_inputs, night):
    """docs/gui_plan.md section 8: a MIRC-X cell in under 30 ms (mean over the night's
    cells, both kinds, including the leave-one-out evaluations of the reference run where
    every star is both target and calibrator)."""
    if night != "shepard":
        pytest.skip("MIRC-X budget")
    v2, t3, headers, ids, hor = night_inputs
    prep = transfer.prepare_night(v2, t3, headers, ids, SEED, hor)
    v2p, t3p, cal2, cal3 = prep["v2"], prep["t3"], prep["v2_cal"], prep["t3_cal"]
    times = []
    for kind, recs, cal, scales in (("v2", v2p, cal2, (2.0, 20.0)), ("t3", t3p, cal3, (3.0, 30.0))):
        cols = transfer.V2_COLS if kind == "v2" else transfer.T3_COLS
        for group, wave, idx in transfer.cell_index(recs):
            crec = {c: recs[c][idx] for c in transfer.CELL_COLS + cols}
            cmod = {c: cal[c][idx] for c in cols}
            t0 = time.perf_counter()
            transfer.transfer_cell(kind, crec, group, wave, headers, cmod, scales,
                                   transfer.cell_rng(SEED, kind, group, wave))
            times.append(time.perf_counter() - t0)
    print(f"cell time: mean {np.mean(times) * 1e3:.1f} ms, max {np.max(times) * 1e3:.1f} ms")
    assert np.mean(times) < 0.030


def test_amplitude_only_invalid_t3(night_inputs, night):
    """A NaN T3AMP (deepclean's flux-dropout test, or a linked or manual amplitude-only
    invalidation) keeps the record and its closure phase: not IDL, which flags the record
    (docs/decisions.md, G0). The phase transfer function barely moves; the amplitude
    transfer function comes from the remaining points, or is NaN in a cell where every
    calibrator amplitude is NaN; other cells are untouched."""
    if night != "shepard":
        pytest.skip("one night is enough")
    v2, t3, headers, ids, hor = night_inputs
    base = transfer.transfer_function(v2, t3, headers, ids, SEED, hor)
    typ, cells = base["t3"]["TYPE"], base["cells"]["t3"]
    t3e = {k: np.array(v) for k, v in t3.items()}
    t3e["T3AMP"] = t3e["T3AMP"].astype(float)
    (_, _, idx_a), (_, _, idx_b) = cells[3], cells[10]
    cal_a = idx_a[typ[idx_a] >= 2][::3]           # a third of cell A's calibrator points
    tgt_a = idx_a[typ[idx_a] == 1][:5]            # and a few target-only points
    cal_b = idx_b[typ[idx_b] >= 2]                # every calibrator point of cell B
    t3e["T3AMP"][np.concatenate([cal_a, tgt_a, cal_b])] = np.nan
    xf = transfer.transfer_function(v2, t3e, headers, ids, SEED, hor)
    assert np.array_equal(xf["t3"]["FLAG"], base["t3"]["FLAG"])
    assert np.isnan(xf["t3"]["T3AMP"][cal_a]).all() and np.isnan(xf["t3"]["T3AMPERR"][tgt_a]).all()
    good_a = idx_a[~xf["t3"]["FLAG"][idx_a] & (typ[idx_a] > 0)]
    d = transfer.mod360(xf["t3_xfer"]["T3PHI"][good_a] - base["t3_xfer"]["T3PHI"][good_a])
    assert np.nanmax(np.abs(d)) < 2.0, np.nanmax(np.abs(d))
    for c in transfer.T3_COLS:
        assert np.isfinite(xf["t3_xfer"][c][good_a]).all(), c
    good_b = idx_b[~xf["t3"]["FLAG"][idx_b] & (typ[idx_b] > 0)]
    assert np.isnan(xf["t3_xfer"]["T3AMP"][good_b]).all()
    assert np.isfinite(xf["t3_xfer"]["T3PHI"][good_b]).all()
    assert np.isfinite(xf["t3_xfer"]["T3PHIERR"][good_b]).all()
    other = np.ones(len(typ), bool)
    other[idx_a] = other[idx_b] = False
    for c in transfer.T3_COLS:
        assert np.array_equal(xf["t3_xfer"][c][other], base["t3_xfer"][c][other], equal_nan=True), c
    # the block average (calibrate.average) uses the same complex mean
    amp = np.array([0.5, np.nan, 0.6, 0.55])
    a, ae, ph, pe = transfer.complex_avg(amp, np.full(4, 0.02), np.array([10.0, 12.0, 8.0, 11.0]),
                                         np.full(4, 2.0), transfer.NumpyRNG(0))
    assert np.isfinite(a) and np.isfinite(ae) and abs(ph - 10.25) < 0.5 and 0.5 < a < 0.6
    a, _, ph, _ = transfer.complex_avg(np.full(2, np.nan), np.full(2, 0.02), np.array([10.0, 12.0]),
                                       np.full(2, 2.0), transfer.NumpyRNG(0))
    assert np.isnan(a) and abs(ph - 11.0) < 1e-9


def test_complex_avg_robust_survives_bad_records():
    """Not IDL: the AVG closure phase of the default path is error-weighted and clipped, so
    a noisy record and a record with an implausibly small error do not capture it (W Ser
    2023Jul26, triangle E1-W1-S1... of docs/decisions.md 2026-12-12)."""
    phi = np.array([9.8, 9.2, -5.8, -7.7, -4.0, -15.7, 0.1, -9.7, -48.7, -3.5, -6.4, -83.7])
    err = np.array([5.4, 5.3, 8.9, 7.6, 8.2, 6.1, 4.5, 14.1, 23.0, 3.6, 90.7, 0.9])
    amp, amperr = np.ones(12), np.full(12, 0.1)
    a, ae, p, pe = transfer.complex_avg_robust(amp, amperr, phi, err, transfer.NumpyRNG(1))
    p = (p + 180) % 360 - 180
    assert abs(p + 3.0) < 3.0 and 1.0 < pe < 4.0
    # the IDL estimator on the same points is captured by the bad records
    _, _, p_idl, pe_idl = transfer.complex_avg(amp, amperr, phi, err, transfer.NumpyRNG(1))
    assert pe_idl > 20
    # clean data: same answer as the plain average, to within the error
    good = slice(0, 8)
    r = transfer.complex_avg_robust(amp[good], amperr[good], phi[good], err[good], transfer.NumpyRNG(1))
    i = transfer.complex_avg(amp[good], amperr[good], phi[good], err[good], transfer.NumpyRNG(1))
    assert abs(((r[2] - i[2] + 180) % 360) - 180) < r[3] and np.isfinite(r[0])
    # amplitude-only invalid points keep their phase
    amp2 = amp.copy(); amp2[:3] = np.nan
    r2 = transfer.complex_avg_robust(amp2[good], amperr[good], phi[good], err[good], transfer.NumpyRNG(1))
    assert np.isfinite(r2[0]) and abs(r2[2] - r[2]) < 1e-9
