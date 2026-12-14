"""Section C (mircx_cal.script lines 388-449, deepclean + edge purge) against IDL."""
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from conftest import load_dump, oracle_dir, strings

from mircx_pycal import deepclean, merge

COLS = {"OI_VIS": ["MJD", "STA_INDEX", "VISAMP", "VISAMPERR", "VISPHI", "VISPHIERR", "FLAG"],
        "OI_VIS2": ["MJD", "STA_INDEX", "VIS2DATA", "VIS2ERR", "FLAG"],
        "OI_T3": ["MJD", "STA_INDEX", "T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR", "FLAG"]}
CHANNEL_COLS = {"VISAMP", "VISAMPERR", "VISPHI", "VISPHIERR", "VIS2DATA", "VIS2ERR",
                "T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR", "FLAG"}


@pytest.fixture(scope="module")
def cleaned(night):
    """Python legacy deepclean + edge purge for every star, keyed by L1 file name."""
    idl = load_dump("A", night)
    oracle_dir("C", night)
    files = strings(idl["unmerged_files"])
    if not Path(files[0]).exists():
        pytest.skip("staged inputs missing")
    aliases = strings(idl["alias_string"])
    out = {}
    for alias in sorted(set(aliases)):
        star_files = [f for f, a in zip(files, aliases) if a == alias]
        _, tables, flux = merge.merge_star(star_files, alias)
        res = deepclean.deepclean_legacy(tables, flux)
        name = merge.l1_name(alias, tables["OI_VIS2"].meta["DATE-OBS"])
        out[name] = (tables, res)
    out["_night"] = night
    return out


def test_rows_values_and_flags_match_idl(cleaned):
    l1 = oracle_dir("C", cleaned["_night"])
    for name, value in cleaned.items():
        if name.startswith("_"):
            continue
        tables, res = value
        with fits.open(l1 / name) as ref:
            nw = len(tables["OI_WAVELENGTH"])
            chans = deepclean.purge_edge_channels(nw)
            np.testing.assert_array_equal(ref["OI_WAVELENGTH"].data["EFF_WAVE"],
                                          np.asarray(tables["OI_WAVELENGTH"]["EFF_WAVE"])[chans])
            for ext, cols in COLS.items():
                keep, flag = res[ext]
                want_rows = len(ref[ext].data)
                assert keep.sum() == want_rows, (name, ext, int(keep.sum()), want_rows)
                for col in cols:
                    got = flag if col == "FLAG" else np.asarray(tables[ext][col])
                    got = got[keep]
                    if col in CHANNEL_COLS:
                        got = got[:, chans]
                    want = ref[ext].data[col]
                    if want.dtype.kind == "f":
                        np.testing.assert_array_equal(got, want, err_msg=f"{name} {ext}.{col}")
                    else:
                        assert np.array_equal(got, want), (name, ext, col)


def test_reasons_cover_every_removed_row(cleaned):
    for name, value in cleaned.items():
        if name.startswith("_"):
            continue
        _, res = value
        for ext in COLS:
            keep, _ = res[ext]
            logged = set().union(*res["reasons"][ext].values()) if res["reasons"][ext] else set()
            assert logged == set(np.flatnonzero(~keep).tolist()), (name, ext)


def test_idl_helpers():
    assert list(deepclean.idl_sub(np.arange(4), [-1])) == [3]       # single: from end
    assert list(deepclean.idl_sub(np.arange(4), [-1, 4, 5])) == [0, 3, 3]  # array: clipped
    np.testing.assert_allclose(deepclean.idl_hanning(8),
                               [0, 0.146446615, 0.5, 0.853553414, 1, 0.853553295, 0.5,
                                0.146446496], atol=5e-9)
    assert deepclean._interpol(np.array([10., 20., 30.]), np.array([.6, .8, 1.]), .5) == pytest.approx(5.0)
    # decreasing x (calc_syserr's chi2 curve)
    assert deepclean._interpol(np.array([0., 1., 2.]), np.array([3., 2., 0.5]), 1.0) == pytest.approx(5 / 3)


def test_flux_dropouts_downward_only_per_block():
    rng = np.random.default_rng(1)
    mjd = np.concatenate([60000 + np.arange(10) * 0.5 / 1440,          # block 1
                          60000 + (10 + np.arange(10) * 0.5) / 1440])   # block 2 after a gap
    flux = np.exp(rng.normal(0, 0.03, (20, 2)))
    flux[10:, 0] *= 0.5          # level jump between blocks: not a dropout
    flux[4, 0] *= 0.4            # strong dip: dropout
    flux[6, 1] *= 2.5            # strong spike: never a dropout
    bad = deepclean.flux_dropouts(mjd, flux)
    assert bad[:, 0].tolist() == [i == 4 for i in range(20)]
    assert not bad[:, 1].any()


def test_flux_dropouts_telescope_absent_in_a_block():
    """A telescope with no flux in a whole block (MYSTIC 2024Jul02) is skipped, not a crash."""
    rng = np.random.default_rng(2)
    mjd = np.concatenate([60000 + np.arange(10) * 0.5 / 1440,
                          60000 + (10 + np.arange(10) * 0.5) / 1440])
    flux = np.exp(rng.normal(0, 0.03, (20, 2)))
    flux[10:, 0] = np.nan
    flux[4, 0] *= 0.4
    bad = deepclean.flux_dropouts(mjd, flux)
    assert bad[:, 0].tolist() == [i == 4 for i in range(20)]
    assert not bad[:, 1].any()


def test_circular_value_test_ignores_wrap():
    t = 60000 + np.arange(12) * 0.5 / 1440
    phi = np.array([179., -179., 178., -178., 179.5, -179.5, 179., -179., 178.5, -178.5, 179., 90.])
    err = np.full(12, 1.0)
    bad = deepclean._clip_fixed(phi, 20 / 1440, 5.0, t, errors=err, circular=True)
    assert bad.tolist() == [11]          # only the 90 deg jump; +-179 are neighbours


def test_error_factor_rule_with_useful_floor():
    t = 60000 + np.arange(12) * 0.5 / 1440
    err = np.full(12, 0.01)
    err[3], err[7], err[9] = 0.05, 0.2, 0.08   # 5x, 20x (above floor), 8x
    assert deepclean._clip_fixed(err, 20 / 1440, 10.0, t, side="factor").tolist() == [7]
    assert deepclean._clip_fixed(err, 20 / 1440, 10.0, t, side="factor", floor=0.3).tolist() == []


def _one_triangle(phi_of, err_of, seed=3):
    """Synthetic star (tests/test_gui_core.raw_star); the records of its first triangle get
    T3PHI = phi_of(n, nchan) and T3PHIERR = err_of(n, nchan). Returns tables, flux, rows."""
    from test_gui_core import raw_star
    raw = raw_star("CAL", ntime=12, seed=seed)
    flux = [[m, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0] for m in np.unique(raw["OI_VIS2"]["MJD"])]
    t3 = raw["OI_T3"]
    sta = np.asarray(t3["STA_INDEX"])
    rows = np.flatnonzero((sta == sta[0]).all(axis=1))
    rows = rows[np.argsort(np.asarray(t3["MJD"])[rows])]
    nchan = np.asarray(t3["T3PHI"]).shape[1]
    t3["MJD"][rows] = t3["MJD"][rows[0]] + np.arange(len(rows)) * 0.5 / 1440   # 30 s apart
    t3["T3PHI"][rows] = phi_of(len(rows), nchan)
    t3["T3PHIERR"][rows] = err_of(len(rows), nchan)
    return raw, flux, rows


def test_error_above_floor_and_3x_typical_removes_the_record():
    """Agreed rule (science lead, 2026-10-25; restored 2026-12-12): an error cuts only when
    above its floor (20 deg) AND more than 3x typical."""
    def errs(n, nchan):
        e = np.full((n, nchan), 5.0)
        e[3], e[7] = 18.0, 45.0            # 3.6x typical but below the floor; above both
        return e
    tables, flux, rows = _one_triangle(lambda n, c: np.zeros((n, c)), errs)
    res = deepclean.deepclean(tables, flux)
    assert np.flatnonzero(~res["OI_T3"][0][rows]).tolist() == [7]
    assert res["reasons"]["OI_T3"]["t3phierr"] == {int(rows[7])}


def test_incoherent_record_fails_the_coherence_test():
    """A record whose phases are random across channels (fringes lost) fails whatever its
    quoted errors; a phase slope common to all records does not (deepclean test
    't3coherence': circular scatter across channels > 40 deg and > 3x its neighbours')."""
    t = 60000 + np.arange(12) * 0.5 / 1440
    phi = np.linspace(-30, 30, 8) + np.random.default_rng(3).normal(0, 4, (12, 8))
    phi[9] = [-170.0, 60.0, -40.0, 150.0, -100.0, 10.0, 110.0, -140.0]
    coh = np.array([deepclean.circ_std(p) for p in phi])
    assert coh[9] > 100 and np.delete(coh, 9).max() < 30
    bad = deepclean._clip_fixed(coh, 20 / 1440, deepclean.COHERENCE_FACTOR, t, side="factor",
                                floor=deepclean.COHERENCE_FLOOR)
    assert bad.tolist() == [9]
    assert deepclean.circ_std([10.0, 10.0, 10.0]) < 1e-3


def test_fixed_path_shepard_rates(cleaned):
    """Regression for the agreed fixed path (deepclean v1, 2026-10-24; error cut and
    channel-coherence test of 2026-12-12: 239/2478 V2, 32/3188 T3): rows removed on
    Shepard, excluding rows already empty (closure phases: T3AMP-only NaN not counted)."""
    if cleaned["_night"] != "shepard":
        pytest.skip("rates recorded for Shepard")
    idl = load_dump("A")
    files, aliases = strings(idl["unmerged_files"]), strings(idl["alias_string"])
    cut = {"OI_VIS2": [0, 0], "OI_T3": [0, 0]}
    for alias in sorted(set(aliases)):
        _, tables, flux = merge.merge_star([f for f, a in zip(files, aliases) if a == alias], alias)
        res = deepclean.deepclean(tables, flux)
        for ext in cut:
            keep, flag = res[ext]
            nonempty = ~flag.all(axis=1)
            cut[ext][0] += int((~keep & nonempty).sum())
            cut[ext][1] += int(nonempty.sum())
    assert cut["OI_VIS2"][0] / cut["OI_VIS2"][1] == pytest.approx(0.096, abs=0.005)
    assert cut["OI_T3"][0] / cut["OI_T3"][1] == pytest.approx(0.010, abs=0.003)
