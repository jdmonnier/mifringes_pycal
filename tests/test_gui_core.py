"""Review-GUI core (G1, docs/gui_plan.md §5, §10): keys, effective state, linked flags,
undo/redo, persistence, BADFLAG import, dirty cells, NS_MI_CLEANLOG and headless replay.

Synthetic data only (no IDL oracle: this is new code, not a port). A night of 4
telescopes, 3 channels, 2 stars ("CAL", "TGT") and 3 times each."""
import json
import os
import sys
from itertools import combinations

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from mircx_pycal import calibrate, cli, deepclean, flatten
from mircx_pycal.gui import commands, flags, persist, replay
from mircx_pycal.gui.flags import Decision, point_key
from mircx_pycal.gui.session import build_session

WAVE = np.array([1.55e-6, 1.60e-6, 1.65e-6])
STATIONS = (1, 2, 3, 4)
BASELINES = list(combinations(STATIONS, 2))
TRIANGLES = list(combinations(STATIONS, 3))
MJD0 = {"CAL": 60151.20, "TGT": 60151.25}


def _xy(sta):
    return {1: (0.0, 0.0), 2: (100.0, 10.0), 3: (-50.0, 200.0), 4: (150.0, -120.0)}[sta]


def raw_star(star, ntime=3, seed=0):
    """Merged tables of one star (as merge.merge_star returns them)."""
    rng = np.random.default_rng(seed)
    nw = len(WAVE)
    mjd = MJD0[star] + 0.01 * np.arange(ntime)
    meta = {"DATE-OBS": "2023-07-26"}

    def uv(a, b):
        (xa, ya), (xb, yb) = _xy(a), _xy(b)
        return xb - xa, yb - ya

    v2, vis, t3 = [], [], []
    for m in mjd:
        for a, b in BASELINES:
            u, v = uv(a, b)
            v2.append((m, 60.0, (a, b), u, v, rng.uniform(0.3, 0.9, nw), np.full(nw, 0.02),
                       np.zeros(nw, bool)))
            vis.append((m, 60.0, (a, b), u, v, rng.uniform(0.5, 0.9, nw), np.full(nw, 0.02),
                        rng.uniform(-5, 5, nw), np.full(nw, 1.0), np.zeros(nw, bool)))
        for a, b, c in TRIANGLES:
            (u1, v1), (u2, v2_) = uv(a, b), uv(b, c)
            t3.append((m, 60.0, (a, b, c), u1, v1, u2, v2_, rng.uniform(0.1, 0.5, nw),
                       np.full(nw, 0.01), rng.uniform(-3, 3, nw), np.full(nw, 0.5),
                       np.zeros(nw, bool)))
    t = {"OI_VIS2": Table(rows=v2, names=("MJD", "INT_TIME", "STA_INDEX", "UCOORD", "VCOORD",
                                           "VIS2DATA", "VIS2ERR", "FLAG"), meta=dict(meta)),
         "OI_VIS": Table(rows=vis, names=("MJD", "INT_TIME", "STA_INDEX", "UCOORD", "VCOORD",
                                           "VISAMP", "VISAMPERR", "VISPHI", "VISPHIERR", "FLAG"),
                         meta=dict(meta)),
         "OI_T3": Table(rows=t3, names=("MJD", "INT_TIME", "STA_INDEX", "U1COORD", "V1COORD",
                                         "U2COORD", "V2COORD", "T3AMP", "T3AMPERR", "T3PHI",
                                         "T3PHIERR", "FLAG"), meta=dict(meta)),
         "OI_WAVELENGTH": Table({"EFF_WAVE": WAVE, "EFF_BAND": np.full(nw, 5e-8)}),
         "OI_TARGET": Table({"TARGET_ID": [1], "TARGET": [star], "RAEP0": [300.0],
                             "DECEP0": [30.0], "EQUINOX": [2000.0]})}
    return t


def clean_result(raw, removed=None, input_flags=None, nan_t3amp=()):
    """A deepclean-like result: rows removed per table, input flags set in raw."""
    out = {"reasons": {}, "hits": {}, "nan": {"OI_T3": {"T3AMP": set(nan_t3amp)}}}
    for ext in ("OI_VIS", "OI_VIS2", "OI_T3"):
        for r, w in (input_flags or {}).get(ext, []):
            raw[ext]["FLAG"][r, w] = True
        keep = np.ones(len(raw[ext]), bool)
        rows = (removed or {}).get(ext, [])
        keep[rows] = False
        out[ext] = (keep, np.asarray(raw[ext]["FLAG"]).copy())
        out["reasons"][ext] = {"value_outlier": set(rows)} if rows else {}
    return out


def make_night():
    """Two stars with input flags, one deepclean-removed V2 row and one T3AMP invalidation."""
    stars = []
    for i, star in enumerate(("CAL", "TGT")):
        raw = raw_star(star, seed=i)
        res = clean_result(raw, removed={"OI_VIS2": [1]} if star == "TGT" else None,
                           input_flags={"OI_T3": [(0, 1)]} if star == "TGT" else None,
                           nan_t3amp=[2] if star == "CAL" else ())
        cleaned = deepclean.apply_clean(raw, res)
        cleaned["OI_TARGET"] = raw["OI_TARGET"]
        stars.append({"star": star, "raw": raw, "tables": cleaned,
                      "layers": replay.clean_layers(raw, res)})
    return stars


SETTINGS = {"calibrators": {"CAL": {"model": "UD", "diam_mas": 0.4, "err_mas": 0.02}},
            "targets": ["CAL", "TGT"], "v2_scales": [2.0, 20.0], "t3_scales": [3.0, 30.0],
            "avg_time": 10.0, "identifier": "TEST"}


@pytest.fixture
def night():
    stars = make_night()
    s = build_session(stars, "2023Jul26", "MIRCX", json.loads(json.dumps(SETTINGS)))
    return stars, s


def key_of(s, kind, star, t, sta, w):
    rows = s.select(kind, star=star, sta=sta, eff_wave=WAVE[w])
    return s.keys[kind][rows[t]]


# --- keys ------------------------------------------------------------------------------
def test_key_round_trip():
    k = point_key("T3", " HD 1 ", 60151.2345678, (1, 2, 3), 1.6e-6)
    assert k.star == "HD 1"
    # float noise far below the quantum gives the same key (tolerance: 1e-7 d, 1e-12 m)
    assert point_key("T3", "HD 1", 60151.2345678 + 3e-11, [1, 2, 3], 1.6e-6 * (1 + 1e-12)) == k
    assert flags.PointKey.from_json(json.loads(json.dumps(k.to_json()))) == k
    d = Decision(k, "NAN_T3AMP", layer="linked", reason="cloud", utc="2026-01-01T00:00:00.000Z",
                 parent=point_key("V2", "HD 1", 60151.2345678, (1, 2), 1.6e-6))
    assert Decision.from_json(json.loads(json.dumps(d.to_json()))) == d
    with pytest.raises(ValueError):
        Decision(point_key("V2", "X", 1.0, (1, 2), 1e-6), "NAN_T3AMP")


def test_session_keys_match_rows(night):
    _, s = night
    for kind in flags.KINDS:
        d = s.data[kind]
        for r in (0, len(s.keys[kind]) - 1):
            k = s.keys[kind][r]
            assert s.row_of[kind][k] == r
            assert k == point_key(kind, d["TARGET"][r], d["MJD"][r], d["STA_INDEX"][r],
                                  d["EFF_WAVE"][r])


# --- effective state ---------------------------------------------------------------------
def test_effective_rules_arrays():
    auto = np.array([False, True, True, False, True])
    ov = np.array([flags.KEEP, flags.KEEP, flags.BAD, flags.NONE, flags.NONE])
    assert flags.effective_flag(auto, ov).tolist() == [False, False, True, False, True]
    inv = flags.effective_invalid(auto_nan=[True, True, False, False],
                                  manual=[flags.KEEP, flags.NONE, flags.BAD, flags.NONE],
                                  linked=[True, False, False, True])
    assert inv.tolist() == [False, True, True, True]


def test_keep_overrides_input_flag(night):
    _, s = night
    k = key_of(s, "T3", "TGT", 0, (1, 2, 3), 1)          # input-flagged in make_night
    r = s.row_of["T3"][k]
    assert s.auto["T3"]["input"][r] and s.effective_flag("T3")[r]
    s.push(commands.flag_points(s, [k], "KEEP", reason="looks fine"))
    assert not s.effective_flag("T3")[r]
    (d,) = s.decisions()
    assert d.layer == "input" and d.action == "KEEP"
    s.undo.undo(s)
    assert s.effective_flag("T3")[r] and not s.overrides


def test_minimal_overrides(night):
    _, s = night
    bad = key_of(s, "V2", "TGT", 0, (1, 3), 0)            # row removed by auto-clean
    good = key_of(s, "V2", "TGT", 0, (1, 2), 0)
    assert len(commands.flag_points(s, [bad], "BAD")) == 0
    assert len(commands.flag_points(s, [good], "KEEP")) == 0
    s.push(commands.flag_points(s, [good], "BAD", link=False))
    assert s.effective_flag("V2")[s.row_of["V2"][good]]
    s.push(commands.flag_points(s, [good], "KEEP"))       # back to automatic: no override
    assert not s.overrides and not s.effective_flag("V2")[s.row_of["V2"][good]]


# --- linked flags (§5.6) ----------------------------------------------------------------
def test_linked_propagation_and_undo(night):
    _, s = night
    v2 = key_of(s, "V2", "TGT", 0, (1, 2), 1)
    cmd = commands.flag_points(s, [v2], "BAD", reason="cloud")
    s.push(cmd)
    t3 = {tri: s.row_of["T3"][key_of(s, "T3", "TGT", 0, tri, 1)] for tri in TRIANGLES}
    vis = s.row_of["VIS"][key_of(s, "VIS", "TGT", 0, (1, 2), 1)]
    inv = s.effective_invalid("T3", "T3AMP")
    assert inv[t3[(1, 2, 3)]] and inv[t3[(1, 2, 4)]]
    assert not inv[t3[(1, 3, 4)]] and not inv[t3[(2, 3, 4)]]
    assert s.effective_invalid("VIS", "VISAMP")[vis] and not s.effective_invalid("VIS", "VISPHI")[vis]
    assert not s.effective_flag("T3")[t3[(1, 2, 4)]]       # phases kept: record not flagged
    # other channel and other time untouched
    other = s.row_of["T3"][key_of(s, "T3", "TGT", 0, (1, 2, 3), 2)]
    assert not s.effective_invalid("T3", "T3AMP")[other]
    linked = [d for d in s.decisions() if d.layer == "linked"]
    assert len(linked) == 3 and all(d.parent == v2 for d in linked)
    s.undo.undo(s)                                          # one step removes all four
    assert not s.overrides and not s.effective_invalid("T3", "T3AMP")[t3[(1, 2, 3)]]
    s.undo.redo(s)
    assert len(s.overrides) == 4
    s.push(commands.clear_points(s, [v2]))                 # unflagging removes the linked
    assert not s.overrides


def test_linked_two_parents(night):
    _, s = night
    a, b = key_of(s, "V2", "TGT", 1, (1, 2), 0), key_of(s, "V2", "TGT", 1, (1, 3), 0)
    tri = s.row_of["T3"][key_of(s, "T3", "TGT", 1, (1, 2, 3), 0)]
    s.push(commands.flag_points(s, [a, b], "BAD"))
    s.push(commands.clear_points(s, [a]))
    assert s.effective_invalid("T3", "T3AMP")[tri]          # still spoiled by (1, 3)
    s.push(commands.clear_points(s, [b]))
    assert not s.effective_invalid("T3", "T3AMP")[tri]
    s.push(commands.flag_points(s, [a], "BAD", link=False))
    assert len(s.overrides) == 1


# --- undo / redo ----------------------------------------------------------------------
def test_undo_redo_groups_and_settings(night):
    _, s = night
    rows = s.select("V2", star="TGT", sta=(1, 4))
    keys = [k for k in s.keys_at("V2", rows) if not s.auto_bad("V2")[s.row_of["V2"][k]]]
    s.push(commands.flag_points(s, keys, "BAD", link=False, scope="time range"))
    assert len(s.overrides) == len(keys) > 1               # a range is one step
    s.undo.mark_saved()
    assert not s.undo.dirty
    g = commands.GroupCommand("calibrator off + flag", [
        commands.set_setting(s, "calibrators", {}),
        commands.set_setting(s, "new_option", 5),
        commands.flag_points(s, [key_of(s, "VIS", "CAL", 1, (2, 3), 0)], "NAN_VISPHI")])
    s.push(g)
    assert s.settings["calibrators"] == {} and s.settings["new_option"] == 5
    assert s.undo.dirty
    s.undo.undo(s)
    assert s.settings["calibrators"] == SETTINGS["calibrators"]
    assert "new_option" not in s.settings
    assert len(s.overrides) == len(keys) and not s.undo.dirty
    s.undo.undo(s)
    assert not s.overrides and s.undo.dirty                  # undo after save: dirty
    for _ in range(2):
        s.undo.redo(s)
    assert s.settings["new_option"] == 5 and len(s.overrides) == len(keys) + 1
    assert s.undo.redo(s) is None
    s.undo.undo(s)
    s.push(commands.set_setting(s, "avg_time", 5.0))         # new command drops redo branch
    assert not s.undo.undone and s.undo.dirty


# --- dirty cells (§7.6) -----------------------------------------------------------------
def test_dirty_cells(night):
    _, s = night
    s.push(commands.flag_points(s, [key_of(s, "V2", "TGT", 0, (1, 2), 0)], "BAD"))
    assert s.dirty == set()                                  # pure target: nothing
    k = key_of(s, "V2", "CAL", 0, (1, 2), 0)
    s.push(commands.flag_points(s, [k], "BAD"))
    assert ("V2", (1, 2), k.wave_q) in s.dirty
    assert ("T3", (1, 2, 3), k.wave_q) in s.dirty            # linked T3AMP on a calibrator
    s.dirty.clear()
    s.push(commands.set_setting(s, "v2_scales", [1.0, 10.0]))
    assert s.dirty == s.cells("V2") and len(s.dirty) == len(BASELINES) * len(WAVE)
    s.dirty.clear()
    s.push(commands.set_setting(s, "identifier", "JDM"))
    assert s.dirty == set()
    cals = dict(s.settings["calibrators"], CAL={"model": "UD", "diam_mas": 0.5, "err_mas": 0.02})
    s.push(commands.set_setting(s, "calibrators", cals))
    assert s.dirty == s.cells("V2", "CAL") | s.cells("T3", "CAL")
    s.dirty.clear()
    s.undo.undo(s)                                           # undo dirties the same cells
    assert s.dirty == s.cells("V2", "CAL") | s.cells("T3", "CAL")


# --- persistence ----------------------------------------------------------------------
def _decision(star, action="BAD", utc="2026-10-26T10:00:00.000Z", user="a", t=0.0, w=0):
    return Decision(point_key("V2", star, MJD0.get(star, 60000.0) + t, (1, 2), WAVE[w]),
                    action, utc=utc, user=user)


def test_atomic_write_deterministic(tmp_path, monkeypatch):
    ds = [_decision("TGT", w=2), _decision("CAL"), _decision("TGT", "KEEP", w=0)]
    doc = persist.make_document("2023Jul26", "MIRCX", SETTINGS, ds, saved_utc="X")
    p = tmp_path / persist.DECISIONS_NAME
    persist.write_decisions(p, doc)
    first = p.read_bytes()
    persist.write_decisions(p, dict(doc, decisions=ds[::-1]))
    assert p.read_bytes() == first                           # order-independent output
    back = persist.read_decisions(p)
    assert back["decisions"] == sorted(ds, key=flags.sort_key)
    assert back["schema_version"] == persist.SCHEMA_VERSION and back["night"] == "2023Jul26"
    assert back["settings"]["calibrators"]["CAL"]["diam_mas"] == 0.4

    def boom(*a, **k):
        raise RuntimeError("disk full")
    monkeypatch.setattr(persist.json, "dump", boom)
    with pytest.raises(RuntimeError):
        persist.write_decisions(p, dict(doc, decisions=ds[:1]))
    assert p.read_bytes() == first                           # old file intact
    assert [f.name for f in tmp_path.iterdir()] == [p.name]  # no temp file left


def test_merge_later_utc_wins_with_conflicts():
    mine = [_decision("TGT", "BAD", utc="2026-10-26T10:00:00.000Z", user="a"),
            _decision("TGT", "BAD", w=1, utc="2026-10-26T10:00:00.000Z", user="a")]
    theirs = [_decision("TGT", "KEEP", utc="2026-10-26T11:00:00.000Z", user="b"),
              _decision("TGT", "BAD", w=1, utc="2026-10-26T09:00:00.000Z", user="b"),
              _decision("OTHER", utc="2026-10-26T09:00:00.000Z", user="b")]
    merged, conflicts = persist.merge_decisions(mine, theirs)
    assert len(merged) == 3
    by = {(d.key.star, d.key.wave_q): d for d in merged}
    assert by[("TGT", mine[0].key.wave_q)].user == "b"       # later UTC wins
    assert by[("TGT", mine[1].key.wave_q)].user == "a"
    assert len(conflicts) == 1 and conflicts[0][0].action == "KEEP"
    doc, c = persist.merge_documents(
        {"decisions": mine, "settings": {"avg_time": 10.0}},
        {"decisions": theirs, "settings": {"avg_time": 15.0}})
    assert doc["settings"]["avg_time"] == 10.0 and len(c) == 2


def test_reload_rederive(night, tmp_path):
    stars, s = night
    removed = key_of(s, "V2", "TGT", 0, (1, 3), 0)           # auto-clean bad
    good = key_of(s, "V2", "TGT", 0, (1, 2), 0)
    t3 = key_of(s, "T3", "TGT", 2, (1, 2, 3), 0)
    ds = [Decision(removed, "BAD"),                          # redundant -> dropped
          Decision(good, "KEEP"),                            # not auto-bad -> dropped + note
          Decision(removed, "KEEP"),                         # kept
          Decision(t3, "NAN_T3AMP", layer="linked", parent=good),   # parent gone -> dropped
          _decision("ELSEWHERE")]                            # star not loaded -> preserved
    p = persist.write_decisions(tmp_path / "d.json",
                                persist.make_document("n", "MIRCX", {}, ds))
    notes = persist.load_into_session(s, persist.read_decisions(p))
    assert {(d.key.star, d.action) for d in s.decisions()} == {("TGT", "KEEP"),
                                                                ("ELSEWHERE", "BAD")}
    assert any("KEEP dropped" in n for n in notes) and any("linked" in n for n in notes)
    assert not s.effective_flag("V2")[s.row_of["V2"][removed]]
    persist.save_session(s, tmp_path / "e.json")
    assert any(d.key.star == "ELSEWHERE"
               for d in persist.read_decisions(tmp_path / "e.json")["decisions"])
    assert not s.undo.dirty


def test_autosave_and_resume(night, tmp_path):
    _, s = night
    p = tmp_path / persist.DECISIONS_NAME
    persist.save_session(s, p)
    assert persist.write_autosave(s, p) is None              # clean: nothing to autosave
    s.push(commands.flag_points(s, [key_of(s, "V2", "TGT", 0, (1, 2), 0)], "BAD"))
    a = persist.write_autosave(s, p)
    os.utime(a, (p.stat().st_mtime + 10,) * 2)
    assert a.name == persist.AUTOSAVE_NAME and persist.autosave_is_newer(p)
    state = {"view": "xfer", "cell": ["V2", [1, 2], 3], "zoom": (0, 1), "reason": "cloud"}
    tok = persist.write_resume_token(tmp_path, s, state, p)
    assert tok.parent.name == persist.SESSION_DIR and tok.name.startswith("2023Jul26_TEST_")
    back = persist.read_resume_token(tmp_path, tok.stem)
    assert back["state"]["zoom"] == [0, 1] and back["autosave"] == str(a)
    assert persist.list_resume_tokens(tmp_path)[0]["token"] == tok.stem


# --- BADFLAG import ------------------------------------------------------------------------
def _write_badflag(path, s, v2_rows, t3_rows, w):
    """A BADFLAG_L1 file: rows copied from the flat records, FLAG set on channel w."""
    hdus = [fits.PrimaryHDU(), fits.BinTableHDU(Table({"EFF_WAVE": WAVE,
                                                       "EFF_BAND": np.full(3, 5e-8)}),
                                                name="OI_WAVELENGTH")]
    for ext, kind, rows, cols in (("OI_VIS2", "V2", v2_rows, ("UCOORD", "VCOORD")),
                                  ("OI_T3", "T3", t3_rows,
                                   ("U1COORD", "V1COORD", "U2COORD", "V2COORD"))):
        d = s.data[kind]
        flag = np.zeros((len(rows), 3), bool)
        flag[:, w] = True
        t = Table({"MJD": d["MJD"][rows], **{c: d[c][rows] for c in cols}, "FLAG": flag})
        hdus.append(fits.BinTableHDU(t, name=ext))
    fits.HDUList(hdus).writeto(path)


def test_badflag_import(night, tmp_path):
    _, s = night
    v2_rows = s.select("V2", star="TGT", sta=(2, 3), eff_wave=WAVE[1])[:2]
    t3_rows = s.select("T3", star="CAL", sta=(2, 3, 4), eff_wave=WAVE[1])[:1]
    path = tmp_path / "BADFLAG_L1.2023Jul26.TGT.oifits"
    _write_badflag(path, s, v2_rows, t3_rows, w=1)
    cmd, n = persist.import_badflags(s, [path])
    assert n == 3 and len(cmd) == 3
    s.push(cmd)
    assert s.effective_flag("V2")[v2_rows].all() and s.effective_flag("T3")[t3_rows].all()
    assert all(d.reason == f"imported from {path.name}" and d.layer == "manual"
               for d in s.decisions())
    assert not any(d.layer == "linked" for d in s.decisions())   # IDL did not propagate
    # parity with calibrate.apply_previous_badflags on the same flat records
    v2 = {c: np.array(v) for c, v in s.data["V2"].items()}
    t3 = {c: np.array(v) for c, v in s.data["T3"].items()}
    v2["FLAG"][:] = t3["FLAG"][:] = False
    assert calibrate.apply_previous_badflags(v2, t3, [path]) == (2, 1)
    assert set(np.flatnonzero(v2["FLAG"])) == set(v2_rows)
    assert set(np.flatnonzero(t3["FLAG"])) == set(t3_rows)


# --- products: replay and NS_MI_CLEANLOG ---------------------------------------------------
def _review(s):
    """A session with every kind of decision."""
    k_input = key_of(s, "T3", "TGT", 0, (1, 2, 3), 1)
    k_nan = key_of(s, "T3", "CAL", 0, (1, 3, 4), 0)          # auto-NaN T3AMP (flux dropout)
    s.push(commands.flag_points(s, [key_of(s, "V2", "CAL", 1, (1, 2), 2)], "BAD", reason="cloud"))
    s.push(commands.flag_points(s, [k_input], "KEEP", reason="fine"))
    s.push(commands.flag_points(s, [k_nan], "KEEP_T3AMP", reason="dropout too small"))
    s.push(commands.flag_points(s, [key_of(s, "VIS", "TGT", 2, (3, 4), 0)], "NAN_VISPHI",
                                reason="phase jump"))
    s.push(commands.flag_points(s, [key_of(s, "T3", "TGT", 1, (2, 3, 4), 2)], "BAD"))
    return k_nan


def test_replay_equals_session(night, tmp_path):
    stars, s = night
    k_nan = _review(s)
    p = persist.save_session(s, tmp_path / persist.DECISIONS_NAME)
    doc = persist.read_decisions(p)
    replayed, kept = [], []
    for st in stars:
        out, used = replay.apply_to_star(st["star"], st["raw"], st["tables"], st["layers"],
                                         doc["decisions"])
        replayed.append(out)
        kept += used
    assert sorted(kept, key=flags.sort_key) == s.decisions()
    flat = flatten.flatten_night(replayed)
    for kind in flags.KINDS:
        tab = flat[flags.FLAT_NAME[kind]]
        keys = flags.point_keys(kind, tab["TARGET"], tab["MJD"], tab["STA_INDEX"], tab["EFF_WAVE"])
        rows = np.array([s.row_of[kind][k] for k in keys])
        assert np.array_equal(np.asarray(tab["FLAG"]), s.effective_flag(kind, rows)), kind
        for col in flags.NAN_COLUMNS[kind]:
            for c in (col, flags.ERROR_COLUMN[col]):
                assert np.array_equal(np.isnan(np.asarray(tab[c], float)),
                                      s.effective_invalid(kind, col, rows)), (kind, c)
    # the KEEP_T3AMP restored the input value (exact: copied)
    r = [i for i, k in enumerate(flags.point_keys("T3", flat["t3"]["TARGET"], flat["t3"]["MJD"],
                                                  flat["t3"]["STA_INDEX"], flat["t3"]["EFF_WAVE"]))
         if k == k_nan][0]
    raw = stars[0]["raw"]["OI_T3"]
    assert flat["t3"]["T3AMP"][r] == raw["T3AMP"][TRIANGLES.index((1, 3, 4)), 0]


def test_cleanlog_table(night, tmp_path):
    stars, s = night
    _review(s)
    tgt = [d for d in s.decisions() if d.key.star == "TGT"]
    totals = replay.layer_totals([stars[1]["layers"]], tgt, n_pipeline=4)
    tab = calibrate.cleanlog_table("TGT", replay.cleanlog_rows(tgt), totals)
    assert len(tab) == 3 and tab.meta["TARGET"] == "TGT"
    assert sorted(tab["ACTION"]) == ["BAD", "KEEP", "NAN_VISPHI"]
    assert list(tab["LAYER"][tab["ACTION"] == "KEEP"]) == ["input"]
    assert tab.meta["NINPUT"] == 1 and tab.meta["NAUTOCL"] == 3 and tab.meta["NAUTOPL"] == 4
    assert tab.meta["NMANUAL"] == 2 and tab.meta["NKEEPIN"] == 1 and tab.meta["NLINKED"] == 0
    assert list(tab["STA_INDEX"][tab["DATATYPE"] == "VIS"][0]) == [3, 4, 0]
    cal = [d for d in s.decisions() if d.key.star == "CAL"]
    ctab = calibrate.cleanlog_table("CAL", replay.cleanlog_rows(cal), {})
    assert sum(ctab["LAYER"] == "linked") == 3 and all(ctab["PARENT"][ctab["LAYER"] == "linked"])
    out = tmp_path / "l2.fits"
    calibrate.write_l2(out, fits.Header(), {"NS_MI_CLEANLOG": tab})
    calibrate.write_l2(tmp_path / "empty.fits", fits.Header(),
                       {"NS_MI_CLEANLOG": calibrate.cleanlog_table("X", [], totals)})
    with fits.open(out) as h, fits.open(tmp_path / "empty.fits") as e:
        assert h["NS_MI_CLEANLOG"].header["NAUTOCL"] == 3 and len(h["NS_MI_CLEANLOG"].data) == 3
        assert e["NS_MI_CLEANLOG"].header["NINPUT"] == 1 and len(e["NS_MI_CLEANLOG"].data) == 0


def test_pipeline_mask():
    before = np.array([False, False, True, False])
    recs = {"FLAG": np.array([True, False, True, False]), "VIS2ERR": np.array([0.1, 0.0, 0.0, 0.1])}
    assert replay.pipeline_mask(before, recs, "V2").tolist() == [True, True, False, False]


# --- CLI ----------------------------------------------------------------------------------
def test_cli_settings_and_legacy_guard(tmp_path):
    args = cli.build_parser().parse_args([str(tmp_path), "--targets", "TGT"])
    assert args.avg_time is None and args.identifier is None
    replay.apply_settings(args, SETTINGS)
    assert (args.calibrators, args.targets, args.avg_time, args.identifier) == \
        ("CAL", "TGT", 10.0, "TEST")
    headers = [{"source": "CAL", "calib": 1, "target": 1, "calsize": 0.3, "calsizeerr": 0.1}]
    replay.apply_models(headers, SETTINGS)
    assert (headers[0]["calsize"], headers[0]["calsizeerr"]) == (0.4, 0.02)
    assert replay.transfer_scales(SETTINGS) == {"v2_scales": (2.0, 20.0), "t3_scales": (3.0, 30.0)}
    p = persist.write_decisions(tmp_path / "d.json", persist.make_document("n", "", {}, []))
    assert cli.main([str(tmp_path), "-q", "--legacy-quirks", "--decisions", str(p)]) == 2


def test_no_qt():
    assert not any(m.split(".")[0] in ("PySide6", "PyQt5", "PyQt6", "pyqtgraph")
                   for m in sys.modules)


# --- CLI replay on a tiny synthetic night -------------------------------------------------
NSTA = 6


def _write_input(path, star, mjd, radec, rng):
    """One synthetic reduced file (*_oifits.fits) with 6 telescopes and 3 channels."""
    nw = len(WAVE)
    bl = list(combinations(range(1, NSTA + 1), 2))
    tri = list(combinations(range(1, NSTA + 1), 3))
    xyz = np.zeros((NSTA, 3))
    xyz[:, :2] = [[0, 0], [30, 5], [-40, 80], [90, -20], [-120, -60], [150, 100]]

    def uv(a, b):
        return tuple(xyz[b - 1, :2] - xyz[a - 1, :2])

    vis = 0.8 if star == "CAL" else 0.5
    meta = {"DATE-OBS": "2023-07-26"}
    hdr = fits.Header({"OBJECT": star, "INSMODE": "H_TEST", "MJD-OBS": mjd})
    n2, n3 = len(bl), len(tri)
    common = lambda n: {"TARGET_ID": np.ones(n, np.int16), "TIME": np.zeros(n),
                        "MJD": np.full(n, mjd), "INT_TIME": np.full(n, 60.0)}
    tabs = {
        "OI_ARRAY": Table({"TEL_NAME": [f"T{i}" for i in range(1, NSTA + 1)],
                           "STA_NAME": [f"S{i}" for i in range(1, NSTA + 1)],
                           "STA_INDEX": np.arange(1, NSTA + 1, dtype=np.int16),
                           "DIAMETER": np.ones(NSTA), "STAXYZ": xyz}, meta={"ARRNAME": "TEST"}),
        "OI_TARGET": Table({"TARGET_ID": [1], "TARGET": [star], "RAEP0": [radec[0]],
                            "DECEP0": [radec[1]], "EQUINOX": [2000.0]}),
        "OI_WAVELENGTH": Table({"EFF_WAVE": WAVE, "EFF_BAND": np.full(nw, 5e-8)}),
        "OI_VIS": Table({**common(n2), "VISAMP": rng.normal(np.sqrt(vis), 0.01, (n2, nw)),
                         "VISAMPERR": np.full((n2, nw), 0.02),
                         "VISPHI": rng.normal(0, 1, (n2, nw)), "VISPHIERR": np.ones((n2, nw)),
                         "UCOORD": [uv(a, b)[0] for a, b in bl],
                         "VCOORD": [uv(a, b)[1] for a, b in bl],
                         "STA_INDEX": np.array(bl, np.int16), "FLAG": np.zeros((n2, nw), bool)},
                        meta=dict(meta)),
        "OI_VIS2": Table({**common(n2), "VIS2DATA": rng.normal(vis, 0.01, (n2, nw)),
                          "VIS2ERR": np.full((n2, nw), 0.02),
                          "UCOORD": [uv(a, b)[0] for a, b in bl],
                          "VCOORD": [uv(a, b)[1] for a, b in bl],
                          "STA_INDEX": np.array(bl, np.int16),
                          "FLAG": np.zeros((n2, nw), bool)}, meta=dict(meta)),
        "OI_T3": Table({**common(n3), "T3AMP": rng.normal(vis ** 1.5, 0.01, (n3, nw)),
                        "T3AMPERR": np.full((n3, nw), 0.02),
                        "T3PHI": rng.normal(0, 1, (n3, nw)), "T3PHIERR": np.ones((n3, nw)),
                        "U1COORD": [uv(a, b)[0] for a, b, c in tri],
                        "V1COORD": [uv(a, b)[1] for a, b, c in tri],
                        "U2COORD": [uv(b, c)[0] for a, b, c in tri],
                        "V2COORD": [uv(b, c)[1] for a, b, c in tri],
                        "STA_INDEX": np.array(tri, np.int16),
                        "FLAG": np.zeros((n3, nw), bool)}, meta=dict(meta)),
        "OI_FLUX": Table({**common(NSTA), "FLUXDATA": rng.normal(100, 1, (NSTA, nw)),
                          "STA_INDEX": np.arange(1, NSTA + 1, dtype=np.int16),
                          "FLAG": np.zeros((NSTA, nw), bool)}, meta=dict(meta))}
    hdus = [fits.PrimaryHDU(header=hdr)]
    for name, t in tabs.items():
        h = fits.BinTableHDU(t, name=name)
        for k, v in t.meta.items():
            h.header[k] = v
        hdus.append(h)
    fits.HDUList(hdus).writeto(path)


@pytest.fixture
def offline(monkeypatch):
    """No SIMBAD or VizieR: names as written; CAL is a 0.4 +- 0.02 mas uniform disk."""
    from mircx_pycal import aliases, calibrators

    class Nothing:
        def __init__(self, *a, **k):
            pass

        def __getattr__(self, name):
            return lambda *a, **k: None

    monkeypatch.setattr(aliases, "resolve_aliases_robust", lambda names, *a, **k: list(names))
    monkeypatch.setattr(aliases, "Simbad", Nothing)
    monkeypatch.setattr(aliases, "star_simbad_info", lambda *a, **k: None)
    monkeypatch.setattr(calibrators, "Catalogs", Nothing)
    monkeypatch.setattr(calibrators, "choose_entry", lambda db, star, *a, **k: (
        {"model": "ud", "params": {"diameter": 0.4}, "errors": {"diameter": 0.02},
         "source": "test", "band": "H"} if star == "CAL" else None))

    def fake_hor(ra, dec, mjd):
        """Cheap stand-in for astropy alt/az (~60 s per run otherwise; G0 vectorises)."""
        ha = np.mod((np.asarray(mjd, float) % 1) * 360.0 - np.asarray(ra, float), 360.0)
        alt = 60.0 + 0.1 * np.asarray(dec, float) - 10.0 * np.cos(np.radians(ha))
        return alt, 270.0 - (180.0 + 0.5 * ha), ha
    monkeypatch.setattr(flatten, "chara_hor", fake_hor)


def test_cli_replay(tmp_path, offline):
    """`pycal --decisions` on a synthetic night: only the reviewed points change."""
    rng = np.random.default_rng(3)
    night = tmp_path / "night"
    night.mkdir()
    for i in range(6):
        for star, radec, dt in (("CAL", (300.0, 30.0), 0.0), ("TGT", (301.0, 31.0), 0.01)):
            _write_input(night / f"{star}_{i}_oifits.fits", star, 60151.2 + 0.02 * i + dt,
                         radec, rng)
    base = [str(night), "-q", "--auto", "--no-pdf", "--seed", "1", "--calibrators", "CAL"]
    assert cli.main(base + ["--out-dir", str(tmp_path / "plain")]) == 0
    (plain,) = (tmp_path / "plain").glob("*TGT*.SPLIT.oifits")
    with fits.open(plain) as h:
        assert len(h["NS_MI_CLEANLOG"].data) == 0 and h["NS_MI_CLEANLOG"].header["NINPUT"] == 0
        mjd2 = h["OI_VIS2"].data["MJD"][0]
    # a review: one target V2 point (linked to its VISAMP and T3AMPs) and one VISPHI
    v2 = point_key("V2", "TGT", mjd2, (1, 2), WAVE[1])
    ds = [Decision(v2, "BAD", reason="cloud", utc="2026-10-26T10:00:00.000Z", user="jdm"),
          Decision(point_key("VIS", "TGT", mjd2, (3, 4), WAVE[0]), "NAN_VISPHI", reason="jump")]
    ds += [Decision(point_key("T3", "TGT", mjd2, t, WAVE[1]), "NAN_T3AMP", layer="linked",
                    parent=v2) for t in combinations(range(1, NSTA + 1), 3) if {1, 2} <= set(t)]
    settings = {"identifier": "REV", "avg_time": 15.0}
    p = persist.write_decisions(tmp_path / "rev.json",
                                persist.make_document("2023Jul26", "MIRCX", settings, ds))
    assert cli.main(base + ["--out-dir", str(tmp_path / "rev"), "--decisions", str(p)]) == 0
    (split,) = (tmp_path / "rev").glob("*TGT*.REV.SPLIT.oifits")
    assert list((tmp_path / "rev").glob("*TGT*.REV.AVG15m.oifits"))     # settings applied
    with fits.open(split) as h, fits.open(plain) as q:
        log_ = h["NS_MI_CLEANLOG"]
        assert len(log_.data) == 6 and log_.header["NMANUAL"] == 2 and log_.header["NLINKED"] == 4
        d, e = h["OI_VIS2"].data, q["OI_VIS2"].data
        r = np.flatnonzero((d["MJD"] == mjd2) & (d["STA_INDEX"] == (1, 2)).all(axis=1))[0]
        assert d["FLAG"][r, 1] and np.isnan(d["VIS2DATA"][r, 1]) and not d["FLAG"][r, 0]
        assert not e["FLAG"][r, 1]
        t, tp = h["OI_T3"].data, q["OI_T3"].data
        on = (t["MJD"] == mjd2) & (t["STA_INDEX"] == 1).any(axis=1) & (t["STA_INDEX"] == 2).any(axis=1)
        assert on.sum() == 4 and np.isnan(t["T3AMP"][on, 1]).all()
        assert np.isfinite(t["T3PHI"][on, 1]).all() and not t["FLAG"][on, 1].any()   # phase kept (G0)
        # untouched rows: the same amplitude-only NaNs as the plain run (deepclean's
        # flux-dropout test), nothing more
        assert np.array_equal(np.isnan(t["T3AMP"][~on, 1]), np.isnan(tp["T3AMP"][~on, 1]))
        assert np.isfinite(t["T3PHI"][~on, 1]).all()
        vis = h["OI_VIS"].data
        rv = (vis["MJD"] == mjd2) & (vis["STA_INDEX"] == (3, 4)).all(axis=1)
        assert np.isnan(vis["VISPHI"][rv, 0]).all() and np.isfinite(vis["VISAMP"][rv, 0]).all()
        # V2 points not touched by the review are identical to the plain run (the target is
        # not a calibrator, so the transfer function is unchanged)
        same = np.ones(d["FLAG"].shape, bool)
        same[r, 1] = False
        assert np.array_equal(d["VIS2DATA"][same], e["VIS2DATA"][same])
