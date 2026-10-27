"""The in-memory review session (Qt-free; docs/gui_plan.md §4, §5, §7.6).

Not in IDL. Holds one night: the flat V2/T3/VIS tables (flatten.flatten_night, the same
structures `pycal` builds in section D), fast indices point key -> flat row, the
automatic flag layers, the override store and its index arrays, the undo stack and the
set of transfer-function cells made stale by changes. The Session is a transparent
container: its methods are the small queries and updates the commands and views need.
Effective-state rules live in flags.py; nothing here recomputes the transfer function
(G0/G5 engine).
"""
from __future__ import annotations

import uuid
from dataclasses import dataclass, field

import numpy as np

from ..log import get_logger
from . import flags
from .commands import UndoStack
from .flags import AUTO_LAYERS, BAD, FLAT_NAME, KEEP, KINDS, NAN_COLUMNS, Decision, PointKey

log = get_logger(__name__)

# Settings that change the transfer function of every cell of one data type (§7.6).
SCALE_SETTINGS = {"v2_scales": "V2", "t3_scales": "T3"}
CALIBRATED_KINDS = ("V2", "T3")      # VIS: calibration comes with G4b (§8.6)


def calibrator_names(settings: dict) -> set[str]:
    """Calibrators of the settings: a list of names or {name: model}."""
    return set(settings.get("calibrators") or ())


@dataclass
class Session:
    night: str
    instrument: str
    settings: dict
    data: dict                                   # kind -> {column: flat array}
    keys: dict                                   # kind -> [PointKey per flat row]
    row_of: dict                                 # kind -> {PointKey: row}
    auto: dict                                   # kind -> {layer: bool (n,)}
    auto_nan: dict                               # kind -> {column: bool (n,)}
    auto_reason: dict                            # kind -> {layer: {row: reason}}
    overrides: dict = field(default_factory=dict)      # store_key -> Decision
    ov_flag: dict = field(default_factory=dict)        # kind -> int8 (n,): NONE/BAD/KEEP
    ov_col: dict = field(default_factory=dict)         # kind -> {column: int8 (n,)}
    linked_n: dict = field(default_factory=dict)       # kind -> {column: int (n,)}
    children: dict = field(default_factory=dict)       # V2 key -> {store keys of linked}
    by_time: dict = field(default_factory=dict)        # kind -> flags.time_index
    dirty: set = field(default_factory=set)            # {(kind, sta, wave_q)}
    undo: UndoStack = field(default_factory=UndoStack)
    session_id: str = field(default_factory=lambda: uuid.uuid4().hex[:12])
    user: str = ""
    host: str = ""

    def __post_init__(self):
        if not self.user:
            self.user, self.host = flags.identity()
        for kind in KINDS:
            n = len(self.keys[kind])
            self.ov_flag[kind] = np.zeros(n, np.int8)
            self.ov_col[kind] = {c: np.zeros(n, np.int8) for c in NAN_COLUMNS[kind]}
            self.linked_n[kind] = {c: np.zeros(n, np.int32) for c in NAN_COLUMNS[kind]}
        self.by_time = {k: flags.time_index(self.keys[k]) for k in ("T3", "VIS")}

    # --- automatic state -------------------------------------------------------------
    def auto_bad(self, kind: str) -> np.ndarray:
        """Union of the automatic record layers (input, auto-clean, auto-pipeline)."""
        out = np.zeros(len(self.keys[kind]), bool)
        for layer in AUTO_LAYERS:
            if layer in self.auto[kind]:
                out |= self.auto[kind][layer]
        return out

    def auto_state(self, key: PointKey, slot: str) -> tuple[bool, bool] | None:
        """(automatically bad record, automatically invalid slot) or None if not loaded."""
        row = self.row_of[key.kind].get(key)
        if row is None:
            return None
        bad = any(self.auto[key.kind][layer][row] for layer in self.auto[key.kind])
        nan = slot in self.auto_nan[key.kind] and bool(self.auto_nan[key.kind][slot][row])
        return bool(bad), nan

    def input_flagged(self, key: PointKey) -> bool:
        row = self.row_of[key.kind].get(key)
        return row is not None and bool(self.auto[key.kind]["input"][row])

    def set_auto_layer(self, kind: str, layer: str, mask, reasons: dict | None = None) -> None:
        """Set an automatic layer, e.g. 'auto-pipeline' from transfer_function's flags."""
        self.auto[kind][layer] = np.asarray(mask, bool).copy()
        self.auto_reason[kind][layer] = dict(reasons or {})

    # --- effective state -------------------------------------------------------------
    def effective_flag(self, kind: str, rows=None) -> np.ndarray:
        """Effective record flag of every flat row (or of `rows`)."""
        out = flags.effective_flag(self.auto_bad(kind), self.ov_flag[kind])
        return out if rows is None else out[rows]

    def effective_invalid(self, kind: str, column: str, rows=None) -> np.ndarray:
        """True where `column` (T3AMP, VISAMP, VISPHI) is effectively NaN."""
        out = flags.effective_invalid(self.auto_nan[kind][column], self.ov_col[kind][column],
                                      self.linked_n[kind][column] > 0)
        return out if rows is None else out[rows]

    def select(self, kind: str, star=None, sta=None, eff_wave=None, mjd_range=None) -> np.ndarray:
        """Flat rows of one data type matching star, stations (any order), channel
        (EFF_WAVE in m, matched at key precision) and MJD range."""
        d = self.data[kind]
        sel = np.ones(len(self.keys[kind]), bool)
        if star is not None:
            sel &= d["TARGET"] == star
        if sta is not None:
            s = np.sort(np.asarray(d["STA_INDEX"]), axis=1)
            sel &= (s == np.sort(np.asarray(sta))).all(axis=1)
        if eff_wave is not None:
            wq = np.rint(np.asarray(d["EFF_WAVE"], float) / flags.WAVE_QUANTUM)
            sel &= wq == round(eff_wave / flags.WAVE_QUANTUM)
        if mjd_range is not None:
            sel &= (d["MJD"] >= mjd_range[0]) & (d["MJD"] <= mjd_range[1])
        return np.flatnonzero(sel)

    def keys_at(self, kind: str, rows) -> list[PointKey]:
        return [self.keys[kind][r] for r in np.atleast_1d(rows)]

    def point_layers(self, kind: str, row: int) -> list[tuple[str, str]]:
        """Every layer touching one point, with its reason (for hover and the inspector)."""
        out = [(layer, self.auto_reason[kind].get(layer, {}).get(row, layer))
               for layer in self.auto[kind] if self.auto[kind][layer][row]]
        out += [("auto-clean", f"{col} invalidated")
                for col, m in self.auto_nan[kind].items() if m[row]]
        key = self.keys[kind][row]
        out += [(d.layer, f"{d.action}: {d.reason}") for sk, d in self.overrides.items()
                if sk[0] == key]
        return out

    # --- overrides ---------------------------------------------------------------------
    def decision_fields(self) -> dict:
        """Who/when/session fields for a new decision."""
        return {"user": self.user, "host": self.host, "utc": flags.now_utc(),
                "session_id": self.session_id}

    def set_override(self, sk: tuple, decision: Decision | None) -> None:
        """Store (or remove, decision=None) one override and update the index arrays."""
        old = self.overrides.pop(sk, None)
        if old is not None:
            self._index(old, -1)
        if decision is not None:
            if decision.store_key != sk:
                raise ValueError("store key does not match the decision")
            self.overrides[sk] = decision
            self._index(decision, +1)

    def _index(self, d: Decision, sign: int) -> None:
        if d.parent is not None:
            ch = self.children.setdefault(d.parent, set())
            (ch.add if sign > 0 else ch.discard)(d.store_key)
        row = self.row_of[d.key.kind].get(d.key)
        if row is None:                          # not loaded: stored and saved, not indexed
            return
        code = (BAD if flags.is_bad_action(d.action) else KEEP) if sign > 0 else flags.NONE
        if d.slot == "FLAG":
            self.ov_flag[d.key.kind][row] = code
        elif d.layer == "linked":
            self.linked_n[d.key.kind][d.slot][row] += sign
        else:
            self.ov_col[d.key.kind][d.slot][row] = code

    def children_of(self, key: PointKey) -> set:
        return set(self.children.get(key, ()))

    def linked_children(self, key: PointKey) -> list[tuple[PointKey, str]]:
        return flags.linked_children(key, self.by_time["T3"], self.by_time["VIS"])

    def decisions(self) -> list[Decision]:
        """All overrides in deterministic order (loaded stars and preserved others)."""
        return sorted(self.overrides.values(), key=flags.sort_key)

    def push(self, cmd) -> None:
        """Apply a command and put it on the undo stack."""
        self.undo.push(cmd, self)

    # --- settings and dirty cells (§7.6) ---------------------------------------------------
    def set_setting(self, name: str, value, remove: bool = False) -> None:
        old = self.settings.get(name)
        if remove:
            self.settings.pop(name, None)
        else:
            self.settings[name] = value
        self.dirty |= self.setting_cells(name, old, None if remove else value)

    def setting_cells(self, name: str, old, new) -> set:
        """Cells a settings change makes stale: scales -> every cell of that data type;
        calibrators -> cells where an added/removed calibrator, or one whose model changed,
        has data; targets -> cells where an added/removed target has data."""
        if name in SCALE_SETTINGS:
            return self.cells(SCALE_SETTINGS[name])
        if name not in ("calibrators", "targets"):
            return set()
        o, n = old or {}, new or {}
        so, sn = set(o), set(n)
        stars = so ^ sn
        if isinstance(o, dict) and isinstance(n, dict):
            stars |= {s for s in so & sn if o[s] != n[s]}
        return set().union(*(self.cells(k, s) for k in CALIBRATED_KINDS for s in stars))

    def cells(self, kind: str, star: str | None = None) -> set:
        """Transfer-function cells (kind, STA_INDEX, wave_q) of one data type [and star]."""
        if kind not in CALIBRATED_KINDS:
            return set()
        return {(kind, k.sta, k.wave_q) for k in self.keys[kind] if star is None or k.star == star}

    def key_cells(self, keys) -> set:
        """Cells made stale by changed points: only calibrator points enter the transfer
        function (a star both target and calibrator dirties its leave-one-out cells, which
        are the same cells); a pure target point dirties nothing."""
        cals = calibrator_names(self.settings)
        return {(k.kind, k.sta, k.wave_q) for k in keys
                if k.kind in CALIBRATED_KINDS and k.star in cals}

    def invalidate(self, keys, names=()) -> None:
        """Called by the undo stack after every apply/revert (settings dirty their cells
        in set_setting, where the old value is known)."""
        self.dirty |= self.key_cells(keys)


def build_session(stars: list[dict], night: str, instrument: str = "",
                  settings: dict | None = None) -> Session:
    """Session from per-star cleaned tables, as `pycal` holds them after section C.

    stars: [{"tables": cleaned tables with OI_TARGET (deepclean.apply_clean output),
    "layers": replay.clean_layers(raw, result) or None}]. Without layers the FLAG column is
    taken as the input layer and there is no auto-clean layer (e.g. tables read from L1)."""
    from ..flatten import flatten_night
    flat = flatten_night([s["tables"] for s in stars])
    data, keys, row_of, auto, auto_nan, reasons = {}, {}, {}, {}, {}, {}
    for kind in KINDS:
        tab = flat[FLAT_NAME[kind]]
        d = {c: np.asarray(tab[c]) for c in tab.colnames}
        d["TARGET"] = np.array([str(s).strip() for s in d["TARGET"]])
        data[kind] = d
        keys[kind] = flags.point_keys(kind, d["TARGET"], d["MJD"], d["STA_INDEX"], d["EFF_WAVE"])
        row_of[kind] = {k: i for i, k in enumerate(keys[kind])}
        if len(row_of[kind]) != len(keys[kind]):
            log.warning("%s: %d points share a key with another point", kind,
                        len(keys[kind]) - len(row_of[kind]))
        n = len(keys[kind])
        auto[kind] = {"input": np.asarray(d["FLAG"], bool).copy(),
                      "auto-clean": np.zeros(n, bool)}
        auto_nan[kind] = {c: np.zeros(n, bool) for c in NAN_COLUMNS[kind]}
        reasons[kind] = {"input": {}, "auto-clean": {}}
    for s in stars:
        lay = s.get("layers")
        if lay is None:
            continue
        star = str(s["tables"]["OI_TARGET"]["TARGET"][0]).strip()
        wave = np.asarray(s["tables"]["OI_WAVELENGTH"]["EFF_WAVE"], float)
        for kind in KINDS:
            tab = s["tables"][flags.EXTNAME[kind]]
            nrow, nw = len(tab), len(wave)
            k = flags.point_keys(kind, star, np.repeat(np.asarray(tab["MJD"], float), nw),
                                 np.repeat(np.asarray(tab["STA_INDEX"]), nw, axis=0),
                                 np.tile(wave, nrow))
            rows = np.array([row_of[kind][x] for x in k], int)
            L = lay[kind]
            auto[kind]["input"][rows] = L["input"].ravel()
            auto[kind]["auto-clean"][rows] = L["auto-clean"].ravel()
            for c, m in L["nan"].items():
                auto_nan[kind][c][rows] = m.ravel()
            for r, why in L["reason"].items():
                for w in range(nw):
                    reasons[kind]["auto-clean"][int(rows[r * nw + w])] = why
    return Session(night=night, instrument=instrument, settings=dict(settings or {}),
                   data=data, keys=keys, row_of=row_of, auto=auto, auto_nan=auto_nan,
                   auto_reason=reasons)
