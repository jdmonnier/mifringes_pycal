"""Point identity, flag layers, decisions and the effective-state rules (Qt-free).

Not in IDL. Design: docs/gui_plan.md §5.1 (keys), §5.2 (layers; KEEP also overrides
input flags, decision 1 of §13), §5.3 (decisions), §5.6 (linked flags). The IDL kept hand
flags as BADFLAG_L1 copies of the data with FLAG set (mircx_cal.script lines 801-887 and
947-1065); here a hand decision is an override keyed by the point's physical identity,
so it survives re-runs that renumber or reorder records.

A *point* is one record (row of OI_VIS2/OI_T3/OI_VIS) at one channel. A decision acts on
one *slot* of a point: "FLAG" (the whole record, OIFITS FLAG) or one quantity column
(T3AMP, VISAMP, VISPHI: that column and its error become NaN, the record stays).
"""
from __future__ import annotations

import getpass
import socket
from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
from typing import Callable, Iterable, NamedTuple

import numpy as np

KINDS = ("V2", "T3", "VIS")
EXTNAME = {"V2": "OI_VIS2", "T3": "OI_T3", "VIS": "OI_VIS"}
FLAT_NAME = {"V2": "v2", "T3": "t3", "VIS": "vis"}          # flatten.flatten_night keys
NAN_COLUMNS = {"V2": (), "T3": ("T3AMP",), "VIS": ("VISAMP", "VISPHI")}
ERROR_COLUMN = {"T3AMP": "T3AMPERR", "VISAMP": "VISAMPERR", "VISPHI": "VISPHIERR"}

MJD_QUANTUM = 1e-7      # day (~9 ms): absorbs float noise between re-runs (§5.1)
WAVE_QUANTUM = 1e-12    # m

LAYERS = ("input", "auto-clean", "auto-pipeline", "manual", "linked")
AUTO_LAYERS = ("input", "auto-clean", "auto-pipeline")

# override codes in the session's index arrays
NONE, BAD, KEEP = 0, 1, -1


class PointKey(NamedTuple):
    """Physical identity of one point: data type, star, time, stations, channel.

    MJD and EFF_WAVE are stored as integer multiples of MJD_QUANTUM and WAVE_QUANTUM, so
    keys compare exactly; STA_INDEX keeps the file's order (a baseline (1, 2) and (2, 1)
    are different records)."""
    kind: str
    star: str
    mjd_q: int
    sta: tuple
    wave_q: int

    @property
    def mjd(self) -> float:
        return self.mjd_q * MJD_QUANTUM

    @property
    def eff_wave(self) -> float:
        return self.wave_q * WAVE_QUANTUM

    def to_json(self) -> dict:
        return {"kind": self.kind, "star": self.star, "mjd": round(self.mjd, 7),
                "sta": list(self.sta), "eff_wave": round(self.eff_wave, 12)}

    @classmethod
    def from_json(cls, d: dict) -> "PointKey":
        return point_key(d["kind"], d["star"], d["mjd"], d["sta"], d["eff_wave"])

    def label(self) -> str:
        sta = "-".join(str(s) for s in self.sta)
        return f"{self.kind} {self.star} MJD {self.mjd:.7f} sta {sta} {self.eff_wave * 1e6:.4f}um"


def point_key(kind: str, star: str, mjd: float, sta: Iterable[int], eff_wave: float) -> PointKey:
    """Key of one point (rounding as in §5.1)."""
    if kind not in KINDS:
        raise ValueError(f"unknown data type {kind!r}")
    return PointKey(kind, str(star).strip(), int(round(float(mjd) / MJD_QUANTUM)),
                    tuple(int(s) for s in sta), int(round(float(eff_wave) / WAVE_QUANTUM)))


def point_keys(kind: str, star, mjd, sta, eff_wave) -> list[PointKey]:
    """Keys of many points; star may be one name or one per point; sta is (n, 2 or 3)."""
    mjd_q = np.rint(np.asarray(mjd, float) / MJD_QUANTUM).astype(np.int64)
    wave_q = np.rint(np.asarray(eff_wave, float) / WAVE_QUANTUM).astype(np.int64)
    sta = np.asarray(sta, int).reshape(len(mjd_q), -1)
    stars = ([str(star).strip()] * len(mjd_q) if np.ndim(star) == 0
             else [str(s).strip() for s in star])
    return [PointKey(kind, s, int(m), tuple(int(x) for x in t), int(w))
            for s, m, t, w in zip(stars, mjd_q, sta, wave_q)]


# --- decisions -------------------------------------------------------------------------
def actions_for(kind: str) -> tuple[str, ...]:
    """Valid actions for a data type: BAD/KEEP on the record, NAN_<col>/KEEP_<col> on a
    quantity (T3AMP for T3; VISAMP, VISPHI for VIS)."""
    cols = NAN_COLUMNS[kind]
    return ("BAD", "KEEP") + tuple(f"NAN_{c}" for c in cols) + tuple(f"KEEP_{c}" for c in cols)


def slot_of(action: str) -> str:
    """'FLAG' for BAD/KEEP, the column name for NAN_<col>/KEEP_<col>."""
    if action in ("BAD", "KEEP"):
        return "FLAG"
    head, _, col = action.partition("_")
    if head not in ("NAN", "KEEP") or col not in ERROR_COLUMN:
        raise ValueError(f"unknown action {action!r}")
    return col


def is_bad_action(action: str) -> bool:
    return action == "BAD" or action.startswith("NAN_")


def now_utc() -> str:
    """UTC time stamp (ISO 8601, ms, 'Z'); string order is time order."""
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds").replace("+00:00", "Z")


def identity() -> tuple[str, str]:
    """(OS user name, host name), recorded on every decision (decision 7, §13)."""
    try:
        user = getpass.getuser()
    except Exception:          # no login name (some containers)
        user = "unknown"
    return user, socket.gethostname()


@dataclass(frozen=True)
class Decision:
    """One override (§5.3). layer: 'manual'; 'input' for a KEEP of an input-flagged point
    (so the log shows that L1 data was resurrected); 'linked' for a quantity invalidation
    propagated from a V2 flag, with `parent` the V2 key (§5.6)."""
    key: PointKey
    action: str
    layer: str = "manual"
    reason: str = ""
    scope: str = ""
    gesture: str = ""
    user: str = ""
    host: str = ""
    utc: str = ""
    session_id: str = ""
    parent: PointKey | None = None

    def __post_init__(self):
        if self.action not in actions_for(self.key.kind):
            raise ValueError(f"action {self.action!r} not valid for {self.key.kind}")
        if self.layer not in ("manual", "input", "linked"):
            raise ValueError(f"decision layer {self.layer!r}")

    @property
    def slot(self) -> str:
        return slot_of(self.action)

    @property
    def store_key(self) -> tuple:
        """Identity in the override store: one manual decision per (point, slot); linked
        decisions are kept per parent, so a T3AMP spoiled by two V2 flags stays invalid
        until both are cleared."""
        return (self.key, self.slot, self.parent)

    def to_json(self) -> dict:
        d = {k: v for k, v in asdict(self).items() if k not in ("key", "parent")}
        d.update(self.key.to_json())
        d["parent"] = self.parent.to_json() if self.parent else None
        return d

    @classmethod
    def from_json(cls, d: dict) -> "Decision":
        fields = {k: d.get(k, "") for k in ("action", "layer", "reason", "scope", "gesture",
                                             "user", "host", "utc", "session_id")}
        parent = PointKey.from_json(d["parent"]) if d.get("parent") else None
        return cls(key=PointKey.from_json(d), parent=parent, **fields)

    def with_(self, **kw) -> "Decision":
        return replace(self, **kw)


def sort_key(d: Decision) -> tuple:
    """Deterministic order: data type, star, time, stations, channel, slot, parent, UTC."""
    k, p = d.key, d.parent
    return (KINDS.index(k.kind), k.star, k.mjd_q, k.sta, k.wave_q, d.slot,
            () if p is None else (p.mjd_q, p.sta, p.wave_q), d.utc)


# --- effective state (§5.2) --------------------------------------------------------------
def effective_flag(auto_bad, override):
    """Record flag: KEEP wins over every automatic layer, input flags included; else a
    manual BAD; else the automatic layers. Arrays of the same shape (override: NONE, BAD,
    KEEP codes)."""
    override = np.asarray(override)
    return np.where(override == KEEP, False, np.where(override == BAD, True,
                                                      np.asarray(auto_bad, bool)))


def effective_invalid(auto_nan, manual, linked):
    """Quantity invalidation (NaN of one column): a manual KEEP_<col> restores an
    automatically invalidated quantity; a manual NAN_<col> invalidates; otherwise any
    linked invalidation, otherwise the automatic one."""
    manual = np.asarray(manual)
    return np.where(manual == KEEP, False, np.where(manual == BAD, True,
                                                    np.asarray(linked, bool)
                                                    | np.asarray(auto_nan, bool)))


def is_redundant(decision: Decision, auto_bad: bool, auto_nan: bool) -> bool:
    """Beamcheck rule: an override equal to the automatic state is not stored. BAD on an
    automatically bad record, KEEP on a record no automatic layer flags, and the same for
    quantity slots (auto_nan = the slot's automatic invalidation)."""
    if decision.slot == "FLAG":
        return auto_bad if decision.action == "BAD" else not auto_bad
    return auto_nan if is_bad_action(decision.action) else not auto_nan


def rederive(decisions: Iterable[Decision],
             auto_state: Callable[[PointKey, str], tuple[bool, bool] | None]):
    """Reload rule (§5.5): re-derive saved overrides against the current automatic flags.

    auto_state(key, slot) -> (auto_bad, auto_nan) for a loaded point, or None if the
    point is not loaded (another star, or not in this reduction): such decisions are kept
    unchanged so they are preserved on save. Redundant BAD/NAN are dropped; a KEEP on a
    point no longer automatically bad is dropped with a note; linked decisions survive
    only while their parent V2 BAD does. Returns (kept decisions, notes)."""
    kept, notes, pending = [], [], []
    for d in decisions:
        if d.layer == "linked":
            pending.append(d)
            continue
        st = auto_state(d.key, d.slot)
        if st is not None and is_redundant(d, *st):
            if not is_bad_action(d.action):
                notes.append(f"KEEP dropped (no longer automatically flagged): {d.key.label()}")
            continue
        kept.append(d)
    parents = {d.key for d in kept if d.slot == "FLAG" and d.action == "BAD"}
    for d in pending:
        if d.parent not in parents:
            notes.append(f"linked flag dropped (parent no longer flagged): {d.key.label()}")
            continue
        st = auto_state(d.key, d.slot)
        if st is not None and is_redundant(d, *st):
            continue
        kept.append(d)
    return kept, notes


# --- linked flags (§5.6) -----------------------------------------------------------------
def time_index(keys: Iterable[PointKey]) -> dict:
    """(star, mjd_q, wave_q) -> keys at that time and channel, for linked propagation."""
    out = {}
    for k in keys:
        out.setdefault((k.star, k.mjd_q, k.wave_q), []).append(k)
    return out


def linked_children(v2_key: PointKey, t3_index: dict, vis_index: dict) -> list[tuple[PointKey, str]]:
    """Points a V2 flag spoils (§5.6): VISAMP on the same baseline and T3AMP on every
    triangle containing it, at the same time and channel. Phases are never propagated.
    Returns [(key, action)]."""
    if v2_key.kind != "V2":
        return []
    pair = set(v2_key.sta)
    where = (v2_key.star, v2_key.mjd_q, v2_key.wave_q)
    out = [(k, "NAN_T3AMP") for k in t3_index.get(where, []) if pair <= set(k.sta)]
    out += [(k, "NAN_VISAMP") for k in vis_index.get(where, []) if set(k.sta) == pair]
    return out
