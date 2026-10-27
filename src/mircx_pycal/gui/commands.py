"""Commands and the undo stack of the review session (Qt-free; docs/gui_plan.md §5.4).

Not in IDL (the IDL GUIs had no undo). Every gesture becomes one Command with
apply(session) and revert(session). Override commands record, for every store key they
touch, the override before and after, so undo and redo replay exactly what was done the
first time, whatever happened in between. A range of points, or a V2 flag with its
linked VISAMP/T3AMP invalidations (§5.6), is one command and so one undo step. Settings
changes (scales, calibrators, diameters, averaging time) are commands too.

The session object is duck-typed here (overrides, set_override, set_setting, auto_state,
linked_children, children_of, decision_fields, invalidate): this module does not import
session.py.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Iterable, Protocol

from .flags import Decision, PointKey, is_redundant, slot_of

_MISSING = object()


class Command(Protocol):
    label: str

    def apply(self, session) -> None: ...

    def revert(self, session) -> None: ...

    def touched(self) -> tuple[list[PointKey], list[str]]: ...


@dataclass
class OverrideCommand:
    """Set or remove overrides: changes = [(store_key, before, after)], None = no override."""
    label: str
    changes: list = field(default_factory=list)

    def apply(self, session) -> None:
        for sk, _, new in self.changes:
            session.set_override(sk, new)

    def revert(self, session) -> None:
        for sk, old, _ in reversed(self.changes):
            session.set_override(sk, old)

    def touched(self):
        return [sk[0] for sk, _, _ in self.changes], []

    def __len__(self):
        return len(self.changes)


@dataclass
class SettingCommand:
    """Change one session setting (targets, calibrators, v2_scales, t3_scales, avg_time,
    identifier, ...); `old` is captured when the command is made."""
    label: str
    name: str
    new: Any
    old: Any = _MISSING

    def apply(self, session) -> None:
        session.set_setting(self.name, self.new)

    def revert(self, session) -> None:
        session.set_setting(self.name, None if self.old is _MISSING else self.old,
                            remove=self.old is _MISSING)

    def touched(self):
        return [], [self.name]


@dataclass
class GroupCommand:
    """Several commands as one undo step (applied in order, reverted in reverse)."""
    label: str
    commands: list = field(default_factory=list)

    def apply(self, session) -> None:
        for c in self.commands:
            c.apply(session)

    def revert(self, session) -> None:
        for c in reversed(self.commands):
            c.revert(session)

    def touched(self):
        keys, names = [], []
        for c in self.commands:
            k, n = c.touched()
            keys += k
            names += n
        return keys, names


@dataclass
class UndoStack:
    """Unlimited undo/redo. `saved` is the stack depth at the last save: the session is
    dirty whenever the depth differs (so an undo after a save marks it dirty, §5.4)."""
    done: list = field(default_factory=list)
    undone: list = field(default_factory=list)
    saved: int = 0

    def push(self, cmd: Command, session) -> Command:
        cmd.apply(session)
        session.invalidate(*cmd.touched())
        self.done.append(cmd)
        if self.saved > len(self.done) - 1:
            self.saved = -1            # the saved state is in the discarded redo branch
        self.undone.clear()
        return cmd

    def undo(self, session) -> Command | None:
        if not self.done:
            return None
        cmd = self.done.pop()
        cmd.revert(session)
        session.invalidate(*cmd.touched())
        self.undone.append(cmd)
        return cmd

    def redo(self, session) -> Command | None:
        if not self.undone:
            return None
        cmd = self.undone.pop()
        cmd.apply(session)
        session.invalidate(*cmd.touched())
        self.done.append(cmd)
        return cmd

    @property
    def dirty(self) -> bool:
        return self.saved != len(self.done)

    def mark_saved(self) -> None:
        self.saved = len(self.done)


# --- command builders --------------------------------------------------------------------
def _change(session, changes, seen, sk, new):
    if sk in seen:
        return
    seen.add(sk)
    old = session.overrides.get(sk)
    if old != new:
        changes.append((sk, old, new))


def _remove_children(session, key, changes, seen):
    for sk in sorted(session.children_of(key), key=lambda s: (s[0], s[1])):
        _change(session, changes, seen, sk, None)


def flag_points(session, keys: Iterable[PointKey], action: str = "BAD", *, reason: str = "",
                scope: str = "", gesture: str = "", link: bool = True,
                label: str | None = None) -> OverrideCommand:
    """One command setting `action` (BAD, KEEP, NAN_<col>, KEEP_<col>) on every key.

    Minimal overrides (beamcheck rule): an action equal to the point's automatic state
    removes the override instead. A KEEP on an input-flagged record is recorded with layer
    'input'. With `link`, a V2 BAD also invalidates VISAMP on that baseline and T3AMP on
    the triangles containing it (layer 'linked', parent = the V2 key); whenever a V2 BAD
    goes away its linked decisions go too. Keys not loaded in the session are skipped."""
    changes, seen = [], set()
    base = session.decision_fields()
    for key in keys:
        st = session.auto_state(key, slot_of(action))
        if st is None:
            continue
        layer = "input" if action == "KEEP" and session.input_flagged(key) else "manual"
        d = Decision(key, action, layer=layer, reason=reason, scope=scope, gesture=gesture,
                     **base)
        new = None if is_redundant(d, *st) else d
        _change(session, changes, seen, d.store_key, new)
        if key.kind != "V2" or d.slot != "FLAG":
            continue
        if new is not None and action == "BAD" and link:
            for child, act in session.linked_children(key):
                cd = Decision(child, act, layer="linked", reason=reason, scope=scope,
                              gesture=gesture, parent=key, **base)
                cst = session.auto_state(child, cd.slot)
                if cst is not None and not is_redundant(cd, *cst):
                    _change(session, changes, seen, cd.store_key, cd)
        else:
            _remove_children(session, key, changes, seen)
    return OverrideCommand(label or f"{action} {len(changes)} override(s)", changes)


def clear_points(session, keys: Iterable[PointKey], slot: str = "FLAG",
                 label: str | None = None) -> OverrideCommand:
    """Return points to their automatic state in one slot (remove the manual override,
    and for a V2 record its linked decisions)."""
    changes, seen = [], set()
    for key in keys:
        _change(session, changes, seen, (key, slot, None), None)
        if key.kind == "V2" and slot == "FLAG":
            _remove_children(session, key, changes, seen)
    return OverrideCommand(label or f"clear {len(changes)} override(s)", changes)


def add_decisions(session, decisions: Iterable[Decision], label: str) -> OverrideCommand:
    """One command storing ready-made decisions (BADFLAG import, merged files)."""
    changes, seen = [], set()
    for d in decisions:
        _change(session, changes, seen, d.store_key, d)
    return OverrideCommand(label, changes)


def set_setting(session, name: str, value, label: str | None = None) -> SettingCommand:
    """Command changing one setting; the current value is remembered for undo."""
    old = session.settings.get(name, _MISSING)
    return SettingCommand(label or f"set {name}", name, value, old)
