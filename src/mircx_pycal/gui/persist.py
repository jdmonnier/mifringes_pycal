"""Review persistence (Qt-free; docs/gui_plan.md §5.5): the decisions file, autosave,
merging files from several reviewers, the reload rule, import of IDL BADFLAG files, and
resume tokens.

Not in IDL. Files (in the night's MIFRINGES_PYCAL/ directory):
- pycal_decisions.json: schema version, tool version, night, instrument, settings and
  the decisions, written atomically (temp file + os.replace) in deterministic order;
- pycal_decisions.autosave.json: the same, written while the session is dirty;
- .session/<token>.json: resume token (open view, cell, zoom, scope, reason, autosave).
IDL BADFLAG_L1.*.oifits files (mircx_cal.script lines 947-1065) are imported as manual BAD
decisions, matched as `calibrate.apply_previous_badflags` does (lines 801-887).
"""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
from pathlib import Path

from ..log import get_logger
from . import flags
from .commands import add_decisions
from .flags import Decision

log = get_logger(__name__)

SCHEMA_VERSION = 1
DECISIONS_NAME = "pycal_decisions.json"
AUTOSAVE_NAME = "pycal_decisions.autosave.json"
SESSION_DIR = ".session"


def tool_version() -> str:
    try:
        from importlib.metadata import version
        return f"mircx_pycal {version('mircx_pycal')}"
    except Exception:          # running from a source tree that is not installed
        return "mircx_pycal (not installed)"


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set)):
        return [_jsonable(v) for v in (sorted(x) if isinstance(x, set) else x)]
    if hasattr(x, "item"):                      # numpy scalars
        return x.item()
    return x


def make_document(night: str, instrument: str, settings: dict, decisions,
                  saved_utc: str | None = None) -> dict:
    """The decisions file content (decision objects kept as Decision until written)."""
    return {"schema_version": SCHEMA_VERSION, "tool": tool_version(), "night": night,
            "instrument": instrument, "saved_utc": saved_utc or flags.now_utc(),
            "settings": dict(settings), "decisions": sorted(decisions, key=flags.sort_key)}


def session_document(session) -> dict:
    return make_document(session.night, session.instrument, session.settings,
                         session.decisions())


def write_json_atomic(path, obj) -> Path:
    """Write JSON through a temporary file in the same directory and os.replace, so a
    reader never sees a half-written file (sorted keys: deterministic output)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=path.name + ".", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "w") as f:
            json.dump(obj, f, indent=1, sort_keys=True)
            f.write("\n")
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise
    return path


def write_decisions(path, doc: dict) -> Path:
    """Write a decisions document (make_document/session_document) atomically."""
    out = dict(doc)
    out["decisions"] = [d.to_json() for d in sorted(doc["decisions"], key=flags.sort_key)]
    out["settings"] = _jsonable(doc.get("settings", {}))
    return write_json_atomic(path, out)


def read_decisions(path) -> dict:
    """Read a decisions file; 'decisions' becomes a list of Decision. A newer schema is
    read anyway, with a warning (provenance is a diagnostic, never a gate)."""
    doc = json.loads(Path(path).read_text())
    if doc.get("schema_version", SCHEMA_VERSION) > SCHEMA_VERSION:
        log.warning("%s: schema %s is newer than this pycal (%d)", path,
                    doc.get("schema_version"), SCHEMA_VERSION)
    doc["decisions"] = [Decision.from_json(d) for d in doc.get("decisions", [])]
    doc.setdefault("settings", {})
    return doc


def save_session(session, path) -> Path:
    """Save the session's decisions and mark the undo stack clean."""
    p = write_decisions(path, session_document(session))
    session.undo.mark_saved()
    log.info("saved %d decision(s) to %s", len(session.overrides), p)
    return p


# --- autosave ------------------------------------------------------------------------------
def autosave_path(decisions_path) -> Path:
    return Path(decisions_path).with_name(AUTOSAVE_NAME)


def write_autosave(session, decisions_path) -> Path | None:
    """Autosave (the GUI calls this every 30 s); only when the session is dirty."""
    if not session.undo.dirty:
        return None
    return write_decisions(autosave_path(decisions_path), session_document(session))


def autosave_is_newer(decisions_path) -> bool:
    """True if an autosave exists and is newer than the decisions file (offer recovery)."""
    a, p = autosave_path(decisions_path), Path(decisions_path)
    return a.exists() and (not p.exists() or a.stat().st_mtime > p.stat().st_mtime)


# --- merge and reload ----------------------------------------------------------------------
def merge_decisions(mine, theirs):
    """Merge two decision lists by store key; the later UTC wins. Returns (merged,
    conflicts), conflicts = [(kept, dropped)] where both had the key with different
    actions."""
    merged = {d.store_key: d for d in mine}
    conflicts = []
    for d in theirs:
        old = merged.get(d.store_key)
        if old is None:
            merged[d.store_key] = d
            continue
        win, lose = (d, old) if d.utc > old.utc else (old, d)
        merged[d.store_key] = win
        if old.action != d.action:
            conflicts.append((win, lose))
    return sorted(merged.values(), key=flags.sort_key), conflicts


def merge_documents(base: dict, other: dict):
    """Merge another reviewer's decisions file into `base` (settings of `base` kept;
    differing settings are reported as conflicts too). Returns (document, conflicts)."""
    decisions, conflicts = merge_decisions(base["decisions"], other["decisions"])
    doc = dict(base, decisions=decisions)
    for k in sorted(set(base.get("settings", {})) | set(other.get("settings", {}))):
        a, b = base["settings"].get(k), other["settings"].get(k)
        if b is not None and _jsonable(a) != _jsonable(b):
            conflicts.append((("setting", k, a), ("setting", k, b)))
    for kept, dropped in conflicts:
        if isinstance(kept, Decision):
            log.warning("conflict on %s: kept %s (%s, %s), dropped %s (%s, %s)",
                        kept.key.label(), kept.action, kept.user, kept.utc, dropped.action,
                        dropped.user, dropped.utc)
        else:
            log.warning("setting %s differs: kept %r, other file %r", kept[1], kept[2],
                        dropped[2])
    return doc, conflicts


def load_into_session(session, doc: dict) -> list[str]:
    """Load a decisions document into a session as its starting state (not undoable),
    applying the reload rule against the session's automatic flags. Settings in the file
    replace the session's. Returns the log notes (dropped KEEPs, orphan linked flags)."""
    kept, notes = flags.rederive(doc["decisions"], session.auto_state)
    for d in kept:
        session.set_override(d.store_key, d)
    for k, v in doc.get("settings", {}).items():
        session.settings[k] = v
    for n in notes:
        log.info(n)
    dropped = len(doc["decisions"]) - len(kept)
    log.info("loaded %d decision(s)%s", len(kept),
             f", {dropped} dropped by the reload rule" if dropped else "")
    return notes


# --- IDL BADFLAG import --------------------------------------------------------------------
def import_badflags(session, paths, reason_prefix: str = "imported from"):
    """Decisions (manual BAD, no linked propagation, as in IDL) for every point flagged in
    IDL BADFLAG_L1.*.oifits files, matched on exact MJD, EFF_WAVE and (u, v) [T3: u1, v1,
    u2, v2] like calibrate.apply_previous_badflags. Points already automatically bad are
    skipped (redundant). Returns (command, n_matched); push the command to apply it."""
    from ..calibrate import badflag_matches
    base = session.decision_fields()
    decisions, n = [], 0
    kinds = {"OI_VIS2": "V2", "OI_T3": "T3"}
    for path, ext, k in badflag_matches(session.data["V2"], session.data["T3"], paths):
        n += 1
        key = session.keys[kinds[ext]][k]
        d = Decision(key, "BAD", reason=f"{reason_prefix} {Path(path).name}",
                     scope="BADFLAG_L1 import", gesture="import", **base)
        if not flags.is_redundant(d, *session.auto_state(key, "FLAG")):
            decisions.append(d)
    log.info("BADFLAG import: %d point(s) matched, %d new decision(s)", n, len(decisions))
    return add_decisions(session, decisions, f"import {len(decisions)} BADFLAG point(s)"), n


# --- resume tokens -------------------------------------------------------------------------
def resume_token(night: str, identifier: str, session_id: str) -> str:
    """night + identifier + short hash of the session id."""
    h = hashlib.sha1(session_id.encode()).hexdigest()[:6]
    return f"{night}_{identifier}_{h}".replace(" ", "_").replace("/", "_")


def write_resume_token(out_dir, session, state: dict, decisions_path=None) -> Path:
    """MIFRINGES_PYCAL/.session/<token>.json with the view state (open view, current cell,
    zoom, scope, reason) and the autosave pointer, for `pycal-review --resume`."""
    token = resume_token(session.night, str(session.settings.get("identifier", "")),
                         session.session_id)
    dpath = Path(decisions_path) if decisions_path else Path(out_dir) / DECISIONS_NAME
    doc = {"token": token, "night": session.night, "session_id": session.session_id,
           "user": session.user, "host": session.host, "utc": flags.now_utc(),
           "decisions": str(dpath), "autosave": str(autosave_path(dpath)),
           "state": _jsonable(state)}
    return write_json_atomic(Path(out_dir) / SESSION_DIR / f"{token}.json", doc)


def read_resume_token(out_dir, token: str) -> dict:
    return json.loads((Path(out_dir) / SESSION_DIR / f"{token}.json").read_text())


def list_resume_tokens(out_dir) -> list[dict]:
    """Saved resume tokens, most recent first (for a 'Recent sessions' menu)."""
    d = Path(out_dir) / SESSION_DIR
    docs = [json.loads(p.read_text()) for p in d.glob("*.json")] if d.is_dir() else []
    return sorted(docs, key=lambda x: x.get("utc", ""), reverse=True)
