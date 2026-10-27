"""Decisions in the products: automatic layers from section C, headless replay of review
decisions onto the cleaned tables, and the NS_MI_CLEANLOG rows (Qt-free).

Not in IDL: the IDL re-applied earlier BADFLAG_L1 files to the flat records
(mircx_cal.script lines 801-887; `calibrate.apply_previous_badflags`). `pycal
--decisions pycal_decisions.json` (default path only) instead applies a review session's
decisions to each star's cleaned tables between sections C and D, so the flat tables, the
transfer function and the products see exactly the session's effective state
(docs/gui_plan.md §3 principle 2, §5.5).
"""
from __future__ import annotations

import numpy as np

from ..log import get_logger
from . import flags
from .flags import ERROR_COLUMN, EXTNAME, KINDS, NAN_COLUMNS, Decision

log = get_logger(__name__)


def clean_layers(raw: dict, result: dict) -> dict:
    """Automatic layers of one star from deepclean (fixed path, rows kept).

    raw: the merged tables before cleaning; result: deepclean.deepclean output. Per data
    type: 'input' (nrow, nw): FLAG of the input plus unflagged non-finite data (deepclean
    _nan_flags); 'auto-clean' (nrow, nw): rows deepclean removed; 'nan': {column: (nrow,
    nw)} quantities deepclean invalidated (T3AMP on flux dropouts); 'reason': {row: test}.
    """
    out = {}
    for kind in KINDS:
        ext = EXTNAME[kind]
        keep, flag = result[ext]
        flag = np.asarray(flag, bool)
        nrow, nw = flag.shape
        nan = {c: np.zeros((nrow, nw), bool) for c in NAN_COLUMNS[kind]}
        for c, rows in result.get("nan", {}).get(ext, {}).items():
            if c in nan and len(rows):
                nan[c][sorted(rows)] = True
        reason = {}
        for test, rows in sorted(result["reasons"][ext].items()):
            for r in rows:
                reason.setdefault(int(r), f"deepclean {test}")
        out[kind] = {"input": flag.copy(),
                     "auto-clean": np.repeat(~np.asarray(keep, bool)[:, None], nw, axis=1),
                     "nan": nan, "reason": reason}
    return out


def _table_index(kind, star, tab, wave):
    nrow, nw = len(tab), len(wave)
    keys = flags.point_keys(kind, star, np.repeat(np.asarray(tab["MJD"], float), nw),
                            np.repeat(np.asarray(tab["STA_INDEX"]), nw, axis=0),
                            np.tile(wave, nrow))
    return {k: divmod(i, nw) for i, k in enumerate(keys)}


def apply_to_star(star: str, raw: dict | None, cleaned: dict, layers: dict,
                  decisions: list[Decision]):
    """Apply review decisions to one star's cleaned tables (default path).

    Decisions are first re-derived against this star's automatic layers (reload rule,
    flags.rederive); then FLAG = effective record flag, and each quantity column (with its
    error) is NaN where effectively invalid and restored from `raw` where a KEEP_<col>
    clears an automatic invalidation. Returns (new tables, decisions applied: those that
    survive the reload rule and match a point of these tables)."""
    star = star.strip()
    mine = [d for d in decisions if d.key.star == star]
    wave = np.asarray(cleaned["OI_WAVELENGTH"]["EFF_WAVE"], float)
    index = {kind: _table_index(kind, star, cleaned[EXTNAME[kind]], wave) for kind in KINDS}

    def auto_state(key, slot):
        rw = index[key.kind].get(key)
        if rw is None:
            return None
        L = layers[key.kind]
        bad = bool(L["input"][rw] or L["auto-clean"][rw])
        return bad, bool(slot in L["nan"] and L["nan"][slot][rw])

    kept, notes = flags.rederive(mine, auto_state)
    for n in notes:
        log.info("%s: %s", star, n)
    kept = [d for d in kept if index[d.key.kind].get(d.key) is not None]
    out = dict(cleaned)
    for kind in KINDS:
        ext = EXTNAME[kind]
        tab = cleaned[ext].copy()
        L = layers[kind]
        shape = L["input"].shape
        ov = np.zeros(shape, np.int8)
        ov_col = {c: np.zeros(shape, np.int8) for c in NAN_COLUMNS[kind]}
        linked = {c: np.zeros(shape, bool) for c in NAN_COLUMNS[kind]}
        for d in kept:
            rw = index[kind].get(d.key) if d.key.kind == kind else None
            if rw is None:
                continue
            code = flags.BAD if flags.is_bad_action(d.action) else flags.KEEP
            if d.slot == "FLAG":
                ov[rw] = code
            elif d.layer == "linked":
                linked[d.slot][rw] = True
            else:
                ov_col[d.slot][rw] = code
        tab["FLAG"] = flags.effective_flag(L["input"] | L["auto-clean"], ov)
        for c in NAN_COLUMNS[kind]:
            inv = flags.effective_invalid(L["nan"][c], ov_col[c], linked[c])
            restore = ~inv & L["nan"][c]
            for col in (c, ERROR_COLUMN[c]):
                vals = np.array(tab[col], float)
                if restore.any():
                    if raw is None:
                        log.warning("%s %s: cannot restore %s without the input tables",
                                    star, ext, col)
                    else:
                        vals[restore] = np.asarray(raw[ext][col], float)[restore]
                vals[inv] = np.nan
                tab[col] = vals.astype(tab[col].dtype)
        out[ext] = tab
    n = {k: sum(d.key.kind == k for d in kept) for k in KINDS}
    if kept:
        log.info("%s: applied %d review decision(s) (V2 %d, T3 %d, VIS %d)", star, len(kept),
                 n["V2"], n["T3"], n["VIS"])
    return out, kept


def pipeline_mask(before_flag, recs: dict, kind: str) -> np.ndarray:
    """'auto-pipeline' layer from transfer_function output: points it flagged (no
    calibrator in that cell) or whose error it set to 0 (leave-one-out impossible)."""
    flag = np.asarray(recs["FLAG"], bool)
    err = np.asarray(recs["VIS2ERR" if kind == "V2" else "T3PHIERR"], float)
    return (flag & ~np.asarray(before_flag, bool)) | (~flag & (err == 0))


def cleanlog_rows(decisions: list[Decision]) -> list[dict]:
    """NS_MI_CLEANLOG rows (one per decision, deterministic order)."""
    rows = []
    for d in sorted(decisions, key=flags.sort_key):
        sta = list(d.key.sta) + [0] * (3 - len(d.key.sta))
        rows.append({"DATATYPE": d.key.kind, "MJD": d.key.mjd, "STA_INDEX": sta,
                     "EFF_WAVE": d.key.eff_wave, "LAYER": d.layer, "ACTION": d.action,
                     "REASON": d.reason, "SCOPE": d.scope, "UTC": d.utc, "USER": d.user,
                     "PARENT": d.parent.label() if d.parent else ""})
    return rows


def layer_totals(layers: list[dict], decisions: list[Decision], n_pipeline: int = 0) -> dict:
    """NS_MI_CLEANLOG header totals for one star: points (record x channel, all data types)
    marked by each automatic layer, and decisions per layer."""
    tot = {"NINPUT": 0, "NAUTOCL": 0, "NAUTONAN": 0, "NAUTOPL": int(n_pipeline)}
    for lay in layers:
        for kind in KINDS:
            tot["NINPUT"] += int(lay[kind]["input"].sum())
            tot["NAUTOCL"] += int(lay[kind]["auto-clean"].sum())
            tot["NAUTONAN"] += int(sum(m.sum() for m in lay[kind]["nan"].values()))
    for name, layer in (("NMANUAL", "manual"), ("NLINKED", "linked"), ("NKEEPIN", "input")):
        tot[name] = sum(d.layer == layer for d in decisions)
    return tot


# --- settings from a decisions file --------------------------------------------------------
def apply_settings(args, settings: dict) -> None:
    """Fill run options from a decisions file's settings: options given on the command line
    win; avg_time and identifier come from the file when not given."""
    cals = settings.get("calibrators")
    if args.calibrators is None and cals is not None:
        args.calibrators = ",".join(sorted(cals))
    if args.targets is None and settings.get("targets") is not None:
        args.targets = ",".join(settings["targets"])
    if args.avg_time is None and settings.get("avg_time") is not None:
        args.avg_time = float(settings["avg_time"])
    if args.identifier is None and settings.get("identifier"):
        args.identifier = str(settings["identifier"])


def apply_models(headers: list[dict], settings: dict) -> None:
    """Calibrator diameters edited in the session: settings['calibrators'] = {star:
    {'model': 'UD', 'diam_mas': d, 'err_mas': e}} replaces calsize/calsizeerr."""
    cals = settings.get("calibrators")
    if not isinstance(cals, dict):
        return
    for h in headers:
        m = cals.get(h["source"]) or {}
        if h["calib"] == 1 and "diam_mas" in m:
            if str(m.get("model", "UD")).upper() != "UD":
                log.warning("%s: model %s not supported; catalogue diameter kept",
                            h["source"], m.get("model"))
                continue
            h["calsize"] = float(m["diam_mas"])
            h["calsizeerr"] = float(m.get("err_mas", h["calsizeerr"]))
            log.info("%s: diameter %.4f +- %.4f mas from the decisions file", h["source"],
                     h["calsize"], h["calsizeerr"])


def transfer_scales(settings: dict) -> dict:
    """transfer_function keyword arguments (v2_scales, t3_scales) from the settings."""
    return {k: tuple(float(x) for x in settings[k]) for k in ("v2_scales", "t3_scales")
            if settings.get(k) is not None}
