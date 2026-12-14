"""Calibrated products (mircx_cal.script sections H-K, lines 921-1544).

IDL: MIRCX/DRS/mircx_blockavg.pro (H); script lines 1068-1270 (J: SPLIT) and 1271-1544
(K: AVG, CALINFO). Legacy path: exact IDL behaviour on the flat night tables (flatten.py)
and the transfer function (transfer.py).
"""
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table

from .merge import idl_median
from . import transfer
from .legacy import transfer as legacy_transfer
from .transfer import mod360, smartgroups

F32 = np.float32


def _last_of_runs(x):
    """IDL UNIQ on an unsorted array: index of the last element of each run of equals."""
    x = np.asarray(x)
    if len(x) == 0:
        return np.array([], int)
    return np.flatnonzero(np.append(x[1:] != x[:-1], True))


def block_groups(v2, t3, headers, avg_time, vis=None):
    """MIRCX/DRS/mircx_blockavg.pro lines 1-125: averaging group per flat V2/T3 record.

    For each target, baseline/triangle: the distinct times of its good records are grouped
    (smartgroups, durations INT_TIME) into blocks no longer than avg_time minutes; all
    records at those times get the group number (-1 for the rest). With `vis` (not IDL),
    each VIS record takes the group of the V2 record with the same (UCOORD, VCOORD, MJD,
    EFF_WAVE), and three arrays are returned."""
    out = {}
    for kind, recs in (("v2", v2), ("t3", t3)):
        tgt = np.asarray(recs["TARGET"])
        typ = np.zeros(len(tgt), int)
        for h in headers:
            sel = tgt == h["source"]
            if h["calib"] == 1:
                typ[sel] = 2
            if h["target"] == 1:
                typ[sel] = 1
        sta = np.vstack(recs["STA_INDEX"])
        m = sta.max() + 1
        gid = (sta[:, 0] + m * sta[:, 1] if kind == "v2"
               else sta[:, 0] + m * sta[:, 1] + m ** 2 * sta[:, 2])
        groups = np.full(len(tgt), -1)
        counter = 0
        flag = np.asarray(recs["FLAG"])
        mjd = np.asarray(recs["MJD"], float)
        itime = np.asarray(recs["INT_TIME"], float)
        for h in headers:
            if h["target"] != 1:
                continue
            for b in np.unique(gid):
                sel = np.flatnonzero((gid == b) & (typ == 1) & (tgt == h["source"]))
                if not len(sel):
                    continue
                good = sel[~flag[sel]]
                if not len(good):
                    continue
                last = _last_of_runs(mjd[good])
                utimes, dtimes = mjd[good][last], itime[good][last]
                g = smartgroups((utimes - utimes.min()) * 24.0 * 60.0, avg_time,
                                dtimes=dtimes / 60.0)
                for i, ut in enumerate(utimes):
                    groups[sel[mjd[sel] == ut]] = counter + g[i]
                counter += 1 + g.max()
        out[kind] = groups
    if vis is None:
        return out["v2"], out["t3"]
    key = ("UCOORD", "VCOORD", "MJD", "EFF_WAVE")
    idx = _match(v2, key)
    cols = [np.asarray(vis[k]) for k in key]
    visg = np.array([out["v2"][idx[k][0]] if k in idx else -1 for k in zip(*cols)], int)
    return out["v2"], out["t3"], visg


def _match(recs, keys):
    """Index lists of flat records by an exact-match key tuple."""
    cols = [np.asarray(recs[k]) for k in keys]
    table = {}
    for i, key in enumerate(zip(*cols)):
        table.setdefault(key, []).append(i)
    return table


def _dvec(d, cals):
    return np.array([(d or {}).get(c, 0.0) for c in cals])


def calibrate_split(tables, v2, v2x, t3, t3x, dfrac=None, vis=None, visx=None, vphi=None,
                    vphix=None):
    """Script lines 1107-1265: calibrate one target's OI_VIS2/OI_T3 rows point by point.

    Each row is matched to the flat records by (UCOORD, VCOORD, MJD) [T3: U1, V1, U2, V2,
    MJD] and each channel by EFF_WAVE. Flagged points, or points whose error is 0 (no
    calibrator / leave-one-out impossible), become NaN and flagged; rows with every
    channel bad are dropped. Returns new OI_VIS2, OI_T3, and with vis/visx (the VIS
    records and their VISAMP transfer function; not in IDL) a new OI_VIS whose VISAMP is
    calibrated like V2 (NaN where it cannot be); with vphi/vphix (the same records with
    the phase flags and the VISPHI transfer function) VISPHI becomes VISPHI - transfer
    phase (NaN where it cannot be) with the errors in quadrature, and FLAG is set only
    where neither quantity is valid; without them VISPHI and FLAG are the input's.

    Fixed path (not IDL): dfrac = {"cals": calibrator names, "v2": ..., "t3": ...} from
    transfer_function (per flat record {calibrator: fractional diameter sensitivity}). Each
    calibrated V2/T3AMP gets the absolute diameter components s_c = |value| f_c, returned as
    out["_DIAM"][ext] (nrow, nwave, ncal), and its error becomes sqrt(err^2 + sum s_c^2).
    """
    wave = np.asarray(tables["OI_WAVELENGTH"]["EFF_WAVE"])
    out = {}
    cals = dfrac["cals"] if dfrac else []
    e = tables["OI_VIS2"].copy()
    idx = _match(v2, ("UCOORD", "VCOORD", "MJD"))
    keep = np.ones(len(e), bool)
    d2 = np.zeros((len(e), len(wave), len(cals)))
    for r in range(len(e)):
        recs = np.array(idx[(e["UCOORD"][r], e["VCOORD"][r], e["MJD"][r])])
        for w, lam in enumerate(wave):
            k = recs[np.asarray(v2["EFF_WAVE"])[recs] == lam][0]
            if v2["FLAG"][k] or v2["VIS2ERR"][k] == 0:
                e["FLAG"][r, w] = True
                e["VIS2DATA"][r, w] = e["VIS2ERR"][r, w] = np.nan
            else:
                e["FLAG"][r, w] = False
                val = v2["VIS2DATA"][k] / v2x["VIS2DATA"][k]
                pe = np.sqrt((v2["VIS2ERR"][k] / v2["VIS2DATA"][k]) ** 2
                             + (v2x["VIS2ERR"][k] / v2x["VIS2DATA"][k]) ** 2)
                e["VIS2DATA"][r, w], e["VIS2ERR"][r, w] = val, pe * abs(val)
                if dfrac:
                    d2[r, w] = abs(val) * _dvec(dfrac["v2"][k], cals)
                    e["VIS2ERR"][r, w] = np.hypot(e["VIS2ERR"][r, w], np.linalg.norm(d2[r, w]))
        keep[r] = not e["FLAG"][r].all()
    out["OI_VIS2"] = e[keep]
    d2 = d2[keep]
    f = tables["OI_T3"].copy()
    idx = _match(t3, ("U1COORD", "V1COORD", "U2COORD", "V2COORD", "MJD"))
    keep = np.ones(len(f), bool)
    d3 = np.zeros((len(f), len(wave), len(cals)))
    for r in range(len(f)):
        recs = np.array(idx[(f["U1COORD"][r], f["V1COORD"][r], f["U2COORD"][r],
                             f["V2COORD"][r], f["MJD"][r])])
        for w, lam in enumerate(wave):
            k = recs[np.asarray(t3["EFF_WAVE"])[recs] == lam][0]
            if t3["FLAG"][k] or t3["T3PHIERR"][k] == 0:
                f["FLAG"][r, w] = True
                for c in ("T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR"):
                    f[c][r, w] = np.nan
            else:
                f["FLAG"][r, w] = False
                amp = t3["T3AMP"][k] / t3x["T3AMP"][k]
                pe = np.sqrt((t3["T3AMPERR"][k] / t3["T3AMP"][k]) ** 2
                             + (t3x["T3AMPERR"][k] / t3x["T3AMP"][k]) ** 2)
                f["T3AMP"][r, w], f["T3AMPERR"][r, w] = amp, pe * abs(amp)
                if dfrac:
                    d3[r, w] = abs(amp) * _dvec(dfrac["t3"][k], cals)
                    f["T3AMPERR"][r, w] = np.hypot(f["T3AMPERR"][r, w], np.linalg.norm(d3[r, w]))
                f["T3PHI"][r, w] = mod360(t3["T3PHI"][k] - t3x["T3PHI"][k])
                f["T3PHIERR"][r, w] = np.sqrt(t3["T3PHIERR"][k] ** 2 + t3x["T3PHIERR"][k] ** 2)
        keep[r] = not f["FLAG"][r].all()
    out["OI_T3"] = f[keep]
    if dfrac:
        out["_DIAM"] = {"cals": cals, "OI_VIS2": d2, "OI_T3": d3[keep]}
    if vis is not None and "OI_VIS" in tables:
        g = tables["OI_VIS"].copy()
        idx = _match(vis, ("UCOORD", "VCOORD", "MJD"))
        dv = np.zeros((len(g), len(wave), len(cals)))
        keep = np.ones(len(g), bool)
        for r in range(len(g)):
            recs = np.array(idx[(g["UCOORD"][r], g["VCOORD"][r], g["MJD"][r])])
            for w, lam in enumerate(wave):
                k = recs[np.asarray(vis["EFF_WAVE"])[recs] == lam][0]
                if vis["FLAG"][k] or vis["VISAMPERR"][k] == 0 or not np.isfinite(visx["VISAMP"][k]):
                    g["VISAMP"][r, w] = g["VISAMPERR"][r, w] = np.nan
                    continue
                val = vis["VISAMP"][k] / visx["VISAMP"][k]
                pe = np.hypot(vis["VISAMPERR"][k] / vis["VISAMP"][k],
                              visx["VISAMPERR"][k] / visx["VISAMP"][k])
                g["VISAMP"][r, w], g["VISAMPERR"][r, w] = val, pe * abs(val)
                if dfrac:
                    dv[r, w] = abs(val) * _dvec(dfrac["vis"][k], cals)
                    g["VISAMPERR"][r, w] = np.hypot(g["VISAMPERR"][r, w], np.linalg.norm(dv[r, w]))
            if vphi is not None:
                for w, lam in enumerate(wave):
                    k = recs[np.asarray(vphi["EFF_WAVE"])[recs] == lam][0]
                    if vphi["FLAG"][k] or vphi["VISPHIERR"][k] == 0 or not np.isfinite(vphix["VISPHI"][k]):
                        g["VISPHI"][r, w] = g["VISPHIERR"][r, w] = np.nan
                    else:
                        g["VISPHI"][r, w] = mod360(vphi["VISPHI"][k] - vphix["VISPHI"][k])
                        g["VISPHIERR"][r, w] = np.hypot(vphi["VISPHIERR"][k], vphix["VISPHIERR"][k])
                    g["FLAG"][r, w] = not (np.isfinite(g["VISAMP"][r, w]) or np.isfinite(g["VISPHI"][r, w]))
            # a row stays while any channel has a calibrated amplitude or a valid phase
            keep[r] = bool(np.any(np.isfinite(g["VISAMP"][r])
                                  | (~np.asarray(g["FLAG"][r], bool) & np.isfinite(g["VISPHI"][r]))))
        out["OI_VIS"] = g[keep]
        if dfrac:
            out["_DIAM"]["OI_VIS"] = dv[keep]
    return out


def _row_records(tab, recs, keys, wave):
    """(nrow, nwave) flat-record index of each table row and channel (-1: none)."""
    idx = _match(recs, keys)
    lam_of = np.asarray(recs["EFF_WAVE"])
    out = np.full((len(tab), len(wave)), -1)
    for r in range(len(tab)):
        found = idx.get(tuple(tab[k][r] for k in keys))
        if not found:
            continue
        found = np.asarray(found)
        for w, lam in enumerate(wave):
            hit = found[lam_of[found] == lam]
            if len(hit):
                out[r, w] = hit[0]
    return out


def transfer_tables(tables, xf):
    """Not in IDL (JDM, 2026-10-27): the transfer function at one target's points as
    OIFITS tables (the XFER product), the tangible record of what the SPLIT file was
    divided by. OI_VIS2: V2 transfer function and its error; OI_T3: T3AMP and T3PHI
    transfer functions; OI_VIS: VISAMP and VISPHI transfer functions. FLAG where the
    point was not calibrated (flagged, no calibrator, leave-one-out impossible)."""
    wave = np.asarray(tables["OI_WAVELENGTH"]["EFF_WAVE"])
    out = {}
    plan = [("OI_VIS2", "v2", ("UCOORD", "VCOORD", "MJD"), (("VIS2DATA", "VIS2ERR", "VIS2ERR"),)),
            ("OI_T3", "t3", ("U1COORD", "V1COORD", "U2COORD", "V2COORD", "MJD"),
             (("T3AMP", "T3AMPERR", "T3PHIERR"), ("T3PHI", "T3PHIERR", "T3PHIERR"))),
            ("OI_VIS", "vis", ("UCOORD", "VCOORD", "MJD"), (("VISAMP", "VISAMPERR", "VISAMPERR"),)),
            ("OI_VIS", "vphi", ("UCOORD", "VCOORD", "MJD"), (("VISPHI", "VISPHIERR", "VISPHIERR"),))]
    for ext, kind, keys, cols in plan:
        if ext not in tables or kind not in xf:
            continue
        recs, xfer = xf[kind], xf[f"{kind}_xfer"]
        tab = out.get(ext) or tables[ext].copy()
        if ext not in out:
            tab["FLAG"][:] = True
        idx = _row_records(tab, recs, keys, wave)
        have = idx >= 0
        safe = np.where(have, idx, 0)
        for val, err, zero in cols:
            ok = have & ~np.asarray(recs["FLAG"], bool)[safe] & (np.asarray(recs[zero], float)[safe] != 0) \
                & np.isfinite(np.asarray(xfer[val], float)[safe])
            tab[val] = np.where(ok, np.asarray(xfer[val], float)[safe], np.nan)
            tab[err] = np.where(ok, np.asarray(xfer[err], float)[safe], np.nan)
            tab["FLAG"] = np.asarray(tab["FLAG"], bool) & ~ok
        out[ext] = tab
    for ext in list(out):
        keep = ~np.asarray(out[ext]["FLAG"], bool).all(axis=1)
        out[ext] = out[ext][keep]
    return out


def _group_geometry(row, recs, members, coords):
    for c in coords:
        row[c] = np.mean(np.asarray(recs[c])[members])
    t = np.asarray(recs["TIME"], float)[members]
    it = np.asarray(recs["INT_TIME"], float)[members]
    row["MJD"] = np.mean(np.asarray(recs["MJD"])[members])
    row["INT_TIME"] = np.nanmax(t + it / 2.0) - np.nanmin(t - it / 2.0)
    return np.mean(t)


def average(split, wave, v2, v2x, t3, t3x, v2_groups, t3_groups, rng, legacy=True,
            dfrac=None, vis=None, visx=None, vis_groups=None, vphi=None, vphix=None):
    """Script lines 1271-1500: average the calibrated SPLIT rows within block groups.

    V2: error-weighted mean of V2/xfer (errors floored at their median if >2 points,
    inflated by sqrt(chi2) if chi2 > 1.25), plus the mean fractional transfer-function
    error in quadrature (not averaged down). T3: complex average (mircx_complex_avg; fixed
    path: transfer.complex_avg_robust, error-weighted phase with a clip) plus mean
    transfer-function errors. One row per group (later rows of a group come out
    empty and are dropped). Legacy: T3 rows matched ignoring MJD (IDL 't3.mjd eq t3.mjd').
    Returns new OI_VIS2, OI_T3 and the mean TIME of each kept row.

    Fixed path: with dfrac (see calibrate_split) the diameter components of a block are the
    mean fractional sensitivities of its points times |average| -- systematic, so not
    averaged down -- added in quadrature to the error and returned as out["_DIAM"].
    With vis/visx/vis_groups (not IDL): OI_VIS averaged in the V2 blocks, VISAMP like V2
    and VISPHI as the 1/err^2-weighted circular mean of the calibrated phases (VISPHI -
    transfer phase from vphi/vphix; the raw phases without them), its error inflated by
    sqrt(chi2) when chi2 > 1.25 plus the mean transfer-phase error in quadrature (not
    averaged down, as for T3PHI).
    """
    out, times = {}, {}
    lib = legacy_transfer if legacy else transfer    # IDL-exact helpers on the legacy path
    wtd_mean = lib.wtd_mean
    complex_avg = lib.complex_avg if legacy else transfer.complex_avg_robust
    cals = dfrac["cals"] if dfrac else []
    e = split["OI_VIS2"].copy()
    d2 = np.zeros((len(e), len(wave), len(cals)))
    used = np.zeros(len(v2["MJD"]), bool)
    idx = _match(v2, ("UCOORD", "VCOORD", "MJD"))
    keep = np.ones(len(e), bool)
    tmean = np.zeros(len(e))
    groups2 = np.asarray(v2_groups)
    for r in range(len(e)):
        first = idx[(e["UCOORD"][r], e["VCOORD"][r], e["MJD"][r])][0]
        members = np.flatnonzero(groups2 == groups2[first])
        row = {}
        tmean[r] = _group_geometry(row, v2, members, ("UCOORD", "VCOORD"))
        for c, val in row.items():
            e[c][r] = val
        for w, lam in enumerate(wave):
            sel = members[(np.asarray(v2["EFF_WAVE"])[members] == lam)
                          & ~np.asarray(v2["FLAG"])[members] & ~used[members]]
            if not len(sel):
                e["FLAG"][r, w] = True
                e["VIS2DATA"][r, w] = e["VIS2ERR"][r, w] = np.nan
                continue
            e["FLAG"][r, w] = False
            val = v2["VIS2DATA"][sel] / v2x["VIS2DATA"][sel]
            err = np.abs(v2["VIS2ERR"][sel] / v2x["VIS2DATA"][sel])
            if len(sel) > 2:
                err = np.maximum(err, idl_median(err))
            pe_x = np.mean(v2x["VIS2ERR"][sel] / v2x["VIS2DATA"][sel])
            if len(sel) > 1:
                avg, newerr = wtd_mean(val, err)
            else:
                avg, newerr = val[0], err[0]
            chi2 = np.sum(((val - avg) / err) ** 2) / max(len(sel) - 1.0, 1.0)
            if chi2 > 1.25:
                avg, newerr = wtd_mean(val, err * np.sqrt(chi2))
            e["VIS2DATA"][r, w] = avg
            e["VIS2ERR"][r, w] = np.sqrt((newerr / avg) ** 2 + pe_x ** 2) * abs(avg)
            if dfrac:
                d2[r, w] = abs(avg) * np.mean([_dvec(dfrac["v2"][k], cals) for k in sel], axis=0)
                e["VIS2ERR"][r, w] = np.hypot(e["VIS2ERR"][r, w], np.linalg.norm(d2[r, w]))
            used[sel] = True
        keep[r] = not e["FLAG"][r].all()
    out["OI_VIS2"], times["OI_VIS2"] = e[keep], tmean[keep]
    d2 = d2[keep]

    f = split["OI_T3"].copy()
    d3 = np.zeros((len(f), len(wave), len(cals)))
    used = np.zeros(len(t3["MJD"]), bool)
    key = ("U1COORD", "V1COORD", "U2COORD", "V2COORD") + (() if legacy else ("MJD",))
    idx = _match(t3, key)
    keep = np.ones(len(f), bool)
    tmean = np.zeros(len(f))
    groups3 = np.asarray(t3_groups)
    for r in range(len(f)):
        first = idx[tuple(f[k][r] for k in key)][0]
        members = np.flatnonzero(groups3 == groups3[first])
        row = {}
        tmean[r] = _group_geometry(row, t3, members, ("U1COORD", "V1COORD", "U2COORD", "V2COORD"))
        for c, val in row.items():
            f[c][r] = val
        for w, lam in enumerate(wave):
            sel = members[(np.asarray(t3["EFF_WAVE"])[members] == lam)
                          & ~np.asarray(t3["FLAG"])[members] & ~used[members]]
            if not len(sel):
                f["FLAG"][r, w] = True
                for c in ("T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR"):
                    f[c][r, w] = np.nan
                continue
            f["FLAG"][r, w] = False
            amp = t3["T3AMP"][sel] / t3x["T3AMP"][sel]
            amperr = t3["T3AMPERR"][sel] / t3x["T3AMP"][sel]
            phi = mod360(t3["T3PHI"][sel] - t3x["T3PHI"][sel])
            a, ae, p, pe_ = complex_avg(amp, amperr, phi, t3["T3PHIERR"][sel], rng)
            f["T3AMP"][r, w] = a
            f["T3PHI"][r, w] = mod360(p)
            pe_x = np.mean(t3x["T3AMPERR"][sel] / t3x["T3AMP"][sel])
            f["T3AMPERR"][r, w] = np.sqrt((ae / a) ** 2 + pe_x ** 2) * abs(a)
            if dfrac:
                d3[r, w] = abs(a) * np.mean([_dvec(dfrac["t3"][k], cals) for k in sel], axis=0)
                f["T3AMPERR"][r, w] = np.hypot(f["T3AMPERR"][r, w], np.linalg.norm(d3[r, w]))
            f["T3PHIERR"][r, w] = np.sqrt(pe_ ** 2 + np.mean(t3x["T3PHIERR"][sel]) ** 2)
            used[sel] = True
        keep[r] = not f["FLAG"][r].all()
    out["OI_T3"], times["OI_T3"] = f[keep], tmean[keep]
    if dfrac:
        out["_DIAM"] = {"cals": cals, "OI_VIS2": d2, "OI_T3": d3[keep]}
    if vis is not None and "OI_VIS" in split:
        g = split["OI_VIS"].copy()
        dv = np.zeros((len(g), len(wave), len(cals)))
        used_a, used_p = np.zeros(len(vis["MJD"]), bool), np.zeros(len(vis["MJD"]), bool)
        idx = _match(vis, ("UCOORD", "VCOORD", "MJD"))
        keep = np.ones(len(g), bool)
        tmean = np.zeros(len(g))
        groupsv = np.asarray(vis_groups)
        lam_of = np.asarray(vis["EFF_WAVE"])
        if vphi is not None:
            phi_ok = ~np.asarray(vphi["FLAG"], bool) & (vphi["VISPHIERR"] != 0) & np.isfinite(vphix["VISPHI"])
            phi_all = mod360(vphi["VISPHI"] - vphix["VISPHI"])
            perr_all, pex_all = vphi["VISPHIERR"], vphix["VISPHIERR"]
        else:
            phi_ok = ~np.asarray(vis["FLAG_IN"], bool) & np.isfinite(vis["VISPHI"]) \
                & np.isfinite(vis["VISPHIERR"]) & (vis["VISPHIERR"] > 0)
            phi_all, perr_all, pex_all = vis["VISPHI"], vis["VISPHIERR"], np.zeros(len(vis["MJD"]))
        amp_ok = ~np.asarray(vis["FLAG"], bool) & (vis["VISAMPERR"] != 0) & np.isfinite(visx["VISAMP"])
        for r in range(len(g)):
            first = idx[(g["UCOORD"][r], g["VCOORD"][r], g["MJD"][r])][0]
            members = np.flatnonzero(groupsv == groupsv[first]) if groupsv[first] >= 0 else np.array([], int)
            if not len(members):
                keep[r] = False
                continue
            row = {}
            tmean[r] = _group_geometry(row, vis, members, ("UCOORD", "VCOORD"))
            for c, val in row.items():
                g[c][r] = val
            for w, lam in enumerate(wave):
                inw = members[lam_of[members] == lam]
                sel = inw[amp_ok[inw] & ~used_a[inw]]
                if len(sel):
                    val = vis["VISAMP"][sel] / visx["VISAMP"][sel]
                    err = np.abs(vis["VISAMPERR"][sel] / visx["VISAMP"][sel])
                    if len(sel) > 2:
                        err = np.maximum(err, idl_median(err))
                    pe_x = np.mean(visx["VISAMPERR"][sel] / visx["VISAMP"][sel])
                    avg, newerr = wtd_mean(val, err) if len(sel) > 1 else (val[0], err[0])
                    chi2 = np.sum(((val - avg) / err) ** 2) / max(len(sel) - 1.0, 1.0)
                    if chi2 > 1.25:
                        avg, newerr = wtd_mean(val, err * np.sqrt(chi2))
                    g["VISAMP"][r, w] = avg
                    g["VISAMPERR"][r, w] = np.sqrt((newerr / avg) ** 2 + pe_x ** 2) * abs(avg)
                    if dfrac:
                        dv[r, w] = abs(avg) * np.mean([_dvec(dfrac["vis"][k], cals) for k in sel], axis=0)
                        g["VISAMPERR"][r, w] = np.hypot(g["VISAMPERR"][r, w], np.linalg.norm(dv[r, w]))
                    used_a[sel] = True
                else:
                    g["VISAMP"][r, w] = g["VISAMPERR"][r, w] = np.nan
                selp = inw[phi_ok[inw] & ~used_p[inw]]
                if len(selp):
                    phi, perr = phi_all[selp], perr_all[selp]
                    wgt = 1.0 / perr ** 2
                    z = np.sum(wgt * np.exp(1j * np.radians(phi))) / np.sum(wgt)
                    mean = np.degrees(np.angle(z))
                    err = 1.0 / np.sqrt(np.sum(wgt))
                    chi2 = np.sum(wgt * mod360(phi - mean) ** 2) / max(len(selp) - 1.0, 1.0)
                    g["VISPHI"][r, w] = mean
                    g["VISPHIERR"][r, w] = np.hypot(err * np.sqrt(chi2) if chi2 > 1.25 else err,
                                                    np.mean(pex_all[selp]))
                    used_p[selp] = True
                else:
                    g["VISPHI"][r, w] = g["VISPHIERR"][r, w] = np.nan
                g["FLAG"][r, w] = not (len(sel) or len(selp))
            keep[r] = not g["FLAG"][r].all()
        out["OI_VIS"], times["OI_VIS"] = g[keep], tmean[keep]
        if dfrac:
            out["_DIAM"]["OI_VIS"] = dv[keep]
    return out, times


def l2_name(prefix, date_tag, star, label, identifier, kind, avg_time=None):
    """Script lines 1083-1100: '<prefix><date>.<star_>.<label>.<id>.SPLIT.oifits' or
    '...<id>.AVG<n>m.oifits'."""
    star1 = star.replace(" ", "_")
    tail = kind if kind in ("SPLIT", "XFER") else "AVG%dm" % int(avg_time)
    return f"{prefix}{date_tag}.{star1}.{label}.{identifier}.{tail}.oifits"


def calinfo(star, headers, xf, hor):
    """Calibrator summary for one target (script lines 1504-1535, CALINFO file), one row per
    calibrator in header order. IDL columns: sky distance (deg) between the medians of the
    target's and the calibrator's unflagged V2 (alt, az), UD diameter and error, reference
    (special calibrators: code and parameters). Added (not in IDL): time separation of the
    medians (h), the model, and each calibrator's typical weight in this target's transfer
    function: mean over the target's unflagged points of its fraction of the total weight
    (V2 and T3; from transfer_function's v2_share/t3_share)."""
    v2, t3 = xf["v2"], xf["t3"]

    def where(recs, name):
        return np.flatnonzero((recs["TARGET"] == name) & ~recs["FLAG"])

    def mean_share(recs, shares, cal):
        fr = [shares[i].get(cal, 0.0) for i in where(recs, star) if shares[i] is not None]
        return float(np.mean(fr)) if fr else np.nan

    it = where(v2, star)
    rows = []
    for h in headers:
        if h["calib"] != 1:
            continue
        ic = where(v2, h["source"])
        dist = dtime = np.nan
        if len(it) and len(ic):
            alt_t, az_t, _ = hor(v2["RA"][it], v2["DEC"][it], v2["MJD"][it])
            alt_c, az_c, _ = hor(v2["RA"][ic], v2["DEC"][ic], v2["MJD"][ic])
            a_t, z_t, a_c, z_c = (idl_median(x) for x in (alt_t, az_t, alt_c, az_c))
            d = np.pi / 180.0
            c = (np.sin(a_c * d) * np.sin(a_t * d)
                 + np.cos(a_c * d) * np.cos(a_t * d) * np.cos((z_c - z_t) * d))
            dist = float(np.degrees(np.arccos(np.clip(c, -1.0, 1.0))))
            dtime = float(abs(np.median(v2["MJD"][ic]) - np.median(v2["MJD"][it])) * 24.0)
        special = int(h.get("special", 0) or 0)
        rows.append({"CALIBRATOR": h["source"], "DIST_SKY": dist, "DIST_TIME": dtime,
                     "MODEL": "UD" if special == 0 else f"special {special}",
                     "UD": float(h["calsize"]) if special == 0 else np.nan,
                     "UD_ERR": float(h["calsizeerr"]) if special == 0 else np.nan,
                     "V2_WEIGHT": mean_share(v2, xf["v2_share"], h["source"]),
                     "T3_WEIGHT": mean_share(t3, xf["t3_share"], h["source"]),
                     "REFERENCE": str(h.get("reference", "") or "").strip()})
    return rows


CALINFO_UNITS = {"DIST_SKY": "deg", "DIST_TIME": "h", "UD": "mas", "UD_ERR": "mas"}


def calinfo_table(star, rows):
    """NS_MI_CALINFO binary table (custom OIFITS 2 extension) from calinfo() rows."""
    cols = ("CALIBRATOR", "DIST_SKY", "DIST_TIME", "MODEL", "UD", "UD_ERR", "V2_WEIGHT",
            "T3_WEIGHT", "REFERENCE")
    tab = Table(rows=[[r[c] for c in cols] for r in rows] or None, names=cols,
                dtype=[str, float, float, str, float, float, float, float, str])
    for c, u in CALINFO_UNITS.items():
        tab[c].unit = u
    tab.meta["TARGET"] = star
    tab.meta["COMMENT"] = "V2_WEIGHT, T3_WEIGHT: mean weight fraction at the target's points"
    return tab


def write_calinfo(path, star, rows):
    """CALINFO text file: IDL's columns (full names, not cut to 10 characters) plus time
    separation and typical V2/T3 weight (%)."""
    w = max([len("Calibrator")] + [len(r["CALIBRATOR"]) for r in rows])
    lines = [f"# Calibrators for {star}; weight = mean share of the transfer-function weight "
             "at the target's points",
             f"{'Calibrator':<{w}}  DIST_deg  DT_h  UD_mas     err_mas    V2wt%  T3wt%  "
             "Reference/model"]
    for r in rows:
        ud = (f"{r['UD']:9.5f}  {r['UD_ERR']:9.5f}" if r["MODEL"] == "UD"
              else f"{'':9}  {'':9}")
        ref = r["REFERENCE"] if r["MODEL"] == "UD" else f"{r['MODEL']} {r['REFERENCE']}"
        lines.append(f"{r['CALIBRATOR']:<{w}}  {r['DIST_SKY']:8.1f}  {r['DIST_TIME']:4.1f}  {ud}  "
                     f"{100 * r['V2_WEIGHT']:5.1f}  {100 * r['T3_WEIGHT']:5.1f}  {ref}")
    Path(path).write_text("\n".join(lines) + "\n")


CORR_MIN = 1e-4          # |correlation| below this is not stored
CORR_MAX_ENTRIES = 5_000_000   # ~80 MB of OI_CORR; larger matrices are not written


DIAM_QUANTITIES = (("OI_VIS2", "VIS2DATA", "VIS2ERR"), ("OI_T3", "T3AMP", "T3AMPERR"),
                   ("OI_VIS", "VISAMP", "VISAMPERR"))


def corr_table(tables, diam, corrname="DIAM"):
    """OIFITS 2 OI_CORR for the calibrator-diameter errors (not in IDL).

    One correlation matrix over every VIS2DATA, then T3AMP, then VISAMP value (row-major:
    row, channel; a table only where `diam` has components for it); CORRINDX_<col> gives
    each row's first index (1-based) and
    the data tables get CORRNAME. Covariance = sum over calibrators of s_c s_c^T, from the
    diameter components s_c (diam, see calibrate_split); correlation = covariance / (err_i
    err_j) with the tables' total errors. Entries with j > i and |corr| >= CORR_MIN only.
    Returns (OI_CORR table or None if too large, number of entries); adds the CORRINDX
    columns and CORRNAME to the data tables in place."""
    parts, sig, start = [], [], 1
    for ext, col, ecol in DIAM_QUANTITIES:
        tab = tables.get(ext)
        if tab is None or not len(tab) or ext not in diam:
            continue
        nrow, nw = np.shape(tab[col])
        tab[f"CORRINDX_{col}"] = (start + nw * np.arange(nrow)).astype(np.int32)
        tab.meta["CORRNAME"] = corrname
        s = np.array(diam[ext], float).reshape(nrow * nw, -1)
        err = np.asarray(tab[ecol], float).ravel()
        bad = ~np.isfinite(np.asarray(tab[col], float).ravel()) | ~np.isfinite(err) | (err <= 0)
        s[bad] = 0.0
        parts.append(s)
        sig.append(np.where(bad, 1.0, err))
        start += nrow * nw
    if not parts:
        return None, 0
    s = np.vstack(parts)
    sig = np.concatenate(sig)
    u = s / sig[:, None]                  # correlation = u u^T off the diagonal
    ndata = len(u)
    ii, jj, cc = [], [], []
    count = 0
    for a in range(0, ndata, 500):         # blocks of rows, upper triangle only
        blk = u[a:a + 500] @ u.T
        r, c = np.nonzero(np.abs(blk) >= CORR_MIN)
        m = c > r + a
        count += int(m.sum())
        if count > CORR_MAX_ENTRIES:
            return None, count
        ii.append(r[m] + a + 1)
        jj.append(c[m] + 1)
        cc.append(blk[r[m], c[m]])
    tab = Table([np.concatenate(ii).astype(np.int32), np.concatenate(jj).astype(np.int32),
                 np.concatenate(cc)], names=("IINDX", "JINDX", "CORR"))
    tab.meta.update({"OI_REVN": 1, "CORRNAME": corrname, "NDATA": ndata})
    return tab, count


def diamerr_table(tables, diam):
    """NS_MI_DIAMERR (custom, not in IDL): the calibrator-diameter error components, one
    row per (data table row, calibrator) with a non-zero component: EXTNAME, ROW (1-based
    row of that table), CALIBRATOR, SIGMA (per channel, same units as the data). The full
    covariance of the diameter errors is sum_c SIGMA_c SIGMA_c^T, so OI_CORR can be rebuilt
    from it even where it is too large to store."""
    rows = []
    for ext, _, _ in DIAM_QUANTITIES:
        if ext not in tables or not len(tables[ext]) or ext not in diam:
            continue
        d = np.asarray(diam[ext])
        for r in range(d.shape[0]):
            for c, cal in enumerate(diam["cals"]):
                if np.any(d[r, :, c] != 0):
                    rows.append((ext, r + 1, cal, d[r, :, c]))
    if not rows:
        return None
    tab = Table(rows=rows, names=("EXTNAME", "ROW", "CALIBRATOR", "SIGMA"))
    tab.meta["COMMENT"] = "diameter error components; covariance = sum over calibrators"
    return tab


def write_l2(path, header, tables, cards=()):
    """Write calibrated products as OIFITS 2 (TIME zeroed). OI_VIS: VISAMP and VISPHI
    calibrated on the default path, both raw on the legacy path;
    NS_MI_CALINFO (if given) lists the calibrators used, NS_MI_CLEANLOG (if given, even
    empty) the review decisions and flag totals, NS_MI_GDT (if given) the dispersion
    cleanup per record; `cards` (keyword, value, comment) go to the primary header."""
    header = header.copy()
    for key, value, comment in cards:
        header[key] = (value, comment)
    hdus = [fits.PrimaryHDU(header=header)]
    for name in ("OI_ARRAY", "OI_TARGET", "OI_WAVELENGTH", "OI_VIS", "OI_VIS2", "OI_T3",
                 "OI_CORR", "NS_MI_CALINFO", "NS_MI_DIAMERR", "NS_MI_CLEANLOG", "NS_MI_GDT"):
        if name not in tables or tables[name] is None:
            continue
        if len(tables[name]) == 0 and name != "NS_MI_CLEANLOG":   # CLEANLOG: header totals
            continue
        tab = tables[name].copy()
        if "TIME" in tab.colnames:
            tab["TIME"] = 0.0
        hdu = fits.BinTableHDU(tab, name=name)
        for k, v in tab.meta.items():
            if k not in hdu.header and k != "EXTNAME":
                hdu.header[k] = v
        hdus.append(hdu)
    fits.HDUList(hdus).writeto(path, overwrite=True)


def badflag_matches(v2, t3, badflag_paths):
    """Script lines 801-887 (section F), matching only: yield (path, extname, flat index)
    for every point flagged in a BADFLAG_L1 file that has a flat V2/T3 record with exactly
    the same MJD, EFF_WAVE and (u, v) [T3: u1, v1, u2, v2]. Unmatched points are skipped
    (IDL prints 'NO MATCH'). Used by apply_previous_badflags and the review-decision
    importer (gui.persist.import_badflags)."""
    from .merge import read_tables
    i2 = _match(v2, ("MJD", "EFF_WAVE", "UCOORD", "VCOORD"))
    i3 = _match(t3, ("MJD", "EFF_WAVE", "U1COORD", "V1COORD", "U2COORD", "V2COORD"))
    for path in badflag_paths:
        _, tab = read_tables(path)
        wave = np.asarray(tab["OI_WAVELENGTH"]["EFF_WAVE"], float)
        for ext, idx, cols in (("OI_VIS2", i2, ("UCOORD", "VCOORD")),
                               ("OI_T3", i3, ("U1COORD", "V1COORD", "U2COORD", "V2COORD"))):
            if ext not in tab:
                continue
            t = tab[ext]
            for r in range(len(t)):
                for w in np.flatnonzero(np.asarray(t["FLAG"][r])):
                    key = (t["MJD"][r], wave[w]) + tuple(t[c][r] for c in cols)
                    for k in idx.get(key, []):
                        yield path, ext, k


def apply_previous_badflags(v2, t3, badflag_paths):
    """Script lines 801-887 (section F): re-apply flags from earlier BADFLAG_L1 files.

    Every point flagged in a BADFLAG file is flagged in the flat V2/T3 records with exactly
    the same MJD, EFF_WAVE and (u, v) [T3: u1, v1, u2, v2] (badflag_matches); unmatched
    points are ignored. Returns the number of V2 and T3 points flagged."""
    n2 = n3 = 0
    for _, ext, k in badflag_matches(v2, t3, badflag_paths):
        if ext == "OI_VIS2":
            v2["FLAG"][k] = True
            n2 += 1
        else:
            t3["FLAG"][k] = True
            n3 += 1
    return n2, n3


_ASCII = {"λ": "lambda", "µ": "u", "μ": "u", "σ": "sigma", "–": "-", "—": "-", "±": "+-",
          "²": "2", "×": "x", "…": "..."}


def _fits_text(text, width):
    """FITS strings are ASCII: common symbols spelled out, others replaced by '?'."""
    s = "".join(_ASCII.get(ch, ch) for ch in str(text))
    return s.encode("ascii", "replace").decode()[:width]


CLEANLOG_COLUMNS = (("DATATYPE", "U4"), ("MJD", "f8"), ("STA_INDEX", ("i2", (3,))),
                    ("EFF_WAVE", "f8"), ("LAYER", "U8"), ("ACTION", "U12"), ("REASON", "U80"),
                    ("SCOPE", "U80"), ("UTC", "U24"), ("USER", "U32"), ("PARENT", "U80"))
CLEANLOG_TOTALS = {"NINPUT": "points flagged in the input (L1) files",
                   "NAUTOCL": "points flagged by automatic cleaning",
                   "NAUTONAN": "quantities invalidated by automatic cleaning",
                   "NAUTOPL": "points flagged by the transfer function (no calibrator)",
                   "NMANUAL": "manual decisions", "NLINKED": "linked decisions (from V2)",
                   "NKEEPIN": "KEEP decisions overriding input flags"}


def cleanlog_table(star, rows, totals):
    """NS_MI_CLEANLOG (custom, not in IDL; docs/gui_plan.md §5.5): one row per review
    decision affecting this star (gui.replay.cleanlog_rows: DATATYPE, MJD, STA_INDEX padded
    with 0 for baselines, EFF_WAVE, LAYER, ACTION, REASON, SCOPE, UTC, USER, PARENT) and
    header totals per layer (CLEANLOG_TOTALS). Written even without decisions, so every
    default-path product records its automatic flag counts."""
    names = [c for c, _ in CLEANLOG_COLUMNS]
    tab = Table(names=names, dtype=[t for _, t in CLEANLOG_COLUMNS])
    for r in rows:
        tab.add_row([_fits_text(r[c], int(t[1:])) if isinstance(t, str) and t.startswith("U")
                     else r[c] for c, t in CLEANLOG_COLUMNS])
    tab["MJD"].unit = "day"
    tab["EFF_WAVE"].unit = "m"
    tab.meta["TARGET"] = star
    for k in CLEANLOG_TOTALS:
        tab.meta[k] = int(totals.get(k, 0))
    return tab
