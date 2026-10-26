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
from .transfer import complex_avg, mod360, smartgroups, wtd_mean

F32 = np.float32


def _last_of_runs(x):
    """IDL UNIQ on an unsorted array: index of the last element of each run of equals."""
    x = np.asarray(x)
    if len(x) == 0:
        return np.array([], int)
    return np.flatnonzero(np.append(x[1:] != x[:-1], True))


def block_groups(v2, t3, headers, avg_time):
    """MIRCX/DRS/mircx_blockavg.pro lines 1-125: averaging group per flat V2/T3 record.

    For each target, baseline/triangle: the distinct times of its good records are grouped
    (smartgroups, durations INT_TIME) into blocks no longer than avg_time minutes; all
    records at those times get the group number (-1 for the rest)."""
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
    return out["v2"], out["t3"]


def _match(recs, keys):
    """Index lists of flat records by an exact-match key tuple."""
    cols = [np.asarray(recs[k]) for k in keys]
    table = {}
    for i, key in enumerate(zip(*cols)):
        table.setdefault(key, []).append(i)
    return table


def calibrate_split(tables, v2, v2x, t3, t3x):
    """Script lines 1107-1265: calibrate one target's OI_VIS2/OI_T3 rows point by point.

    Each row is matched to the flat records by (UCOORD, VCOORD, MJD) [T3: U1, V1, U2, V2,
    MJD] and each channel by EFF_WAVE. Flagged points, or points whose error is 0 (no
    calibrator / leave-one-out impossible), become NaN and flagged; rows with every
    channel bad are dropped. OI_VIS is kept uncalibrated. Returns new OI_VIS2, OI_T3.
    """
    wave = np.asarray(tables["OI_WAVELENGTH"]["EFF_WAVE"])
    out = {}
    e = tables["OI_VIS2"].copy()
    idx = _match(v2, ("UCOORD", "VCOORD", "MJD"))
    keep = np.ones(len(e), bool)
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
        keep[r] = not e["FLAG"][r].all()
    out["OI_VIS2"] = e[keep]
    f = tables["OI_T3"].copy()
    idx = _match(t3, ("U1COORD", "V1COORD", "U2COORD", "V2COORD", "MJD"))
    keep = np.ones(len(f), bool)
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
                f["T3PHI"][r, w] = mod360(t3["T3PHI"][k] - t3x["T3PHI"][k])
                f["T3PHIERR"][r, w] = np.sqrt(t3["T3PHIERR"][k] ** 2 + t3x["T3PHIERR"][k] ** 2)
        keep[r] = not f["FLAG"][r].all()
    out["OI_T3"] = f[keep]
    return out


def _group_geometry(row, recs, members, coords):
    for c in coords:
        row[c] = np.mean(np.asarray(recs[c])[members])
    t = np.asarray(recs["TIME"], float)[members]
    it = np.asarray(recs["INT_TIME"], float)[members]
    row["MJD"] = np.mean(np.asarray(recs["MJD"])[members])
    row["INT_TIME"] = np.nanmax(t + it / 2.0) - np.nanmin(t - it / 2.0)
    return np.mean(t)


def average(split, wave, v2, v2x, t3, t3x, v2_groups, t3_groups, rng, legacy=True):
    """Script lines 1271-1500: average the calibrated SPLIT rows within block groups.

    V2: error-weighted mean of V2/xfer (errors floored at their median if >2 points,
    inflated by sqrt(chi2) if chi2 > 1.25), plus the mean fractional transfer-function
    error in quadrature (not averaged down). T3: complex average (mircx_complex_avg) plus
    mean transfer-function errors. One row per group (later rows of a group come out
    empty and are dropped). Legacy: T3 rows matched ignoring MJD (IDL 't3.mjd eq t3.mjd').
    Returns new OI_VIS2, OI_T3 and the mean TIME of each kept row.
    """
    out, times = {}, {}
    e = split["OI_VIS2"].copy()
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
            used[sel] = True
        keep[r] = not e["FLAG"][r].all()
    out["OI_VIS2"], times["OI_VIS2"] = e[keep], tmean[keep]

    f = split["OI_T3"].copy()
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
            f["T3PHIERR"][r, w] = np.sqrt(pe_ ** 2 + np.mean(t3x["T3PHIERR"][sel]) ** 2)
            used[sel] = True
        keep[r] = not f["FLAG"][r].all()
    out["OI_T3"], times["OI_T3"] = f[keep], tmean[keep]
    return out, times


def l2_name(prefix, date_tag, star, label, identifier, kind, avg_time=None):
    """Script lines 1083-1100: '<prefix><date>.<star_>.<label>.<id>.SPLIT.oifits' or
    '...<id>.AVG<n>m.oifits'."""
    star1 = star.replace(" ", "_")
    tail = "SPLIT" if kind == "SPLIT" else "AVG%dm" % int(avg_time)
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


def write_l2(path, header, tables):
    """Write calibrated products as OIFITS 2 (TIME zeroed). OI_VIS is uncalibrated;
    NS_MI_CALINFO (if given) lists the calibrators used."""
    hdus = [fits.PrimaryHDU(header=header)]
    for name in ("OI_ARRAY", "OI_TARGET", "OI_WAVELENGTH", "OI_VIS", "OI_VIS2", "OI_T3",
                 "NS_MI_CALINFO"):
        if name not in tables or tables[name] is None or len(tables[name]) == 0:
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


def apply_previous_badflags(v2, t3, badflag_paths):
    """Script lines 801-887 (section F): re-apply flags from earlier BADFLAG_L1 files.

    Every point flagged in a BADFLAG file is flagged in the flat V2/T3 records with exactly
    the same MJD, EFF_WAVE and (u, v) [T3: u1, v1, u2, v2]; unmatched points are ignored
    (IDL prints 'NO MATCH'). Returns the number of V2 and T3 points flagged."""
    from .merge import read_tables
    n2 = n3 = 0
    i2 = _match(v2, ("MJD", "EFF_WAVE", "UCOORD", "VCOORD"))
    i3 = _match(t3, ("MJD", "EFF_WAVE", "U1COORD", "V1COORD", "U2COORD", "V2COORD"))
    for path in badflag_paths:
        _, tab = read_tables(path)
        wave = np.asarray(tab["OI_WAVELENGTH"]["EFF_WAVE"], float)
        for ext, idx, cols, recs in (("OI_VIS2", i2, ("UCOORD", "VCOORD"), v2),
                                     ("OI_T3", i3, ("U1COORD", "V1COORD", "U2COORD", "V2COORD"), t3)):
            if ext not in tab:
                continue
            t = tab[ext]
            for r in range(len(t)):
                for w in np.flatnonzero(np.asarray(t["FLAG"][r])):
                    key = (t["MJD"][r], wave[w]) + tuple(t[c][r] for c in cols)
                    for k in idx.get(key, []):
                        recs["FLAG"][k] = True
                        if ext == "OI_VIS2":
                            n2 += 1
                        else:
                            n3 += 1
    return n2, n3
