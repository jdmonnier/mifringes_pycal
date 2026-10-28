"""Covariance of calibrated data from NS_MI_DIAMERR (not in IDL).

The calibrator-diameter errors make the data covariance low-rank plus diagonal:
    C = D + S S^T,
D = random variances (the error columns squared minus the diameter part), S = one column
per calibrator, the diameter error components stored in NS_MI_DIAMERR. Data order: every
VIS2DATA value (row, then channel), then every T3AMP value -- the order OI_CORR uses
(calibrate.corr_table). This module reads that form back, builds the full matrix for small
files, computes chi^2 with the full covariance in O(N k^2) (Woodbury identity), and expands
it into OI_CORR.
"""
import numpy as np

from .merge import read_tables

QUANTITIES = (("OI_VIS2", "VIS2DATA", "VIS2ERR"), ("OI_T3", "T3AMP", "T3AMPERR"),
              ("OI_VIS", "VISAMP", "VISAMPERR"))     # OI_VIS only where NS_MI_DIAMERR has it


def lowrank(tables):
    """Low-rank covariance of a calibrated product (path or dict of tables).

    Returns dict: value, err (total), good (finite and unflagged), d (random variances),
    s (N x k diameter components), cals (k names), index (list of (ext, row, channel)).
    Without NS_MI_DIAMERR (legacy files) s has no columns and d = err^2."""
    if not isinstance(tables, dict):
        tables = read_tables(tables, custom=True)[1]
    tab = tables.get("NS_MI_DIAMERR")
    cals = sorted(set(str(c).strip() for c in tab["CALIBRATOR"])) if tab is not None else []
    col_of = {c: i for i, c in enumerate(cals)}
    vals, errs, good, blocks, index = [], [], [], [], []
    has_vis = tab is not None and bool(np.any(np.char.strip(np.asarray(tab["EXTNAME"], str)) == "OI_VIS"))
    for ext, col, ecol in QUANTITIES:
        t = tables.get(ext)
        if t is None or not len(t) or (ext == "OI_VIS" and not has_vis):
            continue
        v = np.asarray(t[col], float)
        e = np.asarray(t[ecol], float)
        nrow, nw = v.shape
        s = np.zeros((nrow, nw, len(cals)))
        if tab is not None:
            for r in tab[np.char.strip(np.asarray(tab["EXTNAME"], str)) == ext]:
                s[int(r["ROW"]) - 1, :, col_of[str(r["CALIBRATOR"]).strip()]] = r["SIGMA"]
        ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
        if "FLAG" in t.colnames:
            ok &= ~np.asarray(t["FLAG"], bool)
        vals.append(v.ravel())
        errs.append(e.ravel())
        good.append(ok.ravel())
        blocks.append(s.reshape(nrow * nw, len(cals)))
        index += [(ext, r, w) for r in range(nrow) for w in range(nw)]
    s = np.vstack(blocks)
    err = np.concatenate(errs)
    good = np.concatenate(good)
    s[~good] = 0.0
    # random variance; floored at 1e-6 of the total against round-off of stored errors
    d = np.where(good, np.maximum(err ** 2 - np.sum(s ** 2, axis=1), 1e-6 * err ** 2), np.nan)
    return {"value": np.concatenate(vals), "err": err, "good": good, "d": d, "s": s,
            "cals": cals, "index": index}


def full_covariance(lr):
    """Dense covariance D + S S^T over the good data (N x N; for small files only)."""
    g = lr["good"]
    s = lr["s"][g]
    return np.diag(lr["d"][g]) + s @ s.T


def chi2(lr, model):
    """chi^2 = r^T C^-1 r for model values in the same order as lr["value"] (bad data
    ignored), via Woodbury: C^-1 = D^-1 - D^-1 S (I + S^T D^-1 S)^-1 S^T D^-1."""
    g = lr["good"]
    r = (lr["value"] - np.asarray(model, float))[g]
    dinv = 1.0 / lr["d"][g]
    s = lr["s"][g]
    a = s.T @ (dinv * r)
    m = np.eye(s.shape[1]) + s.T @ (dinv[:, None] * s)
    return float(r @ (dinv * r) - a @ np.linalg.solve(m, a))


def oi_corr(tables, corrname="DIAM"):
    """Expand NS_MI_DIAMERR into an OIFITS 2 OI_CORR table (see calibrate.corr_table),
    adding CORRINDX_* columns and CORRNAME to the data tables. Returns (table or None if
    over calibrate.CORR_MAX_ENTRIES, number of entries)."""
    from .calibrate import corr_table
    lr = lowrank(tables)
    diam, start = {}, 0
    for ext, col, _ in QUANTITIES:
        t = tables.get(ext)
        if t is None or not len(t):
            continue
        nrow, nw = np.shape(t[col])
        diam[ext] = lr["s"][start:start + nrow * nw].reshape(nrow, nw, -1)
        start += nrow * nw
    return corr_table(tables, diam, corrname)
