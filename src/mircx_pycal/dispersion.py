"""Differential-phase (VISPHI) dispersion model: group delay, air dispersion, fibre
polynomial and offset per record (docs/gui_plan.md section 8.6; docs/methods.md section 10).

Not in IDL: mircx_cal.script skips mircx_cvis_transferfunction (line 909, `goto,
skipcvis`); the intent is JDM's comment there ("remove shape of dphase using model from
cals; keep the group-delay offsets but remove the 2nd-order term"). Prior art ported:
~/IDLstuff/MYSTIC_MIRCx/2024May03_STS_Tests.script lines 48-70 with
mpfit_dphase_wavenumber.pro (polynomial in wavenumber fitted on angle differences) and
~/IDLstuff/MIRC/mirc_dispersion_test.script lines 44-55 (air phase (z0 - n(k) z1) k from
the Colavita table, i.e. airindex.py).

Model of one OI_VIS record r (baseline (i, j), stations' fibres, differential air path
dL_r in metres) at channel k of wavenumber sigma_k (um^-1), x_k = sigma_k - sigma_0, in
degrees:

    phi_rk = s (dL_r + L0_{j(r)} - L0_{i(r)}) D_k + s dL_r Q V_k
             + sum_j (f_{j,j(r)} - f_{j,i(r)}) F_jk + a_r + b_r x_k

    with dL_r = dL_lab + dL_atm: the delay-line air (cart_factor x the cart difference)
    plus the atmospheric air (h_i - h_j) / sin(alt), h the station heights (metres, the z
    of STAXYZ) and alt the star's altitude. The light to the lower telescope crosses a
    deeper column of ground air; the delay lines compensate that extra optical path with
    laboratory air, and both airs disperse alike (same P, T, Q assumed). Found on
    2023Jul26 (2026-10-27): without it the fitted fixed air paths changed by up to 9 m
    between a star at 35 deg altitude and the stars near the zenith, by exactly
    -h_tel x delta(sec z) for every telescope. Internal-source rows have dL = 0.

D_k, V_k: the curvature of the air phase 2 pi sigma N(sigma) L per metre, dry part at
(P, T) and water-vapour part per g m^-3 (airindex.py), after removing their value and
slope on the channel grid; s the instrument's phase sign; L0_tel: a fixed air path per
telescope (metres, one reference) between the sky beam and the internal source's beam,
fitted on the calibrators when the fibre term comes from the STS (2023Jul26: -3 to
0 m once the atmospheric term is in; its water-vapour part is neglected); F_jk: x^j (j = 2, 3) likewise orthogonalised
to {1, x}, so the fibre polynomial of a telescope's beam, f_{j,tel}, carries no delay or
offset (one telescope is the reference, f = 0); a_r, b_r: offset and residual group
delay of the record (tau_r = b_r / 360 um). Everything is linear in the parameters; the
fit is a Gauss-Newton on angle differences (as mpfit_dphase_wavenumber), weights
1 / VISPHIERR^2, with the per-record (a_r, b_r) eliminated analytically.

Order of operations (JDM, 2026-10-26): the law (Q, fibre) is tuned on the calibrators
and the internal source, applied to every star with its own dL, and only then the
per-record linear cleanup (b_r, a_r; or a_r alone for stars exempt from the delay
cleanup). A target never gets a free curvature term. Every removed quantity is returned
so the raw phases can be rebuilt (NS_MI_GDT per record, the law once per night).
"""
import numpy as np

from . import airindex
from .log import get_logger
from .transfer import angle_diff, mod360

log = get_logger(__name__)

VERSION = "pycal-dispersion-2"    # 2: atmospheric height term in dL
FIBRE_ORDERS = (2, 3)       # x^j terms; order j needs j + 1 channels (fewer channels: fewer orders)
MIN_CHANNELS = 3            # a record needs this many valid phases to carry curvature
ERR_FLOOR_DEG = 0.2         # phase errors below this are not believed
MAX_ITER = 12
ROBUST_K = 2.0              # law fit: a record's weight falls as (K s / rms)^2 beyond K x the median rms
ROBUST_CUT = 6.0            # ... and is 0 beyond this x the median rms (left out of the law)
ROBUST_ITER = 4


# --- record structure -----------------------------------------------------------------
def rows_of(vis, wave_um):
    """Group flat VIS records (flatten.py columns) into OI_VIS rows x channels.

    Returns a dict: index (nrow, nw) flat indices (-1 where a channel is missing), target,
    mjd, sta (nrow, 2), ph / err (nrow, nw; NaN where invalid), valid (nrow, nw), x (nw)
    wavenumber minus its mean (um^-1), wave_um (nw), sigma0.
    """
    target = np.asarray(vis["TARGET"]).astype(str)
    mjd = np.asarray(vis["MJD"], float)
    sta = np.vstack(vis["STA_INDEX"]).astype(int)
    wid = np.asarray(vis["WAVE_ID"], int)
    nw = len(wave_um)
    keys = np.rec.fromarrays([target, mjd, sta[:, 0], sta[:, 1]], names="t,m,a,b")
    ukeys, inv = np.unique(keys, return_inverse=True)
    nrow = len(ukeys)
    index = np.full((nrow, nw), -1)
    index[inv, wid] = np.arange(len(target))
    have = index >= 0
    safe = np.where(have, index, 0)
    ph = np.where(have, np.asarray(vis["VISPHI"], float)[safe], np.nan)
    err = np.where(have, np.asarray(vis["VISPHIERR"], float)[safe], np.nan)
    flag = np.where(have, np.asarray(vis["FLAG"], bool)[safe], True)
    if "FLAG_IN" in vis:
        flag = np.where(have, np.asarray(vis["FLAG_IN"], bool)[safe], True)
    valid = have & ~flag & np.isfinite(ph) & np.isfinite(err) & (err > 0)
    ph, err = np.where(valid, ph, np.nan), np.where(valid, err, np.nan)
    sigma = 1.0 / np.asarray(wave_um, float)
    sigma0 = float(sigma.mean())
    out = {"index": index, "target": ukeys["t"], "mjd": ukeys["m"],
           "sta": np.stack([ukeys["a"], ukeys["b"]], axis=1), "ph": ph, "err": err,
           "valid": valid, "x": sigma - sigma0, "wave_um": np.asarray(wave_um, float),
           "sigma0": sigma0}
    first = index[np.arange(nrow), np.argmax(have, axis=1)]     # one input point per row
    for c in ("RA", "DEC"):
        if c in vis:
            out[c.lower()] = np.asarray(vis[c], float)[first]
    return out


def airpaths(rows, airpath_tables, prof, internal=()):
    """Differential air path (metres) per row: cart_factor x (cart of station 2 - cart of
    station 1), carts interpolated in time between the star's file snapshots
    (NS_MI_AIRPATH; IDL line 547 took the nearest file). Internal sources and unknown
    instruments get 0."""
    nrow = len(rows["mjd"])
    out = np.zeros(nrow)
    if prof["airpath"] != "carts":
        return out
    for star in np.unique(rows["target"]):
        sel = np.flatnonzero(rows["target"] == star)
        if star in internal and prof["internal_airpath_zero"]:
            continue
        tab = airpath_tables.get(star)
        if tab is None or len(tab) == 0:
            continue
        tmjd, tsta, tcart = (np.asarray(tab[c], float) for c in ("MJD", "STA_INDEX", "CART_POS"))
        cart = np.zeros((len(sel), 2))
        for j in range(2):
            for s in np.unique(rows["sta"][sel, j]):
                pick = tsta == s
                rs = sel[rows["sta"][sel, j] == s]
                if pick.any():
                    order = np.argsort(tmjd[pick])
                    cart[np.isin(sel, rs), j] = np.interp(rows["mjd"][rs], tmjd[pick][order],
                                                          tcart[pick][order])
        out[sel] = prof["cart_factor"] * (cart[:, 1] - cart[:, 0])
    return out


def atmospheric_paths(rows, heights, hor, prof, internal=()):
    """Differential atmospheric air path (metres) per row, air of station 2 minus air of
    station 1: (h_1 - h_2) / sin(alt), h the station heights (metres) and alt the star's
    altitude from hor(ra, dec, mjd) -> (alt, az, ha). Only for profiles whose
    'atmosphere' is 'height'; internal sources, rows without coordinates and unknown
    stations get 0. The sign follows airpaths (the lower telescope's light crosses more
    ground air, as the longer cart crosses more laboratory air)."""
    nrow = len(rows["mjd"])
    out = np.zeros(nrow)
    if prof.get("atmosphere") != "height" or not heights or hor is None or "ra" not in rows:
        return out
    sky = ~np.isin(rows["target"], list(internal)) & np.isfinite(rows["ra"]) & np.isfinite(rows["dec"])
    if not sky.any():
        return out
    key = np.column_stack([rows["ra"], rows["dec"], rows["mjd"]])[sky]
    _, first, inv = np.unique(np.ascontiguousarray(key).view("S24").ravel(), return_index=True,
                              return_inverse=True)
    alt, _, _ = hor(key[first, 0], key[first, 1], key[first, 2])
    alt = np.asarray(alt, float)[np.asarray(inv).ravel()]
    h = np.array([[heights.get(int(s), np.nan) for s in pair] for pair in rows["sta"][sky]])
    with np.errstate(divide="ignore", invalid="ignore"):
        d = (h[:, 0] - h[:, 1]) / np.sin(np.radians(alt))
    out[sky] = np.where(np.isfinite(d) & (alt > 0), d, 0.0)
    return out


# --- model columns --------------------------------------------------------------------
def _projector(x, valid_all=None):
    """P = I - X (X^T X)^-1 X^T on the channel grid, X = [1, x]: removes value and slope."""
    X = np.stack([np.ones_like(x), x], axis=1)
    return np.eye(len(x)) - X @ np.linalg.solve(X.T @ X, X.T)


def air_columns(wave_um, x, pressure_mbar, temp_k):
    """D_k (deg per metre of air, dry at P, T) and V_k (deg per metre per g m^-3), the
    curvature parts of 2 pi sigma N L on the channel grid."""
    P = _projector(x)
    sigma = 1e6 / np.asarray(wave_um, float)                        # m^-1
    dry = np.degrees(2 * np.pi * sigma * airindex.dry_term(wave_um, pressure_mbar, temp_k))
    vap = np.degrees(2 * np.pi * sigma * airindex.vapour_term(wave_um, 1.0))
    return P @ dry, P @ vap


def fibre_orders(nw, orders=FIBRE_ORDERS):
    """The polynomial orders the channel count can carry (j <= nw - 1)."""
    return tuple(j for j in orders if j <= nw - 1)


def fibre_basis(x, orders=FIBRE_ORDERS):
    """F_jk: x^j orthogonalised to {1, x} (nw, len(orders))."""
    P = _projector(x)
    return np.stack([P @ x ** j for j in orders], axis=1)


def _global_design(rows, dl, dry, vap, basis, tels, orders=FIBRE_ORDERS, phase_sign=1.0):
    """A (nrow, nw, ntheta): column 0 = s dL V_k (Q); then per telescope but the first
    (reference) and per order the signed fibre basis (f<j>_<tel>); then per telescope but
    the first the signed dry curvature (L0_<tel>, metres of fixed air path). Also the
    fixed part m0 = s dL D_k, s the instrument's phase sign. Internal-source rows get no
    L0 column (their air paths are equal by construction)."""
    nrow, nw = rows["ph"].shape
    ref, free_tels = tels[0], tels[1:]
    nf = basis.shape[1]
    ncol = 1 + len(free_tels) * (nf + 1)
    A = np.zeros((nrow, nw, ncol))
    A[:, :, 0] = phase_sign * dl[:, None] * vap[None, :]
    sign = np.zeros((nrow, len(free_tels)))
    for t, tel in enumerate(free_tels):
        sign[:, t] = (rows["sta"][:, 1] == tel).astype(float) - (rows["sta"][:, 0] == tel)
    sky = (~rows.get("internal", np.zeros(nrow, bool))).astype(float)
    for t in range(len(free_tels)):
        for j in range(nf):
            A[:, :, 1 + t * nf + j] = sign[:, t, None] * basis[None, :, j]
        A[:, :, 1 + len(free_tels) * nf + t] = phase_sign * (sign[:, t] * sky)[:, None] * dry[None, :]
    names = (["Q"] + [f"f{j}_{tel}" for tel in free_tels for j in orders]
             + [f"L0_{tel}" for tel in free_tels])
    return A, phase_sign * dl[:, None] * dry[None, :], names


# --- the fit -------------------------------------------------------------------------
def _init_linear(ph, valid, x, fit_slope):
    """Offset and slope per row from the unwrapped valid phases (in sigma order); `ph`
    should already have the known model part removed."""
    nrow = ph.shape[0]
    a, b = np.zeros(nrow), np.zeros(nrow)
    order = np.argsort(x)
    for r in range(nrow):
        k = order[valid[r][order]]
        if len(k) == 0:
            continue
        p = np.degrees(np.unwrap(np.radians(ph[r, k])))
        if fit_slope and len(k) >= 2:
            c = np.polyfit(x[k], p, 1)
            a[r], b[r] = c[1], c[0]
        else:
            a[r] = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(ph[r, k])))))
    return a, b


def circular_fit(ph, w, x, A=None, m0=None, free=None, fit_slope=True, max_iter=MAX_ITER):
    """Weighted least squares of phases on global columns plus a per-row offset and slope,
    on angle differences (Gauss-Newton; the model is linear, the data circular).

    ph, w: (nrow, nw) phases (deg) and weights (0 where invalid); x: (nw,) wavenumber
    offsets; A: (nrow, nw, nt) global columns or None; m0: (nrow, nw) fixed model part;
    free: bool (nt,) parameters to fit (others stay 0); fit_slope: fit b_r (else b = 0).
    Returns dict: theta, cov (free parameters; NaN elsewhere), a, b, a_err, b_err, resid
    (nrow, nw, deg, 0 where invalid), chi2 (per row), ndof (per row), leverage (nt,).
    """
    nrow, nw = ph.shape
    nt = 0 if A is None else A.shape[2]
    A = np.zeros((nrow, nw, 0)) if A is None else A
    m0 = np.zeros((nrow, nw)) if m0 is None else m0
    free = np.ones(nt, bool) if free is None else np.asarray(free, bool).copy()
    valid = w > 0
    a, b = _init_linear(np.where(valid, angle_diff(ph, m0), 0.0), valid, x, fit_slope)
    theta = np.zeros(nt)
    B = np.stack([np.ones(nw), x], axis=1) if fit_slope else np.ones((nw, 1))
    nb = B.shape[1]
    # per-row nuisance normal matrices and their inverses
    G = np.einsum("rk,ki,kj->rij", w, B, B)
    ok_row = (valid.sum(axis=1) >= nb) & (np.linalg.det(G) > 1e-12 * np.maximum(w.sum(axis=1), 1) ** nb)
    Ginv = np.zeros_like(G)
    Ginv[ok_row] = np.linalg.inv(G[ok_row])
    # leverage of each global column after projecting out the nuisance
    BtWA = np.einsum("ki,rk,rkt->rit", B, w, A)
    Ap = A - np.einsum("ki,rij,rjt->rkt", B, Ginv, BtWA)
    leverage = np.einsum("rk,rkt,rkt->t", w, Ap, Ap)
    free &= leverage > 0.0          # a column nothing constrains (e.g. Q without air paths)
    N = np.einsum("rkt,rk,rku->tu", Ap, w, Ap)[np.ix_(free, free)]
    if free.any():      # columns of very different sizes (Q, x^2, x^3): solve on the scaled system
        D = 1.0 / np.sqrt(np.maximum(np.diag(N), 1e-300))
        Ninv = D[:, None] * np.linalg.pinv(D[:, None] * N * D[None, :], rcond=1e-12) * D[None, :]
    else:
        Ninv = N
    cov = np.full((nt, nt), np.nan)
    for it in range(max_iter):
        model = m0 + np.einsum("rkt,t->rk", A, theta) + a[:, None]
        if fit_slope:
            model = model + b[:, None] * x[None, :]
        rho = np.where(valid, angle_diff(ph, model), 0.0)
        BtWr = np.einsum("ki,rk,rk->ri", B, w, rho)
        rp = rho - np.einsum("ki,rij,rj->rk", B, Ginv, BtWr)
        dtheta = np.zeros(nt)
        if free.any():
            rhs = np.einsum("rkt,rk,rk->t", Ap, w, rp)[free]
            dtheta[free] = Ninv @ rhs
        dab = np.einsum("rij,rj->ri", Ginv, BtWr - np.einsum("ki,rk,rkt,t->ri", B, w, A, dtheta))
        theta = theta + dtheta
        a = a + dab[:, 0]
        if fit_slope:
            b = b + dab[:, 1]
        step = max(np.abs(dtheta).max() if nt else 0.0, np.abs(dab).max() if nrow else 0.0)
        if step < 1e-6:
            break
    model = m0 + np.einsum("rkt,t->rk", A, theta) + a[:, None]
    if fit_slope:
        model = model + b[:, None] * x[None, :]
    rho = np.where(valid, angle_diff(ph, model), 0.0)
    chi2 = np.sum(w * rho ** 2, axis=1)
    ndof = np.maximum(valid.sum(axis=1) - nb, 0)
    red = chi2.sum() / max(ndof.sum() - free.sum(), 1)
    if free.any():
        cov[np.ix_(free, free)] = Ninv * max(red, 1.0)
    ab_var = np.einsum("rii->ri", Ginv) * np.maximum(chi2 / np.maximum(ndof, 1), 1.0)[:, None]
    a_err = np.sqrt(ab_var[:, 0])
    b_err = np.sqrt(ab_var[:, 1]) if fit_slope else np.zeros(nrow)
    a_err[~ok_row], b_err[~ok_row] = np.nan, np.nan
    return {"theta": theta, "cov": cov, "free": free, "a": a, "b": b, "a_err": a_err,
            "b_err": b_err, "resid": rho, "chi2": chi2, "ndof": ndof, "ok": ok_row,
            "leverage": leverage, "red_chi2": red, "iterations": it + 1}


def _weights(rows, sel):
    err = np.maximum(rows["err"][sel], ERR_FLOOR_DEG)
    return np.where(rows["valid"][sel], 1.0 / err ** 2, 0.0)


def fit_law(rows, sel, A, m0, fit_q, fit_fibre, theta0=None, names=None, fit_l0=False):
    """The law on the rows `sel`: Q (column 0), the fibre coefficients (f*), the fixed
    air paths per telescope (L0_*), each fitted or fixed at theta0. Robust: after each
    fit a record's weights are scaled by min(1, (K s / rms_r)^2), s the median residual
    rms over records and rms_r the record's own (0 beyond ROBUST_CUT s), and the fit is
    repeated (ROBUST_ITER times), so records whose phases carry structure the model does
    not describe (poor fringe tracking) do not pull the law. Returns the circular_fit
    result plus 'used' (rows with non-zero weight) and 'scale' (per row of `sel`)."""
    nt = A.shape[2]
    theta0 = np.zeros(nt) if theta0 is None else np.asarray(theta0, float)
    names = names or ["Q"] + ["f"] * (nt - 1)
    free = np.zeros(nt, bool)
    free[0] = fit_q
    free[1:] = [(fit_fibre if n.startswith("f") else fit_l0) for n in names[1:]]
    x = rows["x"]
    sel = np.asarray(sel)
    w0 = _weights(rows, sel)
    fixed = m0[sel] + np.einsum("rkt,t->rk", A[sel], np.where(free, 0.0, theta0))
    scale = np.ones(len(sel))
    for _ in range(ROBUST_ITER + 1):
        res = circular_fit(rows["ph"][sel], w0 * scale[:, None], x, A[sel], fixed, free=free)
        nval = np.maximum((w0 > 0).sum(axis=1), 1)
        rms = np.sqrt(np.sum(res["resid"] ** 2 * (w0 > 0), axis=1) / nval)
        ok = res["ok"] & (nval >= MIN_CHANNELS)
        s = float(np.median(rms[ok])) if ok.any() else 1.0
        new = np.where(ok, np.minimum(1.0, (ROBUST_K * s / np.maximum(rms, 1e-9)) ** 2), 0.0)
        new[rms > ROBUST_CUT * s] = 0.0
        if np.allclose(new, scale, atol=1e-3):
            break
        scale = new
    res["theta"] = np.where(free, res["theta"], theta0)
    res["used"] = sel[scale > 0]
    res["scale"] = scale
    res["median_rms"] = s
    return res


# --- the night ------------------------------------------------------------------------
def calibrate_phases(vis, wave_um, headers, airpath_tables, prof, internal=(),
                     pressure_mbar=None, temp_k=None, fibre_source="auto",
                     no_gd_cleanup=(), heights=None, hor=None):
    """Fit the dispersion law on the night's calibrators (and internal source) and remove
    it, with the per-record group delay and offset, from every VIS record.

    vis: flat VIS records (dict of arrays, flatten.py columns); wave_um: channel
    wavelengths (um); headers: transfer-function headers (source, calib, target);
    airpath_tables: {star: NS_MI_AIRPATH table}; prof: instruments.profile; internal:
    names of internal-source stars; pressure_mbar, temp_k: the night's laboratory air
    (profile defaults when None); fibre_source: 'auto' (internal source when its records
    cover the telescopes, else the calibrators), 'sts', 'cals' or 'none'; no_gd_cleanup:
    stars whose records keep their slope (offset removed only); heights: station heights
    (metres) by STA_INDEX and hor(ra, dec, mjd) -> (alt, az, ha) for the atmospheric air
    term (atmospheric_paths; none without them).

    Returns a dict: visphi (flat array, corrected, NaN where the input was invalid),
    visphierr (the input errors, inflated on calibrator records whose cleanup chi2 > 1),
    rows (rows_of + airpath), law, records (per-row table columns), diag (for the PDF).
    """
    P = prof["lab_pressure_mbar"] if pressure_mbar is None else float(pressure_mbar)
    T = prof["lab_temp_k"] if temp_k is None else float(temp_k)
    rows = rows_of(vis, wave_um)
    rows["internal"] = np.isin(rows["target"], list(internal))
    rows["airpath"] = airpaths(rows, airpath_tables, prof, internal)
    rows["airpath_atm"] = atmospheric_paths(rows, heights or {}, hor, prof, internal)
    dl, x = rows["airpath"] + rows["airpath_atm"], rows["x"]
    tels = sorted(set(rows["sta"].ravel().tolist()))
    dry, vap = air_columns(rows["wave_um"], x, P, T)
    orders = fibre_orders(len(x))
    basis = fibre_basis(x, orders)
    A, m0, names = _global_design(rows, dl, dry, vap, basis, tels, orders, prof.get("phase_sign", 1.0))
    nt = A.shape[2]
    cals = {h["source"] for h in headers if h["calib"] == 1}
    enough = rows["valid"].sum(axis=1) >= MIN_CHANNELS
    sel_cal = np.flatnonzero(np.isin(rows["target"], list(cals)) & enough)
    sel_sts = np.flatnonzero(np.isin(rows["target"], list(internal)) & enough)
    law = {"version": VERSION, "pressure_mbar": P, "temp_k": T, "sigma0": rows["sigma0"],
           "phase_sign": prof.get("phase_sign", 1.0),
           "q_gm3": prof["default_q_gm3"], "q_err": np.nan, "tels": tels, "names": names,
           "fibre_source": "NONE", "n_cal_rows": int(len(sel_cal)), "n_sts_rows": int(len(sel_sts)),
           "fibre_orders": orders, "theta": np.zeros(nt), "cov": np.full((nt, nt), np.nan),
           "atmosphere": "HEIGHT" if np.any(rows["airpath_atm"] != 0) else "NONE",
           "heights": dict(heights or {})}
    use_sts = (fibre_source in ("auto", "sts") and prof["fibre_from_internal"] and len(sel_sts)
               and _covers_tels(rows, sel_sts, tels))
    fit_sts = fit_cal = None
    if use_sts:
        fit_sts = fit_law(rows, sel_sts, A, m0, fit_q=False, fit_fibre=True, names=names)
        law["fibre_source"] = "STS"
        law["theta_sts"], law["cov_sts"] = fit_sts["theta"], fit_sts["cov"]
        law["theta"] = fit_sts["theta"].copy()
    if len(sel_cal) and fibre_source != "none":
        # with the fibre fixed from the STS, the calibrators give Q and the fixed air path
        # per telescope; without STS the fibre polynomial absorbs any fixed air path
        fit_cal = fit_law(rows, sel_cal, A, m0, fit_q=True, fit_fibre=not use_sts,
                          theta0=law["theta"], names=names, fit_l0=use_sts)
        law["theta"] = fit_cal["theta"]
        law["cov"] = fit_cal["cov"]
        if not use_sts:
            law["fibre_source"] = "CALS"
        # the calibrators' own fibre fit, for comparison with the STS one
        if use_sts:
            alt = fit_law(rows, sel_cal, A, m0, fit_q=True, fit_fibre=True, names=names)
            law["theta_cals"], law["cov_cals"] = alt["theta"], alt["cov"]
        if fit_cal["free"][0]:
            law["q_gm3"], law["q_err"] = float(fit_cal["theta"][0]), float(np.sqrt(fit_cal["cov"][0, 0]))
        else:
            law["theta"][0] = prof["default_q_gm3"]
            log.warning("dispersion: humidity unconstrained (no spread of air paths); Q fixed at %.1f g/m3",
                        prof["default_q_gm3"])
    else:
        law["theta"][0] = prof["default_q_gm3"]
    law["q_gm3"] = float(law["theta"][0])
    law["fibre"] = _fibre_dict(law["theta"], names, tels, orders)
    law["fibre_err"] = _fibre_dict(np.sqrt(np.abs(np.diag(law["cov"]))), names, tels, orders)
    law["airpath0"] = {tel: 0.0 for tel in tels}
    law["airpath0_err"] = {tel: 0.0 for tel in tels}
    for n, v, e in zip(names, law["theta"], np.sqrt(np.abs(np.diag(law["cov"])))):
        if n.startswith("L0_"):
            law["airpath0"][int(n[3:])] = float(v)
            law["airpath0_err"][int(n[3:])] = float(e) if np.isfinite(e) else 0.0
    law["red_chi2"] = float(fit_cal["red_chi2"]) if fit_cal else np.nan
    law["n_cal_used"] = int(len(fit_cal["used"])) if fit_cal else 0
    law["n_sts_used"] = int(len(fit_sts["used"])) if fit_sts else 0

    # apply: the law with each record's own dL, then the per-record linear cleanup
    model_law = m0 + np.einsum("rkt,t->rk", A, law["theta"])
    w = _weights(rows, slice(None))
    keep_slope = ~np.isin(rows["target"], list(no_gd_cleanup))
    fit_s = circular_fit(rows["ph"], w * keep_slope[:, None], x, None, model_law, fit_slope=True)
    fit_o = circular_fit(rows["ph"], w * ~keep_slope[:, None], x, None, model_law, fit_slope=False)
    a = np.where(keep_slope, fit_s["a"], fit_o["a"])
    b = np.where(keep_slope, fit_s["b"], 0.0)
    a_err = np.where(keep_slope, fit_s["a_err"], fit_o["a_err"])
    b_err = np.where(keep_slope, fit_s["b_err"], 0.0)
    chi2 = np.where(keep_slope, fit_s["chi2"], fit_o["chi2"])
    ndof = np.where(keep_slope, fit_s["ndof"], fit_o["ndof"])
    removed = model_law + a[:, None] + b[:, None] * x[None, :]
    corrected = np.where(rows["valid"], mod360(angle_diff(rows["ph"], removed)), np.nan)
    visphi = np.full(len(vis["MJD"]), np.nan)
    have = rows["index"] >= 0
    visphi[rows["index"][have]] = corrected[have]
    # calibrators (model phase 0): a record whose residual exceeds its errors has its
    # errors inflated by sqrt(chi2/dof), as the block averages do; targets keep theirs
    # (their residual may be signal)
    infl = np.where(np.isin(rows["target"], list(cals)) & (ndof > 0),
                    np.sqrt(np.maximum(chi2 / np.maximum(ndof, 1), 1.0)), 1.0)
    visphierr = np.asarray(vis["VISPHIERR"], float).copy()
    visphierr[rows["index"][have]] = (rows["err"] * infl[:, None])[have]
    visphierr = np.where(np.isfinite(visphierr), visphierr, np.asarray(vis["VISPHIERR"], float))
    records = {"TARGET": rows["target"], "MJD": rows["mjd"], "STA_INDEX": rows["sta"],
               "AIRPATH": rows["airpath"], "AIRATM": rows["airpath_atm"],
               "GD": b / 360.0, "GD_ERR": b_err / 360.0,                      # um
               "OFFSET": mod360(a), "OFFSET_ERR": a_err, "CHI2": chi2, "NDOF": ndof,
               "NVALID": rows["valid"].sum(axis=1),
               "METHOD": np.where(keep_slope, "GD+OFFSET", "OFFSET"),
               "USED_IN_LAW": np.isin(np.arange(len(dl)), np.concatenate(
                   [fit_cal["used"] if fit_cal else [], fit_sts["used"] if fit_sts else []]).astype(int))}
    # diagnostics on the calibrator/STS rows: residuals after each step, curvature vs dL
    quad = basis[:, 0] / np.sum(basis[:, 0] ** 2)
    raw_lin = circular_fit(rows["ph"], w, x, None, None, fit_slope=True)
    quad_data = polynomial_curvature(rows["ph"], rows["valid"], x, basis[:, 0], len(orders) + 1)
    chk = fit_cal["used"] if fit_cal else sel_cal
    law["air_check"] = _air_check(dl[chk], quad_data[chk] - (model_law @ quad)[chk] + (m0 @ quad)[chk]
                                  + law["theta"][0] * (A[chk, :, 0] @ quad),
                                  dry @ quad, vap @ quad, law["theta"][0], prof.get("phase_sign", 1.0))
    diag = {"sel_cal": sel_cal, "sel_sts": sel_sts, "resid_gd": raw_lin["resid"],
            "resid_air": circular_fit(rows["ph"], w, x, None, m0 + law["theta"][0] * A[:, :, 0],
                                      fit_slope=True)["resid"],
            "resid_full": np.where(rows["valid"], corrected, 0.0),
            "quad_data": quad_data, "quad_model": model_law @ quad,
            "used": records["USED_IN_LAW"],
            "quad_dry": m0 @ quad, "dry": dry, "vap": vap, "basis": basis,
            "fit_cal": fit_cal, "fit_sts": fit_sts}
    log.info("dispersion: P %.0f mbar, T %.0f K, Q %.2f +- %.2f g/m3; fibre from %s "
             "(%d STS rows, %d calibrator rows used); %d records cleaned (GD+offset), %d offset only",
             P, T, law["q_gm3"], law["q_err"], law["fibre_source"], law["n_sts_used"],
             law["n_cal_used"], int(keep_slope.sum()), int((~keep_slope).sum()))
    return {"visphi": visphi, "visphierr": visphierr, "rows": rows, "law": law, "records": records,
            "diag": diag}


def _air_check(dl, quad_data, quad_dry, quad_vap, q, phase_sign):
    """Measured slope of the calibrators' quadratic term against dL (deg/um^-2 per m,
    with its error) beside the model's s (D + Q V): the standing check of the air model."""
    fin = np.isfinite(quad_data)
    dl, quad_data = dl[fin], quad_data[fin]
    out = {"model": phase_sign * (quad_dry + q * quad_vap), "measured": np.nan, "error": np.nan, "n": int(len(dl))}
    if len(dl) > 2 and np.ptp(dl) > 0:
        A = np.stack([np.ones_like(dl), dl], axis=1)
        c, res, *_ = np.linalg.lstsq(A, quad_data, rcond=None)
        resid = quad_data - A @ c
        var = np.sum(resid ** 2) / max(len(dl) - 2, 1)
        cov = var * np.linalg.inv(A.T @ A)
        out["measured"], out["error"] = float(c[1]), float(np.sqrt(cov[1, 1]))
    return out


def _covers_tels(rows, sel, tels):
    seen = set(rows["sta"][sel].ravel().tolist())
    return all(t in seen for t in tels)


def polynomial_curvature(ph, valid, x, f2, degree):
    """Per record, the x^2 coefficient (deg/um^-2) of a polynomial of the given degree
    fitted to the unwrapped valid phases in sigma order (JDM's proxy for the air delay:
    2024May03_STS_Tests.script lines 48-70). The coefficient is expressed on the
    orthogonalised basis function f2 (the same as the law's), NaN below 3 valid points."""
    nrow = ph.shape[0]
    out = np.full(nrow, np.nan)
    order = np.argsort(x)
    norm = f2 / np.sum(f2 ** 2)
    for r in range(nrow):
        k = order[valid[r][order]]
        if len(k) < max(3, degree + 1):
            continue
        p = np.degrees(np.unwrap(np.radians(ph[r, k])))
        deg = min(degree, len(k) - 1)
        c = np.polyfit(x[k], p, deg)
        poly = np.polyval(c, x) - np.polyval(c[-2:], x)          # minus its linear part
        out[r] = poly @ norm
    return out


def _fibre_dict(theta, names, tels, orders=FIBRE_ORDERS):
    out = {tel: np.zeros(len(orders)) for tel in tels}
    for name, val in zip(names[1:], theta[1:]):
        if not name.startswith("f"):
            continue
        j, tel = name[1:].split("_")
        out[int(tel)][orders.index(int(j))] = val
    return out


def law_header(law, target_gd_um=None):
    """FITS header cards (keyword, value, comment) recording the law."""
    cards = [("NS_MIDSP", law["version"], "dispersion model"),
             ("NS_MIP", law["pressure_mbar"], "[mbar] air pressure"),
             ("NS_MIT", law["temp_k"], "[K] air temperature"),
             ("NS_MIQ", law["q_gm3"], "[g/m3] water vapour fitted"),
             ("NS_MIQER", float(law["q_err"]) if np.isfinite(law["q_err"]) else -1.0,
              "[g/m3] its error (-1: not fitted)"),
             ("NS_MISG0", law["sigma0"], "[1/um] wavenumber origin"),
             ("NS_MIFSR", law["fibre_source"], "fibre polynomial: STS/CALS/NONE"),
             ("NS_MIFOR", ",".join(str(j) for j in law["fibre_orders"]), "fibre polynomial orders"),
             ("NS_MIATM", law.get("atmosphere", "NONE"), "atmospheric air term: HEIGHT/NONE")]
    for tel, coef in law["fibre"].items():
        for j, c in zip(law["fibre_orders"], coef):
            cards.append((f"NS_MF{tel}_{j}", float(c), f"[deg um^{j}] fibre term, station {tel}"))
    for tel, v in law.get("airpath0", {}).items():
        cards.append((f"NS_ML0_{tel}", float(v), f"[m] fixed air path, station {tel}"))
    if target_gd_um is not None:
        cards.append(("NS_MIGDT", float(target_gd_um), "[um] mean |group delay| removed"))
    return cards


def records_table(records, rows_sel):
    """astropy Table of NS_MI_GDT for the given rows (those with any valid phase)."""
    from astropy.table import Table
    sel = np.asarray(rows_sel)
    sel = sel[records["NVALID"][sel] > 0]
    return Table({"MJD": records["MJD"][sel], "STA_INDEX": records["STA_INDEX"][sel].astype(np.int16),
                  "AIRPATH": records["AIRPATH"][sel], "AIRATM": records["AIRATM"][sel],
                  "GD": records["GD"][sel],
                  "GD_ERR": records["GD_ERR"][sel], "OFFSET": records["OFFSET"][sel],
                  "OFFSET_ERR": records["OFFSET_ERR"][sel], "CHI2": records["CHI2"][sel],
                  "NDOF": records["NDOF"][sel].astype(np.int16),
                  "NVALID": records["NVALID"][sel].astype(np.int16),
                  "METHOD": records["METHOD"][sel].astype("U9"),
                  "USED_IN_LAW": records["USED_IN_LAW"][sel]},
                 meta={"COMMENT": "per-record dispersion cleanup: AIRPATH (delay lines) and "
                                  "AIRATM (atmosphere) m, GD um, OFFSET deg"})
