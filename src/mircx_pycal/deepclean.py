"""Row-level outlier cleaning of merged L1 data (mircx_cal.script section C, lines 388-449).

IDL: Libraries/OI-data/deepclean_oifits.pro, oidata_robust_smooth.pro,
MIRCX/DRS/mircx_gdt.pro, Libraries/OI-Fitting/purge_oiwavelength.pro.

`deepclean(..., legacy_quirks=True)` (alias `deepclean_legacy`) reproduces the IDL
exactly, including float32 intermediates and IDL subscript rules. The default path
fixes confirmed bugs and applies the improvements agreed in docs/decisions.md. Every
removal is attributed to the test that caused it.

Fixed path so far: group-delay -1 bug fixed; only fringe-lock (GDT) failures propagate
from OI_VIS to OI_VIS2 (IDL: any OI_VIS failure removed the V2 row); flux dropouts found
per telescope, downward only, relative to that telescope's own file-to-file scatter
(`flux_dropouts`; IDL: two-sided 3 sigma on a 20-min running median); row summaries use
unflagged channels only; all tests use time windows (IDL: row-index windows for error
tests); error tests use absolute errors and only remove rows whose error exceeds
ERR_FACTOR x the local running-median error, since noisier data is still useful and is
down-weighted by its error (IDL: 3 sigma either side on VIS2ERR/VIS2DATA, T3AMPERR/T3AMP,
VISAMPERR, VISPHIERR, T3PHIERR); a T3AMP error outlier sets only T3AMP to NaN and keeps
the closure phase (OIFITS 2 per-quantity invalidation).
"""
import numpy as np

from .merge import idl_median

F32 = np.float32
_FWHM_TO_SIGMA = F32(2.0) * np.sqrt(F32(2.0) * np.log(F32(2.0)))  # float32, as IDL


# --- IDL semantics ------------------------------------------------------------
def idl_where(mask):
    """IDL WHERE: indices, or [-1] when nothing matches."""
    w = np.flatnonzero(mask)
    return w if len(w) else np.array([-1])


def idl_sub(a, idx):
    """a[idx] with IDL 8 subscript-array rules.

    A one-element index array behaves like a scalar (negative counts from the
    end, so [-1] is the last element); longer arrays are clipped to [0, n-1].
    """
    a = np.asarray(a)
    idx = np.atleast_1d(idx)
    if len(idx) == 1:
        i = int(idx[0])
        return a[[i + len(a) if i < 0 else i]]
    return a[np.clip(idx, 0, len(a) - 1)]


def _interpol(v, x, u):
    """IDL INTERPOL(v, x, u), linear, scalar u: extrapolates from the end intervals."""
    m = len(x)
    if m < 2:
        return np.nan
    s = min(max(np.searchsorted(x, u, side="right") - 1, 0), m - 2)
    diff = v[s + 1] - v[s]
    with np.errstate(divide="ignore", invalid="ignore"):
        return (u - x[s]) * diff / (x[s + 1] - x[s]) + v[s]


def robust_smooth(values, fwhm, time=None, nsig=2.5):
    """Libraries/OI-data/oidata_robust_smooth.pro lines 1-75.

    Gaussian-weighted running median (FWHM `fwhm` in units of `time`, or of row
    index if `time` is None) and a running scale: the weighted 68th percentile of
    |value - median|, the point itself weighted like its nearest neighbour.
    Returns (result, sigma, ingood, inbad); ingood/inbad follow IDL WHERE ([-1]
    when empty). NaN values are bad; points with NaN ratio are in neither.
    """
    values = np.asarray(values)
    n = len(values)
    if time is None:
        time = np.arange(n, dtype=float)
    sigma_fwhm = F32(fwhm) / _FWHM_TO_SIGMA
    s2 = sigma_fwhm * sigma_fwhm
    good = np.flatnonzero(values == values)
    order = good[np.argsort(values[good], kind="stable")]
    result = np.empty(n)
    sigma = np.empty(n)
    for i in range(n):
        w = np.cumsum(np.exp((F32(-0.5) * (time - time[i]) ** 2) / s2)[order])
        result[i] = _interpol(values[order], w / w.max(), 0.5)
    resid = np.abs(values - result)
    rorder = good[np.argsort(resid[good], kind="stable")]
    for i in range(n):
        g = np.exp((F32(-0.5) * (time - time[i]) ** 2) / s2)
        g[i] = 0
        g[i] = g.max()
        w = np.cumsum(g[rorder])
        sigma[i] = _interpol(resid[rorder], w / w.max(), F32(0.68))
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.abs((values - result) / sigma)
    inbad = idl_where((ratio > nsig) | (values != values))
    ingood = idl_where((ratio <= nsig) & (values == values))
    return result, sigma, ingood, inbad


# --- group delay ----------------------------------------------------------------
def idl_hanning(n):
    """IDL HANNING(n) in single precision (lib/hanning.pro)."""
    a = F32(2) * F32(np.pi) / F32(n)
    return (F32(0.5) - F32(1.0)) * np.cos(np.arange(n, dtype=F32) * a) + F32(0.5)


def idl_deriv(y):
    """IDL DERIV(y) for unit spacing, single precision (lib/deriv.pro)."""
    y = np.asarray(y, F32)
    d = (np.roll(y, -1) - np.roll(y, 1)) / F32(2.0)
    d[0] = (F32(-3.0) * y[0] + F32(4.0) * y[1] - y[2]) / F32(2.0)
    d[-1] = (F32(3.0) * y[-1] - F32(4.0) * y[-2] + y[-3]) / F32(2.0)
    return d


def group_delay(visamp, visphi, flag, eff_wave, legacy=True):
    """MIRCX/DRS/mircx_gdt.pro lines 1-50: group delay (microns) per OI_VIS row.

    FFT of the Hanning-windowed complex visibility across channels; peak refined
    by a 3-bin weighted mean. legacy=True reproduces IDL zeroing the last channel
    of rows with no bad channel (unchecked WHERE = -1).
    """
    waves = np.asarray(eff_wave, F32)
    nw = len(waves)
    dlbd = F32(idl_median(idl_deriv(waves)))
    lbd0 = F32(idl_median(waves))
    scale_gd = F32(1.0) / (lbd0 ** -1 - (lbd0 + dlbd) ** -1) / F32(nw)
    window = idl_hanning(nw)
    deg = F32(np.pi) / F32(180)
    out = np.empty(len(visamp), F32)
    for r, (amps, phis, flags) in enumerate(zip(visamp, visphi, flag)):
        bad = flags | (amps != amps) | (phis != phis)
        cvis = amps * (np.cos(deg * phis).astype(F32) + 1j * np.sin(deg * phis).astype(F32))
        if bad.any():
            cvis[bad] = 0
        elif legacy:
            cvis[-1] = 0
        spec = np.roll(np.abs(np.fft.fft(cvis * window) / nw), nw // 2)
        peak = np.flatnonzero(spec == spec.max())
        bins = np.concatenate([peak - 1, peak, peak + 1])
        wts = idl_sub(spec, bins)
        wtdmean = np.sum(bins * wts) / np.sum(wts)
        out[r] = (wtdmean - nw // 2) * scale_gd * F32(1e6)
    return out


# --- flux dropouts (fixed path) -----------------------------------------------------
FLUX_WINDOW_MIN = 5.0      # running-median FWHM within a block
FLUX_NSIG = 5.0            # cut if more than this many scatters below, in log flux
FLUX_SCATTER_FLOOR = 0.02  # minimum scatter (log flux)
GAP_FACTOR = 2.0           # a gap longer than this x the median file spacing starts a block


def time_blocks(mjd, gap_factor=GAP_FACTOR):
    """Split indices of time-ordered `mjd` into blocks separated by large gaps."""
    mjd = np.asarray(mjd)
    if len(mjd) < 2:
        return [np.arange(len(mjd))]
    dt = np.diff(mjd)
    return np.split(np.arange(len(mjd)), np.flatnonzero(dt > gap_factor * np.median(dt)) + 1)


def flux_dropouts(mjd, flux, window_min=FLUX_WINDOW_MIN, nsig=FLUX_NSIG,
                  floor=FLUX_SCATTER_FLOOR, gap_factor=GAP_FACTOR):
    """Strong downward flux outliers, each telescope on its own (bool array like `flux`).

    `flux` is (n_files, n_telescopes). In log flux, within each block of files
    (split at large time gaps, so level changes between blocks are allowed), a file
    is compared with a running median of FWHM `window_min` minutes. The telescope's
    scatter is the robust spread of consecutive-file differences within blocks
    divided by sqrt(2), so slow drifts do not inflate it. A file is a dropout if it
    lies more than `nsig` scatters below its reference.
    """
    flux = np.asarray(flux, float)
    fwhm = window_min / 1440.0
    out = np.zeros(flux.shape, bool)
    blocks = time_blocks(mjd, gap_factor)
    with np.errstate(divide="ignore", invalid="ignore"):
        logf = np.log(flux)
    for j in range(flux.shape[1]):
        x = logf[:, j]
        dev = np.full(len(x), np.nan)
        diffs = []
        for b in blocks:
            ref = robust_smooth(x[b], fwhm, time=np.asarray(mjd)[b])[0] if len(b) > 1 else x[b]
            dev[b] = x[b] - ref
            diffs.extend(np.diff(x[b]))
        scatter = max(1.4826 * np.nanmedian(np.abs(diffs)) / np.sqrt(2), floor) if diffs else floor
        with np.errstate(invalid="ignore"):
            out[:, j] = dev < -nsig * scatter
    return out


# --- deepclean ------------------------------------------------------------------
def _mark(purge, reasons, test, rows):
    """Set purge[rows]; record `test` as the reason for rows not already purged."""
    rows = np.atleast_1d(rows)
    new = rows[~purge[rows]]
    reasons.setdefault(test, set()).update(int(r) for r in new)
    purge[rows] = True


def _clip(values, fwhm, nsig, time=None):
    """Indices (into `values`) robust_smooth calls bad, applied only if any point is
    not good, exactly as deepclean tests `n_elements(ingood1) ne n_elements(ingood)`."""
    _, _, ingood, inbad = robust_smooth(values, fwhm, time=time, nsig=nsig)
    if len(ingood) != len(values):
        return inbad
    return None


ERR_FACTOR = 3.0   # fixed path: an error test fails only above this x the local median error
VALUE_NSIG = 5.0   # fixed path: a value test fails beyond this x sqrt(error^2 + scatter^2)


def _wrap(deg):
    """Angle difference wrapped to (-180, 180]."""
    return -((-np.asarray(deg, float) + 180.0) % 360.0 - 180.0)


def circ_mean(deg):
    """Circular mean of angles in degrees (NaNs ignored)."""
    z = np.exp(1j * np.deg2rad(np.asarray(deg, float)))
    return float(np.rad2deg(np.angle(np.nanmean(z))))


def _clip_fixed(values, fwhm, nsig, time, side="both", trace=None, errors=None,
                circular=False):
    """Fixed-path outlier test against a robust running median.

    side 'both' / 'high': residual beyond nsig x scale, either side / above only, where
    scale is the robust local scatter, combined in quadrature with `errors` if given.
    side 'factor': value above nsig x the running median (used for error columns).
    circular: values are angles in degrees, compared modulo 360.
    No IDL subscript quirks. If `trace` is a list, the test's inputs and decision
    are appended to it (for diagnostics)."""
    values = np.asarray(values, float)
    ok = np.isfinite(values)
    if errors is not None:
        ok &= np.isfinite(errors)
    if ok.sum() < 3:
        return np.array([], int)
    idx = np.flatnonzero(ok)
    x = values[ok]
    centre = 0.0
    if circular:
        centre = circ_mean(x)
        x = _wrap(x - centre)
    result, sigma, _, _ = robust_smooth(x, fwhm, time=np.asarray(time)[ok])
    resid = _wrap(x - result) if circular else x - result
    scale = sigma if errors is None else np.sqrt(sigma ** 2 + np.asarray(errors, float)[ok] ** 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = resid / scale
    if side == "factor":
        bad = x > nsig * result
    else:
        bad = ((z > nsig) if side == "high" else (np.abs(z) > nsig)) & np.isfinite(z)
    if trace is not None:
        trace.append(dict(index=idx, time=np.asarray(time)[ok], values=x + centre,
                          median=result + centre, sigma=scale, nsig=float(nsig), side=side,
                          bad=bad))
    return idx[bad]


def _nan_flags(table, cols, extra=None):
    """deepclean lines 22-63: flag unflagged NaN data (FLAG 'T')."""
    x = sum(np.asarray(table[c], float) for c in cols)
    bad = (x != x) & ~np.asarray(table["FLAG"])
    if extra is not None:
        bad &= extra
    flag = np.asarray(table["FLAG"]) | bad
    return flag, int(bad.sum())


# OI_VIS failures that also remove the OI_VIS2 row in the fixed path.
VIS_TO_VIS2 = ("gdt",)


def deepclean_legacy(tables, flux_rows, **kw):
    """deepclean with legacy_quirks=True: exact IDL behaviour."""
    return deepclean(tables, flux_rows, legacy_quirks=True, **kw)


def deepclean(tables, flux_rows, dtime=20.0, nsig=3, strict=False, legacy_quirks=False,
              trace=None):
    """deepclean_oifits.pro lines 1-480 as called by mircx_cal.script (/survival).

    `tables`: merged OI_VIS, OI_VIS2, OI_T3, OI_WAVELENGTH (astropy Tables);
    `flux_rows`: per-file [MJD, flux S1..W2] (merge.flux_summary).
    Returns {table: (keep_mask, flag)}, 'reasons': {table: {test: rows first removed
    by that test}}, 'hits': {table: {test: every row the test failed}} and 'nan':
    {table: {column: rows whose column (and its error) is invalidated, row kept}}.
    `trace` (fixed path): optional dict filled with each test's statistic, running
    median, scale and decision per baseline/triangle, for diagnostic plots.
    """
    dd, ee, ff = tables["OI_VIS"], tables["OI_VIS2"], tables["OI_T3"]
    wave = np.asarray(tables["OI_WAVELENGTH"]["EFF_WAVE"])
    f_dd, _ = _nan_flags(dd, ["VISAMP", "VISPHI", "VISAMPERR", "VISPHIERR"])
    f_ee, _ = _nan_flags(ee, ["VIS2DATA", "VIS2ERR"])
    t3extra = (np.asarray(ff["T3PHIERR"]) > F32(1e-5)) & (np.asarray(ff["T3AMPERR"]) > 0)
    f_ff, _ = _nan_flags(ff, ["T3AMP", "T3PHI", "T3AMPERR", "T3PHIERR"], t3extra)
    sta_dd, sta_ee, sta_ff = (np.asarray(t["STA_INDEX"]) for t in (dd, ee, ff))
    mjd_dd, mjd_ee, mjd_ff = (np.asarray(t["MJD"]) for t in (dd, ee, ff))
    pdd, pee, pff = (np.zeros(len(t), bool) for t in (dd, ee, ff))
    rdd, ree, rff = {}, {}, {}
    hits = {"OI_VIS": {}, "OI_VIS2": {}, "OI_T3": {}}
    nan_rows = {"OI_T3": {"T3AMP": set()}}   # fixed path: per-quantity invalidation
    fwhm_t = F32(dtime) / F32(24.0) / F32(60.0)   # dtime/24./60. (same value as /60./24.)

    # A. flux dropouts per telescope (lines 75-130)
    oiflux = np.array(flux_rows, float)
    ftime = oiflux[:, 0]
    if legacy_quirks:
        for j in range(1, 7):
            bad = _clip(oiflux[:, j], fwhm_t, nsig, time=ftime)
            if bad is not None:
                col = oiflux[:, j]
                col[idl_sub(np.arange(len(col)), bad)] = 0
    else:
        oiflux[:, 1:][flux_dropouts(ftime, oiflux[:, 1:])] = 0
    nearest = lambda mjd: int(np.argmin(np.abs(mjd - ftime)))
    for sta, mjd, purge, reasons in ((sta_dd, mjd_dd, pdd, rdd), (sta_ee, mjd_ee, pee, ree),
                                     (sta_ff, mjd_ff, pff, rff)):
        for r in range(len(sta)):
            k = nearest(mjd[r])
            if np.any(oiflux[k, sta[r]] <= 0):
                _mark(purge, reasons, "flux", r)
    pff0 = pff.copy()
    rff0 = {k: set(v) for k, v in rff.items()}

    def baseline_rows(sta):
        for i in range(7):
            for j in range(7):
                rows = np.flatnonzero((sta[:, 0] == i) & (sta[:, 1] == j))
                if len(rows):
                    yield rows

    def run_tests(rows, valid, tests, purge, reasons, table_hits):
        """Apply robust-smooth tests to the valid rows of one baseline/triangle.

        Each test is (name, values, timed, nsig[, opts]); opts (fixed path only) may
        hold side, action ('remove' or a column to set NaN), errors, circular."""
        ingood = np.flatnonzero(valid)
        if len(ingood) == 0:
            _mark(purge, reasons, "no_valid_rows", rows)
            return
        fwhm_i = max(len(ingood) // 5, 10)
        for name, vals, timed, ns, *opt in tests:
            opts = opt[0] if opt else {}
            side, action = opts.get("side", "both"), opts.get("action", "remove")
            if legacy_quirks:
                bad = _clip(vals[ingood], fwhm_t if timed else fwhm_i, ns,
                            time=times[ingood] if timed else None)
                if bad is None:
                    continue
                failed = idl_sub(rows, idl_sub(ingood, bad))
            else:
                tr = None if trace is None else trace.setdefault(name, [])
                errs = opts.get("errors")
                failed = rows[ingood[_clip_fixed(
                    vals[ingood], fwhm_t, ns, times[ingood], side, tr,
                    errors=None if errs is None else errs[ingood],
                    circular=opts.get("circular", False))]]
                if tr:
                    tr[-1]["rows"] = rows[ingood][tr[-1].pop("index")]
                if not len(failed):
                    continue
            table_hits.setdefault(name, set()).update(int(r) for r in failed)
            if action == "remove":
                _mark(purge, reasons, name, failed)
            else:
                nan_rows["OI_T3"][action].update(int(r) for r in failed)

    def summary(table, col, r, flag):
        """Row summary: median over all channels (IDL) or unflagged channels (fixed)."""
        x = np.asarray(table[col][r], float)
        return F32(idl_median(x if legacy_quirks else x[~flag[r]]))

    def phase_summary(table, col, r, flag):
        """Fixed path: circular mean of a row's phases over unflagged channels."""
        x = np.asarray(table[col][r], float)[~flag[r]]
        return circ_mean(x) if np.isfinite(x).any() else np.nan

    # B. OI_VIS per baseline (lines 133-260)
    if len(dd):
        gdt = group_delay(np.asarray(dd["VISAMP"]), np.asarray(dd["VISPHI"]), f_dd, wave,
                          legacy=legacy_quirks)
        for rows in baseline_rows(sta_dd):
            valid = np.array([(~f_dd[r]).any() and not pdd[r] for r in rows])
            med = lambda col: np.array([summary(dd, col, r, f_dd) for r in rows], F32)
            times = mjd_dd[rows]
            if legacy_quirks:
                tests = [("visamperr", med("VISAMPERR"), False, nsig),
                         ("visphierr", med("VISPHIERR"), False, nsig),
                         ("gdt", gdt[rows], False, nsig * F32(1.5)),
                         ("visamp", med("VISAMP"), True, nsig),
                         ("visphi", med("VISPHI"), True, nsig)]
            else:
                aerr, perr = med("VISAMPERR"), med("VISPHIERR")
                phi = np.array([phase_summary(dd, "VISPHI", r, f_dd) for r in rows])
                tests = [("visamperr", aerr, True, ERR_FACTOR, {"side": "factor"}),
                         ("visphierr", perr, True, ERR_FACTOR, {"side": "factor"}),
                         ("gdt", gdt[rows], True, nsig * F32(1.5)),
                         ("visamp", med("VISAMP"), True, VALUE_NSIG, {"errors": aerr}),
                         ("visphi", phi, True, VALUE_NSIG, {"errors": perr, "circular": True})]
            run_tests(rows, valid, tests, pdd, rdd, hits["OI_VIS"])
        if legacy_quirks:
            propagate = np.flatnonzero(pdd)
        else:
            propagate = sorted(set().union(*(hits["OI_VIS"].get(t, set()) for t in VIS_TO_VIS2)))
        for r in propagate:
            if not pee[r]:
                _mark(pee, ree, "from_vis", r)
            if strict:
                _t3_from_baseline(sta_dd[r], mjd_dd[r], dd, sta_ff, mjd_ff, pff, rff)

    # C. OI_VIS2 per baseline (lines 262-330)
    if len(ee):
        for rows in baseline_rows(sta_ee):
            valid = np.array([(~f_ee[r]).any() and not pee[r] for r in rows])
            if legacy_quirks:
                with np.errstate(divide="ignore", invalid="ignore"):
                    err = np.array([F32(idl_median(ee["VIS2ERR"][r] / ee["VIS2DATA"][r]))
                                    for r in rows], F32)
                err_test = ("vis2err_rel", err, False, nsig)
            else:
                err = np.array([summary(ee, "VIS2ERR", r, f_ee) for r in rows], F32)
                err_test = ("vis2err", err, True, ERR_FACTOR, {"side": "factor"})
            v2 = np.array([summary(ee, "VIS2DATA", r, f_ee) for r in rows], F32)
            v2_test = (("vis2", v2, True, nsig) if legacy_quirks else
                       ("vis2", v2, True, VALUE_NSIG, {"errors": err}))
            times = mjd_ee[rows]
            run_tests(rows, valid, [err_test, v2_test], pee, ree, hits["OI_VIS2"])
        for r in np.flatnonzero(pee):
            if len(dd) and not pdd[r]:
                _mark(pdd, rdd, "from_vis2", r)
            if strict:
                _t3_from_baseline(sta_ee[r], mjd_ee[r], ee, sta_ff, mjd_ff, pff, rff)

    # D. OI_T3 per triangle (lines 332-420); non-strict drops VIS/VIS2-propagated cuts
    if len(ff):
        if not strict:
            pff[:] = pff0
            rff.clear()
            rff.update(rff0)
        deg = np.pi / 180.0
        for i in range(7):
            for j in range(7):
                for jj in range(7):
                    rows = np.flatnonzero((sta_ff[:, 0] == i) & (sta_ff[:, 1] == j)
                                          & (sta_ff[:, 2] == jj))
                    if not len(rows):
                        continue
                    n = len(rows)
                    rp, ip, aerr, perr = (np.zeros(n, F32) for _ in range(4))
                    amp, phi = np.full(n, np.nan), np.full(n, np.nan)
                    valid = np.zeros(n, bool)
                    for k, r in enumerate(rows):
                        amps = np.asarray(ff["T3AMP"][r], float)
                        phis = np.asarray(ff["T3PHI"][r], float)
                        good = ~f_ff[r] & (amps == amps) & (phis == phis)
                        if not good.any() or pff[r]:
                            continue
                        valid[k] = True
                        ang = phis[good] * F32(np.pi) / F32(180.0)
                        rp[k] = F32(np.mean(amps[good] * np.cos(ang)))
                        ip[k] = F32(np.mean(amps[good] * np.sin(ang)))
                        aerr[k] = F32(idl_median((ff["T3AMPERR"][r] / amps)[good] if legacy_quirks
                                                 else np.asarray(ff["T3AMPERR"][r])[good]))
                        perr[k] = F32(idl_median(np.asarray(ff["T3PHIERR"][r])[good]))
                        amp[k] = idl_median(amps[good])
                        phi[k] = circ_mean(phis[good])
                    for k in np.flatnonzero(~valid):
                        if not pff[rows[k]]:
                            _mark(pff, rff, "no_valid_channels", rows[k])
                    times = mjd_ff[rows]
                    if legacy_quirks:
                        tests = [("t3amperr_rel", aerr, False, nsig),
                                 ("t3phierr", perr, False, nsig),
                                 ("t3_real", rp, True, nsig),
                                 ("t3_imag", ip, True, nsig)]
                    else:
                        tests = [("t3amperr", aerr, True, ERR_FACTOR,
                                  {"side": "factor", "action": "T3AMP"}),
                                 ("t3phierr", perr, True, ERR_FACTOR, {"side": "factor"}),
                                 ("t3amp", amp, True, VALUE_NSIG,
                                  {"errors": aerr, "action": "T3AMP"}),
                                 ("t3phi", phi, True, VALUE_NSIG,
                                  {"errors": perr, "circular": True})]
                    run_tests(rows, valid, tests, pff, rff, hits["OI_T3"])

    # E. rows with every channel flagged (lines 425-440)
    for flag, purge, reasons in ((f_dd, pdd, rdd), (f_ee, pee, ree), (f_ff, pff, rff)):
        for r in np.flatnonzero(flag.all(axis=1)):
            if not purge[r]:
                _mark(purge, reasons, "all_flagged", r)

    return {"OI_VIS": (~pdd, f_dd), "OI_VIS2": (~pee, f_ee), "OI_T3": (~pff, f_ff),
            "reasons": {"OI_VIS": rdd, "OI_VIS2": ree, "OI_T3": rff}, "hits": hits,
            "nan": nan_rows}


def _t3_from_baseline(sta, mjd, table, sta_ff, mjd_ff, pff, rff):
    """deepclean lines 205-225: T3 rows on baseline `sta` within half an integration
    (only effective with /strict). IDL takes max(INT_TIME) over the table."""
    a, b = sta
    has = lambda x, y: (sta_ff[:, 0] == x) & (sta_ff[:, 1] == y)
    on = (has(a, b) | has(b, a) | ((sta_ff[:, 0] == a) & (sta_ff[:, 2] == b))
          | ((sta_ff[:, 2] == a) & (sta_ff[:, 0] == b)) | ((sta_ff[:, 1] == a) & (sta_ff[:, 2] == b))
          | ((sta_ff[:, 2] == a) & (sta_ff[:, 1] == b)))
    tol = np.nanmax(np.asarray(table["INT_TIME"])) * 0.5 / 3600.0 / 24.0
    for r in np.flatnonzero(on & (np.abs(mjd_ff - mjd) < tol)):
        if not pff[r]:
            _mark(pff, rff, "strict_from_baseline", r)


def purge_edge_channels(n):
    """purge_oiwavelength.pro /edge (lines 50-53): keep channels 1..n-2."""
    return np.arange(1, n - 1)
