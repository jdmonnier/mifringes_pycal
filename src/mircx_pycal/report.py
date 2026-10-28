"""PDF summary of a calibrated OIFITS product (replaces MIRCX/DRS/mircx_reduce_ps.pro).

Follows the IDL pages (portrait here; a colour + symbol pair per baseline/triangle,
flush stacked panels, capped error bars; models in grey/black):
  1. (u,v) coverage in metres and in mega-lambda;
  2. visibility vs baseline with uniform-disk curves (1, 2, 3, 4 mas) and the best-fit
     uniform disk;
  3. V2 vs spatial frequency, one flush panel per baseline;
  4. closure phase and T3 amplitude vs wavelength, one panel per triangle;
  5-7. V2, closure phase and T3 amplitude vs wavelength: rows = baselines/triangles,
     columns = time blocks (IDL rule: within max(median INT_TIME/2, 45 s)).
Nothing is hard-wired to 6 telescopes: counts come from the data, stations are named from
OI_ARRAY, and grids are paginated (rows and time-block columns).
"""
import numpy as np
from scipy.special import j1

SHAPES = ["o", "^", "v", "s", "*", "D", "p", "h", "<", ">", "P", "X"]
# colour-blind-checked categorical order (8 hues); with the 12 shapes every pair is unique
# up to 24 baselines/triangles, then open symbols repeat the pairs
COLOURS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6",
           "#e34948"]
ROWS_PER_PAGE = 15
BLOCKS_PER_PAGE = 5
TRI_COLS, TRI_ROWS = 4, 5
PORTRAIT = (8.5, 11)
CORE_ERR = 3.0      # y range from points with error <= CORE_ERR x the panel's median error


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.8, "xtick.direction": "in",
                         "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
                         "font.family": "sans-serif"})
    return plt


def _colour(i):
    return COLOURS[i % len(COLOURS)]


def _marker(i, ms=5):
    """Colour + symbol for the i-th baseline/triangle (unique pairs up to 24, then open)."""
    c = _colour(i)
    filled = (i // 24) % 2 == 0
    return dict(marker=SHAPES[i % len(SHAPES)], mfc=c if filled else "white", mec=c, mew=0.8,
                ms=ms, ls="none")


def _eb(ax, x, y, e, i, ms=5, **kw):
    if len(x):
        ax.errorbar(x, y, e, ecolor=_colour(i), elinewidth=0.6, capsize=1.5, capthick=0.6,
                    alpha=0.9, **_marker(i, ms), **kw)


def panel_range(val, err, zero=False, limits=None):
    """Y range of one panel from its well-measured points (error <= CORE_ERR x median
    error), widened by their median error and 8%; zero=True keeps 0 in view; limits clips
    (e.g. +-180 deg). Points outside are drawn as edge arrows by _mark_outside. Replaces
    IDL's [min, max] of all values, which a few noisy points can blow up."""
    val, err = np.asarray(val, float), np.asarray(err, float)
    ok = np.isfinite(val)
    if not ok.any():
        return None
    v, e = val[ok], np.where(np.isfinite(err[ok]), np.abs(err[ok]), np.nan)
    if np.isfinite(e).any():
        med = np.nanmedian(e)
        core = e <= CORE_ERR * med
        if core.sum() >= max(2, 0.2 * len(v)):
            v, e = v[core], e[core]
        med = np.nanmedian(e)
    else:
        med = 0.0
    lo, hi = v.min() - med, v.max() + med
    if zero:
        lo, hi = min(lo, 0.0), max(hi, 0.0)
    pad = 0.08 * (hi - lo) if hi > lo else 0.05 * abs(hi) + 1e-3
    lo, hi = lo - pad, hi + pad
    if limits:
        lo, hi = max(lo, limits[0]), min(hi, limits[1])
    return lo, hi


def _mark_outside(ax, x, y, i, yl):
    """Points beyond the y range: open arrows at the edge, in the series colour."""
    if yl is None:
        return
    x, y = np.asarray(x), np.asarray(y)
    for sel, yy, mk in ((y > yl[1], yl[1], "^"), (y < yl[0], yl[0], "v")):
        if sel.any():
            ax.plot(x[sel], np.full(sel.sum(), yy), ls="none", marker=mk, ms=4, mfc="white",
                    mec=_colour(i), mew=0.8, clip_on=False, zorder=5)


def _plot_panel(ax, x, y, e, i, zero=False, limits=None, ms=5):
    """Error bars, own y range, edge arrows; returns the range used."""
    _eb(ax, x, y, e, i, ms)
    yl = panel_range(y, e, zero=zero, limits=limits)
    if yl:
        ax.set_ylim(*yl)
        _mark_outside(ax, x, y, i, yl)
    return yl


def _station_names(oi_array):
    return {int(i): str(n).strip() for i, n in zip(oi_array["STA_INDEX"], oi_array["STA_NAME"])}


def _groups(sta):
    """Distinct station tuples (sorted) and each row's group index."""
    tuples = [tuple(int(v) for v in s) for s in np.asarray(sta)]
    keys = sorted(set(tuples))
    lookup = {k: i for i, k in enumerate(keys)}
    return keys, np.array([lookup[t] for t in tuples], int)


def _label(key, names):
    return "-".join(names.get(int(s), str(s)) for s in key)


def _ut(mjd):
    sec = int(round((mjd % 1) * 86400))
    return "%02d:%02d:%02d UT" % (sec // 3600, sec // 60 % 60, sec % 60)


def _pages(n, per):
    """Split n items into the fewest pages of at most `per`, balanced (20 by 15 -> 10 + 10)."""
    if n == 0:
        return [[]]
    size = -(-n // -(-n // per))
    return [list(range(i, min(i + size, n))) for i in range(0, n, size)]


def _good(tab, col, ecol):
    """Per-channel records IDL keeps (mircx_reduce_ps.pro lines 69-75): value and error
    finite, not flagged. For OI_T3 the test uses T3PHI for every T3 page."""
    return (~np.asarray(tab["FLAG"], bool) & np.isfinite(np.asarray(tab[col], float))
            & np.isfinite(np.asarray(tab[ecol], float)))


def block_window(int_time, good):
    """mircx_reduce_ps.pro line 346: max(median(INT_TIME)/2, 45 s) over the kept per-channel
    records. IDL sets it once from OI_VIS2 and reuses it for OI_T3 (lines 600-615)."""
    from .merge import idl_median
    it = np.broadcast_to(np.asarray(int_time, float)[:, None], good.shape)[good]
    return max(idl_median(it) / 2.0, 45.0) if it.size else 45.0


def _time_blocks(mjd, dt):
    """mircx_reduce_ps.pro lines 339-359: each block starts at the earliest unassigned
    time and takes every time within dt seconds of it (no chaining)."""
    t = np.asarray(mjd, float) * 86400.0
    ut = np.unique(t)
    blk_u = np.full(len(ut), -1)
    b = 0
    for i in range(len(ut)):
        if blk_u[i] < 0:
            blk_u[(np.abs(ut - ut[i]) <= dt) & (blk_u < 0)] = b
            b += 1
    return blk_u[np.searchsorted(ut, t)]


def ud_visibility(sfu, diam_mas):
    x = np.pi * diam_mas * 4.84813681109536e-9 * np.asarray(sfu, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(x == 0, 1.0, 2 * j1(x) / np.where(x == 0, 1, x))


def fit_ud(sfu, v2, err):
    """Best-fit uniform disk to V2 as in mpfit_uniform_ellipse.pro (Libraries/OI-Fitting,
    lines 30-45 and the call in mircx_reduce_ps.pro 304-312): free diameter (mas) and
    zero-baseline visibility V0, model V2 = (V0 * UD)^2, error floors max(err, 5% of V2,
    0.02). Returns (diameter, V0)."""
    from scipy.optimize import least_squares
    ok = np.isfinite(v2) & np.isfinite(err)
    if ok.sum() < 2:
        return np.nan, 1.0
    x, y = sfu[ok], v2[ok]
    e = np.maximum(np.maximum(err[ok], 0.05 * y), 0.02)
    res = least_squares(lambda p: ((p[1] * ud_visibility(x, p[0])) ** 2 - y) / e, [1.0, 1.0],
                        bounds=([1e-5, -np.inf], [np.inf, np.inf]))
    return float(res.x[0]), float(abs(res.x[1]))


def _footer(fig, text):
    fig.text(0.01, 0.005, text, fontsize=6, color="0.3")


def _tidy(ax, nbins=4):
    from matplotlib.ticker import MaxNLocator
    ax.yaxis.set_major_locator(MaxNLocator(nbins=nbins, prune="both"))
    ax.tick_params(labelsize=6)


def make_pdf(path, tables, title=""):
    """Write the summary PDF for one calibrated product (dict of astropy Tables)."""
    plt = _plt()
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.lines import Line2D

    names = _station_names(tables["OI_ARRAY"])
    wave = np.asarray(tables["OI_WAVELENGTH"]["EFF_WAVE"], float)
    wmu = wave * 1e6
    v2 = tables.get("OI_VIS2")
    t3 = tables.get("OI_T3")
    target = str(tables["OI_TARGET"]["TARGET"][0]).strip()
    head = f"{target}   {title}"
    foot = str(path)

    def save(fig):
        fig.suptitle(head, fontsize=11, y=0.985)
        _footer(fig, foot)
        pdf.savefig(fig)
        plt.close(fig)

    def key(fig, keys, rect, ncol):
        """Colour + symbol key for baselines/triangles in its own box."""
        handles = [Line2D([], [], **_marker(k, 5)) for k in range(len(keys))]
        fig.legend(handles, [_label(k, names) for k in keys], loc="upper left",
                   bbox_to_anchor=rect, ncol=ncol, fontsize=7, frameon=False,
                   handletextpad=0.2, columnspacing=1.0)

    with PdfPages(path) as pdf:
        if v2 is not None and len(v2):
            u = np.asarray(v2["UCOORD"], float)
            v = np.asarray(v2["VCOORD"], float)
            data = np.asarray(v2["VIS2DATA"], float)
            err = np.asarray(v2["VIS2ERR"], float)
            ok = _good(v2, "VIS2DATA", "VIS2ERR")
            sf = np.hypot(u, v)[:, None] / wave[None, :]
            bkeys, bidx = _groups(v2["STA_INDEX"])

            # 1. (u,v) coverage: metres (top), mega-lambda (bottom), key at right
            fig = plt.figure(figsize=PORTRAIT)
            axs = [fig.add_axes([0.1, 0.53, 0.62, 0.40]), fig.add_axes([0.1, 0.06, 0.62, 0.40])]
            for ax, unit, scale in ((axs[0], "m", None), (axs[1], "Mλ", 1e6)):
                for b in range(len(bkeys)):
                    r = bidx == b
                    if scale is None:
                        x, y = u[r], v[r]
                    else:
                        x = (u[r][:, None] / wave / scale).ravel()
                        y = (v[r][:, None] / wave / scale).ravel()
                    ax.plot(x, y, **_marker(b, 3))
                    ax.plot(-x, -y, **_marker(b, 3))
                lim = 1.08 * max(np.nanmax(np.abs(ax.get_xlim())), np.nanmax(np.abs(ax.get_ylim())))
                ax.set_xlim(lim, -lim)
                ax.set_ylim(-lim, lim)
                ax.set_aspect("equal")
                # main axes and range circles (50 m; a round step in mega-lambda)
                ax.axhline(0, color="0.4", lw=0.6, zorder=0)
                ax.axvline(0, color="0.4", lw=0.6, zorder=0)
                step = 50.0 if scale is None else next(
                    (s for s in (10, 20, 25, 50, 100, 200, 500) if lim / s <= 8), 1000)
                ang = np.linspace(0, 2 * np.pi, 361)
                for r in np.arange(step, lim * 1.42, step):
                    ax.plot(r * np.cos(ang), r * np.sin(ang), color="0.75", lw=0.5, ls=":",
                            zorder=0)
                    if r < lim:
                        ax.text(-r * 0.7071, r * 0.7071, f"{r:g}", fontsize=5, color="0.45",
                                ha="left", va="bottom", zorder=0)
                ax.set_xlim(lim, -lim)
                ax.set_ylim(-lim, lim)
                ax.set_title(f"(u,v) coverage ({unit}); circles every {step:g} {unit}",
                             fontsize=9)
                ax.set_xlabel(f"East ({unit})")
                ax.set_ylabel(f"North ({unit})")
            key(fig, bkeys, (0.76, 0.93), 1)
            save(fig)

            # 2. visibility vs baseline + uniform-disk curves and best fit, key below
            fig = plt.figure(figsize=PORTRAIT)
            ax = fig.add_axes([0.1, 0.40, 0.86, 0.53])
            with np.errstate(invalid="ignore", divide="ignore"):
                vis = np.sign(data) * np.sqrt(np.abs(data))
                verr = err / (2 * np.maximum(np.abs(vis), 1e-3))
            for b in range(len(bkeys)):
                m = ok & (bidx == b)[:, None]
                _eb(ax, sf[m] / 1e6, vis[m], verr[m], b, 4)
            sfu = np.linspace(0, np.nanmax(sf) * 1.08, 400)
            curves = []
            for d, ls in zip((1.0, 2.0, 3.0, 4.0), ("-", ":", "--", "-.")):
                curves += ax.plot(sfu / 1e6, np.abs(ud_visibility(sfu, d)), color="0.55", ls=ls,
                                  lw=0.8, label=f"{d:.2f} mas")
            dfit, v0 = fit_ud(sf[ok], data[ok], err[ok])
            if np.isfinite(dfit):
                curves += ax.plot(sfu / 1e6, v0 * np.abs(ud_visibility(sfu, dfit)), color="k",
                                  lw=1.4, label=f"{dfit:.2f} mas (best-fit UD)")
            ax.axhline(0, color="k", ls=":", lw=0.6)
            ax.set_xlim(0, sfu[-1] / 1e6)
            yl = panel_range(vis[ok], verr[ok], zero=True)
            if yl:
                ax.set_ylim(yl[0], max(yl[1], 1.1))
                for b in range(len(bkeys)):
                    m = ok & (bidx == b)[:, None]
                    _mark_outside(ax, sf[m] / 1e6, vis[m], b, (yl[0], max(yl[1], 1.1)))
            ax.set_xlabel("Baseline (Mega-Lambda)")
            ax.set_ylabel("Visibility")
            ax.legend(handles=curves, loc="upper right", frameon=False, fontsize=8)
            key(fig, bkeys, (0.08, 0.33), 4)
            save(fig)

            # 3. V2 vs spatial frequency, flush panels per baseline
            xr = (np.nanmin(sf[ok]) * 0.95 / 1e6, np.nanmax(sf[ok]) * 1.05 / 1e6) if ok.any() else None
            for page in _pages(len(bkeys), ROWS_PER_PAGE):
                nrow = max(len(p) for p in _pages(len(bkeys), ROWS_PER_PAGE))
                fig, axs = plt.subplots(nrow, 1, figsize=PORTRAIT, sharex=True, squeeze=False)
                fig.subplots_adjust(hspace=0, left=0.16, right=0.97, top=0.95, bottom=0.05)
                for ax in axs[len(page):, 0]:
                    ax.set_visible(False)
                for ax, b in zip(axs[:, 0], page):
                    m = ok & (bidx == b)[:, None]
                    _plot_panel(ax, sf[m] / 1e6, data[m], err[m], b)
                    ax.axhline(0, color="k", ls=":", lw=0.5)
                    ax.set_ylabel("V²\n" + _label(bkeys[b], names), fontsize=7, rotation=0,
                                  ha="right", va="center")
                    _tidy(ax)
                if xr:
                    axs[0, 0].set_xlim(*xr)
                last = axs[len(page) - 1, 0]
                last.set_xlabel("Spatial Frequency (Mega-Lambda)")
                last.xaxis.set_tick_params(labelbottom=True)
                axs[0, 0].set_title("Visibility-Squared Results", fontsize=9)
                save(fig)

        # 4. closure phase and T3 amplitude per triangle
        if t3 is not None and len(t3):
            tkeys, tidx = _groups(t3["STA_INDEX"])
            okt = _good(t3, "T3PHI", "T3PHIERR")
            for col, ecol, ylab in (("T3PHI", "T3PHIERR", "Closure phase (deg)"),
                                    ("T3AMP", "T3AMPERR", "T3 amplitude")):
                val = np.asarray(t3[col], float)
                e = np.asarray(t3[ecol], float)
                ww = np.broadcast_to(wmu, val.shape)
                phase = col == "T3PHI"
                for page in _pages(len(tkeys), TRI_COLS * TRI_ROWS):
                    fig, axs = plt.subplots(TRI_ROWS, TRI_COLS, figsize=PORTRAIT, squeeze=False,
                                            sharex=True)
                    fig.subplots_adjust(hspace=0.3, wspace=0.35, left=0.09, right=0.98, top=0.94,
                                        bottom=0.06)
                    for ax in axs.flat[len(page):]:
                        ax.set_visible(False)
                    for ax, t in zip(axs.flat, page):
                        m = okt & (tidx == t)[:, None] & np.isfinite(val)
                        _plot_panel(ax, ww[m], val[m], e[m], t, zero=phase,
                                    limits=(-180, 180) if phase else None)
                        ax.axhline(0, color="k", ls="--", lw=0.5)
                        ax.set_title(_label(tkeys[t], names), fontsize=7, pad=2)
                        _tidy(ax, 5)
                    for ax in axs.flat[max(0, len(page) - TRI_COLS):len(page)]:
                        ax.set_xlabel("Wavelength (µm)", fontsize=7)
                        ax.xaxis.set_tick_params(labelbottom=True)
                    for ax in axs[:, 0]:
                        ax.set_ylabel(ylab, fontsize=7)
                    save(fig)

        # 5-7. per time block: rows = baselines/triangles, columns = blocks
        good = {"v2": _good(v2, "VIS2DATA", "VIS2ERR") if v2 is not None and len(v2) else None,
                "t3": _good(t3, "T3PHI", "T3PHIERR") if t3 is not None and len(t3) else None}
        src = ("v2", v2) if good["v2"] is not None else ("t3", t3)
        dt = block_window(src[1]["INT_TIME"], good[src[0]])
        for tab, kind, col, ecol, ylab in ((v2, "v2", "VIS2DATA", "VIS2ERR", "V²"),
                                           (t3, "t3", "T3PHI", "T3PHIERR", "CP"),
                                           (t3, "t3", "T3AMP", "T3AMPERR", "T3amp")):
            if tab is None or not len(tab) or not good[kind].any():
                continue
            keys, gidx = _groups(tab["STA_INDEX"])
            mjd = np.asarray(tab["MJD"], float)
            nchan = good[kind].sum(axis=1)            # kept channel records per row
            rows = nchan > 0
            blk = np.full(len(tab), -1)
            blk[rows] = _time_blocks(mjd[rows], dt)
            val = np.asarray(tab[col], float)
            e = np.asarray(tab[ecol], float)
            okb = good[kind] & np.isfinite(val)
            ww = np.broadcast_to(wmu, val.shape)
            nb = blk.max() + 1
            phase = col == "T3PHI"
            for rpage in _pages(len(keys), ROWS_PER_PAGE):
                for cpage in _pages(nb, BLOCKS_PER_PAGE):
                    nrow = max(len(p) for p in _pages(len(keys), ROWS_PER_PAGE))
                    fig, axs = plt.subplots(nrow, len(cpage), figsize=PORTRAIT,
                                            squeeze=False, sharex=True, sharey="row")
                    fig.subplots_adjust(hspace=0, wspace=0, left=0.15, right=0.98, top=0.94,
                                        bottom=0.05)
                    for ax in axs[len(rpage):].flat:
                        ax.set_visible(False)
                    for i, g in enumerate(rpage):
                        sel = okb & (gidx == g)[:, None]
                        # each row: its own range over the blocks on this page (V2 can
                        # change a lot over the night as the baseline rotates)
                        onpage = sel & np.isin(blk, cpage)[:, None]
                        yl = panel_range(val[onpage], e[onpage], zero=phase,
                                         limits=(-180, 180) if phase else None)
                        for j, b in enumerate(cpage):
                            ax = axs[i, j]
                            m = sel & (blk == b)[:, None]
                            _eb(ax, ww[m], val[m], e[m], g, 4)
                            _mark_outside(ax, ww[m], val[m], g, yl)
                            ax.axhline(0, color="k", ls=":", lw=0.5)
                            _tidy(ax, 3)
                            if i == 0:
                                inb = blk == b     # IDL: mean over the kept channel records
                                ax.set_title(_ut(np.average(mjd[inb], weights=nchan[inb])),
                                             fontsize=7)
                            if j == 0:
                                ax.set_ylabel(f"{ylab}\n" + _label(keys[g], names), fontsize=6,
                                              rotation=0, ha="right", va="center")
                        if yl:
                            axs[i, 0].set_ylim(*yl)
                    from matplotlib.ticker import MaxNLocator
                    for ax in axs[len(rpage) - 1]:
                        ax.set_xlabel("λ (µm)", fontsize=7)
                        ax.xaxis.set_tick_params(labelbottom=True, labelsize=5)
                        ax.xaxis.set_major_locator(MaxNLocator(nbins=3, prune="both"))
                    save(fig)


# --- dispersion validation (docs/gui_plan.md 8.6 item 8) ----------------------------------
def make_dispersion_pdf(path, disp, names, title=""):
    """DISPERSION.<night>.pdf: the dispersion law (dispersion.calibrate_phases output)
    proven on the night's calibrators and internal source. Pages: the law and a per-
    baseline table; curvature against differential air path with the model; residual
    phase against wavelength after the full model; group delay removed against time;
    the fibre polynomials (STS against calibrators)."""
    plt = _plt()
    from matplotlib.backends.backend_pdf import PdfPages

    rows, law, diag, rec = disp["rows"], disp["law"], disp["diag"], disp["records"]
    x, wmu = rows["x"], rows["wave_um"]
    edge = float(np.max(np.abs(x)))
    sel_cal, sel_sts = diag["sel_cal"], diag["sel_sts"]
    sel_fit = np.concatenate([sel_cal, sel_sts]).astype(int)
    bkeys, bidx = _groups(rows["sta"])
    foot = str(path)

    def save(fig):
        fig.suptitle(f"dispersion model   {title}", fontsize=11, y=0.985)
        _footer(fig, foot)
        pdf.savefig(fig)
        plt.close(fig)

    def rms(res, valid):
        v = res[valid]
        return float(np.sqrt(np.mean(v ** 2))) if len(v) else np.nan

    with PdfPages(path) as pdf:
        # 1. the law and the per-baseline table
        fig = plt.figure(figsize=PORTRAIT)
        lines = [f"P = {law['pressure_mbar']:.0f} mbar, T = {law['temp_k']:.0f} K (laboratory, fixed); "
                 f"Q = {law['q_gm3']:.2f} +- {law['q_err']:.2f} g/m3 (water vapour, fitted)",
                 f"fibre polynomial from {law['fibre_source']} (orders {law['fibre_orders']}, "
                 f"sigma0 = {law['sigma0']:.4f} 1/um; reference station {law['tels'][0]})",
                 f"law fitted on {law['n_cal_used']} of {law['n_cal_rows']} calibrator records and "
                 f"{law['n_sts_used']} of {law['n_sts_rows']} STS records; reduced chi2 {law['red_chi2']:.2f}",
                 f"per-record cleanup: group delay + offset ({int((rec['METHOD'] == 'GD+OFFSET').sum())} records), "
                 f"offset only ({int((rec['METHOD'] == 'OFFSET').sum())}); model {law['version']}",
                 "air check: curvature per metre of air path on the calibrators, measured "
                 f"{law['air_check']['measured']:.0f} +- {law['air_check']['error']:.0f} deg/um^2, "
                 f"model {law['air_check']['model']:.0f} ({law['air_check']['n']} records)",
                 "", "records used in the law per baseline (calibrators / STS) and the rms of their phases",
                 "after the group delay, after the air term and after the fibre term (deg); chi2/dof of",
                 "their per-record cleanup with the pipeline's errors",
                 "baseline      n_cal   n_sts   after GD   after air   after fibre   chi2/dof"]
        used = diag["used"]
        for b, key in enumerate(bkeys):
            inb = np.flatnonzero(bidx == b)
            ic, is_ = np.intersect1d(inb, sel_cal), np.intersect1d(inb, sel_sts)
            ic, is_ = ic[used[ic]], is_[used[is_]]
            both = np.concatenate([ic, is_]).astype(int)
            v = rows["valid"][both]
            chi = rec["CHI2"][both].sum() / max(rec["NDOF"][both].sum(), 1)
            lines.append(f"{_label(key, names):<12} {len(ic):5d} {len(is_):7d}   "
                         f"{rms(diag['resid_gd'][both], v):8.2f} {rms(diag['resid_air'][both], v):11.2f} "
                         f"{rms(diag['resid_full'][both], v):11.2f}   {chi:9.2f}")
        lines += ["", "fixed air path per station (m, sky beam minus STS beam, reference 0):",
                  "   " + ", ".join(f"{names.get(t, t)} {v:+.1f} +- {law['airpath0_err'][t]:.1f}"
                                    for t, v in law["airpath0"].items()),
                  "atmospheric air term (h_A - h_B) / sin(alt): " + (
                      "on; station heights (m) " + ", ".join(f"{names.get(t, t)} {h:+.1f}" for t, h in law["heights"].items())
                      if law.get("atmosphere") == "HEIGHT" else "off (no heights / generic instrument)"),
                  "", "fibre terms per station (deg at the band edge, x = %.3f 1/um): quadratic, cubic" % edge]
        alt = law.get("theta_cals")
        from .dispersion import _fibre_dict
        fib_err = (_fibre_dict(np.sqrt(np.abs(np.diag(law["cov_sts"]))), law["names"], law["tels"], law["fibre_orders"])
                   if "cov_sts" in law else law["fibre_err"])
        for tel in law["tels"]:
            f, fe = law["fibre"][tel], fib_err[tel]
            txt = "  ".join(f"{c * edge ** j:7.2f} +- {e * edge ** j:5.2f}" for c, e, j in zip(f, fe, law["fibre_orders"]))
            line = f"station {names.get(tel, tel):<4} {law['fibre_source']}: {txt}"
            if alt is not None:
                from .dispersion import _fibre_dict
                fa = _fibre_dict(alt, law["names"], law["tels"], law["fibre_orders"])[tel]
                line += "   CALS: " + "  ".join(f"{c * edge ** j:7.2f}" for c, j in zip(fa, law["fibre_orders"]))
            lines.append(line)
        fig.text(0.06, 0.93, "\n".join(lines), family="monospace", fontsize=7.5, va="top")
        save(fig)

        # 2. curvature against differential air path, per baseline
        q_scale = edge ** 2       # deg/um^-2 -> deg at the band edge
        per = 15
        for page in range(0, len(bkeys), per):
            keys = list(range(page, min(page + per, len(bkeys))))
            ncol, nrow = 3, int(np.ceil(len(keys) / 3))
            fig, axs = plt.subplots(nrow, ncol, figsize=PORTRAIT, squeeze=False)
            fig.subplots_adjust(left=0.08, right=0.98, top=0.93, bottom=0.06, hspace=0.35, wspace=0.3)
            used = diag["used"]
            for n, b in enumerate(keys):
                ax = axs[n // ncol, n % ncol]
                inb = np.flatnonzero(bidx == b)
                ic, is_ = np.intersect1d(inb, sel_cal), np.intersect1d(inb, sel_sts)
                dl = rows["airpath"] + rows.get("airpath_atm", 0.0)      # delay lines + atmosphere
                qd, qm = diag["quad_data"] * q_scale, diag["quad_model"] * q_scale
                iu, ix = ic[used[ic]], ic[~used[ic]]
                ax.plot(dl[iu], qd[iu], **_marker(b, 3))
                ax.plot(dl[ix], qd[ix], marker=".", ls="none", color="0.6", ms=3)
                if len(is_):
                    ax.plot(dl[is_], qd[is_], marker="x", ls="none", color="0.3", ms=4)
                if len(ic):
                    o = np.argsort(dl[ic])
                    ax.plot(dl[ic][o], qm[ic][o], color="k", lw=0.8)
                res = (qd - qm)[iu]
                res = res[np.isfinite(res)]
                ax.set_title(f"{_label(bkeys[b], names)}  rms {np.sqrt(np.mean(res ** 2)) if len(res) else np.nan:.1f} deg",
                             fontsize=8)
                ax.set_xlabel("differential air path (m)", fontsize=7)
                ax.set_ylabel("quadratic term at band edge (deg)", fontsize=7)
                fin = iu[np.isfinite(qd[iu])]
                if len(fin):
                    lo, hi = np.percentile(qd[fin], [2, 98])
                    pad = 0.3 * (hi - lo) + 2.0
                    lim = (min(lo, np.nanmin(qm[ic])) - pad, max(hi, np.nanmax(qm[ic])) + pad)
                    if np.all(np.isfinite(lim)):
                        ax.set_ylim(*lim)
                _tidy(ax)
            for n in range(len(keys), nrow * ncol):
                axs[n // ncol, n % ncol].set_axis_off()
            fig.text(0.5, 0.955, "x^2 coefficient of a polynomial fitted to each calibrator record (symbols; grey: "
                     "left out of the law; STS crosses at 0) and the law (line: air at P, T, Q, fixed air "
                     "paths, fibre term)", ha="center", fontsize=8)
            save(fig)

        # 3. residual phase against wavelength after the full model
        for page in range(0, len(bkeys), per):
            keys = list(range(page, min(page + per, len(bkeys))))
            ncol, nrow = 3, int(np.ceil(len(keys) / 3))
            fig, axs = plt.subplots(nrow, ncol, figsize=PORTRAIT, squeeze=False)
            fig.subplots_adjust(left=0.08, right=0.98, top=0.93, bottom=0.06, hspace=0.35, wspace=0.3)
            for n, b in enumerate(keys):
                ax = axs[n // ncol, n % ncol]
                inb = np.intersect1d(np.flatnonzero(bidx == b), sel_fit)
                res = np.where(rows["valid"][inb], diag["resid_full"][inb], np.nan)
                for r in res:
                    ax.plot(wmu, r, color=_colour(b), lw=0.4, alpha=0.35)
                if len(inb):
                    with np.errstate(all="ignore"):
                        m, sd = np.nanmean(res, axis=0), np.nanstd(res, axis=0)
                    ax.errorbar(wmu, m, sd, color="k", lw=1.0, capsize=2)
                    ax.set_title(f"{_label(bkeys[b], names)}  rms {rms(diag['resid_full'][inb], rows['valid'][inb]):.1f} deg",
                                 fontsize=8)
                ax.axhline(0, color="0.5", lw=0.5)
                ax.set_xlabel("wavelength (um)", fontsize=7)
                ax.set_ylabel("residual phase (deg)", fontsize=7)
                _tidy(ax)
            for n in range(len(keys), nrow * ncol):
                axs[n // ncol, n % ncol].set_axis_off()
            fig.text(0.5, 0.955, "calibrator and STS phases after group delay, air, fibre and offset removal "
                     "(thin: records; black: mean +- rms per channel)", ha="center", fontsize=8)
            save(fig)

        # 4. group delay removed against time (all stars), per baseline
        stars = sorted(set(rows["target"].tolist()))
        for page in range(0, len(bkeys), per):
            keys = list(range(page, min(page + per, len(bkeys))))
            ncol, nrow = 3, int(np.ceil(len(keys) / 3))
            fig, axs = plt.subplots(nrow, ncol, figsize=PORTRAIT, squeeze=False)
            fig.subplots_adjust(left=0.08, right=0.98, top=0.93, bottom=0.06, hspace=0.35, wspace=0.3)
            for n, b in enumerate(keys):
                ax = axs[n // ncol, n % ncol]
                inb = np.flatnonzero(bidx == b)
                for i, star in enumerate(stars):
                    sel = inb[rows["target"][inb] == star]
                    if len(sel):
                        ax.plot((rows["mjd"][sel] % 1) * 24.0, rec["GD"][sel], **_marker(i, 3), label=star)
                ax.axhline(0, color="0.5", lw=0.5)
                ax.set_title(_label(bkeys[b], names), fontsize=8)
                ax.set_xlabel("UT (h)", fontsize=7)
                ax.set_ylabel("group delay removed (um)", fontsize=7)
                _tidy(ax)
            for n in range(len(keys), nrow * ncol):
                axs[n // ncol, n % ncol].set_axis_off()
            if len(stars):
                h, l = axs[0, 0].get_legend_handles_labels()
                fig.legend(h, l, loc="upper right", fontsize=6, frameon=False, ncol=min(len(stars), 6))
            fig.text(0.5, 0.955, "residual group delay per record (NS_MI_GDT.GD), after the air term",
                     ha="center", fontsize=8)
            save(fig)

        # 5. fibre polynomials per station
        fig, axs = plt.subplots(2, 3, figsize=PORTRAIT, squeeze=False)
        fig.subplots_adjust(left=0.08, right=0.98, top=0.9, bottom=0.08, hspace=0.35, wspace=0.3)
        basis = diag["basis"]
        sign = disp["law"].get("phase_sign", 1.0)
        for n, tel in enumerate(law["tels"]):
            if n >= 6:
                break
            ax = axs[n // 3, n % 3]
            fib = basis @ law["fibre"][tel]
            ax.plot(wmu, fib, color="k", lw=1.0, label=f"fibre ({law['fibre_source']})")
            if law["fibre_source"] == "STS":
                ax.plot(wmu, fib + sign * law["airpath0"][tel] * diag["dry"], color="k", lw=1.0, ls=":",
                        label=f"+ fixed air path {law['airpath0'][tel]:+.1f} m")
            if alt is not None:
                from .dispersion import _fibre_dict
                ax.plot(wmu, basis @ _fibre_dict(alt, law["names"], law["tels"], law["fibre_orders"])[tel], color=_colour(1),
                        lw=1.0, ls="--", label="calibrators alone")
            ax.axhline(0, color="0.5", lw=0.5)
            ax.set_title(f"station {names.get(tel, tel)}", fontsize=8)
            ax.set_xlabel("wavelength (um)", fontsize=7)
            ax.set_ylabel("fibre phase term (deg)", fontsize=7)
            ax.legend(fontsize=6, frameon=False)
            _tidy(ax)
        fig.text(0.5, 0.94, "sky-beam phase term per station (reference station 0): fibre from the STS, plus the "
                 "fixed air path, against the calibrators' own polynomial", ha="center", fontsize=8)
        save(fig)
