"""Transfer function (mircx_cal.script section G, line 895: mircx_transferfunction).

Fixed path, built per cell (GUI phase G0, docs/gui_plan.md section 8). The IDL-exact
version lives frozen in legacy/transfer.py and is not used here.

Methods ported from (IDL file, lines): MIRCX/DRS/mircx_transferfunction.pro (1-1338:
types, systematics, per-channel loop, leave-one-out), mircx_calibmodels.pro (1-120),
mircx_calc_syserr.pro (1-37), mircx_v2_calchunkavg.pro (1-76), mircx_t3_calchunkavg.pro
(1-89), mircxblocksplitter.pro (1-30), mircx_smartgroups.pro (1-110), caltables_vis2_v2.pro
(1-130), caltables_t3_v2.pro (1-150), mircx_complex_avg.pro (1-50);
Libraries/OI-Fitting/uv_uniform_ellipse.pro (1-62); OI-data/wtd_mean.pro (1-27),
angle_diff.pro (1-44); JDM_Misc/mod360.pro (1-10). Differences from IDL are listed in
docs/decisions.md (section G and "G0 engine").

Structure. A *cell* is (data kind, baseline or triangle, spectral channel). `transfer_cell`
computes one cell from its own records, models and a random generator seeded from
(night seed, kind, stations, channel), so a cell recomputed alone is bit-identical to the
same cell in a full run. `transfer_function` loops over the cells of a night and keeps
results in an optional cache keyed by every input of the cell. Everything is float64; the
random draws come from a `NumpyRNG` (randomn/randomu, any shape).
"""
import hashlib
import logging
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool

import numpy as np
from scipy.special import j1

log = logging.getLogger(__name__)

MAS2RAD = 4.8481368110953594e-09       # JDM_Misc/mas2rad.pro
V2_COLS = ("VIS2DATA", "VIS2ERR")
T3_COLS = ("T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR")
VIS_COLS = ("VISAMP", "VISAMPERR")
VPHI_COLS = ("VISPHI", "VISPHIERR")
# kinds: v2, t3 (IDL); vis = VISAMP calibrated like V2 and vphi = VISPHI calibrated like
# T3PHI with unit amplitude (both not in IDL, docs/methods.md section 10); vis and vphi
# are the same records (flat OI_VIS) with their own flags, cells and seeds
KIND_COLS = {"v2": V2_COLS, "t3": T3_COLS, "vis": VIS_COLS, "vphi": VPHI_COLS}
CELL_COLS = ("TIME", "MJD", "ALT", "AZ", "TARGET", "TYPE", "FLAG")
MINWTS = np.exp(-9.0)                  # caltables: no penalty beyond 3 smoothing lengths
V2_ERR_FLOOR = 0.025                   # caltables_vis2_v2.pro line 60
# VISAMP (not in IDL): the V2 machinery on |V| = sqrt(V2 model); fractional errors of an
# amplitude are half those of V2, so its floors are half (docs/decisions.md, G4b step 1)
ERR_FLOOR = {"v2": V2_ERR_FLOOR, "vis": V2_ERR_FLOOR / 2}
SYS_MINERR = {"v2": 0.01, "t3": 0.03, "vis": 0.005}     # mircx_transferfunction.pro
T3_SWITCH_SCALES = (10.0, 90.0)        # mircx_transferfunction.pro: median CP error > 10 deg


# --- random numbers ------------------------------------------------------------------
class NumpyRNG:
    """Seeded generator with the randomn(shape=None)/randomu(shape) interface."""

    def __init__(self, seed=None):
        self.g = np.random.default_rng(seed)

    def randomn(self, n=None):
        return float(self.g.standard_normal()) if n is None else self.g.standard_normal(n)

    def randomu(self, n):
        return self.g.random(n)


KIND_CODE = {"v2": 1, "t3": 2, "vis": 5, "vphi": 6}
MODEL_CODE = 3
AVERAGE_CODE = 4


def night_seed(seed=None) -> int:
    """The night's seed: the one given, or a fresh value (the caller logs it)."""
    return int(np.random.SeedSequence().entropy % 2 ** 32) if seed is None else int(seed)


def star_code(name: str) -> int:
    """Stable 32-bit code of a star name (for the model seed)."""
    return int.from_bytes(hashlib.blake2b(name.strip().encode(), digest_size=4).digest(),
                          "little")


def cell_rng(seed: int, kind: str, group, channel) -> NumpyRNG:
    """Generator of one cell: seeded from (night seed, kind, station indices, channel), so
    the draws do not depend on which other cells are computed (docs/decisions.md)."""
    return NumpyRNG([int(seed), KIND_CODE[kind]] + [int(s) for s in group] + [int(channel)])


def model_rng(seed: int, star: str) -> NumpyRNG:
    return NumpyRNG([int(seed), MODEL_CODE, star_code(star)])


def average_rng(seed: int) -> NumpyRNG:
    """Generator for the block averaging (calibrate.average) of a night."""
    return NumpyRNG([int(seed), AVERAGE_CODE])


# --- small helpers --------------------------------------------------------------------
def _stdev(x, axis=None):
    """Sample standard deviation (n-1); NaN with fewer than two values."""
    x = np.asarray(x, float)
    n = x.size if axis is None else x.shape[axis]
    if n < 2:
        return np.nan if axis is None else np.full(np.delete(x.shape, axis), np.nan)
    return np.std(x, axis=axis, ddof=1)


def mod360(angles):
    """JDM_Misc/mod360.pro: wrap to [-180, 180)."""
    a = np.asarray(angles, float)
    return np.fmod(np.fmod(a + 180.0, 360.0) + 360.0, 360.0) - 180.0


def angle_diff(a1, a2):
    """OI-data/angle_diff.pro: mod360(a1 - a2)."""
    return mod360(np.asarray(a1, float) - np.asarray(a2, float))


def wtd_mean(vector, error):
    """OI-data/wtd_mean.pro: error-weighted mean; non-positive errors get the mean weight.
    Returns (mean, err)."""
    vector = np.asarray(vector, float)
    error = np.asarray(error, float)
    bad = error <= 0
    w = np.zeros(len(error))
    w[~bad] = 1.0 / error[~bad] ** 2
    if bad.any():
        w[bad] = np.mean(w[~bad]) if (~bad).any() else 1.0
    return np.sum(vector * w) / np.sum(w), 1.0 / np.sqrt(np.sum(w))


# --- calibrator models ----------------------------------------------------------------
def uv_uniform_ellipse(u, v, params):
    """OI-Fitting/uv_uniform_ellipse.pro lines 1-62: visibility and phase (0 or 180) of a
    uniform ellipse; params = [diameter (mas), axis ratio, PA (deg), intercept]."""
    diam, ratio, pa, intercept = (float(p) for p in params)
    u = np.asarray(u, float)
    v = np.asarray(v, float)
    minor = 2.0 * diam / (1.0 + ratio) * MAS2RAD
    major = minor * ratio
    diameter = max(abs(diam), 1e-5) * MAS2RAD
    c, s = np.cos(np.radians(90.0 - pa)), np.sin(np.radians(90.0 - pa))
    uprime = (u * c + v * s) * major / diameter
    vprime = (v * c - u * s) * minor / diameter
    krad = np.hypot(uprime, vprime)
    krad[krad == 0] = 1e-15
    x = np.pi * diameter * krad
    f = 2.0 * j1(x) / x
    phases = np.where(f < 0, 180.0, 0.0)
    visib = (intercept / np.abs(f)) if diam < 0 else np.abs(f) * intercept
    return visib, phases


def _ud_visibility(diams_mas, rad, block=20000):
    """Uniform-disk visibility and phase (0 or 180) for several diameters (mas) at the
    uv radii `rad` (inverse radians): uv_uniform_ellipse with axis ratio 1, PA 0,
    intercept 1, evaluated as a (len(diams), len(rad)) table in blocks of records."""
    diams = np.asarray(diams_mas, float)
    diameter = np.maximum(np.abs(diams), 1e-5) * MAS2RAD
    vis = np.empty((len(diams), len(rad)))
    phase = np.empty_like(vis)
    for a in range(0, len(rad), block):
        r = np.where(rad[a:a + block] == 0, 1e-15, rad[a:a + block])
        x = np.pi * diameter[:, None] * r[None, :]
        f = 2.0 * j1(x) / x
        phase[:, a:a + block] = np.where(f < 0, 180.0, 0.0)
        vis[:, a:a + block] = np.where(diams[:, None] < 0, 1.0 / np.abs(f), np.abs(f))
    return vis, phase


def calibmodels_ud(diam, diam_err, rng, v2uv=None, t3uv=None, nboot=100, visuv=None):
    """MIRCX/DRS/mircx_calibmodels.pro lines 1-120, cal_type 0 (uniform disk).

    v2uv = (u, v); t3uv = (u1, v1, u2, v2, u3, v3) in inverse radians; visuv = (u, v) of
    the OI_VIS records (not in IDL): the amplitude |V| and its error from the same draws. Draw 0 is the
    nominal model; draws 1..nboot perturb the diameter by randomn * diam_err (one
    randomn((nboot, 4)) draw, first column used, as IDL perturbs 4 ellipse parameters
    with sigma 0 for all but the diameter). Returns a dict with the model values and
    their standard deviation over the draws (V2, T3 amplitude); the T3 phase error is the
    standard deviation of angle_diff(draw, nominal).
    """
    diams = np.concatenate([[float(diam)], float(diam) + rng.randomn((nboot, 4))[:, 0] * float(diam_err)])
    out = {}
    if v2uv is not None and len(v2uv[0]):
        vis, _ = _ud_visibility(diams, np.hypot(np.asarray(v2uv[0], float), np.asarray(v2uv[1], float)))
        data = vis ** 2
        out["vis2data"], out["vis2err"] = data[0], _stdev(data, axis=0)
    if t3uv is not None and len(t3uv[0]):
        amp = np.ones((nboot + 1, len(t3uv[0])))
        phi = np.zeros_like(amp)
        for k in range(3):
            v, p = _ud_visibility(diams, np.hypot(np.asarray(t3uv[2 * k], float),
                                                  np.asarray(t3uv[2 * k + 1], float)))
            amp *= v
            phi += p
        phi = mod360(phi)
        out["t3amp"], out["t3amperr"] = amp[0], _stdev(amp, axis=0)
        out["t3phi"] = phi[0]
        out["t3phierr"] = _stdev(angle_diff(phi[1:], phi[:1]), axis=0)
    if visuv is not None and len(visuv[0]):
        vis, _ = _ud_visibility(diams, np.hypot(np.asarray(visuv[0], float), np.asarray(visuv[1], float)))
        out["visamp"], out["visamperr"] = vis[0], _stdev(vis, axis=0)
    return out


def _hash_arrays(h, named):
    for name in sorted(named):
        h.update(name.encode())
        h.update(np.ascontiguousarray(named[name]).tobytes())


def calibrator_models(v2, t3, headers, seed, cache=None, nboot=100, vis=None):
    """mircx_transferfunction.pro lines 56-101: calibrator models and data types.

    Returns a dict {kind: (models, types)} for kind "v2", "t3" and, when `vis` records
    are given, "vis": model arrays over every record (1 and 0 where the star is not a
    calibrator) and the type per record (0 unused, 1 target, 2 calibrator, 3 both).
    Models depend only on (star, diameter, error, uv points, seed, nboot), so they are
    cached under that key when `cache` is given.
    """
    recs = {"v2": v2, "t3": t3}
    if vis is not None:
        recs["vis"] = vis
        recs["vphi"] = vis
    cal = {"v2": {"VIS2DATA": np.ones(len(v2["MJD"])), "VIS2ERR": np.zeros(len(v2["MJD"]))},
           "t3": {c: (np.ones if c == "T3AMP" else np.zeros)(len(t3["MJD"])) for c in T3_COLS}}
    if vis is not None:
        cal["vis"] = {"VISAMP": np.ones(len(vis["MJD"])), "VISAMPERR": np.zeros(len(vis["MJD"]))}
        cal["vphi"] = {"VISPHI": np.zeros(len(vis["MJD"])), "VISPHIERR": np.zeros(len(vis["MJD"]))}
    typ = {k: np.zeros(len(r["MJD"]), int) for k, r in recs.items()}
    names = {"v2": ("vis2data", "vis2err"), "t3": ("t3amp", "t3amperr", "t3phi", "t3phierr"),
             "vis": ("visamp", "visamperr"), "vphi": ()}        # UD: phase model 0
    for h in headers:
        idx = {k: np.flatnonzero(r["TARGET"] == h["source"]) for k, r in recs.items()}
        if h["calib"] == 1:
            i2, i3 = idx["v2"], idx["t3"]
            uv = {"v2uv": (v2["U"][i2], v2["V"][i2]) if len(i2) else None,
                  "t3uv": tuple(t3[k][i3] for k in ("U1", "V1", "U2", "V2", "U3", "V3")) if len(i3) else None}
            if vis is not None and len(idx["vis"]):
                uv["visuv"] = (vis["U"][idx["vis"]], vis["V"][idx["vis"]])
            m = None
            if cache is not None:
                hh = hashlib.blake2b(digest_size=16)
                hh.update(repr(("model", h["source"], float(h["calsize"]),
                                float(h["calsizeerr"]), int(nboot), int(seed))).encode())
                for name, arrs in uv.items():
                    _hash_arrays(hh, {f"{name}{i}": a for i, a in enumerate(arrs or ())})
                key = hh.hexdigest()
                m = cache.get(key)
            if m is None:
                m = calibmodels_ud(h["calsize"], h["calsizeerr"], model_rng(seed, h["source"]),
                                   nboot=nboot, **uv)
                if cache is not None:
                    cache[key] = m
            for k in recs:
                if len(idx[k]):
                    for c, nm in zip(KIND_COLS[k], names[k]):
                        cal[k][c][idx[k]] = m[nm]
                    typ[k][idx[k]] = 2
        if h["target"] == 1:
            for k in recs:
                typ[k][idx[k]] = 3 if h["calib"] == 1 else 1
    return {k: (cal[k], typ[k]) for k in recs}


# --- systematic errors and calibrator chunks ------------------------------------------
def calc_syserr(val, err, minerr=0.0):
    """MIRCX/DRS/mircx_calc_syserr.pro lines 1-37: extra error (absolute, from a grid of
    fractions 0..200% of the weighted mean) giving reduced chi2 = 1; returns (syserr,
    wtdmean). Errors floored at `minerr` for the mean and the chi2 (IDL: mean only)."""
    s, m = calc_syserr_groups(val, err, np.zeros(len(val), int), 1, minerr)
    return float(s[0]), float(m[0])


SYSERR_GRID = np.array([0.0, .01, .025, .05, .1, .2, .5, 1.0, 2])


def calc_syserr_groups(val, err, group, ngroup, minerr):
    """calc_syserr for several calibrator stars at once: `group` is the star code of each
    record (0..ngroup-1), `minerr` a scalar or one floor per group. Returns (syserr,
    wtdmean) arrays per group: NaN for a group without records, 0 and the value for a
    single record (mircx_calc_syserr.pro line 12)."""
    from .deepclean import _interpol
    val = np.asarray(val, float)
    err = np.asarray(err, float)
    group = np.asarray(group, int)
    n = np.bincount(group, minlength=ngroup).astype(float)
    terr = np.maximum(err, np.broadcast_to(np.asarray(minerr, float), (ngroup,))[group])
    good = terr > 0
    w = np.where(good, 1.0 / np.where(good, terr, 1.0) ** 2, 0.0)
    ngood = np.bincount(group, good, minlength=ngroup)
    w_bad = np.bincount(group, w, minlength=ngroup) / np.where(ngood > 0, ngood, 1.0)
    w = np.where(good, w, w_bad[group])
    sw = np.bincount(group, w, minlength=ngroup)
    wmean = np.bincount(group, w * val, minlength=ngroup) / np.where(sw > 0, sw, 1.0)
    errs = wmean[None, :] * SYSERR_GRID[:, None]                       # (grid, groups)
    d2 = (val - wmean[group]) ** 2
    chi2 = np.stack([np.bincount(group, d2 / (terr ** 2 + e[group] ** 2), minlength=ngroup)
                     for e in errs]) / np.where(n > 0, n, 1.0)
    best = np.full(ngroup, np.nan)
    for g in range(ngroup):
        if n[g] > 1:
            best[g] = max(_interpol(errs[:, g], chi2[:, g], 1.0), 0.0)
        elif n[g] == 1:
            best[g] = 0.0
    wmean[n == 0] = np.nan
    return best, wmean


def chunk_ids(mjd, target, gap_min=20.0):
    """Chunk index per record: new chunk at a gap > gap_min minutes or a target change
    (mircx_v2_calchunkavg.pro lines 8-14)."""
    mjd = np.asarray(mjd, float)
    gap = (mjd - np.roll(mjd, 1)) * 24.0 * 60.0
    change = (gap > gap_min) | (np.asarray(target) != np.roll(np.asarray(target), 1))
    change[0] = False
    return np.cumsum(change)


def chunk_blocks(mjd, target, npts=3, gap_min=20.0):
    """Block boundaries of the calibrator records: each chunk (chunk_ids) split into
    <= npts near-equal blocks as MIRCX/DRS/mircxblocksplitter.pro (block k of a chunk of L
    records starts at nint(k L / n), n = min(npts, L)). Returns (starts, ends), inclusive;
    the blocks partition the records in order."""
    chunks = chunk_ids(mjd, target, gap_min)
    cstart = np.flatnonzero(np.r_[True, chunks[1:] != chunks[:-1]])
    lens = np.diff(np.r_[cstart, len(chunks)])
    nsplit = np.minimum(npts, np.maximum(lens, 1))
    rep = np.repeat(np.arange(len(lens)), nsplit)
    k = np.arange(len(rep)) - np.repeat(np.cumsum(nsplit) - nsplit, nsplit)
    i0 = np.floor(k * lens[rep] / nsplit[rep] + 0.5).astype(int)
    i1 = np.r_[i0[1:] - 1, 0]
    last = k == nsplit[rep] - 1
    i1[last] = lens[rep][last] - 1
    return cstart[rep] + i0, cstart[rep] + i1


def wtd_mean_blocks(vector, error, starts):
    """wtd_mean over contiguous blocks starting at `starts` (partition of the records):
    (means, errors) per block."""
    vector = np.asarray(vector, float)
    error = np.asarray(error, float)
    good = error > 0
    w = np.where(good, 1.0 / np.where(good, error, 1.0) ** 2, 0.0)
    n_good = np.add.reduceat(good.astype(float), starts)
    w_bad = np.add.reduceat(w, starts) / np.where(n_good > 0, n_good, 1.0)
    w_bad = np.where(n_good > 0, w_bad, 1.0)
    block = np.repeat(np.arange(len(starts)), np.diff(np.r_[starts, len(vector)]))
    w = np.where(good, w, w_bad[block])
    sw = np.add.reduceat(w, starts)
    return np.add.reduceat(vector * w, starts) / sw, 1.0 / np.sqrt(sw)


def complex_avg_blocks(t3amp, t3amperr, t3phi, t3phierr, starts, ends, rng, n_mc=100):
    """MIRCX/DRS/mircx_complex_avg.pro lines 1-50 for several blocks at once: each block
    (records starts[b]..ends[b] inclusive; the blocks partition the records in order) is
    averaged as complex numbers, with Monte-Carlo errors (n_mc draws) inflated by
    sqrt(chi2) when chi2 > 1.25. Returns four arrays (amp, amperr, phi, phierr) of length
    len(starts).

    Not in IDL: a point with NaN amplitude (amplitude-only invalid, docs/decisions.md G0)
    keeps its phase. The phase average takes it with the block's mean finite amplitude (1
    if none) and no amplitude noise; the amplitude average uses the finite points only
    and is NaN for a block without any."""
    starts, ends = np.asarray(starts, int), np.asarray(ends, int)
    cnt = (ends - starts + 1).astype(float)
    amp, amperr = np.asarray(t3amp, float), np.asarray(t3amperr, float)
    phi, phierr = np.asarray(t3phi, float), np.asarray(t3phierr, float)
    n = len(amp)
    block = np.repeat(np.arange(len(starts)), np.diff(np.r_[starts, n]))
    fin = np.isfinite(amp) & np.isfinite(amperr)
    all_fin = bool(fin.all())
    if all_fin:
        cnt_f, amp_p, amperr_p = cnt, amp, amperr
    else:
        cnt_f = np.add.reduceat(fin.astype(float), starts)
        mean_f = np.add.reduceat(np.where(fin, amp, 0.0), starts) / np.maximum(cnt_f, 1.0)
        amp_p = np.where(fin, amp, np.where(cnt_f > 0, mean_f, 1.0)[block])
        amperr_p = np.where(fin, amperr, 0.0)
    deg = np.pi / 180.0
    cos0, sin0 = amp_p * np.cos(phi * deg), amp_p * np.sin(phi * deg)
    re_p = np.add.reduceat(cos0, starts) / cnt
    im_p = np.add.reduceat(sin0, starts) / cnt
    p0 = np.degrees(np.arctan2(im_p, re_p))
    amp_mc = amp_p + amperr_p * rng.randomn((n_mc, n))
    phi_mc = (phi + phierr * rng.randomn((n_mc, n))) * deg
    cos_mc, sin_mc = amp_mc * np.cos(phi_mc), amp_mc * np.sin(phi_mc)
    re = np.add.reduceat(cos_mc, starts, axis=1) / cnt
    im = np.add.reduceat(sin_mc, starts, axis=1) / cnt
    phi_err = _stdev(angle_diff(np.degrees(np.arctan2(im, re)), p0), axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        chi2_phi = np.add.reduceat((angle_diff(phi, p0[block]) / phierr) ** 2, starts) / cnt
    phi_err = np.where(chi2_phi > 1.25, phi_err * np.sqrt(chi2_phi), phi_err)
    if not all_fin:                       # amplitude from the finite points only
        cos0, sin0 = np.where(fin, cos0, 0.0), np.where(fin, sin0, 0.0)
        cos_mc, sin_mc = np.where(fin, cos_mc, 0.0), np.where(fin, sin_mc, 0.0)
        cnt = np.where(cnt_f > 0, cnt_f, np.nan)
        re = np.add.reduceat(cos_mc, starts, axis=1) / cnt
        im = np.add.reduceat(sin_mc, starts, axis=1) / cnt
    a0 = np.hypot(np.add.reduceat(cos0, starts) / cnt, np.add.reduceat(sin0, starts) / cnt)
    amp_err = _stdev(np.hypot(re, im), axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        chi2_amp = np.add.reduceat(np.where(fin, ((amp - a0[block]) / amperr) ** 2, 0.0),
                                   starts) / cnt
    amp_err = np.where(chi2_amp > 1.25, amp_err * np.sqrt(chi2_amp), amp_err)
    return a0, amp_err, mod360(p0), phi_err


def complex_avg(t3amp, t3amperr, t3phi, t3phierr, rng, n_mc=100):
    """mircx_complex_avg.pro for one set of T3 points: (amp, amperr, phi, phierr)."""
    r = complex_avg_blocks(t3amp, t3amperr, t3phi, t3phierr, [0], [len(t3amp) - 1], rng, n_mc)
    return tuple(float(x[0]) for x in r)


ROBUST_NSIG = 4.0        # complex_avg_robust: clip beyond this x max(error, block scatter)
ROBUST_ERR_FLOOR = 1.0   # complex_avg_robust: phase errors floored at this x the block median


def complex_avg_robust(t3amp, t3amperr, t3phi, t3phierr, rng, n_mc=100):
    """Not in IDL (docs/decisions.md 2026-12-12): average of one block of T3 points that
    survives a few bad records, for the calibrated AVG products of the default path.

    Phase: argument of the sum of unit phasors weighted by 1/error^2, the errors floored
    at ROBUST_ERR_FLOOR x the block's median error (as the V2 average does; pipeline errors
    of noisy records are themselves noisy, so one implausibly small error must not capture
    the average). With 4 or more points, points further than ROBUST_NSIG x max(error,
    robust block scatter) from the median phasor, then from the weighted mean, are dropped
    (two passes, at least 3 points kept). Error: Monte Carlo
    (n_mc draws) of the same estimator, inflated by sqrt(chi2) when chi2 > 1.25.
    Amplitude: as mircx_complex_avg (modulus of the mean complex number) over the kept
    points with a finite amplitude; NaN if none. Returns (amp, amperr, phi, phierr)."""
    amp, amperr = np.asarray(t3amp, float), np.asarray(t3amperr, float)
    phi, phierr = np.asarray(t3phi, float), np.asarray(t3phierr, float)
    n = len(phi)
    deg = np.pi / 180.0
    err = np.maximum(phierr, ROBUST_ERR_FLOOR * np.median(phierr))
    w = 1.0 / err ** 2
    keep = np.ones(n, bool)

    def mean_phase(p, k):
        z = np.sum(w[k] * np.exp(1j * p[..., k] * deg), axis=-1)
        return np.degrees(np.angle(z))

    p0 = mean_phase(phi, keep)
    if n >= 4:
        # start from the median phasor, which bad records cannot move far
        z = np.exp(1j * phi * deg)
        p0 = np.degrees(np.angle(np.median(z.real) + 1j * np.median(z.imag)))
        for _ in range(2):
            resid = np.abs(angle_diff(phi, p0))
            scatter = 1.4826 * np.median(resid[keep])
            new = resid <= ROBUST_NSIG * np.maximum(err, scatter)
            if new.sum() < 3:
                break
            same = np.array_equal(new, keep)
            keep = new
            p0 = mean_phase(phi, keep)
            if same:
                break
    amp_mc = amp + amperr * rng.randomn((n_mc, n))
    phi_mc = phi + err * rng.randomn((n_mc, n))
    phi_err = _stdev(angle_diff(mean_phase(phi_mc, keep), p0))
    chi2 = np.mean((angle_diff(phi[keep], p0) / err[keep]) ** 2)
    if chi2 > 1.25:
        phi_err *= np.sqrt(chi2)
    fin = keep & np.isfinite(amp) & np.isfinite(amperr)
    if not fin.any():
        return np.nan, np.nan, float(mod360(p0)), float(phi_err)
    a0 = abs(np.mean(amp[fin] * np.exp(1j * phi[fin] * deg)))
    a_mc = np.abs(np.mean(amp_mc[:, fin] * np.exp(1j * phi_mc[:, fin] * deg), axis=1))
    amp_err = _stdev(a_mc)
    chi2_a = np.mean(((amp[fin] - a0) / amperr[fin]) ** 2)
    if chi2_a > 1.25:
        amp_err *= np.sqrt(chi2_a)
    return float(a0), float(amp_err), float(mod360(p0)), float(phi_err)


def calchunkavg(recs, npts=3, kind="v2", rng=None, gap_min=20.0):
    """mircx_v2_calchunkavg.pro / mircx_t3_calchunkavg.pro: each calibrator visit (chunk)
    split into <= npts blocks; a block is represented by its middle record with the data
    replaced by the (error-weighted / complex) average. `recs` is a dict of equal-length
    arrays (time-ordered calibrator records); returns the indices of the representative
    records and the averaged values (dict of arrays)."""
    starts, ends = chunk_blocks(recs["MJD"], recs["TARGET"], npts, gap_min)
    rep_idx = (starts + ends) // 2                    # IDL fix(mean([in0, in1]))
    if kind == "vphi":                 # circular, unit amplitude (not IDL)
        r = complex_avg_blocks(np.ones(len(recs["MJD"])), np.zeros(len(recs["MJD"])),
                               recs["VISPHI"], recs["VISPHIERR"], starts, ends, rng)
        out = {"VISPHI": r[2], "VISPHIERR": r[3]}
    elif kind != "t3":
        d, e = KIND_COLS[kind]
        out = dict(zip((d, e), wtd_mean_blocks(recs[d], recs[e], starts)))
    else:
        r = complex_avg_blocks(recs["T3AMP"], recs["T3AMPERR"], recs["T3PHI"], recs["T3PHIERR"],
                               starts, ends, rng)
        out = dict(zip(T3_COLS, r))
    return rep_idx, out


def smartgroups(times, max_time, dtimes=None):
    """MIRCX/DRS/mircx_smartgroups.pro lines 1-110 (non-adaptive): group sorted times
    (with optional durations `dtimes`) into runs spanning at most max_time, then
    rebalance groups smaller than 0.4 x the median group size with their neighbour."""
    times0 = np.asarray(times, float)
    n = len(times0)
    groups = np.zeros(n, int)
    if n == 1:
        return groups
    insort = np.argsort(times0, kind="stable")
    t = times0[insort]
    dt = np.zeros(n) if dtimes is None else np.asarray(dtimes, float)[insort]
    start, end = t - dt / 2, t + dt / 2
    groups[:] = -1
    g = 0
    groups[0] = 0
    for i in range(1, n):
        first = np.flatnonzero(groups == g)[0]
        if t[i] + dt[i] / 2 - (t[first] - dt[first] / 2) <= max_time:
            groups[i] = g
        else:
            g += 1
            groups[i] = g
    numper = np.array([np.sum(groups == i) for i in range(g + 1)])
    med = np.median(numper) if len(numper) % 2 else np.sort(numper)[len(numper) // 2]
    small = [i for i in range(g + 1) if numper[i] <= .4 * med and i > 0]
    for s in small:
        in0 = np.flatnonzero(groups == s - 1)
        in1 = np.flatnonzero(groups == s)
        big = np.concatenate([in0, in1])
        m = len(big)
        diff = np.full(m - 1, n)
        for j in range(1, m):
            if (end[big[j - 1]] - start[big[0]] <= max_time) and (end[big[-1]] - start[big[j]] <= max_time):
                diff[j - 1] = abs(j - (m - j))
        if diff.min() < n:
            best = int(np.flatnonzero(diff == diff.min())[0])
            groups[big[0]:big[best] + 1] = s - 1
            groups[big[best + 1]:big[-1] + 1] = s
    out = np.zeros(n, int)
    out[insort] = groups
    return out


# --- transfer function at the target points (vectorised) ------------------------------
def _sky_angle(alt_c, az_c, alt_t, az_t):
    """Angle (deg) between calibrator and target directions (caltables lines 40-46)."""
    d = np.pi / 180.0
    c = (np.sin(alt_c * d) * np.sin(alt_t * d)
         + np.cos(alt_c * d) * np.cos(alt_t * d) * np.cos((az_c - az_t) * d))
    return np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))


def weight_matrix(tgt, cal, time_scale, sky_scale):
    """Time x sky weights (targets x calibrator chunks): Gaussians in time (hours) and in
    angular distance (deg), each floored at exp(-9). tgt/cal carry TIME (s), ALT, AZ."""
    dt = (tgt["TIME"][:, None] - cal["TIME"][None, :]) / 3600.0
    wt = np.maximum(np.exp(-dt ** 2 / time_scale ** 2), MINWTS)
    ang = _sky_angle(cal["ALT"][None, :], cal["AZ"][None, :], tgt["ALT"][:, None], tgt["AZ"][:, None])
    wa = np.maximum(np.exp(-ang ** 2 / sky_scale ** 2), MINWTS)
    return wt * wa


def _per_star(w, star, nstar, tot):
    """Row fraction per calibrator star (targets x nstar); star: integer code per chunk."""
    onehot = np.zeros((len(star), nstar))
    onehot[np.arange(len(star)), star] = 1.0
    return (w @ onehot) / tot[:, None]


def _bootstrap_resample(w, rng, nsamps, nvals):
    """Bootstrap index draws and the resampled weight matrix (targets x samples x chunks)."""
    inb = np.minimum((nvals * rng.randomu((nsamps, nvals))).astype(int), nvals - 1)
    return inb, w[:, inb]


def _star_codes(cal):
    """Integer code per chunk and the number of stars: cal["STAR"] (codes, as transfer_cell
    passes) or cal["TARGET"] (names)."""
    if "STAR" in cal:
        star = np.asarray(cal["STAR"], int)
        return star, int(cal.get("NSTAR", star.max() + 1))
    names, inv = np.unique(cal["TARGET"], return_inverse=True)
    return np.asarray(inv).ravel(), len(names)


def caltables_vis2(tgt, cal, model, sysv, time_scale, sky_scale, rng, nsamps=20,
                   errweight=True, cols=V2_COLS, err_floor=V2_ERR_FLOOR):
    """MIRCX/DRS/caltables_vis2_v2.pro lines 1-130, vectorised: V2 transfer function at
    each target point = weighted mean of calibrator value/model (time, sky and 1/err^2
    weights) with a bootstrap error (nsamps draws over the chunks, each draw also
    perturbing the values by their measurement and systematic errors).

    tgt: dict of arrays TIME (s), ALT, AZ; cal: the same plus VIS2DATA, VIS2ERR (chunk
    averages) and the star of each chunk, either TARGET (names) or STAR (integer codes,
    with NSTAR); model/sysv: the calibrator model and systematic arrays (VIS2DATA,
    VIS2ERR) at the chunks. Returns a dict: value, err (per target), shares (targets x
    stars: weight fraction per calibrator star), dfrac (targets x stars: fractional change
    of the value for a 1-sigma change of that star's diameter; docs/methods.md section 7).
    Not in IDL: shares, dfrac, the diameter term left out of the bootstrap; cols and
    err_floor make the same machinery calibrate VISAMP (cols VIS_COLS, floor halved).
    """
    star, nstar = _star_codes(cal)
    d, e = cols
    val = cal[d] / model[d]
    pe1 = np.abs(cal[e] / cal[d])
    pe2 = np.abs(model[e] / model[d])
    val_err = val * pe1
    diam_err = val * pe2
    sys_err = sysv[e] / sysv[d] * val
    raw = np.hypot(val * np.hypot(pe1, pe2), sys_err)
    err = np.maximum(raw, err_floor)
    w = weight_matrix(tgt, cal, time_scale, sky_scale)
    if errweight:
        w = w / err ** 2
    tot = np.sum(w, axis=1)
    value = (w @ val) / tot
    shares = _per_star(w, star, nstar, tot)
    # errors scale with val above the floor, so the weights move with the values:
    # dT = sum w dval (1 - 2 (val - T) / val) / sum w, with dval = diam_err
    lever = np.where((errweight & (raw > err_floor))[None, :],
                     1.0 - 2.0 * (val[None, :] - value[:, None]) / val[None, :], 1.0)
    safe = np.where(value == 0, 1.0, value)
    dfrac = _per_star(w * diam_err[None, :] * lever, star, nstar, tot) / safe[:, None]
    dfrac[value == 0] = 0.0
    nvals = len(val)
    val0 = val[None, :] + val_err[None, :] * rng.randomn((nsamps, nvals)) \
        + sys_err[None, :] * rng.randomn(nsamps)[:, None]
    inb, wb = _bootstrap_resample(w, rng, nsamps, nvals)
    results = np.einsum("tsc,sc->st", wb, np.take_along_axis(val0, inb, axis=1)) / np.sum(wb, axis=2).T
    return {"value": value, "err": _stdev(results, axis=0), "shares": shares, "dfrac": dfrac}


def caltables_t3(tgt, cal, model, sysv, time_scale, sky_scale, rng, nsamps=20, errweight=True):
    """MIRCX/DRS/caltables_t3_v2.pro lines 1-150, vectorised: complex weighted mean of
    calibrator T3AMP/model and T3PHI - model, weights time, sky and 1/T3PHIERR^2 (IDL:
    sqrt of normalised T3AMP- and T3PHI-error weights); bootstrap errors as caltables_vis2.
    Returns a dict: amp, amperr, phi, phierr (per target), shares, dfrac (amplitude
    only: UD closure-phase models carry no diameter error).

    Chunks with NaN amplitude (amplitude-only invalid) count for the phase with the mean
    finite amplitude and are left out of the amplitude, which is NaN without any."""
    star, nstar = _star_codes(cal)
    deg = np.pi / 180.0
    va = cal["T3AMP"] / model["T3AMP"]
    vp = cal["T3PHI"] - model["T3PHI"]
    pe1 = np.abs(cal["T3AMPERR"] / cal["T3AMP"])
    pe2 = np.abs(model["T3AMPERR"] / model["T3AMP"])
    sys_a = sysv["T3AMPERR"] / sysv["T3AMP"] * va
    p_err = np.hypot(cal["T3PHIERR"], model["T3PHIERR"])
    w = weight_matrix(tgt, cal, time_scale, sky_scale)
    if errweight:
        w = w / p_err ** 2
    tot = np.sum(w, axis=1)
    fin = np.isfinite(va) & np.isfinite(pe1) & np.isfinite(sys_a)
    if fin.all():
        va_p, va_err_p, sys_p, w_a, tot_a = va, va * pe1, sys_a, w, tot
    else:
        va_p = np.where(fin, va, np.mean(va[fin]) if fin.any() else 1.0)
        va_err_p, sys_p = np.where(fin, va * pe1, 0.0), np.where(fin, sys_a, 0.0)
        w_a = w * fin[None, :]
        tot_a = np.sum(w_a, axis=1)
        tot_a[tot_a == 0] = np.nan
    cosp, sinp = np.cos(vp * deg), np.sin(vp * deg)
    cval_p = ((w @ (va_p * cosp)) + 1j * (w @ (va_p * sinp))) / tot
    cval_a = ((w_a @ np.where(fin, va * cosp, 0.0)) + 1j * (w_a @ np.where(fin, va * sinp, 0.0))) / tot_a
    amp = np.abs(cval_a)
    shares = _per_star(w, star, nstar, tot)
    # |complex mean| changes by sum w va pe2 cos(phi - phi_mean) / sum w
    proj = np.cos(vp[None, :] * deg - np.angle(cval_a)[:, None])
    safe = np.where(np.isfinite(amp) & (amp != 0), amp, 1.0)
    dfrac = _per_star(w_a * np.where(fin, va * pe2, 0.0)[None, :] * proj, star, nstar, tot_a) / safe[:, None]
    dfrac[amp == 0] = 0.0
    nvals = len(va)
    va0 = np.abs(va_p[None, :] + va_err_p[None, :] * rng.randomn((nsamps, nvals))
                 + sys_p[None, :] * rng.randomn(nsamps)[:, None])
    vp0 = (vp[None, :] + cal["T3PHIERR"][None, :] * rng.randomn((nsamps, nvals))) * deg
    inb, wb = _bootstrap_resample(w, rng, nsamps, nvals)
    z0 = np.take_along_axis(va0 * np.exp(1j * vp0), inb, axis=1)
    res_p = np.einsum("tsc,sc->st", wb, z0) / np.sum(wb, axis=2).T
    if fin.all():
        res_a = res_p
    else:
        wba = w_a[:, inb]
        res_a = np.einsum("tsc,sc->st", wba, np.where(fin[inb], z0, 0.0)) / np.sum(wba, axis=2).T
    phi = np.degrees(np.angle(cval_p))
    return {"amp": amp, "amperr": _stdev(np.abs(res_a), axis=0), "phi": mod360(phi),
            "phierr": _stdev(angle_diff(np.degrees(np.angle(res_p)), phi[None, :]), axis=0),
            "shares": shares, "dfrac": dfrac}


# --- one cell -------------------------------------------------------------------------
ERR_ZERO_COL = {"v2": "VIS2ERR", "t3": "T3PHIERR", "vis": "VISAMPERR", "vphi": "VISPHIERR"}   # leave-one-out impossible
def _station_matrix(sta_index):
    sta = np.asarray(sta_index)
    if sta.dtype == object:
        sta = np.vstack([np.asarray(x) for x in sta])
    return sta.astype(np.int64)


def cell_index(recs):
    """The cells of a night's records: list of (stations, channel, row indices), sorted by
    station indices then WAVE_ID. `stations` is the tuple of STA_INDEX values."""
    sta = _station_matrix(recs["STA_INDEX"])
    cols = [sta[:, k] for k in range(sta.shape[1])] + [np.asarray(recs["WAVE_ID"], np.int64)]
    key = np.zeros(len(sta), np.int64)
    for c in cols:                              # mixed radix, most significant first
        key = key * (int(c.max()) + 1) + c
    uniq, first, inv = np.unique(key, return_index=True, return_inverse=True)
    inv = np.asarray(inv).ravel()
    order = np.argsort(inv, kind="stable")
    bounds = np.searchsorted(inv[order], np.arange(len(uniq) + 1))
    return [(tuple(int(c[f]) for c in cols[:-1]), int(cols[-1][f]), order[bounds[i]:bounds[i + 1]])
            for i, f in enumerate(first)]


def cell_key(kind, group, wave, recs, models, headers, scales, nsamps, seed, any_cal=True):
    """Cache key of one cell: a hash of everything transfer_cell reads."""
    h = hashlib.blake2b(digest_size=16)
    hdr = tuple((str(x["source"]), int(x["calib"]), int(x["target"])) for x in headers)
    h.update(repr((kind, tuple(int(g) for g in group), int(wave), hdr,
                   tuple(float(s) for s in scales), int(nsamps), int(seed),
                   bool(any_cal))).encode())
    _hash_arrays(h, recs)
    _hash_arrays(h, models)
    return h.hexdigest()


def transfer_cell(kind, recs, group, wave, headers, models, scales, rng, nsamps=20,
                  any_cal=True):
    """mircx_transferfunction.pro lines 500-700 and 1080-1230 (one baseline or triangle and
    channel), fixed path: the transfer function of one cell.

    kind: "v2", "t3", "vis" (VISAMP, calibrated like V2) or "vphi" (VISPHI, like T3PHI
    with unit amplitude and the T3 scales); recs: dict of the cell's arrays (TIME s, MJD, ALT, AZ, TARGET,
    TYPE, FLAG and the data columns); group: station indices; wave: channel id (both only
    name the cell); headers: dicts with source, calib, target (order sets the order of the
    leave-one-out evaluations); models: calibrator model arrays over the cell's records;
    scales: (time scale h, sky scale deg); rng: the cell's generator (cell_rng);
    any_cal: whether the night has calibrators at all for this kind (line 480: without
    any, nothing is flagged and the transfer function is 1).

    Steps: records with no calibrator in the cell are flagged; a systematic error per
    calibrator star (calc_syserr, twice); the transfer function at every unflagged record
    of a target or calibrator star from the chunk averages of all calibrators; for T3, if
    the median phase error exceeds 10 deg, again with the 10 h / 90 deg scales; then each
    star that is both target and calibrator is re-evaluated without itself at doubled
    scales (leave-one-out), or, with no other calibrator, its error column is zeroed.

    Returns a dict over the cell's records: xfer and sys (dicts of columns; records not
    evaluated keep a copy of the data, as before), flag (updated), err_zero (bool),
    share and dfrac (object arrays: {calibrator: fraction} or None), scales (the ones
    last used).
    """
    cols = KIND_COLS[kind]
    n = len(recs["MJD"])
    flag = np.array(recs["FLAG"], bool)
    typ = np.asarray(recs["TYPE"], int)
    names = np.asarray(recs["TARGET"])
    stars = np.array(sorted({h["source"] for h in headers if h["calib"] == 1}))
    code = np.full(n, -1)                   # calibrator star index per record, -1 otherwise
    for j, star in enumerate(stars):
        code[names == star] = j
    data = {c: np.array(recs[c], float) for c in cols}
    xfer = {c: data[c].copy() for c in cols}
    sysd = {c: data[c].copy() for c in cols}
    share = np.empty(n, object)
    dfr = np.empty(n, object)
    share[:], dfr[:] = None, None
    err_zero = np.zeros(n, bool)
    ts0, ss0 = scales
    state = {"ts": ts0, "ss": ss0}
    out = {"xfer": xfer, "sys": sysd, "flag": flag, "err_zero": err_zero, "share": share,
           "dfrac": dfr, "scales": (ts0, ss0)}
    base = ~flag
    sel_in = np.flatnonzero(base & (typ != 0))
    sel_c = np.flatnonzero(base & (typ >= 2))
    if len(sel_c) == 0:
        if any_cal:
            flag[base & ((typ == 1) | (typ == 3))] = True
        return out
    key_d, key_e = cols[:2]
    if kind != "vphi":                  # systematic amplitude error per calibrator star
        minerr = SYS_MINERR[kind]
        sel_m = sel_c[code[sel_c] >= 0]                      # modelled calibrator records
        sel_s = sel_m[np.isfinite(data[key_d][sel_m])]       # ... with a finite amplitude
        v = data[key_d][sel_s] / models[key_d][sel_s]
        e = data[key_e][sel_s] / models[key_d][sel_s]
        s0, _ = calc_syserr_groups(v, e, code[sel_s], len(stars), minerr)
        s1, wm = calc_syserr_groups(v, e, code[sel_s], len(stars), np.nan_to_num(s0))
        sysd[key_e][sel_m], sysd[key_d][sel_m] = s1[code[sel_m]], wm[code[sel_m]]   # NaN: no finite point
    evals = []                              # (targets, shares, dfrac) per evaluation
    owner = np.full(n, -1)                  # which evaluation a record's shares come from

    def xfer_at(sel_tgt, sel_cal, ts, ss):
        crec = {c: data[c][sel_cal] for c in cols}
        crec["MJD"], crec["TARGET"] = recs["MJD"][sel_cal], names[sel_cal]
        rep, avg = calchunkavg(crec, npts=3, kind=kind, rng=rng)
        ridx = sel_cal[rep]
        cal = {c: recs[c][ridx] for c in ("TIME", "ALT", "AZ")}
        cal["STAR"], cal["NSTAR"] = code[ridx], len(stars)
        cal.update(avg)
        model = {c: models[c][ridx] for c in cols}
        sysv = {c: sysd[c][ridx] for c in cols}
        tgt = {c: recs[c][sel_tgt] for c in ("TIME", "ALT", "AZ")}
        if kind == "vphi":              # T3PHI machinery with unit amplitudes
            one, zero = np.ones(len(ridx)), np.zeros(len(ridx))
            cal.update({"T3AMP": one, "T3AMPERR": zero, "T3PHI": cal["VISPHI"], "T3PHIERR": cal["VISPHIERR"]})
            model = {"T3AMP": one, "T3AMPERR": zero, "T3PHI": model["VISPHI"], "T3PHIERR": model["VISPHIERR"]}
            r = caltables_t3(tgt, cal, model, {"T3AMP": one, "T3AMPERR": zero}, ts, ss, rng, nsamps=nsamps)
            res = (r["phi"], r["phierr"])
        elif kind != "t3":
            r = caltables_vis2(tgt, cal, model, sysv, ts, ss, rng, nsamps=nsamps, cols=cols,
                               err_floor=ERR_FLOOR[kind])
            res = (r["value"], r["err"])
        else:
            r = caltables_t3(tgt, cal, model, sysv, ts, ss, rng, nsamps=nsamps)
            res = (r["amp"], r["amperr"], r["phi"], r["phierr"])
        owner[sel_tgt] = len(evals)
        evals.append((sel_tgt, r["shares"], r["dfrac"], np.unique(code[ridx])))
        return res

    def evaluate(sel_tgt, sel_cal, mult):
        res = xfer_at(sel_tgt, sel_cal, state["ts"] * mult, state["ss"] * mult)
        if kind in ("t3", "vphi") and np.median(res[-1]) > 10.0:
            state["ts"], state["ss"] = T3_SWITCH_SCALES
            res = xfer_at(sel_tgt, sel_cal, state["ts"] * mult, state["ss"] * mult)
        for c, r in zip(cols, res):
            xfer[c][sel_tgt] = r

    evaluate(sel_in, sel_c, 1)
    if (base & (typ == 3)).any():            # lines 628-670 / 1193-1229: leave-one-out
        for h in headers:
            if h["calib"] != 1:
                continue
            j = int(np.flatnonzero(stars == h["source"])[0])
            sel_h = np.flatnonzero(base & (typ == 3) & (code == j))
            if not len(sel_h):
                continue
            sel_o = np.flatnonzero(base & (typ >= 2) & (code != j))
            if len(sel_o):
                evaluate(sel_h, sel_o, 2)
            else:
                err_col = ERR_ZERO_COL[kind]
                data[err_col][sel_h] = 0.0
                err_zero[sel_h] = True
    for k, (sel, sh, df, present) in enumerate(evals):   # last evaluation of a record wins
        keep = np.flatnonzero(owner[sel] == k)
        if len(keep):
            keys = stars[present].tolist()
            share[sel[keep]] = [dict(zip(keys, row)) for row in sh[keep][:, present].tolist()]
            dfr[sel[keep]] = [dict(zip(keys, row)) for row in df[keep][:, present].tolist()]
    out["scales"] = (state["ts"], state["ss"])
    return out


# --- the night ------------------------------------------------------------------------
def _altaz(recs, hor):
    """Altitude and azimuth per record, computed once per distinct (RA, DEC, MJD)."""
    key = np.ascontiguousarray(np.column_stack([np.asarray(recs[c], float)
                                                for c in ("RA", "DEC", "MJD")]))
    _, first, inv = np.unique(key.view("S24").ravel(), return_index=True, return_inverse=True)
    inv = np.asarray(inv).ravel()
    alt, az, _ = hor(key[first, 0], key[first, 1], key[first, 2])
    return np.asarray(alt, float)[inv], np.asarray(az, float)[inv]


def prepare_night(v2, t3, headers, target_id_of, seed, hor, cache=None, vis=None):
    """The inputs of the cells: copies of the V2/T3 (and VIS) records with non-finite data
    flagged (mircx_transferfunction.pro lines 40-46; T3 amplitudes excepted, see below),
    TARGET stripped, TARGET_ID, ALT, AZ and TYPE added, the data columns as float64, plus
    the calibrator models (calibrator_models). VIS records (not in IDL) come out twice:
    "vis" (FLAG_IN keeps the input flag, FLAG adds a non-finite VISAMP/VISAMPERR) for the
    amplitude cells and "vphi" (FLAG adds a non-finite or non-positive VISPHIERR, or a
    non-finite VISPHI) for the phase cells.
    Returns {"v2": recs, "t3": recs, "v2_cal": models, "t3_cal": models[, "vis", "vis_cal",
    "vphi", "vphi_cal"]}."""
    v2 = {k: np.array(v) for k, v in v2.items()}
    t3 = {k: np.array(v) for k, v in t3.items()}
    v2["FLAG"] = v2["FLAG"].astype(bool) | ~np.isfinite(v2["VIS2DATA"]) | ~np.isfinite(v2["VIS2ERR"])
    if vis is not None:
        vis = {k: np.array(v) for k, v in vis.items()}
        vis["FLAG_IN"] = vis["FLAG"].astype(bool)
        vis["FLAG"] = vis["FLAG_IN"] | ~np.isfinite(vis["VISAMP"]) | ~np.isfinite(vis["VISAMPERR"])
    t3["FLAG"] = t3["FLAG"].astype(bool) | ~np.isfinite(t3["T3PHI"]) | ~np.isfinite(t3["T3PHIERR"])
    # not IDL (which flags the record): a non-finite T3AMP or T3AMPERR invalidates the
    # amplitude only; the record and its closure phase stay (docs/decisions.md, G0)
    amp_bad = ~np.isfinite(t3["T3AMP"]) | ~np.isfinite(t3["T3AMPERR"])
    t3["T3AMP"], t3["T3AMPERR"] = t3["T3AMP"].astype(float), t3["T3AMPERR"].astype(float)
    t3["T3AMP"][amp_bad], t3["T3AMPERR"][amp_bad] = np.nan, np.nan
    recs = {"v2": v2, "t3": t3}
    if vis is not None:
        recs["vis"] = vis
        vphi = {k: np.array(v) for k, v in vis.items()}
        vphi["VISPHI"], vphi["VISPHIERR"] = vphi["VISPHI"].astype(float), vphi["VISPHIERR"].astype(float)
        vphi["FLAG"] = (vis["FLAG_IN"] | ~np.isfinite(vphi["VISPHI"]) | ~np.isfinite(vphi["VISPHIERR"])
                        | (vphi["VISPHIERR"] <= 0))
        recs["vphi"] = vphi
    for kind, r in recs.items():
        r["TARGET"] = np.array([str(s).strip() for s in r["TARGET"]])
        r["TARGET_ID"] = np.array([target_id_of[s] for s in r["TARGET"]])
        if kind == "vphi":
            r["ALT"], r["AZ"] = recs["vis"]["ALT"], recs["vis"]["AZ"]
        else:
            r["ALT"], r["AZ"] = _altaz(r, hor)
        for c in KIND_COLS[kind]:
            r[c] = r[c].astype(float)
    models = calibrator_models(v2, t3, headers, seed, cache, vis=vis)
    out = {}
    for kind, (cal, typ) in models.items():
        recs[kind]["TYPE"] = typ
        out[kind], out[f"{kind}_cal"] = recs[kind], cal
    return out


def _cell_job(job):
    """transfer_cell on a pickled job (workers)."""
    kind, crec, group, wave, headers, cmod, scales, seed, nsamps, any_cal = job
    return transfer_cell(kind, crec, group, wave, headers, cmod, scales,
                         cell_rng(seed, kind, group, wave), nsamps=nsamps, any_cal=any_cal)


CELL_BATCH = 256     # cells in flight per worker batch (bounds the pickled inputs in memory)


def transfer_function(v2, t3, headers, target_id_of, seed, hor, nsamps=20,
                      v2_scales=(2.0, 20.0), t3_scales=(3.0, 30.0), cache=None, workers=1,
                      vis=None):
    """MIRCX/DRS/mircx_transferfunction.pro (scriptmode, no clicks) for V2 and T3, as a
    loop over cells (transfer_cell).

    v2/t3: dicts of flat arrays (flatten.py columns, FLAG as bool); vis (optional, not in
    IDL): the OI_VIS records, whose VISAMP is calibrated like V2 with the V2 scales and
    the model |V| = sqrt(V2 model); headers: dicts with
    source, calib, target, calsize, calsizeerr (UD only); target_id_of: star -> TARGET_ID
    (kept in the returned records); seed: the night seed (None: a fresh one, returned as
    "seed"); hor(ra, dec, mjd) -> (alt, az, ha). cache: optional dict; cells and models
    found in it under their input key are reused, new ones are added. workers > 1 runs
    the cells in that many processes (cells are independent; CELL_BATCH cells at a time).

    Returns a dict with v2/t3 (records with ALT, AZ, TYPE and the updated FLAG and error
    arrays), v2_xfer/t3_xfer, v2_cal/t3_cal (models), v2_sys/t3_sys, v2_type/t3_type,
    v2_share/t3_share and v2_dfrac/t3_dfrac (per record {calibrator: weight fraction /
    fractional diameter sensitivity} or None), seed, cells ({kind: cell_index}) and
    cache_stats ({"computed", "cached"}); with vis, the same under vis, vis_xfer, ... for
    the amplitude and under vphi, vphi_xfer, ... for the phase (VISPHI calibrated like
    T3PHI with the T3 scales; model phase 0 for uniform disks).
    """
    seed = night_seed(seed)
    out = prepare_night(v2, t3, headers, target_id_of, seed, hor, cache, vis=vis)
    kinds = [("v2", v2_scales), ("t3", t3_scales)]
    if vis is not None:
        kinds += [("vis", v2_scales), ("vphi", t3_scales)]
    for kind, _ in kinds:
        out[f"{kind}_type"] = out[kind]["TYPE"]
    out.update({"seed": seed, "cells": {}})
    stats = {"computed": 0, "cached": 0}
    pool = ProcessPoolExecutor(max_workers=workers) if workers > 1 else None
    for kind, scales in kinds:
        recs, cal = out[kind], out[f"{kind}_cal"]
        cols = KIND_COLS[kind]
        n = len(recs["MJD"])
        xfer = {c: recs[c].copy() for c in cols}
        sysd = {c: recs[c].copy() for c in cols}
        share, dfr = np.empty(n, object), np.empty(n, object)
        share[:], dfr[:] = None, None
        any_cal = bool((recs["TYPE"] >= 2).any())
        err_col = ERR_ZERO_COL[kind]
        cells = cell_index(recs)
        results, jobs = {}, []
        for i, (group, wave, idx) in enumerate(cells):
            crec = {c: recs[c][idx] for c in CELL_COLS + cols}
            cmod = {c: cal[c][idx] for c in cols}
            key = None
            if cache is not None:
                key = cell_key(kind, group, wave, crec, cmod, headers, scales, nsamps, seed, any_cal)
                results[i] = cache.get(key)
            if results.get(i) is None:
                jobs.append((i, key, (kind, crec, group, wave, headers, cmod, scales, seed,
                                      nsamps, any_cal)))
            else:
                stats["cached"] += 1
        step = CELL_BATCH if pool else max(len(jobs), 1)
        for b in range(0, len(jobs), step):
            batch = jobs[b:b + step]
            outs = None
            if pool:
                try:
                    outs = list(pool.map(_cell_job, [j[2] for j in batch],
                                         chunksize=max(1, len(batch) // (4 * workers))))
                except BrokenProcessPool:        # e.g. a main module the workers cannot import
                    log.warning("worker pool failed; computing the remaining cells serially")
                    pool.shutdown(wait=False)
                    pool = None
            if outs is None:
                outs = [_cell_job(j[2]) for j in batch]
            for (i, key, _), res in zip(batch, outs):
                results[i] = res
                stats["computed"] += 1
                if cache is not None:
                    cache[key] = res
        for i, (group, wave, idx) in enumerate(cells):
            res = results[i]
            for c in cols:
                xfer[c][idx] = res["xfer"][c]
                sysd[c][idx] = res["sys"][c]
            recs["FLAG"][idx] = res["flag"]
            recs[err_col][idx[res["err_zero"]]] = 0.0
            share[idx] = res["share"]
            dfr[idx] = res["dfrac"]
        if not any_cal:
            for c in cols:
                xfer[c][:] = 1.0 if c in ("VIS2DATA", "T3AMP", "VISAMP") else 0.0
        out[f"{kind}_xfer"], out[f"{kind}_sys"] = xfer, sysd
        out[f"{kind}_share"], out[f"{kind}_dfrac"] = share.tolist(), dfr.tolist()
        out["cells"][kind] = cells
    if pool:
        pool.shutdown()
    out["cache_stats"] = stats
    log.info("transfer function: seed %d, %d cells computed, %d from cache", seed,
             stats["computed"], stats["cached"])
    return out
