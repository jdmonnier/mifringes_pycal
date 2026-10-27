"""Transfer function (mircx_cal.script section G, line 895: mircx_transferfunction).

IDL: MIRCX/DRS/mircx_transferfunction.pro, mircx_calibmodels.pro, mircx_calc_syserr.pro,
mircx_v2_calchunkavg.pro, mircx_t3_calchunkavg.pro, mircxblocksplitter.pro,
mircx_smartgroups.pro, caltables_vis2_v2(_fast).pro, caltables_t3_v2(_fast).pro,
mircx_complex_avg.pro; Libraries/OI-Fitting/uv_uniform_ellipse.pro; OI-data/wtd_mean.pro,
angle_diff.pro; JDM_Misc/mod360.pro.

This module holds the legacy (IDL-exact) building blocks. Random numbers come from an
object with randomn(n=None) and randomu(n) methods: `StreamRNG` replays the oracle's
shared float32 streams; the fixed path uses a seeded numpy generator.
"""
import numpy as np
from scipy.special import j1

F32 = np.float32
IDL_PI_UVELL = F32(3.1415926)          # uv_uniform_ellipse.pro: pi=3.1415926 (float)
MAS2RAD = 4.8481368110953594e-09       # JDM_Misc/mas2rad.pro


# --- random numbers ------------------------------------------------------------------
class StreamRNG:
    """Sequential reader of the oracle's float32 RANDOMN/RANDOMU streams."""

    def __init__(self, normal_path, uniform_path):
        self._n = np.memmap(normal_path, dtype="<f4", mode="r")
        self._u = np.memmap(uniform_path, dtype="<f4", mode="r")
        self.pn = 0
        self.pu = 0

    def randomn(self, n=None):
        if n is None:
            x = F32(self._n[self.pn])
            self.pn += 1
            return x
        x = np.array(self._n[self.pn:self.pn + n], dtype=F32)
        self.pn += n
        return x

    def randomu(self, n):
        x = np.array(self._u[self.pu:self.pu + n], dtype=F32)
        self.pu += n
        return x


class NumpyRNG:
    """Seeded generator for the fixed path (float32 draws like IDL)."""

    def __init__(self, seed=None):
        self.g = np.random.default_rng(seed)

    def randomn(self, n=None):
        return F32(self.g.standard_normal(dtype=F32)) if n is None else \
            self.g.standard_normal(n, dtype=F32)

    def randomu(self, n):
        return self.g.random(n, dtype=F32)


# --- small IDL helpers ------------------------------------------------------------------
def idl_stdev(x):
    """IDL STDEV: sample standard deviation (n-1)."""
    x = np.asarray(x)
    return float(np.std(x, ddof=1)) if len(x) > 1 else np.nan


def mod360(angles):
    """JDM_Misc/mod360.pro: wrap to [-180, 180) with C-like mod (double)."""
    a = np.asarray(angles, float)
    return np.fmod(np.fmod(a + 180.0, 360.0) + 360.0, 360.0) - 180.0


def angle_diff(a1, a2):
    """OI-data/angle_diff.pro: mod360(a1 - a2) via !radeg round trip (as IDL)."""
    radeg = 57.295779513082323
    a1 = np.asarray(a1, float) / radeg
    a2 = np.asarray(a2, float) / radeg
    return mod360(radeg * a1 - radeg * a2)


def wtd_mean(vector, error):
    """OI-data/wtd_mean.pro: error-weighted mean (float32 weights); returns (mean, err)."""
    vector = np.asarray(vector, float)
    error = np.asarray(error, float)
    bad = error <= 0
    if bad.any():
        w = np.zeros(len(error), F32)
        w[~bad] = (1.0 / error[~bad] ** 2).astype(F32)
        w[bad] = F32(np.mean(w[~bad]))
    else:
        w = (1.0 / error ** 2).astype(F32)
    wmean = np.sum(vector * w) / np.sum(w)
    return wmean, 1.0 / np.sqrt(np.sum(w))


# --- calibrator models ------------------------------------------------------------------
def uv_uniform_ellipse(u, v, params):
    """OI-Fitting/uv_uniform_ellipse.pro: visibility (and phase 0/180) of a uniform
    ellipse; params = [diameter (mas), axis ratio, PA (deg), intercept] (float32 as IDL)."""
    p = np.asarray(params, F32)
    u = np.asarray(u, float)
    v = np.asarray(v, float)
    minor = (F32(2) * p[0] / (F32(1.0) + p[1])) * MAS2RAD
    major = minor * float(p[1])
    diameter = max(abs(float(p[0])), float(F32(1e-5))) * MAS2RAD
    intercept, ratio, angle = p[3], p[1], p[2]
    angle_nofw = F32(90.0) - angle
    c = np.cos(angle_nofw * IDL_PI_UVELL / F32(180.0))
    s = np.sin(angle_nofw * IDL_PI_UVELL / F32(180.0))
    uprime = (u * c + v * s) * major / diameter
    vprime = (v * c - u * s) * minor / diameter
    krad = np.sqrt(uprime * uprime + vprime * vprime)
    krad[krad == 0] = 1e-15
    x = float(IDL_PI_UVELL) * diameter * krad
    f = 2 * j1(x) / x
    phases = np.where(f < 0, 180.0, 0.0)
    visib = (intercept / np.abs(f)) if p[0] < 0 else np.abs(f) * float(intercept)
    return visib, phases


def calibmodels_ud(diam, diam_err, rng, v2uv=None, t3uv=None, nboot=100):
    """MIRCX/DRS/mircx_calibmodels.pro lines 1-120, cal_type 0 (uniform disk).

    v2uv = (u, v); t3uv = (u1, v1, u2, v2, u3, v3) in inverse radians. Draw 0 is the
    nominal model; draws 1..nboot perturb the 4 ellipse parameters by
    randomn(4)*[diam_err, 0, 0, 0]. Returns dict with model values and their stdev
    (V2 and T3 amplitude); T3 phase error is the stdev of angle_diff(draws, nominal).
    """
    nv2 = 0 if v2uv is None else len(v2uv[0])
    nt3 = 0 if t3uv is None else len(t3uv[0])
    data = np.zeros((nv2, nboot + 1), F32)
    data2 = np.zeros((nt3, nboot + 1), F32)
    data3 = np.zeros((nt3, nboot + 1), F32)
    base = np.array([diam, 1.0, 0.0, 1.0], F32)
    psigma = np.array([diam_err, 0.0, 0.0, 0.0], F32)
    for b in range(nboot + 1):
        params = base if b == 0 else base + rng.randomn(4) * psigma
        if nv2:
            vis, _ = uv_uniform_ellipse(v2uv[0], v2uv[1], params)
            data[:, b] = vis ** 2
        if nt3:
            v1, p1 = uv_uniform_ellipse(t3uv[0], t3uv[1], params)
            v2_, p2 = uv_uniform_ellipse(t3uv[2], t3uv[3], params)
            v3, p3 = uv_uniform_ellipse(t3uv[4], t3uv[5], params)
            data2[:, b] = v1 * v2_ * v3
            data3[:, b] = mod360(p1 + p2 + p3)
    out = {}
    if nv2:
        out["vis2data"] = data[:, 0].astype(float)
        out["vis2err"] = np.array([idl_stdev(row) for row in data])
    if nt3:
        out["t3amp"] = data2[:, 0].astype(float)
        out["t3amperr"] = np.array([idl_stdev(row) for row in data2])
        out["t3phi"] = data3[:, 0].astype(float)
        out["t3phierr"] = np.array([idl_stdev(angle_diff(row[1:], row[0])) for row in data3])
    return out


# --- systematic errors and calibrator chunks ------------------------------------------------
def calc_syserr(val, err, minerr=0.0, legacy=True):
    """MIRCX/DRS/mircx_calc_syserr.pro lines 1-37: extra error (absolute, from a grid of
    fractions 0..200% of the weighted mean) giving reduced chi2 = 1; returns (syserr,
    wtdmean). IDL floors errors at `minerr` for the mean but not in the chi2 (legacy)."""
    val = np.asarray(val, float)
    err = np.asarray(err, float)
    if len(val) == 1:
        return 0.0, float(val[0])
    terr = np.maximum(err, minerr)
    wmean, _ = wtd_mean(val, terr)
    perrs = np.array([0.0, .01, .025, .05, .1, .2, .5, 1.0, 2], F32)
    errs = wmean * perrs
    e_chi = err if legacy else terr
    result = np.array([np.sum((val - wmean) ** 2 / (e_chi ** 2 + e ** 2)) / len(val)
                       for e in errs], F32)
    from ..deepclean import _interpol
    best = max(_interpol(errs, result, 1.0), 0.0)
    return best, wmean


def blocksplitter(nfiles, nsplit, minfiles=1):
    """MIRCX/DRS/mircxblocksplitter.pro: start/end indices of <= nsplit near-equal blocks."""
    nsplit0 = nsplit
    while max(int(nfiles * 1.0 / minfiles), 1) < nsplit0:
        nsplit0 -= 1
    x = np.arange(nsplit0, dtype=F32) * F32(1.0) * F32(nfiles) / F32(nsplit0)
    i0 = np.floor(x + F32(0.5)).astype(int)   # IDL NINT: half away from zero (x >= 0)
    i1 = np.roll(i0, -1) - 1
    i1[nsplit0 - 1] = nfiles - 1
    return i0, i1


def chunk_ids(mjd, target, gap_min=20.0):
    """Chunk index per record: new chunk at a gap > gap_min minutes or a target change
    (mircx_v2_calchunkavg.pro lines 8-14; IDL ignores its timegap argument: 20 min)."""
    mjd = np.asarray(mjd, float)
    gap = (mjd - np.roll(mjd, 1)) * 24.0 * 60.0
    change = (gap > gap_min) | (np.asarray(target) != np.roll(np.asarray(target), 1))
    change[0] = False
    return np.cumsum(change)


def complex_avg(t3amp, t3amperr, t3phi, t3phierr, rng, n_mc=100):
    """MIRCX/DRS/mircx_complex_avg.pro lines 1-50: average of T3 points as complex numbers,
    with Monte-Carlo errors (n_mc draws) inflated by sqrt(chi2) when chi2 > 1.25."""
    from ..flatten import ri2at
    t3amp, t3amperr = np.asarray(t3amp, float), np.asarray(t3amperr, float)
    t3phi, t3phierr = np.asarray(t3phi, float), np.asarray(t3phierr, float)
    n = len(t3amp)
    deg = float(F32(np.pi)) / 180.0
    rp0 = np.sum(t3amp * np.cos(t3phi * deg)) / n
    ip0 = np.sum(t3amp * np.sin(t3phi * deg)) / n
    a0, p0 = ri2at(np.array([rp0]), np.array([ip0]))
    amps = np.zeros(n_mc, F32)
    phis = np.zeros(n_mc, F32)
    for i in range(n_mc):
        amp = t3amp + t3amperr * rng.randomn(n)
        phi = t3phi + t3phierr * rng.randomn(n)
        rp = np.sum(amp * np.cos(phi * deg)) / n
        ip = np.sum(amp * np.sin(phi * deg)) / n
        a, p = ri2at(np.array([rp]), np.array([ip]))
        amps[i] = a[0]
        phis[i] = mod360(p)[0]
    avg_amp = float(a0[0])
    avg_amperr = idl_stdev(amps)
    avg_phi = float(mod360(p0)[0])
    avg_phierr = idl_stdev(angle_diff(phis, avg_phi))
    chi2_amp = np.sum(((t3amp - avg_amp) / t3amperr) ** 2) / n
    chi2_phi = np.sum((angle_diff(t3phi, avg_phi) / t3phierr) ** 2) / n
    if chi2_amp > 1.25:
        avg_amperr *= np.sqrt(chi2_amp)
    if chi2_phi > 1.25:
        avg_phierr *= np.sqrt(chi2_phi)
    return avg_amp, avg_amperr, avg_phi, avg_phierr


def calchunkavg(recs, npts=3, kind="v2", rng=None, gap_min=20.0):
    """mircx_v2_calchunkavg.pro / mircx_t3_calchunkavg.pro: each calibrator visit (chunk)
    split into <= npts blocks; a block is represented by its middle record with the data
    replaced by the (error-weighted / complex) average. `recs` is a dict of equal-length
    arrays (time-ordered calibrator records); returns the indices of the representative
    records and the averaged values (dict of arrays)."""
    chunks = chunk_ids(recs["MJD"], recs["TARGET"], gap_min)
    rep_idx, out = [], {k: [] for k in (("VIS2DATA", "VIS2ERR") if kind == "v2" else
                                        ("T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR"))}
    for c in range(chunks.max() + 1 if len(chunks) else 0):
        idx = np.flatnonzero(chunks == c)
        i0, i1 = blocksplitter(len(idx), npts, 1)
        for a, b in zip(i0, i1):
            in0, in1 = idx[0] + a, idx[0] + b
            rep_idx.append(int(np.mean([in0, in1])))   # IDL fix(mean([in0,in1]))
            sl = slice(in0, in1 + 1)
            if kind == "v2":
                m, e = wtd_mean(recs["VIS2DATA"][sl], recs["VIS2ERR"][sl])
                out["VIS2DATA"].append(m)
                out["VIS2ERR"].append(e)
            else:
                r = complex_avg(recs["T3AMP"][sl], recs["T3AMPERR"][sl], recs["T3PHI"][sl],
                                recs["T3PHIERR"][sl], rng)
                for k, val in zip(("T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR"), r):
                    out[k].append(val)
    return np.array(rep_idx, int), {k: np.array(v) for k, v in out.items()}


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


# --- transfer function at the target points ----------------------------------------------
MINWTS = np.exp(-1.0 * F32(3.0) ** 2)   # caltables: no penalty beyond 3 smoothing lengths


def _sky_angle(alt_c, az_c, alt_t, az_t):
    """Angle (deg) between calibrator and target directions (caltables lines 40-46)."""
    d = float(F32(np.pi)) / 180.0
    c = (np.sin(alt_c * d) * np.sin(alt_t * d)
         + np.cos(alt_c * d) * np.cos(alt_t * d) * np.cos((az_c - az_t) * d))
    return 180.0 / float(F32(np.pi)) * np.arccos(np.clip(c, -1.0, 1.0))


def _weights(times_c, alt_c, az_c, t, alt, az, time_scale, sky_scale):
    wt = np.maximum(np.exp(-1.0 * (times_c - t) ** 2 / time_scale ** 2), MINWTS)
    wa = np.maximum(np.exp(-1.0 * _sky_angle(alt_c, az_c, alt, az) ** 2 / sky_scale ** 2), MINWTS)
    return wt * wa


def _record_shares(shares, names, w):
    """Append {calibrator: fraction of the total weight} for one target point."""
    if shares is not None:
        tot = np.sum(w)
        uniq, inv = np.unique(names, return_inverse=True)
        frac = np.bincount(inv, weights=w) / tot if tot > 0 else np.zeros(len(uniq))
        shares.append(dict(zip(uniq.tolist(), frac.tolist())))


def _record_dfrac(dfrac, names, w, contrib, value):
    """Append {calibrator: fractional transfer-function change for a 1-sigma change of that
    calibrator's diameter} for one target point: sum of normalised weight x contribution
    over the calibrator's points, divided by the transfer-function value."""
    if dfrac is not None:
        tot = np.sum(w)
        uniq, inv = np.unique(names, return_inverse=True)
        a = np.bincount(inv, weights=w * contrib) / tot if tot > 0 else np.zeros(len(uniq))
        dfrac.append(dict(zip(uniq.tolist(), (a / value if value else a * 0).tolist())))


def caltables_vis2(tgt, cal, model, sysv, time_scale, sky_scale, rng, hor, nsamps=20,
                   errweight=True, shares=None, dfrac=None, diam_in_boot=True):
    """MIRCX/DRS/caltables_vis2_v2.pro lines 1-130: V2 transfer function at each target
    point = weighted mean of calibrator value/model (time, sky, 1/err^2 weights) with a
    bootstrap error (nsamps draws). tgt/cal: dicts of arrays (TIME s, RA, DEC, MJD,
    VIS2DATA, VIS2ERR); model/sysv: calibrator model and systematic arrays (VIS2DATA,
    VIS2ERR). hor(ra, dec, mjd) -> (alt, az, ha). Returns (xfer, xfer_err).
    shares (a list, optional; not in IDL): receives each target point's weight fraction per
    calibrator (cal["TARGET"]) in the main estimate. Fixed path (not IDL):
    diam_in_boot=False leaves the calibrator-diameter term out of the bootstrap, and dfrac
    receives each point's fractional diameter sensitivity per calibrator instead, so the
    diameter error can be carried as a correlated component."""
    alt_t, az_t, _ = hor(tgt["RA"], tgt["DEC"], tgt["MJD"])
    alt_c, az_c, _ = hor(cal["RA"], cal["DEC"], cal["MJD"])
    times = cal["TIME"] / 3600.0
    times_out = tgt["TIME"] / 3600.0
    val = cal["VIS2DATA"] / model["VIS2DATA"]
    pe1 = np.abs(cal["VIS2ERR"] / cal["VIS2DATA"])
    pe2 = np.abs(model["VIS2ERR"] / model["VIS2DATA"])
    pe = np.sqrt(pe1 * pe1 + pe2 * pe2)
    val_err = val * pe1
    diam_err = val * pe2
    sys_err = sysv["VIS2ERR"] / sysv["VIS2DATA"] * val
    err = np.maximum(np.sqrt((val * pe) ** 2 + sys_err ** 2), F32(0.025))
    at_floor = np.sqrt((val * pe) ** 2 + sys_err ** 2) <= F32(0.025)
    werr = 1.0 / err ** 2
    cvals = np.zeros(len(times_out), F32)
    for ss in range(len(times_out)):
        w = _weights(times, alt_c, az_c, times_out[ss], alt_t[ss], az_t[ss], time_scale, sky_scale)
        if errweight:
            w = w * werr
        cvals[ss] = np.sum(w * val) / np.sum(w)
        _record_shares(shares, cal.get("TARGET"), w)
        if dfrac is not None:
            # errors scale with val above the 0.025 floor, so weights (1/err^2) move too:
            # dT = sum w dval (1 - 2 (val - T) / val) / sum w, with dval = diam_err
            lever = np.where(errweight & ~at_floor, 1.0 - 2.0 * (val - cvals[ss]) / val, 1.0)
            _record_dfrac(dfrac, cal.get("TARGET"), w, diam_err * lever, cvals[ss])
    nvals = len(val)
    results = np.zeros((nsamps, len(times_out)), F32)
    for i in range(nsamps):
        val0 = val + val_err * rng.randomn(nvals)
        if diam_in_boot:
            val0 = val0 + diam_err * rng.randomn()
        val0 = val0 + sys_err * rng.randomn()
        inb = (nvals * rng.randomu(nvals)).astype(int)
        for ss in range(len(times_out)):
            w = _weights(times[inb], alt_c[inb], az_c[inb], times_out[ss], alt_t[ss], az_t[ss],
                         time_scale, sky_scale)
            if errweight:
                w = w * (1.0 / err[inb] ** 2)
            results[i, ss] = np.sum(w * val0[inb]) / np.sum(w)
    booterr = np.array([idl_stdev(results[:, ss]) for ss in range(len(times_out))])
    return cvals.astype(float), booterr


def caltables_t3(tgt, cal, model, sysv, time_scale, sky_scale, rng, hor, nsamps=20,
                 errweight=True, legacy=True, shares=None, dfrac=None, diam_in_boot=True):
    """MIRCX/DRS/caltables_t3_v2.pro lines 1-150: complex weighted mean of calibrator
    T3AMP/model and T3PHI - model; weights time, sky and (legacy) sqrt of normalised
    T3AMP- and T3PHI-error weights (fixed path: T3PHI errors only); bootstrap errors.
    Returns (t3amp, t3amperr, t3phi, t3phierr) at the target points."""
    alt_t, az_t, _ = hor(tgt["RA"], tgt["DEC"], tgt["MJD"])
    alt_c, az_c, _ = hor(cal["RA"], cal["DEC"], cal["MJD"])
    deg = float(F32(np.pi)) / 180.0
    times = cal["TIME"] / 3600.0
    times_out = tgt["TIME"] / 3600.0
    va = cal["T3AMP"] / model["T3AMP"]
    vp = cal["T3PHI"] - model["T3PHI"]
    pe1 = np.abs(cal["T3AMPERR"] / cal["T3AMP"])
    pe2 = np.abs(model["T3AMPERR"] / model["T3AMP"])
    pe = np.sqrt(pe1 * pe1 + pe2 * pe2)
    va_err = va * pe1
    dva_err = va * pe2
    vp_err = cal["T3PHIERR"]
    dvp_err = model["T3PHIERR"]
    sys_a = sysv["T3AMPERR"] / sysv["T3AMP"] * va
    a_err = np.maximum(np.sqrt((va * pe) ** 2 + sys_a ** 2), F32(0.05))
    p_err = np.sqrt(vp_err ** 2 + dvp_err ** 2)

    def ew(ae, pe_):
        wa = np.min(ae ** 2) / ae ** 2
        wp = np.min(pe_ ** 2) / pe_ ** 2
        return np.sqrt(wa * wp) if legacy else wp

    cvals = np.zeros(len(times_out), np.complex64)
    for ss in range(len(times_out)):
        w = _weights(times, alt_c, az_c, times_out[ss], alt_t[ss], az_t[ss], time_scale, sky_scale)
        if errweight:
            w = w * ew(a_err, p_err)
        cvals[ss] = complex(np.sum(w * va * np.cos(vp * deg)),
                            np.sum(w * va * np.sin(vp * deg))) / np.sum(w)
        _record_shares(shares, cal.get("TARGET"), w)
        if dfrac is not None:   # amplitude only: UD closure-phase models have no error
            # |complex mean| changes by sum w va pe2 cos(phi - phi_mean) / sum w
            proj = np.cos(vp * deg - np.angle(cvals[ss]))
            _record_dfrac(dfrac, cal.get("TARGET"), w, va * pe2 * proj, abs(cvals[ss]))
    nvals = len(va)
    results = np.zeros((nsamps, len(times_out)), np.complex64)
    for i in range(nsamps):
        va0 = va + va_err * rng.randomn(nvals)
        if diam_in_boot:
            va0 = va0 + dva_err * rng.randomn()
        va0 = np.abs(va0 + sys_a * rng.randomn())
        vp0 = vp + vp_err * rng.randomn(nvals)
        if diam_in_boot:
            vp0 = vp0 + dvp_err * rng.randomn()
        inb = (nvals * rng.randomu(nvals)).astype(int)
        for ss in range(len(times_out)):
            w = _weights(times[inb], alt_c[inb], az_c[inb], times_out[ss], alt_t[ss], az_t[ss],
                         time_scale, sky_scale)
            if errweight:
                w = w * ew(a_err[inb], p_err[inb])
            results[i, ss] = complex(np.sum(w * va0[inb] * np.cos(vp0[inb] * deg)),
                                     np.sum(w * va0[inb] * np.sin(vp0[inb] * deg))) / np.sum(w)
    amp_err = np.array([idl_stdev(np.abs(results[:, ss])) for ss in range(len(times_out))])
    phi_err = np.array([idl_stdev(angle_diff(np.degrees(np.angle(results[:, ss])),
                                             np.degrees(np.angle(cvals[ss]))))
                        for ss in range(len(times_out))])
    return (np.abs(cvals).astype(float), amp_err,
            mod360(np.degrees(np.angle(cvals))), phi_err)


def caltables_fast(func, tgt, *args, max_time_min=15.0, target_id=None, shares=None,
                   dfrac=None, **kw):
    """caltables_*_v2_fast.pro: split target points into smartgroups of <= 15 min
    (time offset by 1 day per TARGET_ID, so stars never share a group) and evaluate each
    group separately (the random draws are consumed group by group). shares/dfrac: optional
    lists of len(tgt) filled with each point's calibrator weight fractions / diameter
    sensitivities."""
    mjd = np.asarray(tgt["MJD"], float)
    tt0 = (mjd - mjd.min()) * 24.0 * 60.0 + 24 * 60.0 * np.asarray(target_id)
    grps = smartgroups(tt0, max_time_min)
    outs = None
    for g in range(grps.max() + 1):
        sel = np.flatnonzero(grps == g)
        sub = {k: np.asarray(v)[sel] for k, v in tgt.items()}
        local = [] if shares is not None else None
        dloc = [] if dfrac is not None else None
        res = func(sub, *args, shares=local, dfrac=dloc, **kw)
        for full, part in ((shares, local), (dfrac, dloc)):
            if full is not None:
                for j, d in zip(sel, part):
                    full[j] = d
        if outs is None:
            outs = [np.zeros(len(mjd)) for _ in res]
        for o, r in zip(outs, res):
            o[sel] = r
    return tuple(outs)


def legacy_target_ids(n_stars):
    """merge_oidata.pro target renumbering for one OI_TARGET per file (all id 1): the
    first file keeps 1, each later file gets the smallest unused id (0, 2, 3, ...)."""
    ids = [1]
    for _ in range(1, n_stars):
        cand = 0
        while cand in ids or cand == 1:
            cand += 1
        ids.append(cand)
    return ids


# --- main loops ------------------------------------------------------------------------
V2_COLS = ("VIS2DATA", "VIS2ERR")
T3_COLS = ("T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR")


def _sub(recs, idx, cols=("TIME", "RA", "DEC", "MJD", "TARGET")):
    return {c: np.asarray(recs[c])[idx] for c in cols}


def transfer_function(v2, t3, headers, target_id_of, rng, hor, legacy=True, nsamps=20,
                      v2_scales=(2.0, 20.0), t3_scales=(3.0, 30.0)):
    """MIRCX/DRS/mircx_transferfunction.pro (scriptmode, no clicks) for V2 and T3.

    v2/t3: dicts of flat arrays (flatten.py columns, FLAG as bool); headers: dicts with
    source, calib, target, calsize, calsizeerr (UD only); target_id_of: star -> TARGET_ID
    (IDL merge numbering, used by the time grouping). Returns dict with v2/t3 transfer
    functions, calibrator models, systematics, types, the updated FLAG/err arrays, and
    v2_share/t3_share: per row, the calibrator weight fractions of the final transfer
    function at that point (None if not computed; not in IDL, for CALINFO). Fixed path
    (legacy=False): transfer-function errors exclude the calibrator diameters, which are
    returned as v2_dfrac/t3_dfrac (per row {calibrator: fractional sensitivity}).
    """
    v2 = {k: np.array(v) for k, v in v2.items()}
    t3 = {k: np.array(v) for k, v in t3.items()}
    # lines 40-46: non-finite data flagged
    v2["FLAG"] |= ~np.isfinite(v2["VIS2DATA"]) | ~np.isfinite(v2["VIS2ERR"])
    t3["FLAG"] |= (~np.isfinite(t3["T3AMP"]) | ~np.isfinite(t3["T3AMPERR"])
                   | ~np.isfinite(t3["T3PHI"]) | ~np.isfinite(t3["T3PHIERR"]))
    n2, n3 = len(v2["MJD"]), len(t3["MJD"])
    tgt2 = np.array([str(s).strip() for s in v2["TARGET"]])
    tgt3 = np.array([str(s).strip() for s in t3["TARGET"]])
    v2["TARGET"], t3["TARGET"] = tgt2, tgt3
    v2["TARGET_ID"] = np.array([target_id_of[s] for s in tgt2])
    t3["TARGET_ID"] = np.array([target_id_of[s] for s in tgt3])
    cal2 = {"VIS2DATA": np.ones(n2), "VIS2ERR": np.zeros(n2)}
    cal3 = {"T3AMP": np.ones(n3), "T3AMPERR": np.zeros(n3), "T3PHI": np.zeros(n3),
            "T3PHIERR": np.zeros(n3)}
    sys2 = {c: v2[c].astype(float).copy() for c in V2_COLS}
    sys3 = {c: t3[c].astype(float).copy() for c in T3_COLS}
    x2 = {c: v2[c].astype(float).copy() for c in V2_COLS}
    x3 = {c: t3[c].astype(float).copy() for c in T3_COLS}
    type2, type3 = np.zeros(n2, int), np.zeros(n3, int)
    share2, share3 = [None] * n2, [None] * n3
    dfr2, dfr3 = [None] * n2, [None] * n3

    # lines 56-101: calibrator models and data types, per header in order
    for h in headers:
        i2 = np.flatnonzero(tgt2 == h["source"])
        i3 = np.flatnonzero(tgt3 == h["source"])
        if h["calib"] == 1:
            m = calibmodels_ud(h["calsize"], h["calsizeerr"], rng,
                               v2uv=(v2["U"][i2], v2["V"][i2]) if len(i2) else None,
                               t3uv=tuple(t3[k][i3] for k in ("U1", "V1", "U2", "V2", "U3", "V3"))
                               if len(i3) else None)
            if len(i2):
                cal2["VIS2DATA"][i2], cal2["VIS2ERR"][i2] = m["vis2data"], m["vis2err"]
                type2[i2] = 2
            if len(i3):
                for c, k in zip(T3_COLS, ("t3amp", "t3amperr", "t3phi", "t3phierr")):
                    cal3[c][i3] = m[k]
                type3[i3] = 2
        if h["target"] == 1:
            type2[i2], type3[i3] = 1, 1
        if h["target"] == 1 and h["calib"] == 1:
            type2[i2], type3[i3] = 3, 3

    def one_kind(kind, recs, cal, sysd, xfer, typ, group_id, scales, share, dfr):
        cols = V2_COLS if kind == "v2" else T3_COLS
        flag = recs["FLAG"]
        any_cal = (typ >= 2).any()
        wave = recs["WAVE_ID"]
        ts0, ss0 = scales
        ts, ss = ts0, ss0

        def syserr(sel):
            if kind == "v2":
                v, e = recs["VIS2DATA"][sel] / cal["VIS2DATA"][sel], recs["VIS2ERR"][sel] / cal["VIS2DATA"][sel]
                minerr = 0.01
            elif legacy:
                v, e, minerr = recs["T3AMP"][sel], recs["T3AMPERR"][sel], 0.03
            else:
                v = recs["T3AMP"][sel] / cal["T3AMP"][sel]
                e = recs["T3AMPERR"][sel] / cal["T3AMP"][sel]
                minerr = 0.03
            s0, _ = calc_syserr(v, e, minerr=minerr, legacy=legacy)
            s, wm = calc_syserr(v, e, minerr=s0, legacy=legacy)
            key_e, key_d = ("VIS2ERR", "VIS2DATA") if kind == "v2" else ("T3AMPERR", "T3AMP")
            sysd[key_e][sel], sysd[key_d][sel] = s, wm

        def xfer_at(sel_tgt, sel_cal, ts_, ss_):
            rep, avg = calchunkavg({c: recs[c][sel_cal] for c in ("MJD", "TARGET") + cols},
                                   npts=3, kind=kind, rng=rng)
            calrec = _sub(recs, sel_cal[rep])
            calrec.update(avg)
            model = {c: cal[c][sel_cal[rep]] for c in cols}
            sysv = {c: sysd[c][sel_cal[rep]] for c in cols}
            tg = _sub(recs, sel_tgt)
            func = caltables_vis2 if kind == "v2" else caltables_t3
            kw = {} if kind == "v2" else {"legacy": legacy}
            local, dloc = [None] * len(sel_tgt), [None] * len(sel_tgt)
            res = caltables_fast(func, tg, calrec, model, sysv, ts_, ss_, rng, hor,
                                 nsamps=nsamps, target_id=recs["TARGET_ID"][sel_tgt],
                                 shares=local, dfrac=None if legacy else dloc,
                                 diam_in_boot=legacy, **kw)
            for i, d, f in zip(sel_tgt, local, dloc):   # last evaluation wins, like the values
                share[i] = d
                dfr[i] = f
            return res

        def store(sel, res):
            for c, r in zip(cols, res):
                xfer[c][sel] = r

        def maybe_switch(sel_tgt, sel_cal, res, ts_, ss_, mult):
            nonlocal ts, ss
            if kind == "t3" and np.median(np.concatenate([res[3], res[3]])) > 10.0:
                ts, ss = 10.0, 90.0
                res = xfer_at(sel_tgt, sel_cal, ts * mult, ss * mult)
            return res

        for g in np.unique(group_id):
            for passno in (1, 2):
                if passno == 2 and not (typ == 3).any():
                    break   # line 552/1125: no target+calibrator stars, no recalculation
                for l in np.unique(wave):
                    if not legacy:
                        ts, ss = ts0, ss0   # fixed path: no sticky switch
                    base = (group_id == g) & (wave == l) & ~flag
                    sel_in = np.flatnonzero(base & (typ != 0))
                    sel_c = np.flatnonzero(base & (typ >= 2))
                    tgt_types = (1, 3) if passno == 1 else (1,)
                    sel_t = np.flatnonzero(base & np.isin(typ, tgt_types))
                    if len(sel_c) == 0:
                        if any_cal and len(sel_t):
                            flag[sel_t] = True
                        continue
                    sys_types = (2, 3) if passno == 1 else (2,)
                    for h in headers:
                        if h["calib"] != 1:
                            continue
                        sel_h = np.flatnonzero(base & np.isin(typ, sys_types) & (recs["TARGET"] == h["source"]))
                        if len(sel_h):
                            syserr(sel_h)
                    res = xfer_at(sel_in, sel_c, ts, ss)
                    res = maybe_switch(sel_in, sel_c, res, ts, ss, 1)
                    store(sel_in, res)
                    if passno == 2:   # lines 628-670 / 1193-1229: leave-one-out
                        for h in headers:
                            sel_h = np.flatnonzero(base & (typ == 3) & (recs["TARGET"] == h["source"]))
                            sel_o = np.flatnonzero(base & (typ >= 2) & (recs["TARGET"] != h["source"]))
                            if len(sel_o) and len(sel_h):
                                res = xfer_at(sel_h, sel_o, ts * 2, ss * 2)
                                res = maybe_switch(sel_h, sel_o, res, ts, ss, 2)
                                store(sel_h, res)
                            elif len(sel_h):
                                err_col = "VIS2ERR" if kind == "v2" else "T3PHIERR"
                                recs[err_col][sel_h] = 0.0
        if not any_cal:
            for c in cols:
                xfer[c][:] = 1.0 if c in ("VIS2DATA", "T3AMP") else 0.0

    sta2 = np.vstack(v2["STA_INDEX"])
    sta3 = np.vstack(t3["STA_INDEX"])
    m2, m3 = sta2.max() + 1, sta3.max() + 1
    bid = sta2[:, 0] + m2 * sta2[:, 1]
    tid = sta3[:, 0] + m3 * sta3[:, 1] + m3 ** 2 * sta3[:, 2]
    one_kind("v2", v2, cal2, sys2, x2, type2, bid, v2_scales, share2, dfr2)
    one_kind("t3", t3, cal3, sys3, x3, type3, tid, t3_scales, share3, dfr3)
    return {"v2": v2, "t3": t3, "v2_xfer": x2, "t3_xfer": x3, "v2_cal": cal2, "t3_cal": cal3,
            "v2_sys": sys2, "t3_sys": sys3, "v2_type": type2, "t3_type": type3,
            "v2_share": share2, "t3_share": share3, "v2_dfrac": dfr2, "t3_dfrac": dfr3}
