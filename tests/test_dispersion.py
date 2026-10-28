"""Dispersion engine (GUI phase G4b; not in IDL, no oracle): on a synthetic night with
known air paths, humidity and fibre polynomials, the law is recovered from the
calibrators (and from the STS alone), the calibrators' residuals go flat, and a target's
injected quadratic phase comes out untouched (docs/gui_plan.md 8.6, "order of operations").
"""
import numpy as np
import pytest
from astropy.table import Table

from mircx_pycal import dispersion, instruments

WAVE = np.linspace(1.50, 1.74, 8)             # um, MIRC-X H like
TELS = (1, 2, 3, 4, 5, 6)
BASES = [(a, b) for i, a in enumerate(TELS) for b in TELS[i + 1:]]
Q_TRUE = 4.5
FIBRE = {1: (0.0, 0.0), 2: (3000.0, -40000.0), 3: (-2500.0, 30000.0), 4: (800.0, 10000.0),
         5: (-1500.0, -20000.0), 6: (2000.0, 50000.0)}        # deg per um^-j, j = 2, 3
AIR0 = {1: 0.0, 2: -3.0, 3: 7.0, 4: 2.5, 5: 10.0, 6: -2.5}    # m: fixed air path per telescope (sky beam)
HEIGHT = {1: 0.0, 2: 0.6, 3: -5.9, 4: -2.8, 5: -10.8, 6: 0.5}  # m: station heights (CHARA STAXYZ z)
RADEC = {"CAL1": (300.0, -16.0), "CAL2": (315.0, 42.0), "TGT": (340.0, 48.0), "STS": (272.0, -15.0)}
P, T = 820.0, 290.0
PROF = instruments.profile("CHARA")


def hor(ra, dec, mjd):
    """A stand-in for the night's horizon function: a smooth altitude between 30 and
    80 deg from a crude hour angle (sec z 1.02-2.0, as a real night); az unused."""
    ra, dec, mjd = (np.asarray(v, float) for v in (ra, dec, mjd))
    lst = (280.0 + 360.9856 * (mjd - 60151.0)) % 360.0
    ha = np.radians(lst - ra)
    alt = 30.0 + 50.0 * (0.5 + 0.5 * np.cos(ha)) * (0.7 + 0.3 * np.cos(np.radians(dec)))
    return alt, np.zeros_like(alt), np.degrees(ha)


def _night(rng, quad_target=20000.0, noise=1.0, n_cal_files=12, n_sts=6, sts=True, atmosphere=True):
    """Flat VIS records + NS_MI_AIRPATH tables of a night: CAL1, CAL2 (calibrators), TGT
    (with an injected quadratic phase), STS (equal air paths). With `atmosphere` the sky
    records carry the height term (h_A - h_B) / sin(alt) of ground air (same P, T, Q)."""
    x = 1.0 / WAVE - np.mean(1.0 / WAVE)
    dry, vap = dispersion.air_columns(WAVE, x, P, T)
    basis = dispersion.fibre_basis(x)
    recs = {c: [] for c in ("TARGET", "MJD", "STA_INDEX", "WAVE_ID", "VISPHI", "VISPHIERR",
                            "VISAMP", "VISAMPERR", "FLAG", "EFF_WAVE", "RA", "DEC")}
    airpath = {}
    stars = [("CAL1", n_cal_files), ("CAL2", n_cal_files), ("TGT", n_cal_files)]
    if sts:
        stars.append(("STS", n_sts))
    for star, nfile in stars:
        carts = {}
        for f in range(nfile):
            mjd = 60151.2 + 0.02 * f + {"CAL1": 0.0, "CAL2": 0.005, "TGT": 0.01, "STS": -0.1}[star]
            cart = rng.uniform(0, 40, 6) if star != "STS" else rng.uniform(0, 40, 6)
            carts[mjd] = cart
            alt = hor(*RADEC[star], mjd)[0] if (atmosphere and star != "STS") else 90.0
            for a, b in BASES:
                dl = 0.0 if star == "STS" else 2.0 * (cart[b - 1] - cart[a - 1])
                dl0 = 0.0 if star == "STS" else AIR0[b] - AIR0[a]
                if atmosphere and star != "STS":
                    dl = dl + (HEIGHT[a] - HEIGHT[b]) / np.sin(np.radians(alt))
                fib = sum((FIBRE[b][j] - FIBRE[a][j]) * basis[:, j] for j in range(2))
                tau, off = rng.uniform(-3, 3), rng.uniform(-180, 180)
                phi = PROF["phase_sign"] * ((dl + dl0) * dry + dl * Q_TRUE * vap) + fib + off + 360.0 * tau * x
                if star == "TGT":
                    phi = phi + quad_target * basis[:, 0]
                phi = phi + rng.normal(0, noise, len(WAVE))
                for k in range(len(WAVE)):
                    recs["TARGET"].append(star)
                    recs["MJD"].append(mjd)
                    recs["STA_INDEX"].append((a, b))
                    recs["WAVE_ID"].append(k)
                    recs["VISPHI"].append(dispersion.mod360(phi[k]))
                    recs["VISPHIERR"].append(noise)
                    recs["VISAMP"].append(0.8)
                    recs["VISAMPERR"].append(0.02)
                    recs["FLAG"].append(False)
                    recs["EFF_WAVE"].append(WAVE[k] * 1e-6)
                    recs["RA"].append(RADEC[star][0])
                    recs["DEC"].append(RADEC[star][1])
        airpath[star] = Table(rows=[(1, m, 0.0, s, c[s - 1]) for m, c in carts.items() for s in TELS],
                              names=("TARGET_ID", "MJD", "INT_TIME", "STA_INDEX", "CART_POS"))
    vis = {c: np.array(v) for c, v in recs.items()}
    vis["STA_INDEX"] = np.array(recs["STA_INDEX"], int)
    headers = [{"source": "CAL1", "calib": 1, "target": 0}, {"source": "CAL2", "calib": 1, "target": 1},
               {"source": "TGT", "calib": 0, "target": 1}, {"source": "STS", "calib": 0, "target": 0}]
    return vis, airpath, headers, basis


def _fibre_check(law, tol):
    """tol: allowed error in degrees at the band edge (x = 0.04 um^-1), per order."""
    edge = 0.04 ** np.array([2.0, 3.0])
    for tel, coef in FIBRE.items():
        ref = np.array(coef) - np.array(FIBRE[1])
        assert np.all(np.abs(law["fibre"][tel] - ref) * edge < tol), (tel, law["fibre"][tel], ref)


def test_law_recovered_with_sts():
    rng = np.random.default_rng(1)
    vis, airpath, headers, basis = _night(rng)
    res = dispersion.calibrate_phases(vis, WAVE, headers, airpath, PROF, internal=("STS",),
                                      pressure_mbar=P, temp_k=T, heights=HEIGHT, hor=hor)
    law = res["law"]
    assert law["fibre_source"] == "STS" and law["atmosphere"] == "HEIGHT"
    atm = res["rows"]["airpath_atm"]
    assert np.all(atm[res["rows"]["target"] == "STS"] == 0.0) and np.ptp(atm) > 5.0
    assert abs(law["q_gm3"] - Q_TRUE) < 3 * law["q_err"] + 0.05 and law["q_err"] < 0.5
    _fibre_check(law, tol=0.6)
    for tel, v in AIR0.items():
        assert abs(law["airpath0"][tel] - v) < 0.5, (tel, law["airpath0"][tel], v)
    assert np.all(np.abs(law["air_check"]["measured"] - law["air_check"]["model"]) < 3 * law["air_check"]["error"] + 20)
    # the calibrators' own fibre fit (which absorbs the fixed air paths) agrees with the
    # STS fibre term plus the fitted fixed air paths: the whole sky-beam term per telescope
    alt = dispersion._fibre_dict(law["theta_cals"], law["names"], law["tels"], law["fibre_orders"])
    x = res["rows"]["x"]
    dry, _ = dispersion.air_columns(WAVE, x, P, T)
    for tel in TELS[1:]:
        sky = basis @ law["fibre"][tel] + PROF["phase_sign"] * law["airpath0"][tel] * dry
        assert np.all(np.abs(basis @ alt[tel] - sky) < 1.0), tel
    rows, rec = res["rows"], res["records"]
    # calibrators and STS flat within the noise after the full model
    cal = np.isin(rows["target"], ["CAL1", "CAL2", "STS"])
    resid = res["diag"]["resid_full"][cal][rows["valid"][cal]]
    assert abs(np.std(resid) - 1.0) < 0.25
    # the target keeps its quadratic phase: fit it back from the corrected phases
    tg = rows["target"] == "TGT"
    quad = basis[:, 0] / np.sum(basis[:, 0] ** 2)
    q_tgt = res["diag"]["resid_full"][tg] @ quad
    assert abs(np.mean(q_tgt) - 20000.0) < 600.0 and np.std(q_tgt) < 2000.0
    # the corrected flat array is aligned with the input records
    k = np.flatnonzero((vis["TARGET"] == "TGT") & (vis["WAVE_ID"] == 3))[:5]
    assert np.isfinite(res["visphi"][k]).all()
    # removed quantities recorded per record
    assert rec["METHOD"][tg][0] == "GD+OFFSET" and np.all(np.abs(rec["GD"][cal]) < 4.0)
    assert np.all(rec["AIRPATH"][rows["target"] == "STS"] == 0.0)
    assert np.allclose(rec["AIRATM"], atm)


def test_atmospheric_term_is_the_airmass_dependence():
    """Without the height term the fixed air paths absorb -h_tel x sec z of the stars
    (biased, star dependent); with it they are recovered and the calibrators go flat."""
    rng = np.random.default_rng(7)
    vis, airpath, headers, basis = _night(rng)
    without = dispersion.calibrate_phases(vis, WAVE, headers, airpath, PROF, internal=("STS",),
                                          pressure_mbar=P, temp_k=T)
    with_ = dispersion.calibrate_phases(vis, WAVE, headers, airpath, PROF, internal=("STS",),
                                        pressure_mbar=P, temp_k=T, heights=HEIGHT, hor=hor)
    assert without["law"]["atmosphere"] == "NONE" and with_["law"]["atmosphere"] == "HEIGHT"
    assert abs(with_["law"]["airpath0"][5] - AIR0[5]) < 0.5
    assert abs(without["law"]["airpath0"][5] - AIR0[5]) > 3.0     # W1, 10.8 m below S1
    rows = with_["rows"]
    cal = np.isin(rows["target"], ["CAL1", "CAL2"])
    r_with = np.std(with_["diag"]["resid_full"][cal][rows["valid"][cal]])
    r_without = np.std(without["diag"]["resid_full"][cal][rows["valid"][cal]])
    assert r_with < 1.3 and r_without > 1.2 * r_with
    cards = dict((k, v) for k, v, _ in dispersion.law_header(with_["law"]))
    assert cards["NS_MIATM"] == "HEIGHT" and cards["NS_MIDSP"] == "pycal-dispersion-2"


def test_law_from_calibrators_without_sts():
    rng = np.random.default_rng(2)
    vis, airpath, headers, basis = _night(rng, sts=False, atmosphere=False)
    res = dispersion.calibrate_phases(vis, WAVE, headers, airpath, PROF, internal=(),
                                      pressure_mbar=P, temp_k=T)
    law = res["law"]
    assert law["fibre_source"] == "CALS"
    assert abs(law["q_gm3"] - Q_TRUE) < 3 * law["q_err"] + 0.05
    # the fibre term absorbs the fixed air paths: compare the total per-telescope curve
    x = res["rows"]["x"]
    dry, _ = dispersion.air_columns(WAVE, x, P, T)
    for tel in TELS[1:]:
        truth = basis @ (np.array(FIBRE[tel]) - np.array(FIBRE[1])) + PROF["phase_sign"] * AIR0[tel] * dry
        assert np.all(np.abs(basis @ law["fibre"][tel] - truth) < 1.0), tel


def test_no_delay_cleanup_keeps_slope():
    rng = np.random.default_rng(3)
    vis, airpath, headers, basis = _night(rng, atmosphere=False)
    res = dispersion.calibrate_phases(vis, WAVE, headers, airpath, PROF, internal=("STS",),
                                      pressure_mbar=P, temp_k=T, no_gd_cleanup=("TGT",))
    rec, rows = res["records"], res["rows"]
    tg = rows["target"] == "TGT"
    assert np.all(rec["METHOD"][tg] == "OFFSET") and np.all(rec["GD"][tg] == 0.0)
    # the slope survives in the corrected phases
    x = rows["x"]
    slopes = [np.polyfit(x, np.degrees(np.unwrap(np.radians(p))), 1)[0]
              for p in res["diag"]["resid_full"][tg]]
    assert np.std(slopes) > 100.0


def test_generic_instrument_has_no_air_term():
    rng = np.random.default_rng(4)
    vis, airpath, headers, basis = _night(rng, sts=False, atmosphere=False)
    prof = instruments.profile("TEST")
    res = dispersion.calibrate_phases(vis, WAVE, headers, airpath, prof, heights=HEIGHT, hor=hor)
    assert np.all(res["rows"]["airpath"] == 0.0) and res["law"]["q_gm3"] == prof["default_q_gm3"]
    assert np.all(res["rows"]["airpath_atm"] == 0.0) and res["law"]["atmosphere"] == "NONE"
    assert np.isfinite(res["visphi"]).all()


def test_header_cards_and_table():
    rng = np.random.default_rng(5)
    vis, airpath, headers, basis = _night(rng, n_cal_files=4, n_sts=3, atmosphere=False)
    res = dispersion.calibrate_phases(vis, WAVE, headers, airpath, PROF, internal=("STS",))
    cards = dict((k, v) for k, v, _ in dispersion.law_header(res["law"], 1.5))
    assert cards["NS_MIFSR"] == "STS" and cards["NS_MIGDT"] == 1.5 and "NS_MF2_3" in cards
    assert all(len(k) <= 8 for k in cards)
    tab = dispersion.records_table(res["records"], np.flatnonzero(res["rows"]["target"] == "TGT"))
    assert len(tab) == 4 * len(BASES) and tab["METHOD"][0] == "GD+OFFSET"


def test_bad_records_do_not_pull_the_law():
    rng = np.random.default_rng(6)
    vis, airpath, headers, basis = _night(rng, atmosphere=False)
    # corrupt 15% of the calibrator records with 30-degree wiggles
    rows = dispersion.rows_of(vis, WAVE)
    cal = np.flatnonzero(np.isin(rows["target"], ["CAL1", "CAL2"]))
    bad = rng.choice(cal, size=len(cal) // 7, replace=False)
    for r in bad:
        k = rows["index"][r]
        vis["VISPHI"][k] = dispersion.mod360(vis["VISPHI"][k] + 30.0 * np.sin(np.arange(len(WAVE)) * 2.1))
    res = dispersion.calibrate_phases(vis, WAVE, headers, airpath, PROF, internal=("STS",),
                                      pressure_mbar=P, temp_k=T)
    law = res["law"]
    assert abs(law["q_gm3"] - Q_TRUE) < 0.5
    _fibre_check(law, tol=0.6)
    assert law["n_cal_used"] <= len(cal) - len(bad) // 2       # most bad records left out
    # calibrator errors inflated on the bad records only
    err = res["visphierr"]
    assert np.median(err[rows["index"][bad]]) > 5.0 and np.median(err[rows["index"][np.setdiff1d(cal, bad)]]) < 1.5
