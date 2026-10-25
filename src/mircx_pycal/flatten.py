"""One record per (row, channel) for the whole night (mircx_cal.script section D).

IDL: Libraries/OI-data/extract_vis2data_fast.pro, extract_t3data_fast.pro,
extract_visdata_fast.pro, ri2at.pro; MIRCX/DRS/chara_hor.pro; script lines 449-556.
"""
import numpy as np
from astropy.table import Table, vstack

from .merge import seconds_since_0h

F32 = np.float32


def ri2at(re, im):
    """Libraries/OI-data/ri2at.pro lines 1-40: amplitude and angle (deg, 0-360).

    Amplitude goes through IDL single-precision COMPLEX(), as in IDL. With re=V and
    im=U this gives baseline length and position angle east of north.
    """
    re = np.asarray(re, float)
    im = np.asarray(im, float)
    amp = np.abs(re.astype(F32) + 1j * im.astype(F32)).astype(float)
    ph = np.zeros_like(re)
    nz = re != 0
    ph[nz] = np.arctan(im[nz] / re[nz]) * 180.0 / np.pi
    ph[re < 0] += 180.0
    ph = np.fmod(ph + 360.0, 360.0)
    ph[(re == 0) & (im < 0)] = 270.0
    ph[(re == 0) & (im > 0)] = 90.0
    return amp, ph


def _common(tab, wave, target, row_fields):
    """Columns shared by all record types, repeated per channel."""
    nrow, nw = len(tab), len(wave)
    rep = lambda x: np.repeat(np.asarray(x), nw, axis=0)
    date_obs = tab.meta.get("DATE-OBS", "")
    mjd = np.asarray(tab["MJD"], float)
    cols = {
        "DATE_OBS": np.full(nrow * nw, date_obs),
        "EFF_WAVE": np.tile(np.asarray(wave["EFF_WAVE"], float), nrow),
        "EFF_BAND": np.tile(np.asarray(wave["EFF_BAND"], float), nrow),
        "WAVE_ID": np.tile(np.arange(nw, dtype=np.int16), nrow),
        "TARGET": np.full(nrow * nw, target["TARGET"]),
        "RA": np.full(nrow * nw, float(target["RAEP0"])),
        "DEC": np.full(nrow * nw, float(target["DECEP0"])),
        "EQUINOX": np.full(nrow * nw, float(target["EQUINOX"])),
        "TIME": rep(seconds_since_0h(mjd, [date_obs] * nrow)),
        "MJD": rep(mjd),
        "INT_TIME": rep(tab["INT_TIME"]),
    }
    for name in row_fields:
        cols[name] = rep(tab[name])
    return cols


def _channels(tab, names):
    return {n: np.asarray(tab[n]).reshape(-1) for n in names}


def flatten_vis2(tab, wave, target):
    """extract_vis2data_fast.pro lines 1-190 for one star's OI_VIS2."""
    c = _common(tab, wave, target, ["UCOORD", "VCOORD", "STA_INDEX"])
    c.update(_channels(tab, ["VIS2DATA", "VIS2ERR", "FLAG"]))
    c["U"] = c["UCOORD"] / c["EFF_WAVE"]
    c["V"] = c["VCOORD"] / c["EFF_WAVE"]
    c["BASELINE"], c["PA"] = ri2at(c["VCOORD"], c["UCOORD"])
    c["SFU"] = c["BASELINE"] / c["EFF_WAVE"]
    return Table(c)


def flatten_vis(tab, wave, target):
    """extract_visdata_fast.pro for one star's OI_VIS (amplitude/phase columns)."""
    c = _common(tab, wave, target, ["UCOORD", "VCOORD", "STA_INDEX"])
    c.update(_channels(tab, ["VISAMP", "VISAMPERR", "VISPHI", "VISPHIERR", "FLAG"]))
    c["U"] = c["UCOORD"] / c["EFF_WAVE"]
    c["V"] = c["VCOORD"] / c["EFF_WAVE"]
    c["BASELINE"], c["PA"] = ri2at(c["VCOORD"], c["UCOORD"])
    c["SFU"] = c["BASELINE"] / c["EFF_WAVE"]
    return Table(c)


def flatten_t3(tab, wave, target):
    """extract_t3data_fast.pro lines 1-209 for one star's OI_T3."""
    c = _common(tab, wave, target, ["U1COORD", "V1COORD", "U2COORD", "V2COORD", "STA_INDEX"])
    c.update(_channels(tab, ["T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR", "FLAG"]))
    c["U3COORD"] = -1.0 * c["U1COORD"] - c["U2COORD"]
    c["V3COORD"] = -1.0 * c["V1COORD"] - c["V2COORD"]
    for k in "123":
        c["U" + k] = c[f"U{k}COORD"] / c["EFF_WAVE"]
        c["V" + k] = c[f"V{k}COORD"] / c["EFF_WAVE"]
        c["BASELINE" + k], c["PA" + k] = ri2at(c[f"V{k}COORD"], c[f"U{k}COORD"])
    return Table(c)


def flatten_night(stars, legacy_quirks=False):
    """Flat V2, T3 and VIS records of all stars, sorted by MJD (script lines 522-534).

    `stars`: list of cleaned table dicts (deepclean.apply_clean output plus OI_TARGET).
    Legacy: closure phases with T3PHIERR < 1e-5 are flagged (script lines 528-532); the
    fixed path handles invalid errors in deepclean's validity rule.
    """
    parts = {"v2": [], "t3": [], "vis": []}
    for t in stars:
        target = t["OI_TARGET"][0]
        wave = t["OI_WAVELENGTH"]
        parts["v2"].append(flatten_vis2(t["OI_VIS2"], wave, target))
        parts["t3"].append(flatten_t3(t["OI_T3"], wave, target))
        parts["vis"].append(flatten_vis(t["OI_VIS"], wave, target))
    out = {}
    for k, p in parts.items():
        tab = vstack(p, metadata_conflicts="silent")
        out[k] = tab[np.argsort(np.asarray(tab["MJD"]), kind="stable")]
    if legacy_quirks:
        bad = np.asarray(out["t3"]["T3PHIERR"]) < F32(1e-5)
        out["t3"]["FLAG"][bad] = True
    return out


def target_labels(stars):
    """Script lines 486-495: '<target>(xNNN)' with the number of OI_VIS2 rows."""
    return ["%s(x%03d)" % (str(t["OI_TARGET"]["TARGET"][0]).split("(")[0].strip(),
                            len(t["OI_VIS2"])) for t in stars]


def l2_prefix(eff_wave, beamcomb=None):
    """Script lines 489-494 for MIRC-X/MYSTIC: L2 file prefix from the band.

    IDL decides MYSTIC when the median wavelength exceeds 1.9 um (headers say
    INSTRUME='MIRCX' for both); BEAMCOMB ('MYSTIC' or 'MIRC') is the better source
    when given, and must agree with the band.
    """
    band_mystic = float(np.median(eff_wave)) > 1.9e-6
    if beamcomb is not None and (beamcomb.strip().upper() == "MYSTIC") != band_mystic:
        raise ValueError(f"BEAMCOMB={beamcomb!r} disagrees with median wavelength")
    return "MYSTIC_L2." if band_mystic else "MIRCX_L2."


CHARA_LAT = 34.0 + 13.0 / 60 + 33.3065 / 3600      # deg, chara_hor.pro
CHARA_LON = -(118.0 + 3.0 / 60 + 25.6858 / 3600)   # deg (east positive)


def chara_hor(ra, dec, mjd):
    """MIRCX/DRS/chara_hor.pro: altitude, 'azimuth' (IDL convention 270 - az) and hour
    angle (deg) at CHARA. Uses astropy without refraction; IDL's Astrolib eq2hor adds
    refraction and differs by up to ~0.1 deg near the horizon. Only sky distances for
    weighting depend on it (science lead: precision not critical)."""
    import astropy.units as u
    from astropy.coordinates import TETE, AltAz, EarthLocation, SkyCoord
    from astropy.time import Time

    loc = EarthLocation(lat=CHARA_LAT * u.deg, lon=CHARA_LON * u.deg, height=1742 * u.m)
    t = Time(np.asarray(mjd, float), format="mjd", scale="utc")
    c = SkyCoord(np.asarray(ra, float) * u.deg, np.asarray(dec, float) * u.deg, frame="fk5",
                 equinox="J2000")
    aa = c.transform_to(AltAz(obstime=t, location=loc))
    lst = t.sidereal_time("apparent", longitude=CHARA_LON * u.deg).deg
    ra_date = c.transform_to(TETE(obstime=t)).ra.deg   # RA of date, as eq2hor precesses
    ha = np.mod(lst - ra_date, 360.0)
    return aa.alt.deg, 270.0 - aa.az.deg, ha


# chara_hor.pro lines 25-26: 33.3065 and 25.6858 are IDL FLOAT literals (float32-rounded
# before promotion to double).
CHARA_LAT_LEGACY = 34.0 + 13.0 / 60 + float(F32(33.3065)) / 3600
CHARA_LONG_LEGACY = 118.0 + 3.0 / 60 + float(F32(25.6858)) / 3600   # deg W


def chara_hor_legacy(ra, dec, mjd):
    """MIRCX/DRS/chara_hor.pro lines 1-34, exactly: Astrolib eq2hor (precession,
    nutation, aberration, refraction at altitude 0) at the CHARA position; returns
    (tel_alt, tel_az = 270 - az, tel_ha) in degrees. ra, dec in degrees (J2000)."""
    from .astrolib import eq2hor

    jd = np.asarray(mjd, dtype=np.float64) + 2400000.5
    alt, az, ha = eq2hor(ra, dec, jd, lat=CHARA_LAT_LEGACY, lon=-1.0 * CHARA_LONG_LEGACY)
    return alt, 270.0 - az, ha
