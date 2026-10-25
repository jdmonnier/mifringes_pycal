"""IDL Astrolib EQ2HOR chain, reproducing IDL bit-for-bit where it matters (~1e-12 deg).

IDL sources: Libraries/Astrolib/pro/astro/{eq2hor,precess,premat,co_nutate,nutate,
co_aberration,sunpos,ct2lst,hadec2altaz,co_refract,ten}.pro, Libraries/Astrolib/pro/
misc/cirrange.pro and IDL's lib/poly.pro.

IDL arithmetic mirrored here:
- Undecorated literals (``23.4392911``, ``20.49552``, ``0.0166667``, ...) are IDL FLOAT;
  combined with doubles they are promoted *after* rounding to float32, so they enter
  as ``_f(x) = float(np.float32(x))``. Mixed float/double array literals (nutate
  ``coeff1``, ``sdelt``, ``cdelt``) likewise hold float32-rounded values.
- IDL ``mod`` on doubles is C ``fmod`` (sign of the dividend): ``np.fmod``.
- EQ2HOR precesses one element at a time (scalar path of PRECESS); every step is
  elementwise, so it is vectorised here without changing results. CO_REFRACT's
  per-element iteration is vectorised with a per-element convergence mask.
"""
import numpy as np

D2R = np.pi / 180.0


def _f(x):
    """Value of an IDL FLOAT literal promoted to double."""
    return float(np.float32(x))


def _arr(x):
    return np.atleast_1d(np.asarray(x, dtype=np.float64))


def _out(y, like):
    return y if np.ndim(like) else y[0]


def ten(dd, mm=0.0, ss=0.0):
    """Sexagesimal -> decimal (three-argument form, non-negative inputs).

    IDL: Libraries/Astrolib/pro/astro/ten.pro lines 1-73 (vector=dblarr(3) path, l. 47-67).
    Arguments are stored into a double vector, so pass float32-rounded values for IDL
    float literals (e.g. ``ten(23, 26, _f(21.448))``).
    """
    v = np.abs(np.array([dd, mm, ss], dtype=np.float64))
    sign = -1.0 if (dd < 0 or mm < 0 or ss < 0) else 1.0
    return (v[0] + v[1] / 60.0 + v[2] / 3600.0) * sign


def poly(x, c):
    """Horner evaluation, IDL lib/poly.pro: y = c[n]; y = y*x + c[i], i = n-1..0."""
    y = c[-1] + 0.0 * x
    for ci in c[-2::-1]:
        y = y * x + ci
    return y


def cirrange(ang, radians=False):
    """IDL: Libraries/Astrolib/pro/misc/cirrange.pro lines 1-49 (fmod, then +cnst if < 0)."""
    cnst = np.pi * 2.0 if radians else 360.0
    ang = np.fmod(ang, cnst)
    return np.where(ang < 0.0, ang + cnst, ang)


def premat(equinox1, equinox2, fk4=False):
    """Precession matrix, vectorised over equinox2.

    IDL: Libraries/Astrolib/pro/astro/premat.pro lines 1-92. Returns ``R`` with shape
    (..., 3, 3) such that the rotated vector is ``x2 = R @ x`` (IDL's ``r # x``, i.e.
    ``R = transpose`` of IDL's column-major r[col,row]).
    """
    sec_to_rad = (np.pi / 180.0) / 3600.0
    t = 0.001 * (np.asarray(equinox2, dtype=np.float64) - equinox1)
    if not fk4:
        st = 0.001 * (equinox1 - 2000.0)
        a = sec_to_rad * t * (23062.181 + st * (139.656 + 0.0139 * st)
                              + t * (30.188 - 0.344 * st + 17.998 * t))
        b = sec_to_rad * t * t * (79.280 + 0.410 * st + 0.205 * t) + a
        c = sec_to_rad * t * (20043.109 - st * (85.33 + 0.217 * st)
                              + t * (-42.665 - 0.217 * st - 41.833 * t))
    else:
        st = 0.001 * (equinox1 - 1900.0)
        a = sec_to_rad * t * (23042.53 + st * (139.75 + 0.06 * st)
                              + t * (30.23 - 0.27 * st + 18.0 * t))
        b = sec_to_rad * t * t * (79.27 + 0.66 * st + 0.32 * t) + a
        c = sec_to_rad * t * (20046.85 - st * (85.33 + 0.37 * st)
                              + t * (-42.67 - 0.37 * st - 41.8 * t))
    sina, sinb, sinc = np.sin(a), np.sin(b), np.sin(c)
    cosa, cosb, cosc = np.cos(a), np.cos(b), np.cos(c)
    # IDL rows r[*,k] become numpy columns R[:, k].
    r0 = [cosa * cosb * cosc - sina * sinb, sina * cosb + cosa * sinb * cosc, cosa * sinc]
    r1 = [-cosa * sinb - sina * cosb * cosc, cosa * cosb - sina * sinb * cosc, -sina * sinc]
    r2 = [-cosb * sinc, -sinb * sinc, cosc]
    return np.stack([np.stack(r0, -1), np.stack(r1, -1), np.stack(r2, -1)], -1)


def precess(ra, dec, equinox1, equinox2, fk4=False):
    """Precess (ra, dec) in degrees; elementwise, one equinox2 per element.

    IDL: Libraries/Astrolib/pro/astro/precess.pro lines 1-163 (scalar path, npts=1, as
    called per element by eq2hor). Sums of the matrix product are done in IDL order.
    """
    deg_to_rad = np.pi / 180.0
    ra_rad = _arr(ra) * deg_to_rad
    dec_rad = _arr(dec) * deg_to_rad
    a = np.cos(dec_rad)
    x = [a * np.cos(ra_rad), a * np.sin(ra_rad), np.sin(dec_rad)]
    r = premat(equinox1, equinox2, fk4=fk4) * np.ones((ra_rad.size, 1, 1))
    x2 = [r[:, i, 0] * x[0] + r[:, i, 1] * x[1] + r[:, i, 2] * x[2] for i in range(3)]
    ra_out = np.arctan2(x2[1], x2[0]) / deg_to_rad
    ra_out = ra_out + (ra_out < 0.0) * 360.0
    dec_out = np.arcsin(x2[2]) / deg_to_rad
    return _out(ra_out, ra), _out(dec_out, dec)


# nutate.pro lines 66-124 (float literals inside double arrays are float32-rounded)
_NUT_COEFF = [
    [297.85036, 445267.111480, _f(-0.0019142), 1.0 / 189474.0],
    [357.52772, 35999.050340, -0.0001603, -1.0 / 3e5],
    [134.96298, 477198.867398, 0.0086972, 1.0 / 5.625e4],
    [93.27191, 483202.017538, _f(-0.0036825), -1.0 / 3.27270e5],
    [125.04452, -1934.136261, 0.0020708, 1.0 / 4.5e5],
]
_D_LNG = [0, -2, 0, 0, 0, 0, -2, 0, 0, -2, -2, -2, 0, 2, 0, 2, 0, 0, -2, 0, 2, 0, 0, -2, 0,
          -2, 0, 0, 2, -2, 0, -2, 0, 0, 2, 2, 0, -2, 0, 2, 2, -2, -2, 2, 2, 0, -2, -2, 0, -2,
          -2, 0, -1, -2, 1, 0, 0, -1, 0, 0, 2, 0, 2]
_M_LNG = [0, 0, 0, 0, 1, 0, 1, 0, 0, -1] + [0] * 17 + [2, 0, 2, 1, 0, -1, 0, 0, 0, 1, 1, -1,
                                                       0, 0, 0, 0, 0, 0, -1, -1, 0, 0, 0, 1,
                                                       0, 0, 1, 0, 0, 0, -1, 1, -1, -1, 0, -1]
_MP_LNG = [0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, -1, 0, 1, -1, -1, 1, 2, -2, 0, 2, 2, 1, 0, 0,
           -1, 0, -1, 0, 0, 1, 0, 2, -1, 1, 0, 1, 0, 0, 1, 2, 1, -2, 0, 1, 0, 0, 2, 2, 0, 1,
           1, 0, 0, 1, -2, 1, 1, 1, -1, 3, 0]
_F_LNG = [0, 2, 2, 0, 0, 0, 2, 2, 2, 2, 0, 2, 2, 0, 0, 2, 0, 2, 0, 2, 2, 2, 0, 2, 2, 2, 2, 0,
          0, 2, 0, 0, 0, -2, 2, 2, 2, 0, 2, 2, 0, 2, 2, 0, 0, 0, 2, 0, 2, 0, 2, -2, 0, 0, 0,
          2, 2, 0, 0, 2, 2, 2, 2]
_OM_LNG = [1, 2, 2, 2, 0, 0, 2, 1, 2, 2, 0, 1, 2, 0, 1, 2, 1, 1, 0, 1, 2, 2, 0, 2, 0, 0, 1,
           0, 1, 2, 1, 1, 1, 0, 1, 2, 2, 0, 2, 1, 0, 2, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0,
           0, 0, 2, 0, 0, 2, 2, 2, 2]
_SIN_LNG = [-171996, -13187, -2274, 2062, 1426, 712, -517, -386, -301, 217, -158, 129, 123,
            63, 63, -59, -58, -51, 48, 46, -38, -31, 29, 29, 26, -22, 21, 17, 16, -16, -15,
            -13, -12, 11, -10, -8, 7, -7, -7, -7, 6, 6, 6, -6, -6, 5, -5, -5, -5, 4, 4, 4,
            -4, -4, -4, 3, -3, -3, -3, -3, -3, -3, -3]
_SDELT = [_f(v) for v in [-174.2, -1.6, -0.2, 0.2, -3.4, 0.1, 1.2, -0.4, 0, -0.5, 0, 0.1,
                          0, 0, 0.1, 0, -0.1]] + [0.0] * 10 + [_f(-0.1), 0.0, _f(0.1)] \
    + [0.0] * 33
_COS_LNG = [92025, 5736, 977, -895, 54, -7, 224, 200, 129, -95, 0, -70, -53, 0, -33, 26, 32,
            27, 0, -24, 16, 13, 0, -12, 0, 0, -10, 0, -8, 7, 9, 7, 6, 0, 5, 3, -3, 0, 3, 3,
            0, -3, -3, 3, 3, 0, 3, 3, 3] + [0] * 14
_CDELT = [_f(v) for v in [8.9, -3.1, -0.5, 0.5, -0.1, 0.0, -0.6, 0.0, -0.1, 0.3]] + [0.0] * 53
_NUT_TERMS = np.array([_D_LNG, _M_LNG, _MP_LNG, _F_LNG, _OM_LNG, _SIN_LNG, _SDELT, _COS_LNG,
                       _CDELT], dtype=np.float64)
assert _NUT_TERMS.shape == (9, 63)


def nutate(jd):
    """Nutation in longitude and obliquity (arcsec), IAU 1980 series (Meeus ch. 22).

    IDL: Libraries/Astrolib/pro/astro/nutate.pro lines 1-145. TOTAL is summed
    sequentially over the 63 terms.
    """
    dtor = np.pi / 180.0
    t = (_arr(jd) - 2451545.0) / 36525.0
    d, m, mprime, f, omega = (cirrange(poly(t, c) * dtor, radians=True) for c in _NUT_COEFF)
    dl, ml, mpl, fl, oml, sin_lng, sdelt, cos_lng, cdelt = _NUT_TERMS
    nut_long = np.zeros_like(t)
    nut_obliq = np.zeros_like(t)
    for k in range(63):
        arg = dl[k] * d + ml[k] * m + mpl[k] * mprime + fl[k] * f + oml[k] * omega
        nut_long = nut_long + (sdelt[k] * t + sin_lng[k]) * np.sin(arg)
        nut_obliq = nut_obliq + (cdelt[k] * t + cos_lng[k]) * np.cos(arg)
    return _out(0.0001 * nut_long, jd), _out(0.0001 * nut_obliq, jd)


def co_nutate(jd, ra, dec):
    """Nutation offsets (arcsec) of (ra, dec) (degrees, equinox of date).

    IDL: Libraries/Astrolib/pro/astro/co_nutate.pro lines 1-112.
    Returns (d_ra, d_dec, eps [rad], d_psi [arcsec], d_eps [arcsec]).
    """
    jd, ra, dec = _arr(jd), _arr(ra), _arr(dec)
    d2as = np.pi / (180.0 * 3600.0)
    t = (jd - 2451545.0) / 36525.0
    d_psi, d_eps = nutate(jd)
    eps0 = _f(23.4392911) * 3600.0 - _f(46.8150) * t - _f(0.00059) * t**2 \
        + _f(0.001813) * t**3
    eps = (eps0 + d_eps) / 3600.0 * D2R
    ce, se = np.cos(eps), np.sin(eps)
    x = np.cos(ra * D2R) * np.cos(dec * D2R)
    y = np.sin(ra * D2R) * np.cos(dec * D2R)
    z = np.sin(dec * D2R)
    x2 = x - (y * ce + z * se) * d_psi * d2as
    y2 = y + (x * ce * d_psi - z * d_eps) * d2as
    z2 = z + (x * se * d_psi + y * d_eps) * d2as
    r = np.sqrt(x2**2 + y2**2 + z2**2)
    xyproj = np.sqrt(x2**2 + y2**2)
    ra2 = np.where(xyproj != 0, np.arctan2(y2, x2), 0.0)
    dec2 = np.where((xyproj != 0) | (z != 0), np.arcsin(z2 / r), 0.0)
    ra2 = ra2 / D2R
    dec2 = dec2 / D2R
    ra2 = np.where(ra2 < 0.0, ra2 + 360.0, ra2)
    return (ra2 - ra) * 3600.0, (dec2 - dec) * 3600.0, eps, d_psi, d_eps


def sunpos(jd):
    """Apparent solar RA, Dec, mean longitude, obliquity (degrees), low precision.

    IDL: Libraries/Astrolib/pro/astro/sunpos.pro lines 1-167 (degrees output).
    """
    dtor = np.pi / 180.0
    t = (_arr(jd) - 2415020.0) / 36525.0
    l = (279.696678 + np.fmod(36000.768925 * t, 360.0)) * 3600.0
    me = 358.475844 + np.fmod(35999.049750 * t, 360.0)
    ellcor = (6910.1 - 17.2 * t) * np.sin(me * dtor) + 72.3 * np.sin(2.0 * me * dtor)
    l = l + ellcor
    mv = 212.603219 + np.fmod(58517.803875 * t, 360.0)
    vencorr = 4.8 * np.cos((299.1017 + mv - me) * dtor) + \
        5.5 * np.cos((148.3133 + 2.0 * mv - 2.0 * me) * dtor) + \
        2.5 * np.cos((315.9433 + 2.0 * mv - 3.0 * me) * dtor) + \
        1.6 * np.cos((345.2533 + 3.0 * mv - 4.0 * me) * dtor) + \
        1.0 * np.cos((318.15 + 3.0 * mv - 5.0 * me) * dtor)
    l = l + vencorr
    mm = 319.529425 + np.fmod(19139.858500 * t, 360.0)
    marscorr = 2.0 * np.cos((343.8883 - 2.0 * mm + 2.0 * me) * dtor) + \
        1.8 * np.cos((200.4017 - 2.0 * mm + me) * dtor)
    l = l + marscorr
    mj = 225.328328 + np.fmod(3034.6920239 * t, 360.0)
    jupcorr = 7.2 * np.cos((179.5317 - mj + me) * dtor) + \
        2.6 * np.cos((263.2167 - mj) * dtor) + \
        2.7 * np.cos((87.1450 - 2.0 * mj + 2.0 * me) * dtor) + \
        1.6 * np.cos((109.4933 - 2.0 * mj + me) * dtor)
    l = l + jupcorr
    d = 350.7376814 + np.fmod(445267.11422 * t, 360.0)
    l = l + 6.5 * np.sin(d * dtor)
    l = l + 6.4 * np.sin((231.19 + 20.20 * t) * dtor)
    l = np.fmod(l + 2592000.0, 1296000.0)
    longmed = l / 3600.0
    l = l - 20.5
    omega = 259.183275 - np.fmod(1934.142008 * t, 360.0)
    l = l - 17.2 * np.sin(omega * dtor)
    oblt = 23.452294 - 0.0130125 * t + (9.2 * np.cos(omega * dtor)) / 3600.0
    l = l / 3600.0
    ra = np.arctan2(np.sin(l * dtor) * np.cos(oblt * dtor), np.cos(l * dtor))
    ra = np.where(ra < 0.0, ra + 2.0 * np.pi, ra)
    dec = np.arcsin(np.sin(l * dtor) * np.sin(oblt * dtor))
    return tuple(_out(v, jd) for v in (ra / dtor, dec / dtor, longmed, oblt))


def co_aberration(jd, ra, dec, eps=None):
    """Annual aberration offsets (arcsec) of (ra, dec) (degrees).

    IDL: Libraries/Astrolib/pro/astro/co_aberration.pro lines 1-78. ``eps`` (radians,
    true obliquity) is normally passed from co_nutate, as eq2hor does.
    """
    jd, ra, dec = _arr(jd), _arr(ra), _arr(dec)
    t = (jd - 2451545.0) / 36525.0
    if eps is None:                                   # lines 40-53
        d_epsilon = nutate(jd)[1]
        eps0 = ten(23, 26, _f(21.448)) * 3600.0 - _f(46.8150) * t - _f(0.00059) * t**2 \
            + _f(0.001813) * t**3
        eps = (eps0 + d_epsilon) / 3600.0 * D2R
    sunlon = sunpos(jd)[2]
    e = 0.016708634 - 0.000042037 * t - 0.0000001267 * t**2
    pi = _f(102.93735) + _f(1.71946) * t + _f(0.00046) * t**2
    k = _f(20.49552)
    cd, sd = np.cos(dec * D2R), np.sin(dec * D2R)
    ce, te = np.cos(eps), np.tan(eps)
    cp, sp = np.cos(pi * D2R), np.sin(pi * D2R)
    cs, ss = np.cos(sunlon * D2R), np.sin(sunlon * D2R)
    ca, sa = np.cos(ra * D2R), np.sin(ra * D2R)
    term1 = (ca * cs * ce + sa * ss) / cd
    term2 = (ca * cp * ce + sa * sp) / cd
    term3 = (cs * ce * (te * cd - sa * sd) + ca * sd * ss)
    term4 = (cp * ce * (te * cd - sa * sd) + ca * sd * sp)
    return -k * term1 + e * k * term2, -k * term3 + e * k * term4


def ct2lst(lng, jd):
    """Local mean sidereal time (hours) from JD; CT2LST, lst, lng, tz, jd form.

    IDL: Libraries/Astrolib/pro/astro/ct2lst.pro lines 1-104 (N_params = 4 path).
    """
    c = [280.46061837, 360.98564736629, 0.000387933, _f(38710000.0)]
    t0 = _arr(jd) - 2451545.0
    t = t0 / 36525
    theta = c[0] + (c[1] * t0) + t**2 * (c[2] - t / c[3])
    lst = (theta + float(lng)) / 15.0
    lst = np.where(lst < 0.0, 24.0 + np.fmod(lst, 24), lst)
    return _out(np.fmod(lst, 24.0), jd)


def hadec2altaz(ha, dec, lat, ws=False):
    """(ha, dec) -> (alt, az), degrees; az east of north (or west of south if ws).

    IDL: Libraries/Astrolib/pro/astro/hadec2altaz.pro lines 1-74.
    """
    ha, dec = _arr(ha), _arr(dec)
    sh, ch = np.sin(ha * D2R), np.cos(ha * D2R)
    sd, cd = np.sin(dec * D2R), np.cos(dec * D2R)
    sl, cl = np.sin(lat * D2R), np.cos(lat * D2R)
    x = -ch * cd * sl + sd * cl
    y = -sh * cd
    z = ch * cd * cl + sd * sl
    r = np.sqrt(x**2 + y**2)
    az = np.arctan2(y, x) / D2R
    alt = np.arctan2(z, r) / D2R
    az = np.where(az < 0, az + 360.0, az)
    if ws:
        az = np.fmod(az + 180.0, 360.0)
    return alt, az


def co_refract_forward(a, p=1010.0, t=283.0):
    """Refraction (degrees) for apparent altitude a (degrees), Saemundsson/Bennett.

    IDL: Libraries/Astrolib/pro/astro/co_refract.pro lines 108-137 (float32 literals).
    """
    a = np.asarray(a, dtype=np.float64)
    r = _f(0.0166667) / np.tan((a + _f(7.31) / (a + _f(4.4))) * D2R)
    low = _f(3.569) * (_f(0.1594) + _f(0.0196) * a + _f(0.00002) * a**2) \
        / (1.0 + _f(0.505) * a + _f(0.0845) * a**2)
    r = np.where(a < 15.0, low, r)
    tpcor = p / 1010.0 * 283 / t
    return tpcor * r


def co_refract(a, altitude=0.0, pressure=None, temperature=None, to_observed=False,
               epsilon=0.25):
    """Apparent <-> observed altitude (degrees).

    IDL: Libraries/Astrolib/pro/astro/co_refract.pro lines 139-183. ``altitude`` is an
    IDL FLOAT (eq2hor default ``0.``), so the default temperature and pressure are
    computed in float32 as IDL does. The /TO_OBSERVED iteration (per element in IDL)
    runs vectorised; each element stops at the same iteration as in IDL.
    """
    a = _arr(a)
    alt32 = np.float32(altitude)
    if temperature is None:
        temperature = np.float32(211.5) if alt32 > 11000 else \
            np.float32(283.0) - np.float32(0.0065) * alt32
    if pressure is None:
        pressure = np.float32(1010.0) * (np.float32(1) - np.float32(np.float32(6.5)
                                         / np.float32(288000)) * alt32) ** np.float32(5.255)
    p = float(pressure) + a * 0.0
    t = float(temperature) + a * 0.0
    if not to_observed:
        return a - co_refract_forward(a, p, t)
    cur = a + co_refract_forward(a, p, t)
    todo = np.ones(a.shape, bool)
    while todo.any():
        last = cur[todo]
        new = a[todo] + co_refract_forward(last, p[todo], t[todo])
        cur[todo] = new
        done = np.abs(last - new) * 3600.0 < _f(epsilon)
        idx = np.flatnonzero(todo)
        todo[idx[done]] = False
    return cur


def eq2hor(ra, dec, jd, lat, lon, altitude=0.0):
    """J2000 (ra, dec) [deg] -> (alt, az, ha) [deg] at JD, IDL EQ2HOR defaults.

    IDL: Libraries/Astrolib/pro/astro/eq2hor.pro lines 143-262 with precess_=nutate_=
    aberration_=refract_=1, no /B1950, no /WS (az east of north). ``lon`` is east
    longitude in degrees; ``altitude`` in metres (IDL FLOAT, default 0.).
    """
    ra, dec, jd = np.broadcast_arrays(_arr(ra), _arr(dec), _arr(jd))
    j_now = (jd - _f(2451545.0)) / 365.25 + 2000.0              # line 197
    ra_, dec_ = precess(ra, dec, 2000.0, j_now)                  # lines 206-210
    dra1, ddec1, eps, d_psi, _ = co_nutate(jd, ra_, dec_)        # line 220
    dra2, ddec2 = co_aberration(jd, ra_, dec_, eps=eps)          # line 221
    ra_ = ra_ + (dra1 * 1 + dra2 * 1) / 3600.0
    dec_ = dec_ + (ddec1 * 1 + ddec2 * 1) / 3600.0
    lmst = ct2lst(lon, jd) * 15.0                                # lines 232-234
    last = lmst + d_psi * np.cos(eps) / 3600.0
    ha = last - ra_                                              # lines 242-245
    ha = np.where(ha < 0, ha + 360.0, ha)
    ha = np.fmod(ha, 360.0)
    alt, az = hadec2altaz(ha, dec_, lat)                         # line 250
    alt = co_refract(alt, altitude=altitude, to_observed=True)   # lines 258-259
    return alt, az, ha
