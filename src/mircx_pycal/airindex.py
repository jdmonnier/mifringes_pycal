"""Refractivity of air in the infrared (not in IDL).

Source: Colavita, Swain, Akeson, Koresko & Hill 2004, PASP 116, 876, "Effects of
Atmospheric Water Vapor on Infrared Interferometry" (docs/references/
Colavita2004_PASP116_876.pdf). The paper gives no closed formula for the IR water-vapour
term: Table 1 tabulates the refractivity from a HITRAN line-by-line sum, averaged over
10 nm, with gaps at the absorption bands, and eqs. (3)-(4) give the scaling with density.
Dry air follows Ciddor (1996) to 2.5 um.

Refractivity N = n - 1, at fixed total pressure P (eq. 4):
    N = N_T + N_Q,   N_T = R_d(l) a_d P / T,   N_Q = R_Q*(l) Q,
with Q the water-vapour density (g m^-3). Table 1 gives 1e8 N_d at P = 1013.25 mbar,
T = 293.16 K, 450 ppm CO2, and 1e8 N_Q for Q = 3 g m^-3, so the terms scale as
    N_T(l) = N_d(l) (P / 1013.25) (293.16 / T),   N_Q(l) = N_Q,table(l) Q / 3.
The phase of a differential air path L (metres) is 2 pi sigma N L with sigma = 1/lambda;
the dispersion module removes the linear part (group delay) and the offset and keeps the
curvature, which is what the humidity sets (water vapour is ~200x more dispersive than
dry air at K, Table 4). In-band line structure (Fig. 3b, ~1e-9 ripple) is not in the
table and is ignored.
"""
import numpy as np
from scipy.interpolate import CubicSpline

P_REF, T_REF, Q_REF = 1013.25, 293.16, 3.0      # Table 1 reference conditions
A_D, A_Q = 348.5, 216.6                         # g m^-3 mbar^-1 K (eq. 3)

# Table 1: wavelength (um), 1e8 N_d, 1e8 N_w (pure water vapour), 1e8 N_Q (water vapour
# displacing air at fixed total pressure). N_d to two decimals from JDM's transcription
# (~/IDLstuff/MIRC/colavita2004_refractivity_table1_highprecision.csv, used by his
# mirc_dispersion_test.script and chara_ldc.script); the paper prints integers. Gaps
# between 1.32-1.50, 1.75-2.00, 2.40-3.50, 4.10-4.50 and 4.90-8.00 um are absorption bands.
TABLE1 = np.array([
    (1.16, 26908.34, 92.25, -15.58), (1.20, 26900.90, 92.18, -15.62),
    (1.24, 26894.17, 92.10, -15.67), (1.28, 26888.07, 92.02, -15.73),
    (1.32, 26882.52, 91.92, -15.81),
    (1.50, 26862.80, 91.74, -15.91), (1.55, 26858.51, 91.64, -15.99),
    (1.60, 26854.61, 91.54, -16.08), (1.65, 26851.06, 91.44, -16.16),
    (1.70, 26847.82, 91.33, -16.26), (1.75, 26844.85, 91.19, -16.38),
    (2.00, 26833.17, 90.92, -16.61), (2.05, 26831.33, 90.76, -16.76),
    (2.10, 26829.62, 90.61, -16.90), (2.15, 26828.02, 90.46, -17.05),
    (2.20, 26826.52, 90.29, -17.21), (2.25, 26825.12, 90.10, -17.40),
    (2.30, 26823.80, 89.88, -17.61), (2.35, 26822.57, 89.61, -17.88),
    (2.40, 26821.40, 89.26, -18.22),
    (3.50, 26805.88, 88.80, -18.62), (3.60, 26804.76, 88.46, -18.95),
    (3.70, 26803.53, 88.12, -19.29), (3.80, 26802.09, 87.78, -19.62),
    (3.90, 26800.20, 87.43, -19.97), (4.00, 26797.26, 87.06, -20.33),
    (4.10, 26790.99, 86.68, -20.68),
    (4.50, 26813.60, 84.91, -22.54), (4.60, 26810.29, 84.39, -23.05),
    (4.70, 26808.42, 83.81, -23.62), (4.80, 26807.16, 83.17, -24.25),
    (4.90, 26806.24, 82.48, -24.94),
    (8.00, 26799.14, 81.19, -26.20), (8.50, 26798.72, 77.56, -29.83),
    (9.00, 26798.34, 74.43, -32.96), (9.50, 26797.98, 71.31, -36.08),
    (10.00, 26797.63, 68.16, -39.22), (10.50, 26797.27, 64.91, -42.48),
    (11.00, 26796.88, 61.52, -45.87), (11.50, 26796.44, 58.00, -49.39),
    (12.00, 26795.89, 54.30, -53.08), (12.50, 26795.17, 50.35, -57.02),
    (13.00, 26794.07, 46.33, -61.04), (13.50, 26792.46, 41.95, -65.42),
])
BANDS = [(1.16, 1.32), (1.50, 1.75), (2.00, 2.40), (3.50, 4.10), (4.50, 4.90), (8.00, 13.50)]
# Why extrapolate at all: Table 1 has no entries between 1.75 and 2.00 um (the authors left
# a gap at the 1.9 um water band) and the paper has no formula for the vapour term, so
# there are no coefficients for a channel below 2.00 um. MYSTIC K starts at 1.998 um in
# most modes and at 1.970 um in K_GRISM981 (13 channels, night 2024Jul02). Those channels
# take the K-band spline continued past its first point. Science lead, 2026-12-13:
# extrapolate. The dry term is smooth there (Ciddor's formula holds to 2.5 um); the vapour
# term changes slowly at the edge (1e8 N_Q -16.61 at 2.00, -16.76 at 2.05 um), but the
# table ignores in-band line structure, which grows toward 1.9 um. Mathar 2007 (J. Opt. A
# 9, 470) has no gap, but is one smooth polynomial over 1.3-2.5 um and its K-band vapour
# curvature is 1.8x this table's; checked 2026-12-13 and not adopted (docs/decisions.md).
BAND_PAD = 0.05     # um: a channel this close to a band edge takes the spline's extrapolation


def _splines(column):
    """One cubic spline in wavenumber per contiguous band (column 1: N_d, 3: N_Q)."""
    out = []
    for lo, hi in BANDS:
        sel = (TABLE1[:, 0] >= lo) & (TABLE1[:, 0] <= hi)
        sigma = 1.0 / TABLE1[sel, 0]
        order = np.argsort(sigma)
        out.append((lo, hi, CubicSpline(sigma[order], TABLE1[sel, column][order] * 1e-8)))
    return out


_ND, _NQ = _splines(1), _splines(3)


def _evaluate(splines, wave_um, derivative=0):
    wave = np.atleast_1d(np.asarray(wave_um, float))
    out = np.full(wave.shape, np.nan)
    for lo, hi, spl in splines:
        sel = (wave >= lo - BAND_PAD) & (wave <= hi + BAND_PAD) & np.isnan(out)
        out[sel] = spl(1.0 / wave[sel], derivative)
    if np.isnan(out).any():
        raise ValueError(f"wavelength outside the tabulated bands {BANDS}: "
                         f"{wave[np.isnan(out)]} um")
    return out


def dry_term(wave_um, pressure_mbar, temp_k):
    """N_T: dry-air refractivity at total pressure P (eq. 4, Table 1 scaled)."""
    return _evaluate(_ND, wave_um) * (pressure_mbar / P_REF) * (T_REF / temp_k)


def vapour_term(wave_um, q_gm3):
    """N_Q: water vapour displacing air at fixed total pressure, density Q (g m^-3)."""
    return _evaluate(_NQ, wave_um) * (q_gm3 / Q_REF)


def refractivity(wave_um, pressure_mbar, temp_k, q_gm3):
    """N = n - 1 at wavelength(s) in um, total pressure (mbar), temperature (K) and
    water-vapour density Q (g m^-3); eq. (4)."""
    return dry_term(wave_um, pressure_mbar, temp_k) + vapour_term(wave_um, q_gm3)


def dispersion(wave_um, pressure_mbar, temp_k, q_gm3):
    """D = group delay minus phase delay per unit air path (eq. 13): D = k dN/dk =
    -lambda dN/dlambda. Colavita Fig. 5: 0.59-0.76 um/m at K for PTI."""
    sigma = 1.0 / np.atleast_1d(np.asarray(wave_um, float))
    dn = (_evaluate(_ND, wave_um, 1) * (pressure_mbar / P_REF) * (T_REF / temp_k)
          + _evaluate(_NQ, wave_um, 1) * (q_gm3 / Q_REF))      # dN/dsigma
    return sigma * dn


def saturation_pressure(temp_k):
    """Saturation vapour pressure over water (mbar), Buck 1996 formula."""
    t = temp_k - 273.15
    return 6.1121 * np.exp((18.678 - t / 234.5) * (t / (257.14 + t)))


def vapour_density(temp_k, rel_humidity):
    """Water-vapour density Q (g m^-3) from temperature (K) and relative humidity (0-1):
    Q = 216.6 p_w / T with p_w in mbar (Table 1 note)."""
    return A_Q * rel_humidity * saturation_pressure(temp_k) / temp_k


def vapour_pressure(temp_k, q_gm3):
    """Water-vapour partial pressure (mbar) from density, the inverse of vapour_density."""
    return q_gm3 * temp_k / A_Q


def phase(wave_um, airpath_m, pressure_mbar, temp_k, q_gm3):
    """Phase (radians) of a differential air path (metres) at wavelength(s) in um:
    2 pi sigma N L, before removal of group delay and offset."""
    sigma = 1e6 / np.atleast_1d(np.asarray(wave_um, float))   # m^-1
    return 2 * np.pi * sigma * refractivity(wave_um, pressure_mbar, temp_k, q_gm3) * airpath_m


def ciddor_dry(wave_um, pressure_mbar, temp_k):
    """Dry-air refractivity, Ciddor 1996 (Appl. Opt. 35, 1566) eq. 1 for standard air
    (15 C, 1013.25 mbar, 450 ppm CO2), scaled with density P/T. Cross-check of Table 1
    (valid to 1.69 um in Ciddor; Colavita: agrees to 2.5 um)."""
    s2 = (1.0 / np.asarray(wave_um, float)) ** 2
    n_std = (5792105.0 / (238.0185 - s2) + 167917.0 / (57.362 - s2)) * 1e-8
    return n_std * (pressure_mbar / 1013.25) * (288.15 / temp_k)
