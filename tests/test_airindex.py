"""Air refractivity (Colavita et al. 2004); no IDL oracle. Checked against the paper's
own numbers: Ciddor agreement, Table 4 dispersion factors, the PTI group-minus-phase
rate (Sec. 3.1.1), the humidity of the Table 1 note, and the K-band curvature of
Sec. 3.3."""
import numpy as np
import pytest

from mircx_pycal import airindex as ai


def test_band_edge_padding():
    """A channel just outside a tabulated band (MYSTIC K: 1.998 um; K_GRISM981: 1.970 um,
    science lead 2026-12-13) is extrapolated; one well inside an absorption gap is refused."""
    n = ai.refractivity(np.array([1.998, 2.00, 2.42, 1.970]), 820.0, 290.0, 3.0)
    assert np.all(np.isfinite(n)) and abs(n[0] / n[1] - 1) < 1e-4 and abs(n[3] / n[1] - 1) < 1e-3
    with pytest.raises(ValueError):
        ai.refractivity(1.85, 820.0, 290.0, 3.0)


def test_table_matches_ciddor_dry_air():
    waves = np.array([1.50, 1.60, 1.70, 1.75, 2.00, 2.20, 2.40])
    table = ai.dry_term(waves, ai.P_REF, ai.T_REF)
    ciddor = ai.ciddor_dry(waves, ai.P_REF, ai.T_REF)
    assert np.all(np.abs(table / ciddor - 1) < 2e-4)


def test_dispersion_factors_table4():
    """d = (dN/N)/(dk/k) at 2.2 um: dry 0.0024, water vapour -0.442 (Table 4)."""
    p, t, q = ai.P_REF, ai.T_REF, ai.Q_REF
    d_t = ai.dispersion(2.2, p, t, 0.0) / ai.dry_term(2.2, p, t)
    d_q = (ai.dispersion(2.2, p, t, q) - ai.dispersion(2.2, p, t, 0.0)) / ai.vapour_term(2.2, q)
    assert abs(d_t - 0.0024) < 0.0004
    assert abs(d_q + 0.442) < 0.02
    d_q16 = (ai.dispersion(1.6, p, t, q) - ai.dispersion(1.6, p, t, 0.0)) / ai.vapour_term(1.6, q)
    assert abs(d_q16 + 0.169) < 0.02


def test_pti_group_minus_phase_rate():
    """Sec. 3.1.1: T = 15 C, P = 800 mbar, 4.3-12.8 mbar water vapour -> D = 0.59-0.76
    um per metre of air delay at K."""
    t, p = 288.16, 800.0
    lo = ai.dispersion(2.2, p, t, ai.A_Q * 4.3 / t) * 1e6
    hi = ai.dispersion(2.2, p, t, ai.A_Q * 12.8 / t) * 1e6
    assert abs(lo - 0.59) < 0.03 and abs(hi - 0.76) < 0.03


def test_humidity_of_table_note():
    """Table 1 note: Q = 3 g m^-3 at 293.16 K is 4.1 mbar and 17% relative humidity."""
    assert abs(ai.vapour_pressure(293.16, 3.0) - 4.1) < 0.05
    rh = 3.0 / ai.vapour_density(293.16, 1.0)
    assert abs(rh - 0.17) < 0.01


def test_k_band_curvature_sec33():
    """Sec. 3.3: 100 m of air with Q = 3 g m^-3 leaves ~60 nm rms of path error over
    2.0-2.4 um after the linear (group-delay) term is removed."""
    waves = np.linspace(2.0, 2.4, 41)
    path = ai.vapour_term(waves, 3.0) * 100.0
    resid = path - np.polyval(np.polyfit(waves, path, 1), waves)
    assert 40e-9 < np.std(resid) < 80e-9


def test_phase_scales_with_path_and_rejects_gaps():
    ph = ai.phase(np.array([1.55, 1.65]), 2.0, 900.0, 285.0, 5.0)
    assert np.allclose(ph, 2 * ai.phase(np.array([1.55, 1.65]), 1.0, 900.0, 285.0, 5.0))
    with pytest.raises(ValueError):
        ai.refractivity(1.9, 900.0, 285.0, 5.0)
