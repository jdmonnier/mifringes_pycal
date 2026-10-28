"""Fixed-path validity rule (docs/decisions.md, section C): input data judged per
quantity and channel. One quantity of a pair invalid (value or error not finite, or
error <= 0) -> that quantity and its error NaN, record kept unflagged; both invalid, or
V2 / T3PHI invalid -> FLAG. The legacy path flags any NaN record as IDL does.
"""
import numpy as np
from test_gui_core import raw_star  # noqa: F401

from mircx_pycal import deepclean


def _night(seed=3):
    raw = raw_star("CAL", ntime=12, seed=seed)
    flux = [[m, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0] for m in np.unique(raw["OI_VIS2"]["MJD"])]
    vis, v2, t3 = raw["OI_VIS"], raw["OI_VIS2"], raw["OI_T3"]
    vis["VISAMP"][0, 1] = np.nan            # amplitude only
    vis["VISPHIERR"][1, 2] = 0.0            # phase only (error <= 0)
    vis["VISAMP"][2, 0] = np.nan            # both -> FLAG
    vis["VISPHI"][2, 0] = np.nan
    t3["T3AMPERR"][0, 1] = -1.0             # amplitude only
    t3["T3PHI"][1, 0] = np.nan              # phase -> FLAG
    v2["VIS2ERR"][0, 2] = np.nan            # V2 -> FLAG
    return raw, flux


def test_fixed_path_per_quantity():
    raw, flux = _night()
    res = deepclean.deepclean(raw, flux)
    out = deepclean.apply_clean(raw, res)
    vis, v2, t3 = out["OI_VIS"], out["OI_VIS2"], out["OI_T3"]
    assert not vis["FLAG"][0, 1] and np.isnan(vis["VISAMP"][0, 1]) and np.isnan(vis["VISAMPERR"][0, 1])
    assert np.isfinite(vis["VISPHI"][0, 1])
    assert not vis["FLAG"][1, 2] and np.isnan(vis["VISPHI"][1, 2]) and np.isnan(vis["VISPHIERR"][1, 2])
    assert np.isfinite(vis["VISAMP"][1, 2])
    assert vis["FLAG"][2, 0] and not vis["FLAG"][2, 1]
    assert not t3["FLAG"][0, 1] and np.isnan(t3["T3AMP"][0, 1]) and np.isfinite(t3["T3PHI"][0, 1])
    assert t3["FLAG"][1, 0] and not t3["FLAG"][1, 1]
    assert v2["FLAG"][0, 2] and not v2["FLAG"][0, 1]
    masks = res["nan_mask"]
    assert masks["OI_VIS"]["VISAMP"].sum() == 1 and masks["OI_VIS"]["VISPHI"].sum() == 1
    assert masks["OI_T3"]["T3AMP"].sum() == 1
    # the invalid points change nothing in the outlier tests (same removals as without them)
    res0 = deepclean.deepclean(raw_star("CAL", ntime=12, seed=3), flux)
    assert res["reasons"] == res0["reasons"]


def test_legacy_path_flags_record():
    raw, flux = _night()
    res = deepclean.deepclean_legacy(raw, flux)
    _, f_vis = res["OI_VIS"]
    assert f_vis[0, 1] and f_vis[2, 0] and not f_vis[1, 2]     # IDL: NaN flags, err=0 does not
    assert "nan_mask" in res and res["nan_mask"] == {}
