"""Per-instrument facts the generic code reads instead of branching on the combiner.

Not in IDL (mircx_cal.script is CHARA/MIRC-X only). One profile per array/combiner
family; `profile(arrname)` picks it from OI_ARRAY.ARRNAME. Everything that depends on the
instrument lives here: how the differential air path is known, which stars are internal
light sources and what they are good for, the laboratory air defaults.

CHARA (MIRC-X, MYSTIC), science lead 2026-10-27:
- the air path of a beam is the delay-line cart position (header CARTPOS keywords, double
  pass: factor 2); the long pipes and the PoPs are in vacuum. The differential air path
  is recorded as 2 (cart_B - cart_A) (IDL line 547); the sign of the air phase in the
  pipeline's VISPHI convention is `phase_sign` (-1: checked on 2023Jul26, where the
  measured curvature per metre, -819 deg/um^-2, matches the dry-air model, +835);
- the STS (internal source) bypasses the delay lines, so its records have equal air
  paths: the differential air path is 0 whatever the carts read;
- the STS records measure the fibre dispersion mismatch between beams, which is constant
  over a night: they train the fibre polynomial (dispersion.py). This use of an internal
  source is CHARA/MIRC-X/MYSTIC specific; other combiners do not get it;
- the air that matters is the laboratory's (delay lines), nearly constant over a night:
  pressure and temperature are per-night constants (defaults below, overridable), and the
  water-vapour density is fitted on the calibrators;
- the stations sit at different heights (OI_ARRAY STAXYZ z: W1 -10.8 m, E1 -5.9 m below
  S1), so the light to a lower telescope crosses (h_ref - h_tel) / sin(alt) more ground
  air, which the delay lines compensate with laboratory air: `atmosphere` = "height" adds
  that column to the differential air path (dispersion.atmospheric_paths; found on
  2023Jul26, where it is the whole of the airmass dependence of the fitted air paths).
"""
from . import merge

PROFILES = {
    "CHARA": {
        "name": "CHARA (MIRC-X, MYSTIC)",
        "airpath": "carts",                      # NS_MI_AIRPATH.CART_POS, metres
        "cart_keys": merge.CHARA_CART_KEYS,
        "cart_factor": 2.0,                      # mircx_cal.script line 547: 2 x (cart_B - cart_A)
        "phase_sign": -1.0,                      # VISPHI = -(air phase of B minus A), see above
        "internal_prefix": "STS",                # aliases.INTERNAL_PREFIX
        "internal_airpath_zero": True,
        "fibre_from_internal": True,
        "atmosphere": "height",                  # (h_A - h_B) / sin(alt) of ground air, same P, T, Q
        "lab_pressure_mbar": 820.0,              # Mount Wilson, 1742 m
        "lab_temp_k": 290.0,                     # laboratory, ~17 C
        "default_q_gm3": 3.0,                    # water vapour when nothing constrains it
    },
    "GENERIC": {
        "name": "generic",
        "airpath": None,                         # unknown: no air term (dL = 0)
        "cart_keys": {},
        "cart_factor": 0.0,
        "phase_sign": 1.0,
        "internal_prefix": None,
        "internal_airpath_zero": True,
        "fibre_from_internal": False,
        "atmosphere": None,
        "lab_pressure_mbar": 1013.25,
        "lab_temp_k": 293.16,
        "default_q_gm3": 3.0,
    },
}


def profile(arrname: str | None) -> dict:
    """The profile for an OI_ARRAY.ARRNAME ('CHARA...' -> CHARA, else GENERIC)."""
    key = (arrname or "").strip().upper()
    if key.startswith("CHARA"):
        return dict(PROFILES["CHARA"], arrname=key)
    return dict(PROFILES["GENERIC"], arrname=key)
