"""Where the stored 2024 IDL products of each oracle night live (read-only RAID)."""
from pathlib import Path

RAID = Path("/Volumes/MYSTICRAID6/DATA/MIRCX_MYSTIC_REDUCED")
STORED = {
    "shepard": RAID / "MIRCX/2023Jul26/oifits_jdm_normal_2024Mar14/MIRCX_IDL",
    "mystic_2022aug21": RAID / "MYSTIC/2022Aug21/oifits_jdm_normal_2024Apr02_coh15/MIRCX_IDL",
}


def stored_products(night):
    p = STORED.get(night)
    return p if p is not None and p.is_dir() else None
