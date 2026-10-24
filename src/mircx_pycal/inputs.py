"""Input discovery and per-file target names (mircx_cal.script section A)."""
from pathlib import Path

from astropy.io import fits

from .idlstr import string_vector

# Output-directory names that mark an already-merged directory (script line 79).
OUTPUT_DIR_NAMES = ("MIRCX_IDL", "MIFRINGES_PYCAL")


def find_input_files(input_dir):
    """mircx_cal.script lines 97-122: list a night's input files, non-recursive.

    `input_dir` is the IDL directory string with its trailing '/'. Tries
    '*_oifits.fits', then 'MIRC_L1.*.oifits', then 'PION*.fits'. Returns
    (files, mirc_check, pionier_check). The checks are substring tests on the
    first file's full path, as in IDL, so a directory path containing 'PION'
    also sets pionier_check.
    """
    files = []
    for pattern in ("*_oifits.fits", "MIRC_L1.*.oifits", "PION*.fits"):
        files = sorted(input_dir + p.name for p in Path(input_dir).glob(pattern))
        if files:
            break
    first = files[0] if files else ""
    mirc_check = int(first.find("MIRC_L1.") > 0)
    pionier_check = int(first.find("PION") > 0)
    return files, mirc_check, pionier_check


def is_output_dir(input_dir):
    """mircx_cal.script lines 79-83: True if `input_dir` is already an output dir,
    in which case merging and cleaning are skipped. Also accepts the Python name."""
    return any(name in input_dir for name in OUTPUT_DIR_NAMES)


def l1_dir(input_dir, subdir="MIFRINGES_PYCAL"):
    """mircx_cal.script line 85 (IDL: subdir='MIRCX_IDL'). Keeps IDL's '//' join."""
    return input_dir + "/" + subdir + "/"


def output_label(dir_l1):
    """mircx_cal.script lines 132-133: label = last path component of `dir_l1`.

    Used in output file names; equals the output subdirectory name.
    """
    return list(reversed(string_vector(dir_l1, "/")))[1]


def esopar(cards, parameter):
    """MIRCX/DRS/esopar.pro lines 4-54 for string values.

    `cards` are raw 80-character header card images. Matches `parameter` as a
    substring anywhere in a card; if several match, uses the one whose '=' comes
    first. Returns the text between the first two quotes, or '-1' if no card
    matches. (Unquoted numeric values are not needed in section A.)
    """
    hits = [c for c in cards if parameter in c]
    if not hits:
        return "-1"
    card = min(hits, key=lambda c: c.find("="))  # IDL: first of the shortest
    p1 = card.find("'")
    if p1 == -1:
        raise NotImplementedError(f"numeric esopar value: {card!r}")
    p2 = card.find("'", p1 + 1)
    return card[p1 + 1:p2]


def primary_header_cards(path):
    """Raw 80-character primary-header cards up to and including END (as IDL headfits)."""
    cards = []
    with open(path, "rb") as fh:
        while True:
            block = fh.read(2880).decode("ascii", "replace")
            if len(block) < 2880:
                raise ValueError(f"no END card in {path}")
            for i in range(0, 2880, 80):
                cards.append(block[i:i + 80])
                if block[i:i + 8] == "END     ":
                    return cards


def target_name(path):
    """mircx_cal.script lines 145-168: the target name recorded in one file.

    First of: header 'HIERARCH ESO OBS TARG NAME', header 'OBJECT', or the
    first OI_TARGET TARGET entry (text before any '(').
    """
    cards = primary_header_cards(path)
    with fits.open(path) as hdul:
        oi_target = hdul["OI_TARGET"].data["TARGET"][0]
    name = esopar(cards, "HIERARCH ESO OBS TARG NAME").strip()
    if name == "-1":
        name = esopar(cards, "OBJECT").strip()
    if name == "-1":
        name = string_vector(oi_target, "(")[0].strip()
    return name


def target_radec(path):
    """First OI_TARGET (RAEP0, DECEP0) in degrees: the catalog position, not pointing."""
    with fits.open(path) as hdul:
        t = hdul["OI_TARGET"].data
        return float(t["RAEP0"][0]), float(t["DECEP0"][0])
