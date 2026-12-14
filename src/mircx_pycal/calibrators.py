"""Target/calibrator selection and calibrator models (mircx_cal.script section E).

IDL: mircx_cal.script lines 557-783; MIRCX/DRS/searchcalinfo.pro, readcalinfo.pro.
The legacy readers reproduce IDL's use of mircx_calibrators.txt; the fixed path uses a
JSON database with several entries per star and per-band models, plus catalogue
lookups by position (JSDC v2, Merand et al. 2005, Kervella et al. 2021).
"""
import json
import os
import warnings
from datetime import date
from pathlib import Path

import numpy as np

from .idlstr import string_vector
from .log import get_logger

log = get_logger(__name__)

VIZIER_SERVERS = ("vizier.cds.unistra.fr", "vizier.cfa.harvard.edu")
DB_FORMAT = "mifringes-calibrators"
DATA = Path(__file__).parent / "data"
MERAND_CSV = DATA / "catalogs" / "merand2005_calib.csv"
SOURCE_PRIORITY = ("user", "chara", "merand", "jsdc")   # agreed 2026-10-25
KERVELLA_SNR_WARN = 3.0
# SIMBAD object types that make a poor calibrator (variables, binaries, emission lines)
BAD_OTYPE_TOKENS = ("V*", "SB*", "EB*", "**", "Be*", "Em*", "Ce*", "Mi*", "LP*", "RR*",
                    "Pu*", "s*b", "Ro*", "BY*", "RS*", "Al*", "WR*", "C*")


class CalibratorWarning(UserWarning):
    """A calibrator choice needs a human look."""


# --- legacy: mircx_calibrators.txt ------------------------------------------------
def read_calinfo_txt(path):
    """MIRCX/DRS/readcalinfo.pro lines 1-22: whitespace-split lines name ud err ref.

    As in IDL, every line is read (a '#' line is just a name that never matches).
    """
    cals = []
    with open(path) as fh:
        for line in fh:
            av = string_vector(line.rstrip("\n"))
            if len(av) >= 4:
                cals.append((av[0], float(av[1]), float(av[2]), av[3]))
    return cals


def search_calinfo(cals, name):
    """MIRCX/DRS/searchcalinfo.pro lines 1-20: first entry whose name equals `name` with
    spaces replaced by underscores; returns (ud, err, reference) or None."""
    key = name.replace(" ", "_")
    for n, ud, err, ref in cals:
        if n == key:
            return ud, err, ref
    return None


def legacy_selection(stars, txt_path):
    """Script lines 657-778 with the dialogs' defaults (auto run): every star a target,
    stars found in mircx_calibrators.txt calibrators with their UD diameter.

    Returns (headers, listnames) like IDL: headers are dicts with source, calib, target,
    calsize, calsizeerr, special, reference.
    """
    cals = read_calinfo_txt(txt_path)
    headers, listnames = [], []
    for s in stars:
        found = search_calinfo(cals, s)
        h = {"source": s, "target": 1, "calib": int(found is not None), "special": 0,
             "calsize": float(np.float32(found[0])) if found else 0.0,
             "calsizeerr": float(np.float32(found[1])) if found else 0.0,
             "reference": found[2] if found else " "}
        headers.append(h)
        listnames.append(s if not found else
                         "%s [KNOWN CAL: UD %4.2f +/- %4.2f mas]" % (s, np.float32(found[0]), np.float32(found[1])))
    return headers, listnames


# --- catalogue lookups -----------------------------------------------------------------
class Catalogs:
    """JSDC v2 and Kervella et al. 2021 via VizieR (by position, cached), Merand 2005 from
    the bundled CSV."""

    def __init__(self, cache_path=None, radius_arcsec=5.0):
        """radius_arcsec: match radius. Catalogue positions are accurate to << 1",
        so 5" avoids picking up a neighbour (IDL used 1': SU Cyg -> an A0 star nearby)."""
        self.cache_path = cache_path
        self.radius = radius_arcsec
        self.cache = {}
        if cache_path and os.path.exists(cache_path):
            with open(cache_path) as fh:
                self.cache = json.load(fh)
        self._merand = None

    def _cached(self, key, fetch):
        if key not in self.cache:
            self.cache[key] = fetch()
            if self.cache_path:
                with open(self.cache_path, "w") as fh:
                    json.dump(self.cache, fh, indent=1)
        return self.cache[key]

    def _vizier(self, catalog, ra, dec):
        import astropy.units as u
        from astropy.coordinates import SkyCoord
        from astroquery.vizier import Vizier

        # CDS first, then the Harvard mirror (same order as the SIMBAD lookups)
        for attempt, server in enumerate(VIZIER_SERVERS, 1):
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    r = Vizier(columns=["**", "_r"], row_limit=20,
                               vizier_server=server).query_region(
                        SkyCoord(ra, dec, unit="deg"), radius=self.radius * u.arcsec,
                        catalog=catalog)
                break
            except Exception as exc:  # requests/urllib timeouts, server errors
                if attempt == len(VIZIER_SERVERS):
                    raise
                log.warning("VizieR %s query failed at %s (%s); trying next server",
                            catalog, server, exc)
        if not r:
            return []
        t = r[0]
        rows = []
        for row in t:
            rows.append({k: (None if np.ma.is_masked(row[k]) else
                             (row[k].item() if hasattr(row[k], "item") else str(row[k])))
                         for k in t.colnames})
        return sorted(rows, key=lambda x: x.get("_r") or 0.0)

    def jsdc(self, ra, dec):
        """Nearest JSDC v2 entry within the radius (dict) or None; warns on several."""
        rows = self._cached(f"jsdc:{ra:.6f}:{dec:.6f}",
                            lambda: self._vizier("II/346/jsdc_v2", ra, dec))
        if len(rows) > 1:
            warnings.warn(f"JSDC: {len(rows)} entries within {self.radius:g}\" of "
                          f"({ra:.5f}, {dec:.5f}); using the nearest", CalibratorWarning)
        return rows[0] if rows else None

    def kervella(self, ra, dec):
        """Nearest Kervella et al. 2021 (proper-motion anomaly) entry or None."""
        rows = self._cached(f"kervella:{ra:.6f}:{dec:.6f}",
                            lambda: self._vizier("J/A+A/657/A7/tablea1", ra, dec))
        return rows[0] if rows else None

    def merand(self, ra, dec, radius_arcsec=5.0):
        """Merand et al. 2005 entry within 5\" from the bundled catalogue, or None."""
        if self._merand is None:
            import astropy.units as u
            from astropy.coordinates import SkyCoord
            from astropy.table import Table
            t = Table.read(MERAND_CSV, format="ascii.csv", comment="#")
            self._merand = (t, SkyCoord(t["RAJ2000"], t["DEJ2000"], unit=(u.hourangle, u.deg)))
        import astropy.units as u
        from astropy.coordinates import SkyCoord
        t, coords = self._merand
        sep = SkyCoord(ra, dec, unit="deg").separation(coords).arcsec
        k = int(np.argmin(sep))
        if sep[k] > radius_arcsec:
            return None
        return {c: (None if np.ma.is_masked(t[c][k]) else t[c][k].item()
                    if hasattr(t[c][k], "item") else t[c][k]) for c in t.colnames}


def band_of(eff_wave):
    """Photometric band of a setup from its median wavelength (MIRC-X H, MYSTIC K)."""
    w = float(np.median(eff_wave))
    return "K" if w > 1.9e-6 else "H"


# --- JSON calibrator database ------------------------------------------------------------
def empty_db():
    return {"format": DB_FORMAT, "version": 1, "stars": {}}


def load_db(path):
    if path is None or not os.path.exists(path):
        return empty_db()
    with open(path) as fh:
        db = json.load(fh)
    if db.get("format") != DB_FORMAT:
        raise ValueError(f"{path} is not a {DB_FORMAT} file")
    return db


def save_db(db, path):
    with open(path, "w") as fh:
        json.dump(db, fh, indent=1)
        fh.write("\n")


def make_entry(band, model, params, errors, source, reference, notes="", status="",
               author=""):
    """One calibrator model: e.g. band 'H', model 'ud', params {'diameter': 0.385} (mas),
    errors {'diameter': 0.0099}. Models: 'ud', 'ellipse', 'binary', ... (any params).

    `notes` is free text on how the model was derived (data, nights, method, who), kept
    with the entry; `status` says how far it can be trusted or shared: 'published',
    'internal' (our own work, not published yet), 'caution' (do not use without a look),
    or '' (not reviewed); `author` is who derived it. Science lead, 2026-12-14: keep such
    notes, especially for internal work; a star may hold entries from several people."""
    return {"band": band, "model": model, "params": dict(params), "errors": dict(errors),
            "source": source, "reference": reference, "added": date.today().isoformat(),
            "notes": notes, "status": status, "author": author}


def merge_db(db, other):
    """Add another database's entries to `db` (in place): entries of a star are appended
    after the existing ones, identical entries (date aside) are not repeated. Returns the
    number added. Several entries per star and band are normal; `choose_entry` picks."""
    same = lambda a, b: all(a.get(k) == b.get(k) for k in
                            ("band", "model", "params", "errors", "source", "reference"))
    added = 0
    for star, entries in other["stars"].items():
        have = db["stars"].setdefault(star, [])
        for e in entries:
            if not any(same(e, h) for h in have):
                have.append(dict(e))
                added += 1
    return added


# --- one-time import of the IDL calibrator file ---------------------------------------------
# Reference texts in mircx_calibrators.txt that are catalogue look-ups (most were appended
# by IDL itself when an unknown calibrator was used): kept for the record with source
# 'idl-catalogue', which ranks after every live source, so the catalogues still decide.
_CATALOGUE_REF = ("bourges2017", "jmmc", "searchcal", "search_cal", "merand2005", "none")
_INTERNAL_REF = ("jdm_", "mircx", "mircxfit")
_CAUTION_REF = ("dontuse", "bad_calibrator", "binary", "rough", "multiple")


def import_idl_txt(txt_path, alias_db, band="H"):
    """Calibrator database from an IDL mircx_calibrators.txt (not an IDL routine: a
    one-time conversion; the legacy path keeps reading the text file itself).

    Each line `name ud err reference` becomes a uniform-disk entry in `band` (the file's
    values are H-band, used by IDL for K too). '#' lines are skipped. The star key is the
    alias database's canonical name when the name is known there, else the name with
    underscores as spaces. Hand-derived lines get source 'user'; catalogue look-ups get
    'idl-catalogue'. The file's reference text is kept as `reference`; `status` is
    'internal' for our own fits, 'caution' where the text warns. Lines for one star keep
    file order (IDL uses the first). Returns (db, n_lines).
    """
    from . import aliases
    index = aliases.name_index(alias_db)
    db = empty_db()
    n = 0
    for name, ud, err, ref in read_calinfo_txt(txt_path):
        if name.startswith("#"):
            continue
        plain = aliases.norm_name(name.replace("_", " "))
        canon = index.get(aliases.norm_name(name)) or index.get(plain) or {plain}
        low = ref.lower()
        catalogue = low.startswith(_CATALOGUE_REF) and not any(t in low for t in _CAUTION_REF)
        status = ("caution" if any(t in low for t in _CAUTION_REF)
                  else "internal" if low.startswith(_INTERNAL_REF) else "")
        entry = make_entry(band, "ud", {"diameter": ud}, {"diameter": err},
                           "idl-catalogue" if catalogue else "user", ref,
                           notes=f"imported from {os.path.basename(str(txt_path))} "
                                 f"(H-band UD; IDL used it for K too)", status=status)
        db["stars"].setdefault(sorted(canon)[0], []).append(entry)
        n += 1
    return db, n


def catalogue_entries(star_info, band):
    """Candidate UD entries for one star from Merand and JSDC (in priority order)."""
    out = []
    m = star_info.get("merand")
    col = {"J": "UDdiamJ", "H": "UDdiamH", "K": "UDdiamKs"}.get(band)
    if m and col and m.get(col):
        out.append(make_entry(band, "ud", {"diameter": m[col]},
                              {"diameter": m.get("e_UDdiam") or 0.0}, "merand",
                              "Merand et al. 2005, A&A 433, 1155"))
    j = star_info.get("jsdc")
    if j and j.get(f"UDD{band}"):
        ud = j[f"UDD{band}"]
        frac = (j.get("e_LDD") or 0.0) / j["LDD"] if j.get("LDD") else 0.0
        out.append(make_entry(band, "ud", {"diameter": ud}, {"diameter": ud * frac}, "jsdc",
                              "Chelli et al. 2016 / Bourges et al. 2017 (JSDC v2)"))
    return out


def choose_entry(db, star, band, star_info=None, priority=SOURCE_PRIORITY):
    """The model to use for `star` in `band`: database entries and catalogue candidates,
    by source priority (user > chara > merand > jsdc), then newest. None if nothing."""
    cands = [e for e in db["stars"].get(star, []) if e["band"] == band]
    if star_info:
        cands += catalogue_entries(star_info, band)
    rank = {s: i for i, s in enumerate(priority)}
    cands.sort(key=lambda e: (rank.get(e["source"], len(rank)), [-int(x) for x in
                              e.get("added", "0-0-0").split("-")]))
    return cands[0] if cands else None


# --- calibrator guess and selection ------------------------------------------------------
def calibrator_guess(star, star_info, db, internal=False):
    """Pre-filled guess: is `star` likely a calibrator? Returns (bool, reason)."""
    if internal:
        return False, "internal source"
    own = [e for e in db["stars"].get(star, []) if e["source"] != "idl-catalogue"]
    if any(e.get("status") == "caution" for e in own):
        return False, "calibrator database: caution (%s)" % next(
            e["reference"] for e in own if e.get("status") == "caution")
    if own:
        return True, "in calibrator database"
    j = star_info.get("jsdc")
    if not j:
        return False, "not in JSDC"
    if j.get("CalFlag"):
        return False, f"JSDC CalFlag={j['CalFlag']}"
    k = star_info.get("kervella")
    snr = k.get("snrPMaH2EG3b") if k else None
    if snr is not None and snr > KERVELLA_SNR_WARN:
        return False, f"Kervella binary candidate (snrPMa={snr:.1f})"
    otype = star_info.get("otype") or ""
    if any(tok in otype for tok in BAD_OTYPE_TOKENS):
        return False, f"SIMBAD type {otype}"
    return True, "JSDC CalFlag=0"


def selection_table(stars, infos, db, band, internal):
    """Rows for the checklist: star, guess, reason, diameter source/value, warnings."""
    rows = []
    for s in stars:
        info = infos.get(s, {})
        guess, why = calibrator_guess(s, info, db, internal.get(s, False))
        entry = choose_entry(db, s, band, info)
        k = info.get("kervella")
        snr = k.get("snrPMaH2EG3b") if k else None
        rows.append({"star": s, "calibrator": guess, "target": not internal.get(s, False),
                     "why": why, "entry": entry, "sptype": (info.get("jsdc") or {}).get("SpType"),
                     "kervella_snr": snr})
        if guess and snr is not None and snr > KERVELLA_SNR_WARN:
            warnings.warn(f"{s}: Kervella binary indicator snrPMa={snr:.1f}", CalibratorWarning)
    return rows


def headers_from_rows(rows):
    """Transfer-function headers (source, calib, target, calsize, calsizeerr, special,
    reference) from the selection rows. Only uniform-disk models are supported so far; a
    chosen calibrator without one is not used."""
    headers = []
    for r in rows:
        e = r["entry"]
        ud = bool(r["calibrator"] and e and e.get("model") == "ud")
        headers.append({"source": r["star"], "target": int(bool(r["target"])), "calib": int(ud),
                        "calsize": float(e["params"]["diameter"]) if ud else 0.0,
                        "calsizeerr": float(e["errors"].get("diameter", 0.0)) if ud else 0.0,
                        "special": 0,
                        "reference": (e.get("reference") or e.get("source") or "") if ud else ""})
    return headers


def format_table(rows, band):
    lines = [f"  #  {'star':16s} cal  {'UD_' + band + ' (mas)':>16s}  {'source':7s} "
             f"{'SpType':12s} Kervella  why"]
    for i, r in enumerate(rows):
        e = r["entry"]
        ud = f"{e['params']['diameter']:.3f}±{e['errors'].get('diameter', 0):.3f}" if e else "-"
        snr = f"{r['kervella_snr']:.1f}" if r["kervella_snr"] is not None else "-"
        lines.append(f"{i:3d}  {r['star']:16s} {'[x]' if r['calibrator'] else '[ ]'}  {ud:>16s}  "
                     f"{(e or {}).get('source', '-'):7s} {str(r['sptype'] or '-'):12s} {snr:>8s}  "
                     f"{r['why']}")
    return "\n".join(lines)


def choose_interactively(rows, band, settings=None, input_fn=input, print_fn=print):
    """One setup form for all questions (terminal version until a GUI exists).

    Shows the run settings and the star table together. Edit with 'avg 15', 'id JDM',
    'prevflags yes' or calibrator numbers to toggle ('2 5'); Enter accepts everything.
    Returns (rows, settings).
    """
    settings = dict(settings or {})
    while True:
        print_fn("Settings: " + ", ".join(f"{k}={v}" for k, v in settings.items()))
        print_fn(format_table(rows, band))
        ans = input_fn("Edit (e.g. 'avg 15', 'id JDM', '2 5' toggles calibrators), "
                       "Enter to accept: ").strip()
        if not ans:
            return rows, settings
        key, _, val = ans.partition(" ")
        if key in ("avg", "avg_time"):
            settings["avg_time"] = float(val)
        elif key == "id":
            settings["identifier"] = val.strip()
        elif key in ("prevflags", "previous_flags"):
            settings["previous_flags"] = val.strip().lower() in ("y", "yes", "1", "true")
        else:
            for tok in ans.replace(",", " ").split():
                if tok.isdigit() and int(tok) < len(rows):
                    rows[int(tok)]["calibrator"] = not rows[int(tok)]["calibrator"]
