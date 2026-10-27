"""Canonical target names (aliases) via SIMBAD and the alias table.

IDL: MIRCX/DRS/mircx_aliascheck.pro; called from mircx_cal.script lines 177-196.
"""
import json
import os
import warnings
from datetime import date

from .idlstr import strcompress, string_vector
from .log import get_logger

log = get_logger(__name__)


class AliasError(RuntimeError):
    """The alias table is corrupt for this name (IDL stops here)."""


def read_alias_table(path):
    """mircx_aliascheck.pro lines 67-87: (identifier, alias) pairs, one per line.

    Each line is whitespace-trimmed and compressed, then split on ','.
    """
    with open(path) as fh:
        return [tuple(string_vector(line.rstrip("\n"), ",")[:2]) for line in fh]


SIMBAD_SERVERS = ("simbad.cds.unistra.fr", "simbad.harvard.edu")   # primary, mirror
SIMBAD_TIMEOUT = 30   # seconds per request (integer for astroquery); its default is 1080


class SimbadUnavailable(RuntimeError):
    """No SIMBAD server answered."""


def _simbad_client(server):
    """A fresh astroquery Simbad client on `server` (tests replace this)."""
    from astroquery.simbad import Simbad, conf

    with conf.set_temp("timeout", SIMBAD_TIMEOUT):
        q = Simbad()
    q.server = server
    return q


def simbad_call(query):
    """Run `query(client)` against each SIMBAD server in turn, primary then mirror,
    with a short socket timeout; SimbadUnavailable when none answers. Network and
    service errors move to the next server; anything else propagates."""
    import socket

    from pyvo.dal.exceptions import DALAccessError

    failures = []
    previous = socket.getdefaulttimeout()
    socket.setdefaulttimeout(SIMBAD_TIMEOUT)
    try:
        for server in SIMBAD_SERVERS:
            try:
                return query(_simbad_client(server))
            except (OSError, DALAccessError) as exc:
                failures.append(f"{server}: {type(exc).__name__}: {exc}")
                log.warning("SIMBAD %s failed (%s); trying next server", server,
                            type(exc).__name__)
    finally:
        socket.setdefaulttimeout(previous)
    raise SimbadUnavailable("no SIMBAD server answered; rerun later or with "
                            "--simbad-cache (" + "; ".join(failures) + ")")


def simbad_main_id(name):
    """Live SIMBAD main identifier for `name`, or None if not found."""
    result = simbad_call(lambda q: q.query_object(name))
    if result is None or len(result) == 0:
        return None
    return str(result["main_id"][0])


def resolve_alias(name, table, simbad=simbad_main_id, ask=None):
    """mircx_aliascheck.pro lines 5-131: canonical alias for one target name.

    `simbad(name)` returns SIMBAD's main identifier or None; tests inject
    recorded answers. The name is sent with its first space replaced by an
    underscore (IDL str_replace without /global). The
    identifier (whitespace-compressed), or the name with '_' turned back into
    spaces if SIMBAD fails, is looked up in `table`. With no match, `ask(name,
    identifier)` supplies a new alias (the caller appends it to the table); with
    no `ask`, AliasError is raised.
    """
    query = name.replace(" ", "_", 1)
    ident = simbad(query)
    if ident is not None:
        ident = strcompress(ident)
    else:
        ident = query.replace("_", " ")
    matches = [alias for key, alias in table if key == ident]
    if len(matches) > 1:
        raise AliasError(f"alias table has {len(matches)} entries for {ident!r}")
    if matches:
        return matches[0]
    if ask is None:
        raise AliasError(f"no alias established for {name!r} (SIMBAD: {ident!r})")
    return ask(name, ident)


def resolve_aliases(names, table, **kw):
    """mircx_cal.script lines 177-196: one alias per file, resolving each distinct name once."""
    resolved = {n: resolve_alias(n, table, **kw) for n in sorted(set(names))}
    return [resolved[n] for n in names]


# ---------------------------------------------------------------------------
# Alias database (JSON). Replaces mircx_aliasfile.txt; see docs/methods.md.
# ---------------------------------------------------------------------------
DB_FORMAT = "mifringes-aliases"

# Fixes applied when converting mircx_aliasfile.txt (agreed with the science lead).
TXT_SKIP_LINES = {("Alternative ID", " MIRC ALIAS"),  # header row
                  ("junktest", "junktest")}
TXT_MERGE = {          # old alias -> canonical star it is merged into
    "HR 452": "HD 9712",     # line 396 vs 417-418; SIMBAD main id is HD 9712
    "HD_30739": "HD 30739",  # '* pi.02 Ori,HD_30739' and 'HD_30739,HD 30739'
    "STS-E": "STS E",        # same internal source (STS + etalon)
}
INTERNAL_PREFIX = "STS"  # internal light source (STS, STS E = with etalon)


def norm_name(s):
    """Name used for matching: trimmed, whitespace runs collapsed."""
    return strcompress(s.strip())


def convert_alias_txt(txt_path):
    """Build a JSON alias database from an IDL mircx_aliasfile.txt.

    Each canonical star lists the names that map to it, in file order. Duplicate
    lines collapse; names are trimmed; TXT_SKIP_LINES are dropped and TXT_MERGE
    folds inconsistent aliases into one star. Stars named STS* are internal.
    """
    stars = {}
    for key, alias in read_alias_table(txt_path):
        if (key, alias) in TXT_SKIP_LINES:
            continue
        key, alias = norm_name(key), norm_name(alias)
        alias = TXT_MERGE.get(alias, alias)
        names = stars.setdefault(alias, {"names": []})["names"]
        if key not in names:
            names.append(key)
    for star in TXT_MERGE.values():
        if star not in stars[star]["names"]:
            stars[star]["names"].append(star)
    for canon, entry in stars.items():
        if canon.startswith(INTERNAL_PREFIX):
            entry["internal"] = True
    db = {"format": DB_FORMAT, "version": 1,
          "converted_from": f"{txt_path} on {date.today().isoformat()}",
          "stars": dict(sorted(stars.items()))}
    check_alias_db(db)
    return db


def load_alias_db(path):
    with open(path) as fh:
        db = json.load(fh)
    if db.get("format") != DB_FORMAT:
        raise AliasError(f"{path} is not a {DB_FORMAT} file")
    check_alias_db(db)
    return db


def save_alias_db(db, path):
    with open(path, "w") as fh:
        json.dump(db, fh, indent=1, ensure_ascii=False)
        fh.write("\n")


def name_index(db, implicit=True):
    """name -> set of canonical stars. With `implicit`, each canonical name matches itself."""
    index = {}
    for canon, entry in db["stars"].items():
        for name in entry["names"] + ([canon] if implicit else []):
            index.setdefault(name, set()).add(canon)
    return index


def check_alias_db(db):
    """A name may belong to only one star."""
    bad = {n: sorted(c) for n, c in name_index(db).items() if len(c) > 1}
    if bad:
        raise AliasError(f"names assigned to several stars: {bad}")


def alias_pairs(db):
    """(name, canonical) pairs equivalent to the IDL text table, for resolve_alias."""
    return [(name, canon) for canon, entry in db["stars"].items() for name in entry["names"]]


def add_alias(db, canonical, name):
    """Record `name` as a name of `canonical` (creating the star if new)."""
    names = db["stars"].setdefault(canonical, {"names": []})["names"]
    for n in (canonical, name):
        if n not in names:
            names.append(n)
    check_alias_db(db)


# ---------------------------------------------------------------------------
# Robust resolution (switch; default pipeline behaviour stays IDL resolve_alias).
# ---------------------------------------------------------------------------
class AliasWarning(UserWarning):
    """Name resolution succeeded but something needs a human look."""


POSITION_TOL_ARCSEC = 2.0     # header (catalog) RA/Dec vs SIMBAD
NEIGHBOUR_RADIUS_ARCSEC = 5.0
NEIGHBOUR_DELTA_V = 5.0       # neighbours fainter than this (or with no V) are ignored


class Simbad:
    """Live SIMBAD queries with an optional JSON cache file (offline re-runs)."""

    def __init__(self, cache_path=None):
        self.cache_path = cache_path
        self.cache = {}
        if cache_path and os.path.exists(cache_path):
            with open(cache_path) as fh:
                self.cache = json.load(fh)

    def _cached(self, key, fetch):
        if key not in self.cache:
            self.cache[key] = fetch()
            if self.cache_path:
                with open(self.cache_path, "w") as fh:
                    json.dump(self.cache, fh, indent=1)
        return self.cache[key]

    def main_id(self, name):
        """SIMBAD main identifier as `simbad_main_id` (legacy alias check), cached."""
        return self._cached("main:" + name, lambda: simbad_main_id(name))

    def info(self, name):
        """{'main_id', 'ids', 'ra', 'dec', 'V'} for `name`, or None if unknown."""
        if "info:" + name not in self.cache:
            log.debug("SIMBAD query: %s", name)
        return self._cached("info:" + name, lambda: _simbad_info(name))

    def neighbours(self, main_id, ra, dec, radius):
        """Other SIMBAD objects within `radius` arcsec: [{'main_id', 'sep', 'V'}]."""
        return self._cached(f"near:{main_id}:{radius}",
                            lambda: _simbad_neighbours(ra, dec, radius))


def _masked_float(v):
    import numpy as np
    return None if v is np.ma.masked or v is None else float(v)


def _simbad_info(name):
    def query(q):
        q.add_votable_fields("V", "otype")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = q.query_object(name)
            if r is None or len(r) == 0:
                return None, None
            return r, q.query_objectids(name)

    r, ids = simbad_call(query)
    if r is None:
        return None
    return {"main_id": norm_name(str(r["main_id"][0])),
            "ids": [norm_name(str(i)) for i in ids["id"]],
            "ra": float(r["ra"][0]), "dec": float(r["dec"][0]),
            "V": _masked_float(r["V"][0]), "otype": str(r["otype"][0])}


def _simbad_neighbours(ra, dec, radius):
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    centre = SkyCoord(ra, dec, unit="deg")

    def query(q):
        q.add_votable_fields("V")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return q.query_region(centre, radius=radius * u.arcsec)

    r = simbad_call(query)
    if r is None:
        return []
    return [{"main_id": norm_name(str(m)),
             "sep": float(centre.separation(SkyCoord(a, d, unit="deg")).arcsec),
             "V": _masked_float(v)}
            for m, a, d, v in zip(r["main_id"], r["ra"], r["dec"], r["V"])]


def _sep_arcsec(ra1, dec1, ra2, dec2):
    from astropy.coordinates import SkyCoord
    return float(SkyCoord(ra1, dec1, unit="deg").separation(
        SkyCoord(ra2, dec2, unit="deg")).arcsec)


def resolve_alias_robust(name, db, simbad, radec=None, ask=None):
    """Canonical star for `name`, more robust than the IDL lookup.

    Matches the observer's name directly and every SIMBAD identifier of the
    object (not only the main one) against the database; canonical names match
    themselves. Preference: SIMBAD main id, then the name itself, then other
    SIMBAD identifiers. Internal sources skip SIMBAD. Warns (AliasWarning) if
    candidates disagree, if `radec` (header catalog position, deg) is more than
    POSITION_TOL_ARCSEC from SIMBAD, or if a comparably bright SIMBAD object
    lies within NEIGHBOUR_RADIUS_ARCSEC (e.g. close binary components).
    """
    index = name_index(db)
    own = {norm_name(name), norm_name(name.replace("_", " "))}
    direct = set().union(*(index.get(n, set()) for n in own))
    if any(db["stars"][c].get("internal") for c in direct):
        return _single(direct, name)

    try:
        info = simbad.info(name)
    except Exception as exc:  # network down: fall back to the database alone
        warnings.warn(f"{name}: SIMBAD unavailable ({exc}); using alias database only",
                      AliasWarning)
        info = None

    via_main = via_ids = set()
    if info:
        via_main = index.get(info["main_id"], set())
        via_ids = set().union(*(index.get(i, set()) for i in info["ids"]))
    found = direct | via_main | via_ids
    if len(found) > 1:
        warnings.warn(f"{name}: ambiguous, matches stars {sorted(found)}", AliasWarning)
    chosen = via_main or direct or via_ids
    if chosen:
        canon = _single(chosen, name)
    elif ask is not None:
        canon = ask(name, info["main_id"] if info else norm_name(name.replace("_", " ")))
        add_alias(db, canon, norm_name(name))
    else:
        raise AliasError(f"no alias established for {name!r}"
                         + (f" (SIMBAD: {info['main_id']!r})" if info else ""))

    if info:
        _check_position(name, info, radec)
        _check_neighbours(name, info, simbad)
    return canon


def _single(cands, name):
    if len(cands) > 1:
        raise AliasError(f"{name}: database maps it to several stars {sorted(cands)}")
    return next(iter(cands))


def _check_position(name, info, radec):
    if radec is None:
        return
    sep = _sep_arcsec(radec[0], radec[1], info["ra"], info["dec"])
    if sep > POSITION_TOL_ARCSEC:
        warnings.warn(f"{name}: header position is {sep:.1f}\" from SIMBAD "
                      f"{info['main_id']}; check the target name", AliasWarning)


def _check_neighbours(name, info, simbad):
    v0 = info["V"]
    for n in simbad.neighbours(info["main_id"], info["ra"], info["dec"],
                               NEIGHBOUR_RADIUS_ARCSEC):
        if n["main_id"] == info["main_id"] or n["V"] is None:
            continue
        if v0 is None or n["V"] <= v0 + NEIGHBOUR_DELTA_V:
            warnings.warn(f"{name}: {n['main_id']} (V={n['V']:.1f}) lies {n['sep']:.1f}\" "
                          f"from {info['main_id']} (V={v0}); possible confusion",
                          AliasWarning)


def star_simbad_info(star, db, simbad):
    """SIMBAD info for a canonical star (via its names), or None (internal/unknown)."""
    entry = db["stars"].get(star, {})
    if entry.get("internal"):
        return None
    for name in [star] + entry.get("names", []):
        try:
            info = simbad.info(name)
        except Exception:  # network down
            return None
        if info:
            return info
    return None


def resolve_aliases_robust(names, db, simbad, radecs=None, ask=None):
    """One canonical star per file; each distinct name resolved once.

    `radecs` (optional) gives each file's header (RA, Dec) in degrees; the first
    file of each name is used for the position check.
    """
    first = {}
    for i, n in enumerate(names):
        first.setdefault(n, i)
    resolved = {n: resolve_alias_robust(n, db, simbad,
                                        radecs[first[n]] if radecs else None, ask)
                for n in sorted(first)}
    return [resolved[n] for n in names]
