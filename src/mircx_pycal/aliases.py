"""Canonical target names (aliases) via SIMBAD and the alias table.

IDL: MIRCX/DRS/mircx_aliascheck.pro; called from mircx_cal.script lines 177-196.
"""
from .idlstr import strcompress, string_vector


class AliasError(RuntimeError):
    """The alias table is corrupt for this name (IDL stops here)."""


def read_alias_table(path):
    """mircx_aliascheck.pro lines 67-87: (identifier, alias) pairs, one per line.

    Each line is whitespace-trimmed and compressed, then split on ','.
    """
    with open(path) as fh:
        return [tuple(string_vector(line.rstrip("\n"), ",")[:2]) for line in fh]


def simbad_main_id(name):
    """Live SIMBAD main identifier for `name`, or None if not found."""
    from astroquery.simbad import Simbad

    result = Simbad.query_object(name)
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
