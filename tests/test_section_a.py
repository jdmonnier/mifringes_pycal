"""Section A (mircx_cal.script lines 1-197) against the IDL dump."""
import json
import os

import pytest
from conftest import FIXTURES, load_dump, strings

from mircx_pycal import aliases, inputs
from mircx_pycal.idlstr import string_vector


@pytest.fixture(scope="module")
def idl(night):
    d = load_dump("A", night)
    d["night"] = night
    return d


@pytest.fixture(scope="module")
def input_dir(idl):
    d = idl["dir_l1"][: -len("/MIRCX_IDL/")]
    if not os.path.isdir(d):
        pytest.skip("staged input directory missing")
    return d


def test_find_input_files(idl, input_dir):
    files, mirc_check, pionier_check = inputs.find_input_files(input_dir)
    assert files == strings(idl["unmerged_files"])
    assert len(files) == idl["nf"]
    assert (mirc_check, pionier_check) == (idl["mirc_check"], idl["pionier_check"])


def test_l1_dir_and_label(idl, input_dir):
    assert inputs.l1_dir(input_dir, "MIRCX_IDL") == idl["dir_l1"]
    assert inputs.output_label(idl["dir_l1"]) == idl["label"] == "MIRCX_IDL"
    assert inputs.output_label(inputs.l1_dir(input_dir)) == "MIFRINGES_PYCAL"


def test_is_output_dir():
    assert inputs.is_output_dir("/data/night/MIRCX_IDL/")
    assert inputs.is_output_dir("/data/night/MIFRINGES_PYCAL/")
    assert not inputs.is_output_dir("/data/night/")


def test_target_names(idl, input_dir):
    files = strings(idl["unmerged_files"])
    assert [inputs.target_name(f) for f in files] == strings(idl["target_string"])


def test_aliases(idl, input_dir):
    recorded = json.loads((FIXTURES / f"simbad_{idl['night']}.json").read_text())
    table = aliases.read_alias_table(os.path.join(input_dir, "..", "work", "mircx_aliasfile.txt"))
    got = aliases.resolve_aliases(strings(idl["target_string"]), table,
                                  simbad=lambda q: recorded[q])
    assert got == strings(idl["alias_string"])


def test_esopar_picks_earliest_equals():
    cards = ["HIERARCH ESO OBS TARG NAME OBJECT = 'long'".ljust(80),
             "OBJECT  = 'Vega    '           / name".ljust(80)]
    assert inputs.esopar(cards, "OBJECT") == "Vega    "
    assert inputs.esopar(cards, "NOPE") == "-1"


def test_string_vector():
    assert string_vector("/a/b//MIRCX_IDL/", "/") == ["", "a", "b", "", "MIRCX_IDL", ""]
    assert string_vector("  HD  198288 ,x ", ",") == ["HD 198288 ", "x"]


def test_alias_first_space_only_and_errors():
    seen = []
    def simbad(q):
        seen.append(q)
        return None
    table = [("HD 1 A B", "Star")]
    assert aliases.resolve_alias("HD 1 A B", table, simbad=simbad) == "Star"
    assert seen == ["HD_1 A B"]
    with pytest.raises(aliases.AliasError):
        aliases.resolve_alias("X", [("X", "a"), ("X", "b")], simbad=lambda q: None)
    with pytest.raises(aliases.AliasError):
        aliases.resolve_alias("Y", [], simbad=lambda q: None)
    assert aliases.resolve_alias("Y", [], simbad=lambda q: None,
                                 ask=lambda n, i: "new") == "new"


@pytest.mark.network
def test_live_simbad_matches_recorded():
    recorded = json.loads((FIXTURES / "simbad_shepard.json").read_text())
    for query, ident in recorded.items():
        if query.startswith("_"):
            continue
        live = aliases.simbad_main_id(query)
        assert (live and aliases.strcompress(live)) == ident


# --- JSON alias database and robust resolution ------------------------------
import warnings
from pathlib import Path

DB_PATH = Path(aliases.__file__).parent / "data" / "mifringes_aliases.json"
OLD_TXT = Path("/Users/monnier/Subversion/Users/MIRCX_files/mircx_aliasfile.txt")


@pytest.fixture(scope="module")
def db():
    return aliases.load_alias_db(DB_PATH)


def test_json_db_matches_old_text_file(db):
    if not OLD_TXT.exists():
        pytest.skip("IDL alias file not available")
    index = aliases.name_index(db, implicit=False)
    for key, alias in aliases.read_alias_table(OLD_TXT):
        if (key, alias) in aliases.TXT_SKIP_LINES:
            continue
        alias = aliases.norm_name(alias)
        want = aliases.TXT_MERGE.get(alias, alias)
        assert index[aliases.norm_name(key)] == {want}, key


def test_idl_method_with_json_db_reproduces_idl(idl, db):
    recorded = json.loads((FIXTURES / f"simbad_{idl['night']}.json").read_text())
    got = aliases.resolve_aliases(strings(idl["target_string"]), aliases.alias_pairs(db),
                                  simbad=lambda q: recorded[q])
    assert got == strings(idl["alias_string"])


def test_robust_method_on_shepard_no_warnings(idl, input_dir, db):
    if idl["night"] != "shepard":
        pytest.skip("SIMBAD cache recorded for Shepard only")
    files = strings(idl["unmerged_files"])
    sim = aliases.Simbad(FIXTURES / "simbad_cache_shepard.json")
    sim.cache_path = None  # read-only: never write the fixture
    with warnings.catch_warnings():
        warnings.simplefilter("error", aliases.AliasWarning)
        got = aliases.resolve_aliases_robust(strings(idl["target_string"]), db, sim,
                                             [inputs.target_radec(f) for f in files])
    assert got == strings(idl["alias_string"])


class FakeSimbad:
    def __init__(self, info, near=()):
        self._info, self._near = info, list(near)

    def info(self, name):
        if self._info == "down":
            raise OSError("offline")
        return self._info.get(name)

    def neighbours(self, main_id, ra, dec, radius):
        return self._near


def small_db(**stars):
    return {"format": aliases.DB_FORMAT, "version": 1,
            "stars": {k: dict(v) for k, v in stars.items()}}


STAR = {"main_id": "HD 1", "ids": ["HD 1", "HR 9", "* alf Foo"], "ra": 10.0, "dec": 20.0, "V": 5.0}


def resolve(name, db, sim, radec=None, **kw):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = aliases.resolve_alias_robust(name, db, sim, radec, **kw)
    return out, [str(x.message) for x in w]


def test_robust_matches_secondary_simbad_id():
    # SIMBAD renamed the main id: IDL would miss, robust finds it via another id.
    db = small_db(**{"alf Foo": {"names": ["HR 9"]}})
    assert resolve("HD_1", db, FakeSimbad({"HD_1": STAR}), (10.0, 20.0)) == ("alf Foo", [])


def test_robust_canonical_matches_itself_and_internal_skips_simbad():
    db = small_db(**{"alf Foo": {"names": []}, "STS E": {"names": ["STS E"], "internal": True}})
    assert resolve("alf_Foo", db, FakeSimbad({}))[0] == "alf Foo"
    assert resolve("STS_E", db, FakeSimbad("down")) == ("STS E", [])


def test_robust_warnings():
    db = small_db(**{"alf Foo": {"names": ["HD 1"]}, "Other": {"names": ["HR 9"]}})
    near = [{"main_id": "HD 1", "sep": 0.0, "V": 5.0},
            {"main_id": "Gaia faint", "sep": 2.0, "V": None},
            {"main_id": "HD 1B", "sep": 0.8, "V": 7.0}]
    name, msgs = resolve("HD_1", db, FakeSimbad({"HD_1": STAR}, near), (10.0, 20.01))
    assert name == "alf Foo"  # SIMBAD main id wins
    assert any("ambiguous" in m for m in msgs)
    assert any("from SIMBAD" in m for m in msgs)     # 36" offset
    assert any("HD 1B" in m for m in msgs) and not any("Gaia" in m for m in msgs)


def test_robust_offline_and_ask():
    db = small_db(**{"alf Foo": {"names": ["HD 1"]}})
    name, msgs = resolve("HD 1", db, FakeSimbad("down"))
    assert name == "alf Foo" and "SIMBAD unavailable" in msgs[0]
    with pytest.raises(aliases.AliasError):
        resolve("HD_2", db, FakeSimbad({}))
    name, _ = resolve("HD_2", db, FakeSimbad({}), ask=lambda n, i: "New Star")
    assert name == "New Star" and db["stars"]["New Star"]["names"] == ["New Star", "HD_2"]


def test_db_rejects_name_on_two_stars():
    with pytest.raises(aliases.AliasError):
        aliases.check_alias_db(small_db(a={"names": ["x"]}, b={"names": ["x"]}))


def test_logging_levels(capsys):
    import logging
    from mircx_pycal.log import TRACE, get_logger, pipeline_warning, setup_logging
    lg = get_logger("test")
    for verbosity, expect in ((-1, logging.WARNING), (0, logging.INFO), (1, logging.DEBUG),
                              (2, TRACE)):
        assert setup_logging(verbosity).level == expect
    setup_logging(0)
    lg.debug("hidden")
    pipeline_warning(lg, "odd %s", "thing")
    err = capsys.readouterr().err
    assert "hidden" not in err and "## WARNING odd thing" in err
