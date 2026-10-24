"""Section A (mircx_cal.script lines 1-197) against the IDL dump."""
import json
import os

import pytest
from conftest import FIXTURES, load_dump, strings

from mircx_pycal import aliases, inputs
from mircx_pycal.idlstr import string_vector


@pytest.fixture(scope="module")
def idl():
    return load_dump("A")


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
    recorded = json.loads((FIXTURES / "simbad_shepard.json").read_text())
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
