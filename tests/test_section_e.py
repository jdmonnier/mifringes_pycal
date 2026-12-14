"""Section E (mircx_cal.script lines 557-783): targets, calibrators, diameters vs IDL."""
import numpy as np
import pytest
from conftest import load_dump, strings

from mircx_pycal import calibrators

CAL_TXT = "/Users/monnier/Subversion/Users/MIRCX_files/mircx_calibrators.txt"


@pytest.fixture(scope="module")
def idl(night):
    d = load_dump("E", night)
    d["night"] = night
    return d


def test_targets_headers_and_labels_match_idl(idl):
    stars = [s.strip() for s in strings(idl["targets"])]
    headers, labels = calibrators.legacy_selection(stars, CAL_TXT)
    h = idl["headers"]
    for i, ph in enumerate(headers):
        assert ph["source"] == h["SOURCE"][i].decode().strip()
        assert ph["target"] == h["TARGET"][i]
        assert ph["calib"] == h["CALIB"][i], ph["source"]
        assert np.float32(ph["calsize"]) == h["CALSIZE"][i]
        assert np.float32(ph["calsizeerr"]) == h["CALSIZEERR"][i]
        if ph["calib"]:
            assert ph["reference"] == h["REFERENCE"][i].decode().strip()
    assert labels == [s.strip() for s in strings(idl["listnames"])]


@pytest.mark.network
def test_jsdc_by_position_matches_idl_by_name(idl):
    """IDL queries JSDC by name, Python by position: same UD_H, error and SpType."""
    from mircx_pycal import inputs  # noqa: F401
    v2 = idl["v2"]
    cat = calibrators.Catalogs()
    for i, star in enumerate(s.strip() for s in strings(idl["targets"])):
        sel = np.array([t.decode().strip() == star for t in v2["TARGET"]])
        if not sel.any() or idl["udh"][i] == 0:
            continue
        ra, dec = float(v2["RA"][sel][0]), float(v2["DEC"][sel][0])
        j = cat.jsdc(ra, dec)
        if j is None:
            # IDL's 1' name search picked up a neighbour (e.g. SU Cyg -> an A0 star)
            j = calibrators.Catalogs(radius_arcsec=60).jsdc(ra, dec)
            assert j is not None and j["_r"] * 60 > 5, star
        assert np.isclose(j["UDDH"], idl["udh"][i], rtol=1e-6), star
        assert np.isclose(j["UDDH"] * j["e_LDD"] / j["LDD"], idl["udh_err"][i], rtol=1e-5), star
        assert j["SpType"].strip() == idl["sptypes"][i].decode().strip(), star


def test_guess_and_choice_rules():
    db = calibrators.empty_db()
    info = {"jsdc": {"CalFlag": 0, "UDDH": 0.4, "UDDK": 0.41, "LDD": 0.42, "e_LDD": 0.01,
                     "SpType": "K0III"}, "otype": "*"}
    assert calibrators.calibrator_guess("A", info, db)[0]
    assert not calibrators.calibrator_guess("A", dict(info, otype="SB*"), db)[0]
    assert not calibrators.calibrator_guess("A", dict(info, kervella={"snrPMaH2EG3b": 8.0}), db)[0]
    assert not calibrators.calibrator_guess("STS", {}, db, internal=True)[0]
    e = calibrators.choose_entry(db, "A", "K", info)
    assert e["source"] == "jsdc" and e["params"]["diameter"] == 0.41
    db["stars"]["A"] = [calibrators.make_entry("K", "ud", {"diameter": 0.5},
                                               {"diameter": 0.02}, "user", "test")]
    assert calibrators.choose_entry(db, "A", "K", info)["source"] == "user"
    assert calibrators.choose_entry(db, "A", "H", info)["source"] == "jsdc"


def test_interactive_toggle():
    rows = [{"star": "A", "calibrator": True, "target": True, "why": "", "entry": None,
             "sptype": None, "kervella_snr": None},
            {"star": "B", "calibrator": False, "target": True, "why": "", "entry": None,
             "sptype": None, "kervella_snr": None}]
    answers = iter(["0 1", "avg 15", "id JDM", ""])
    out, settings = calibrators.choose_interactively(
        rows, "H", {"avg_time": 10.0, "identifier": "XYZ"},
        input_fn=lambda _: next(answers), print_fn=lambda *_: None)
    assert [r["calibrator"] for r in out] == [False, True]
    assert settings == {"avg_time": 15.0, "identifier": "JDM"}


def test_import_idl_calibrator_file(tmp_path):
    """One-time import of mircx_calibrators.txt (not an IDL routine): hand-derived lines
    become 'user' entries, catalogue look-ups 'idl-catalogue', warnings 'caution'."""
    txt = tmp_path / "cals.txt"
    txt.write_text("gam_Lyr 0.737 0.015 JDM_MIRC_PAVO_Joint\n"
                   "HD_189462 0.385 0.0099 Bourges2017\n"
                   "##STS 0.0 0.0 Bourges2017\n"
                   "37_And 0.68 0.03 Xiao_*binary*\n")
    adb = {"stars": {"gam Lyr": {"names": ["HD 176437", "HD_176437"]}}}
    db, n = calibrators.import_idl_txt(txt, adb)
    assert n == 3 and set(db["stars"]) == {"gam Lyr", "HD 189462", "37 And"}
    g = db["stars"]["gam Lyr"][0]
    assert (g["source"], g["status"], g["params"]["diameter"]) == ("user", "internal", 0.737)
    assert db["stars"]["HD 189462"][0]["source"] == "idl-catalogue"
    assert calibrators.calibrator_guess("gam Lyr", {}, db)[0]
    assert not calibrators.calibrator_guess("37 And", {"jsdc": {"CalFlag": 0}}, db)[0]
    assert calibrators.calibrator_guess("HD 189462", {}, db) == (False, "not in JSDC")
    # a live catalogue entry outranks the imported catalogue look-up; a user entry wins
    info = {"jsdc": {"UDDH": 0.40, "LDD": 0.41, "e_LDD": 0.01}}
    assert calibrators.choose_entry(db, "HD 189462", "H", info)["source"] == "jsdc"
    assert calibrators.choose_entry(db, "gam Lyr", "H", info)["source"] == "user"


def test_merge_keeps_several_entries_per_star():
    a = calibrators.empty_db()
    a["stars"]["X"] = [calibrators.make_entry("H", "ud", {"diameter": 1.0}, {"diameter": 0.1},
                                              "user", "A", notes="fit to 2 nights", author="JDM")]
    b = calibrators.empty_db()
    b["stars"]["X"] = [dict(a["stars"]["X"][0]),
                       calibrators.make_entry("K", "ud", {"diameter": 1.1}, {"diameter": 0.1},
                                              "user", "B", status="internal", author="other")]
    assert calibrators.merge_db(a, b) == 1 and len(a["stars"]["X"]) == 2
