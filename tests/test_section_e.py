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
