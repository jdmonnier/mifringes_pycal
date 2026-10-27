"""Sections H-K (block groups, calibrated SPLIT and AVG products) legacy path vs IDL."""
import numpy as np
import pytest
from astropy.io import fits
from conftest import load_dump, oracle_dir, strings
from test_section_g import RNG_DIR, _flat

from mircx_pycal import calibrate, merge
from mircx_pycal.legacy import transfer

pytestmark = pytest.mark.slow    # legacy transfer function + products, ~2-3 min per night; run with `pytest -m slow`

COLS2 = ["TARGET", "TARGET_ID", "RA", "DEC", "MJD", "TIME", "INT_TIME", "WAVE_ID", "EFF_WAVE",
         "U", "V", "UCOORD", "VCOORD", "VIS2DATA", "VIS2ERR", "STA_INDEX", "FLAG"]
COLS3 = ["TARGET", "TARGET_ID", "RA", "DEC", "MJD", "TIME", "INT_TIME", "WAVE_ID", "EFF_WAVE",
         "U1", "V1", "U2", "V2", "U3", "V3", "U1COORD", "V1COORD", "U2COORD", "V2COORD",
         "T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR", "STA_INDEX", "FLAG"]


@pytest.fixture(scope="module")
def chain(night):
    flatten = pytest.importorskip("mircx_pycal.flatten")
    e, k = load_dump("E", night), load_dump("K", night)
    l1 = oracle_dir("K", night)
    if not (RNG_DIR / "normal_f32.bin").exists():
        pytest.skip("RNG streams missing")
    v2, t3 = _flat(e["v2"], COLS2), _flat(e["t3"], COLS3)
    ids = {s: int(i) for s, i in zip(v2["TARGET"], v2["TARGET_ID"])}
    ids.update({s: int(i) for s, i in zip(t3["TARGET"], t3["TARGET_ID"])})
    h = k["headers"]
    headers = [{"source": h["SOURCE"][i].decode().strip(), "calib": int(h["CALIB"][i]),
                "target": int(h["TARGET"][i]), "calsize": float(h["CALSIZE"][i]),
                "calsizeerr": float(h["CALSIZEERR"][i]), "special": int(h["SPECIAL"][i]),
                "reference": h["REFERENCE"][i].decode().strip()} for i in range(len(h))]
    rng = transfer.StreamRNG(RNG_DIR / "normal_f32.bin", RNG_DIR / "uniform_f32.bin")
    xf = transfer.transfer_function(v2, t3, headers, ids, rng, flatten.chara_hor_legacy)
    v2g, t3g = calibrate.block_groups(xf["v2"], xf["t3"], headers, float(k["avg_time"]))
    products = {}
    for i, hd in enumerate(headers):          # IDL loops over the L1 files in this order
        if hd["target"] != 1:
            continue
        l1name = strings(k["oifits_files"])[i].split("/")[-1]
        star_ = hd["source"].replace(" ", "_")
        src = sorted(l1.glob(f"MIRCX_L1.*.{star_}.ALL.oifits"))[0]
        _, tables = merge.read_tables(src)
        split = calibrate.calibrate_split(tables, xf["v2"], xf["v2_xfer"], xf["t3"], xf["t3_xfer"])
        avg, _ = calibrate.average(split, np.asarray(tables["OI_WAVELENGTH"]["EFF_WAVE"]),
                                   xf["v2"], xf["v2_xfer"], xf["t3"], xf["t3_xfer"],
                                   v2g, t3g, rng)
        avgname = strings(k["oifits_files_avg"])[i].split("/")[-1]
        products[hd["source"]] = (l1 / l1name, split, l1 / avgname, avg)
    return k, v2g, t3g, products, night, xf, headers


def test_block_groups_match_idl(chain):
    k, v2g, t3g = chain[:3]
    assert np.array_equal(v2g, k["v2_groups"])
    assert np.array_equal(t3g, k["t3_groups"])


def _compare(path, tables, kind_cols, tol=1e-5):
    with fits.open(path) as ref:
        for ext, cols in kind_cols.items():
            want, got = ref[ext].data, tables[ext]
            assert len(got) == len(want), (path.name, ext, len(got), len(want))
            for c in cols:
                a, b = np.asarray(got[c], float), np.asarray(want[c], float)
                if c == "FLAG":
                    assert np.array_equal(np.asarray(got[c]), want[c]), (path.name, ext, c)
                elif c == "T3PHI":   # circular; 1e-4 deg (float32 complex averaging)
                    d = transfer.mod360(a - b)
                    assert np.nanmax(np.abs(d)) < 1e-4, (path.name, ext, c, np.nanmax(np.abs(d)))
                else:
                    ok = np.isclose(a, b, rtol=tol, atol=tol * 1e-3, equal_nan=True)
                    assert ok.all(), (path.name, ext, c, int((~ok).sum()))


SPLIT_COLS = {"OI_VIS2": ["MJD", "VIS2DATA", "VIS2ERR", "FLAG"],
              "OI_T3": ["MJD", "T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR", "FLAG"]}
AVG_COLS = {"OI_VIS2": ["MJD", "UCOORD", "VCOORD", "INT_TIME", "VIS2DATA", "VIS2ERR", "FLAG"],
            "OI_T3": ["MJD", "U1COORD", "V2COORD", "T3AMP", "T3AMPERR", "T3PHI", "T3PHIERR",
                      "FLAG"]}


def test_split_matches_idl(chain):
    for star, (spath, split, _, _) in chain[3].items():
        _compare(spath, split, SPLIT_COLS)


def test_avg_matches_idl(chain):
    for star, (_, _, apath, avg) in chain[3].items():
        _compare(apath, avg, AVG_COLS)


def test_split_values_match_stored_2024(chain, night):
    """Sanity vs the stored 2024 products, re-run with the 2024 choices: only the stars with
    stored SPLIT files were targets (calibrators were not). Values depend on the Monte-Carlo
    model errors only through the weights, so agreement is ~1e-3, not exact."""
    import idl_oracle_paths
    stored = idl_oracle_paths.stored_products(night)
    if stored is None:
        pytest.skip("no stored products for this night")
    flatten = pytest.importorskip("mircx_pycal.flatten")
    k, e = load_dump("K", night), load_dump("E", night)
    v2, t3 = _flat(e["v2"], COLS2), _flat(e["t3"], COLS3)
    ids = {s: int(i) for s, i in zip(v2["TARGET"], v2["TARGET_ID"])}
    ids.update({s: int(i) for s, i in zip(t3["TARGET"], t3["TARGET_ID"])})
    h = k["headers"]
    split_files = {p.name for p in stored.glob("*SPLIT.oifits")}
    # 2024 calibrators and diameters from the stored CALINFO files (names cut to 10 chars)
    cal2024 = {}
    for f in stored.glob("CALINFO.*.txt"):
        for line in f.read_text().splitlines()[1:]:
            name10, ud, err = line[:10].strip(), float(line.split()[-3]), float(line.split()[-2])
            cal2024[name10] = (ud, err)
    headers = []
    for i in range(len(h)):
        src = h["SOURCE"][i].decode().strip()
        is_tgt = any(f".{src.replace(' ', '_')}." in n for n in split_files)
        cal = cal2024.get(src[:10])
        headers.append({"source": src, "calib": int(cal is not None), "target": int(is_tgt),
                        "calsize": cal[0] if cal else 0.0, "calsizeerr": cal[1] if cal else 0.0})
    n2, n3 = calibrate.apply_previous_badflags(v2, t3, sorted(stored.glob("BADFLAG_L1.*.oifits")))
    print("2024 hand flags re-applied: V2", n2, "T3", n3)
    xf = transfer.transfer_function(v2, t3, headers, ids, transfer.NumpyRNG(1),
                                    flatten.chara_hor_legacy)
    l1 = oracle_dir("K", night)
    worst = {}
    for hd in headers:
        if not hd["target"]:
            continue
        star_ = hd["source"].replace(" ", "_")
        _, tables = merge.read_tables(sorted(l1.glob(f"MIRCX_L1.*.{star_}.ALL.oifits"))[0])
        split = calibrate.calibrate_split(tables, xf["v2"], xf["v2_xfer"], xf["t3"], xf["t3_xfer"])
        ref = sorted(stored.glob(f"*.{star_}.*SPLIT.oifits"))[0]
        with fits.open(ref) as r:
            sv, mv = r["OI_VIS2"].data, split["OI_VIS2"]
            kv = {(round(m, 9), tuple(x)): j for j, (m, x) in enumerate(zip(sv["MJD"], sv["STA_INDEX"]))}
            pv = [(j, kv[(round(m, 9), tuple(x))]) for j, (m, x) in
                  enumerate(zip(mv["MJD"], mv["STA_INDEX"])) if (round(m, 9), tuple(x)) in kv]
            a = np.asarray(mv["VIS2DATA"], float)[[q[0] for q in pv]]
            b = sv["VIS2DATA"][[q[1] for q in pv]]
            rel = np.abs(a / b - 1)
            worst[star_] = np.nanmax(rel)
            worst[star_ + " V2 median/99pct"] = (float(np.nanmedian(rel)), float(np.nanpercentile(rel, 99)))
            worst[star_ + " V2 rows"] = (len(mv), len(sv))
            # match T3 rows by (MJD, STA_INDEX): the 2024 run may have hand-flagged rows
            st = r["OI_T3"].data
            key = {(round(m, 9), tuple(x)): j for j, (m, x) in enumerate(zip(st["MJD"], st["STA_INDEX"]))}
            mine = split["OI_T3"]
            pairs = [(j, key[(round(m, 9), tuple(x))]) for j, (m, x) in
                     enumerate(zip(mine["MJD"], mine["STA_INDEX"])) if (round(m, 9), tuple(x)) in key]
            a3 = np.asarray(mine["T3PHI"], float)[[p_[0] for p_ in pairs]]
            b3 = st["T3PHI"][[p_[1] for p_ in pairs]]
            worst[star_ + " CP(deg)"] = np.nanmax(np.abs(transfer.mod360(a3 - b3)))
            worst[star_ + " T3 rows"] = (len(mine), len(st))
    print(worst)
    # Today's IDL code differs from the 2024 run (mircx_calibmodels.pro changed 2024-09-30,
    # interactive choices unknown): loose sanity bounds, exact row agreement.
    for k_, v in worst.items():
        if "rows" in k_:
            assert v[0] == v[1], (k_, v)
        elif "pct" in k_:
            assert v[0] < 0.05, (k_, v)
        elif "CP" in k_:
            assert v < 1.5, (k_, v)


def _read_idl_calinfo(path):
    """IDL CALINFO: name (a10), distance (f5.1), UD, err, reference."""
    rows = []
    for line in path.read_text().splitlines()[1:]:
        f = line[10:].split()
        rows.append((line[:10].strip(), float(f[0]), float(f[1]), float(f[2]),
                     " ".join(f[3:])))
    return rows


def test_calinfo_matches_idl(chain):
    """Script lines 1504-1535: same calibrators, sky distances (0.1 deg), diameters,
    references; the added weights are fractions summing to 1 over the calibrators."""
    flatten = pytest.importorskip("mircx_pycal.flatten")
    _, _, _, products, night, xf, headers = chain
    l1 = oracle_dir("K", night)
    for star in products:
        f = sorted(l1.glob(f"CALINFO.*.{star.replace(' ', '_')}.*.txt"))[0]
        want = _read_idl_calinfo(f)
        got = calibrate.calinfo(star, headers, xf, flatten.chara_hor_legacy)
        assert len(got) == len(want), star
        for g, (name, dist, ud, err, ref) in zip(got, want):
            assert g["CALIBRATOR"][:10].strip() == name
            assert abs(g["DIST_SKY"] - dist) <= 0.051, (star, name, g["DIST_SKY"], dist)
            assert abs(g["UD"] - ud) < 1e-6 and abs(g["UD_ERR"] - err) < 1e-6
            assert g["REFERENCE"] == ref
        for col in ("V2_WEIGHT", "T3_WEIGHT"):
            tot = sum(g[col] for g in got if np.isfinite(g[col]))
            assert abs(tot - 1.0) < 1e-6, (star, col, tot)
