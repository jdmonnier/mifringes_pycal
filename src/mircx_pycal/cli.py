"""`pycal` command line: run the calibration steps on one night's directory.

So far covers mircx_cal.script sections A-D (discovery, names, merge, cleaning,
flattening) in memory; output writing comes with the later sections.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

from . import aliases, calibrate, calibrators, deepclean, flatten, inputs, merge, report, transfer
from .gui import persist, replay
from .legacy import transfer as legacy_transfer
from . import dispersion, instruments
from .log import get_logger, pipeline_warning, setup_logging, timed

log = get_logger("cli")
DEFAULT_ALIAS_DB = Path(__file__).parent / "data" / "mifringes_aliases.json"
DEFAULT_CAL_DB = Path(__file__).parent / "data" / "mifringes_calibrators.json"
DEFAULT_AVG_TIME = 10.0
DEFAULT_ID = "XYZ"


def build_parser():
    p = argparse.ArgumentParser(prog="pycal", description=__doc__)
    p.add_argument("night_dir", help="directory with the night's *_oifits.fits")
    p.add_argument("--alias-db", default=str(DEFAULT_ALIAS_DB), help="alias database (JSON)")
    p.add_argument("--simbad-cache", help="JSON cache for SIMBAD answers (offline re-runs)")
    p.add_argument("--calibrator-db", default=str(DEFAULT_CAL_DB),
                   help="calibrator database (JSON); catalogues fill in stars not in it")
    p.add_argument("--catalog-cache", help="JSON cache for VizieR catalogue answers")
    p.add_argument("--legacy-calibrators", default="/Users/monnier/Subversion/Users/MIRCX_files/"
                   "mircx_calibrators.txt", help="IDL calibrator file (legacy path only)")
    p.add_argument("--avg-time", type=float, default=None,
                   help=f"maximum averaging time for the AVG products (minutes; default "
                        f"{DEFAULT_AVG_TIME:g})")
    p.add_argument("--id", default=None, dest="identifier",
                   help=f"identifier for this calibration run (e.g. JDM; default {DEFAULT_ID})")
    p.add_argument("--auto", action="store_true",
                   help="accept the pre-filled target/calibrator guess without asking")
    p.add_argument("--calibrators", help="comma-separated calibrators (overrides the guess)")
    p.add_argument("--targets", help="comma-separated targets (default: all non-internal stars)")
    p.add_argument("--legacy-quirks", action="store_true",
                   help="reproduce the IDL pipeline exactly, bugs included")
    p.add_argument("-v", "--verbose", action="count", default=0,
                   help="more detail (-v debug, -vv trace)")
    p.add_argument("-q", "--quiet", action="store_true", help="warnings only")
    p.add_argument("--log-file", help="also write the log (at least DEBUG) to this file")
    p.add_argument("--timing-json", help="write per-step timings to this JSON file")
    p.add_argument("--out-dir", help="output directory (default <night_dir>/MIFRINGES_PYCAL)")
    p.add_argument("--seed", type=int, help="random seed for the Monte-Carlo errors")
    p.add_argument("--workers", type=int, default=1,
                   help="processes for the transfer function's cells (default 1)")
    p.add_argument("--no-pdf", action="store_true", help="do not write the PDF summaries")
    p.add_argument("--split-corr", action="store_true",
                   help="also write OI_CORR in SPLIT files (large: ~N^2/2 entries; "
                        "NS_MI_DIAMERR always holds the same information compactly)")
    p.add_argument("--decisions", metavar="JSON",
                   help="apply review decisions and settings (pycal_decisions.json, from the "
                        "review GUI) before the transfer function; default path only")
    p.add_argument("--air-pressure", type=float, metavar="MBAR",
                   help="laboratory air pressure for the dispersion model (default: the "
                        "instrument profile's, CHARA 820 mbar)")
    p.add_argument("--air-temp", type=float, metavar="K",
                   help="laboratory air temperature for the dispersion model (default: the "
                        "instrument profile's, CHARA 290 K)")
    p.add_argument("--fibre-source", choices=("auto", "sts", "cals", "none"), default="auto",
                   help="where the fibre dispersion polynomial comes from: the internal "
                        "source (STS) when present, else the calibrators (default auto)")
    p.add_argument("--no-gd-cleanup", default="", metavar="STARS",
                   help="comma-separated stars whose VISPHI keeps its slope (group delay "
                        "not removed per record; offset only), e.g. binaries")
    p.add_argument("--no-xfer-files", action="store_true",
                   help="do not write the XFER products (transfer function at each target's points)")
    p.add_argument("--rng-stream", nargs=2, metavar=("NORMAL", "UNIFORM"),
                   help="validation only: read random draws from these float32 files "
                        "(the IDL oracle's streams) instead of a generator")
    return p


def run(args):
    timings = {}
    night_dir = str(Path(args.night_dir).resolve()) + "/"
    legacy = args.legacy_quirks
    log.info("night %s (%s path)", night_dir, "legacy IDL" if legacy else "fixed")
    review = None
    if args.decisions:
        if legacy:
            log.error("--decisions works on the default path only, not with --legacy-quirks")
            return 2
        dpath = Path(args.decisions)
        if not dpath.exists() and not dpath.is_absolute():
            dpath = Path(args.out_dir or Path(night_dir) / "MIFRINGES_PYCAL") / dpath
        review = persist.read_decisions(dpath)
        replay.apply_settings(args, review["settings"])
        log.info("review decisions: %d from %s (night %s, %s)", len(review["decisions"]), dpath,
                 review.get("night"), review.get("tool"))
    if args.avg_time is None:
        args.avg_time = DEFAULT_AVG_TIME
    if args.identifier is None:
        args.identifier = DEFAULT_ID

    with timed(log, "A discovery+names", timings):
        files, mirc_check, pionier_check = inputs.find_input_files(night_dir)
        if not files:
            log.error("no input files in %s", night_dir)
            return 1
        names = [inputs.target_name(f) for f in files]
        db = aliases.load_alias_db(args.alias_db)
        sim = aliases.Simbad(args.simbad_cache)
        if legacy:
            star_of = aliases.resolve_aliases(names, aliases.alias_pairs(db), simbad=sim.main_id)
        else:
            star_of = aliases.resolve_aliases_robust(names, db, sim,
                                                    [inputs.target_radec(f) for f in files])
        log.info("%d files, %d header names -> %d stars", len(files), len(set(names)),
                 len(set(star_of)))
        for n in sorted(set(names)):
            log.debug("  %-24s -> %s", n, star_of[names.index(n)])

    with timed(log, "B setups+merge", timings):
        setups = merge.survey_setups(files)
        for s in setups:
            log.info("setup %s: %d files, %d channels", s["name"], len(s["files"]),
                     len(s["wavelength"]))
        merged = {}
        for setup in setups:
            sfiles = set(setup["files"])
            for star in sorted(set(star_of)):
                star_files = [f for f, a in zip(files, star_of) if a == star and f in sfiles]
                if star_files:
                    merged[(setup["name"], star)] = merge.merge_star(star_files, star)
                    log.debug("  merged %s / %s: %d files", setup["name"], star, len(star_files))

    with timed(log, "C deepclean", timings):
        cleaned = []
        layers, kept = {}, {}      # fixed path: automatic flag layers, review decisions per star
        for (setup, star), (_, tables, flux) in merged.items():
            res = deepclean.deepclean(tables, flux, legacy_quirks=legacy)
            for ext in ("OI_VIS2", "OI_T3"):
                keep, flag = res[ext]
                nonempty = ~flag.all(axis=1)
                counts = {k: sum(1 for r in v if nonempty[r]) for k, v in res["reasons"][ext].items()}
                tests = ", ".join(f"{k} {n}" for k, n in sorted(counts.items()) if n)
                log.info("  %-14s %-7s removed %3d/%3d (%4.1f%%)%s", star, ext,
                         int((~keep & nonempty).sum()), int(nonempty.sum()),
                         100 * (~keep & nonempty).sum() / max(nonempty.sum(), 1),
                         f": {tests}" if tests else "")
            nan_amp = len(res["nan"]["OI_T3"]["T3AMP"])
            if nan_amp:
                log.debug("  %-14s OI_T3   T3AMP set to NaN on %d rows", star, nan_amp)
            for ext, masks in res.get("nan_mask", {}).items():
                for col, mask in masks.items():
                    if mask.any():
                        log.info("  %-14s %-7s %s invalid in the input on %d points (kept, NaN)",
                                 star, ext, col, int(mask.sum()))
            for ext, hits in res["hits"].items():
                for test in ("visamperr", "visphierr", "vis2err", "t3amperr", "t3phierr",
                             "t3coherence"):
                    if test in hits and not legacy:
                        pipeline_warning(log, "%s %s: %d rows cut by %s (> %gx typical and "
                                         "above its floor)", star, ext, len(hits[test]), test,
                                         deepclean.COHERENCE_FACTOR if test == "t3coherence"
                                         else deepclean.ERR_FACTOR)
            for ext in ("OI_VIS", "OI_VIS2", "OI_T3"):
                n_inf = int(sum(np.isinf(np.asarray(tables[ext][c], float)).sum()
                                for c in tables[ext].colnames
                                if tables[ext][c].dtype.kind == "f" and tables[ext][c].ndim == 2))
                if n_inf:
                    pipeline_warning(log, "%s %s contains %d infinite values", star, ext, n_inf)
            out = deepclean.apply_clean(tables, res, legacy_quirks=legacy)
            out["OI_TARGET"] = tables["OI_TARGET"]
            if not legacy:
                lay = replay.clean_layers(tables, res)
                layers.setdefault(star, []).append(lay)
                if review is not None:
                    out, used = replay.apply_to_star(star, tables, out, lay, review["decisions"])
                    kept.setdefault(star, []).extend(used)
            cleaned.append(out)

    if review is not None:
        n_used = sum(len(v) for v in kept.values())
        log.info("review decisions applied: %d of %d in the file (others: other stars or "
                 "points, redundant, or dropped by the reload rule)", n_used,
                 len(review["decisions"]))
    with timed(log, "D flatten", timings):
        flat = flatten.flatten_night(cleaned, legacy_quirks=legacy)
        alt, az, ha = flatten.chara_hor(flat["v2"]["RA"], flat["v2"]["DEC"], flat["v2"]["MJD"])
        log.info("flat tables: %d V2, %d T3, %d VIS records", len(flat["v2"]), len(flat["t3"]),
                 len(flat["vis"]))

    with timed(log, "E targets+calibrators", timings):
        stars = [str(t["OI_TARGET"]["TARGET"][0]).strip() for t in cleaned]
        band = calibrators.band_of(cleaned[0]["OI_WAVELENGTH"]["EFF_WAVE"])
        if legacy:
            headers, _ = calibrators.legacy_selection(stars, args.legacy_calibrators)
            if args.calibrators is not None:
                chosen = {s.strip() for s in args.calibrators.split(",") if s.strip()}
                for h in headers:
                    if h["source"] not in chosen:
                        h["calib"] = 0
            if args.targets is not None:
                chosen = {s.strip() for s in args.targets.split(",") if s.strip()}
                for h in headers:
                    h["target"] = int(h["source"] in chosen)
            log.info("calibrators (IDL file): %s",
                     ", ".join(h["source"] for h in headers if h["calib"]) or "none")
        else:
            cdb = calibrators.load_db(args.calibrator_db)
            cats = calibrators.Catalogs(args.catalog_cache)
            sim = aliases.Simbad(args.simbad_cache)
            internal, infos = {}, {}
            for t, s in zip(cleaned, stars):
                internal[s] = bool(db["stars"].get(s, {}).get("internal"))
                if internal[s]:
                    continue
                ra, dec = float(t["OI_TARGET"]["RAEP0"][0]), float(t["OI_TARGET"]["DECEP0"][0])
                sinfo = aliases.star_simbad_info(s, db, sim)
                infos[s] = {"jsdc": cats.jsdc(ra, dec), "kervella": cats.kervella(ra, dec),
                            "merand": cats.merand(ra, dec),
                            "otype": sinfo.get("otype") if sinfo else None}
            rows = calibrators.selection_table(stars, infos, cdb, band, internal)
            if args.calibrators is not None:
                chosen = {s.strip() for s in args.calibrators.split(",") if s.strip()}
                for r in rows:
                    r["calibrator"] = r["star"] in chosen
            elif not args.auto:
                rows, chosen_settings = calibrators.choose_interactively(
                    rows, band, {"avg_time": args.avg_time, "identifier": args.identifier})
                args.avg_time = chosen_settings["avg_time"]
                args.identifier = chosen_settings["identifier"]
            if args.targets is not None:
                chosen = {s.strip() for s in args.targets.split(",") if s.strip()}
                for r in rows:
                    r["target"] = r["star"] in chosen
            for line in calibrators.format_table(rows, band).splitlines():
                log.info(line)
            for r in rows:
                if r["calibrator"] and r["entry"] is None:
                    log.warning("%s chosen as calibrator but has no %s-band model", r["star"], band)
            log.info("avg_time %.1f min; identifier %s", args.avg_time, args.identifier)
            headers = calibrators.headers_from_rows(rows)
            if review is not None:
                replay.apply_models(headers, review["settings"])
            log.info("band %s; calibrators: %s", band,
                     ", ".join(r["star"] for r in rows if r["calibrator"]) or "none")

    hor = flatten.chara_hor_legacy if legacy else flatten.chara_hor
    with timed(log, "G transfer function", timings):
        v2 = {c: np.asarray(flat["v2"][c]) for c in flat["v2"].colnames}
        t3 = {c: np.asarray(flat["t3"][c]) for c in flat["t3"].colnames}
        vis = {c: np.asarray(flat["vis"][c]) for c in flat["vis"].colnames}
        for d in (v2, t3, vis):
            d["TARGET"] = np.array([str(s).strip() for s in d["TARGET"]])
        l1_order = sorted(stars, key=lambda s: s.replace(" ", "_"))
        disp = None
        if not legacy:   # VISPHI dispersion law on the calibrators + STS, removed from every star
            first_tab = next(iter(merged.values()))[1]
            prof = instruments.profile(first_tab["OI_ARRAY"].meta.get("ARRNAME"))
            airpath_tables = {}
            for (_, star), (_, mtab, _) in merged.items():
                if "NS_MI_AIRPATH" in mtab:
                    airpath_tables.setdefault(star, []).append(mtab["NS_MI_AIRPATH"])
            from astropy.table import vstack
            airpath_tables = {k: vstack(v) for k, v in airpath_tables.items()}
            wid = vis["WAVE_ID"].astype(int)
            wave_um = np.array([vis["EFF_WAVE"][wid == i][0] for i in range(wid.max() + 1)]) * 1e6
            internal_names = {s for s in stars if db["stars"].get(s, {}).get("internal")}
            no_gd = {x.strip() for x in args.no_gd_cleanup.split(",") if x.strip()}
            arr = first_tab["OI_ARRAY"]        # station heights: z of STAXYZ (local frame)
            heights = {int(s): float(xyz[2]) for s, xyz in zip(arr["STA_INDEX"], arr["STAXYZ"])}
            disp = dispersion.calibrate_phases(
                vis, wave_um, headers, airpath_tables, prof, internal=internal_names,
                pressure_mbar=args.air_pressure, temp_k=args.air_temp,
                fibre_source=args.fibre_source, no_gd_cleanup=no_gd, heights=heights, hor=hor)
            vis["VISPHI"], vis["VISPHIERR"] = disp["visphi"], disp["visphierr"]
        if legacy:   # frozen IDL-exact path: one sequential random stream, as IDL
            ids = dict(zip(l1_order, legacy_transfer.legacy_target_ids(len(l1_order))))
            rng = (legacy_transfer.StreamRNG(*args.rng_stream) if args.rng_stream
                   else legacy_transfer.NumpyRNG(args.seed))
            xf = legacy_transfer.transfer_function(v2, t3, headers, ids, rng, hor, legacy=True)
        else:        # per-cell engine: every cell seeded from (night seed, kind, stations, channel)
            if args.rng_stream:
                log.warning("--rng-stream applies to --legacy-quirks only; ignored")
            ids = dict(zip(l1_order, range(1, len(l1_order) + 1)))
            scales = replay.transfer_scales(review["settings"]) if review is not None else {}
            xf = transfer.transfer_function(v2, t3, headers, ids, args.seed, hor,
                                            workers=args.workers, vis=vis, **scales)
            rng = transfer.average_rng(xf["seed"])
            log.info("night seed %d (repeat with --seed %d)", xf["seed"], xf["seed"])
        n_pipeline = {}
        if not legacy:
            for kind, recs, before in (("V2", xf["v2"], v2["FLAG"]), ("T3", xf["t3"], t3["FLAG"])):
                m = replay.pipeline_mask(before, recs, kind)
                for s_, n_ in zip(*np.unique(recs["TARGET"][m], return_counts=True)):
                    n_pipeline[s_] = n_pipeline.get(s_, 0) + int(n_)
        dfrac = None if legacy else {
            "cals": [h["source"] for h in headers if h["calib"] == 1],
            "v2": xf["v2_dfrac"], "t3": xf["t3_dfrac"], "vis": xf["vis_dfrac"]}
    with timed(log, "H-K calibrate + average + write", timings):
        if legacy:
            v2g, t3g = calibrate.block_groups(xf["v2"], xf["t3"], headers, args.avg_time)
            vis_kw = {}
        else:   # not IDL: VISAMP calibrated like V2, VISPHI raw (dispersion module later)
            v2g, t3g, visg = calibrate.block_groups(xf["v2"], xf["t3"], headers, args.avg_time,
                                                    vis=xf["vis"])
            vis_kw = {"vis": xf["vis"], "visx": xf["vis_xfer"], "vphi": xf["vphi"],
                      "vphix": xf["vphi_xfer"]}
        out_dir = Path(args.out_dir or Path(night_dir) / "MIFRINGES_PYCAL")
        out_dir.mkdir(parents=True, exist_ok=True)
        prefix = flatten.l2_prefix(cleaned[0]["OI_WAVELENGTH"]["EFF_WAVE"])
        ident = f"{args.identifier}"
        by_star = {str(t["OI_TARGET"]["TARGET"][0]).strip(): (t, m) for t, m in
                   zip(cleaned, merged.values())}
        if disp is not None and not args.no_pdf:
            first_m = next(iter(merged.values()))[1]
            dtag = merge.l1_name("x", first_m["OI_VIS2"].meta["DATE-OBS"]).split(".")[1]
            dpdf = out_dir / f"DISPERSION.{dtag}.MIFRINGES_PYCAL.{ident}.pdf"
            try:
                report.make_dispersion_pdf(dpdf, disp, report._station_names(first_m["OI_ARRAY"]),
                                           f"{dtag} {ident}")
                log.info("wrote %s", dpdf.name)
            except Exception as exc:          # a plotting failure must not cost the products
                log.error("dispersion PDF not written: %s", exc)
        for h in headers:
            if h["target"] != 1:
                continue
            tables, (hdr, mtab, _) = by_star[h["source"]]
            split = calibrate.calibrate_split(tables, xf["v2"], xf["v2_xfer"], xf["t3"],
                                              xf["t3_xfer"], dfrac=dfrac, **vis_kw)
            avg, _ = calibrate.average(split, np.asarray(tables["OI_WAVELENGTH"]["EFF_WAVE"]),
                                       xf["v2"], xf["v2_xfer"], xf["t3"], xf["t3_xfer"],
                                       v2g, t3g, rng, legacy=legacy, dfrac=dfrac,
                                       **(dict(vis_kw, vis_groups=visg) if vis_kw else {}))
            date_tag = merge.l1_name(h["source"], mtab["OI_VIS2"].meta["DATE-OBS"]).split(".")[1]
            cinfo = calibrate.calinfo(h["source"], headers, xf, hor)
            calibrate.write_calinfo(
                out_dir / f"CALINFO.{date_tag}.{h['source'].replace(' ', '_')}."
                          f"MIFRINGES_PYCAL.{ident}.txt", h["source"], cinfo)
            common = {"OI_ARRAY": mtab["OI_ARRAY"], "OI_TARGET": mtab["OI_TARGET"],
                      "OI_WAVELENGTH": tables["OI_WAVELENGTH"], "OI_VIS": tables["OI_VIS"],
                      "NS_MI_CALINFO": calibrate.calinfo_table(h["source"], cinfo)}
            cards = []
            if not legacy:
                src = h["source"]
                if disp is not None:
                    rsel = np.flatnonzero(disp["rows"]["target"] == src)
                    common["NS_MI_GDT"] = dispersion.records_table(disp["records"], rsel)
                    gd = np.abs(disp["records"]["GD"][rsel])
                    cards = dispersion.law_header(disp["law"], float(np.mean(gd)) if len(gd) else 0.0)
                if not args.no_xfer_files:
                    xname = calibrate.l2_name(prefix, date_tag, src, "MIFRINGES_PYCAL", ident, "XFER")
                    xt = calibrate.transfer_tables(tables, xf)
                    calibrate.write_l2(out_dir / xname, hdr, dict(common, **xt), cards)
                    log.info("wrote %s", xname)
                common["NS_MI_CLEANLOG"] = calibrate.cleanlog_table(
                    src, replay.cleanlog_rows(kept.get(src, [])),
                    replay.layer_totals(layers.get(src, []), kept.get(src, []),
                                        n_pipeline.get(src, 0)))
            for kind, prod in (("SPLIT", split), ("AVG", avg)):
                name = calibrate.l2_name(prefix, date_tag, h["source"], "MIFRINGES_PYCAL",
                                         ident, kind, args.avg_time)
                if "_DIAM" in prod:
                    prod["NS_MI_DIAMERR"] = calibrate.diamerr_table(prod, prod["_DIAM"])
                if "_DIAM" in prod and (kind == "AVG" or args.split_corr):   # OI_CORR
                    corr, n = calibrate.corr_table(prod, prod["_DIAM"])
                    if corr is None and n:
                        log.info("%s: OI_CORR not written (%d entries > %d)", name, n,
                                 calibrate.CORR_MAX_ENTRIES)
                        for ext, col, _ in calibrate.DIAM_QUANTITIES:
                            if ext in prod and f"CORRINDX_{col}" in prod[ext].colnames:
                                prod[ext].remove_column(f"CORRINDX_{col}")
                                prod[ext].meta.pop("CORRNAME", None)
                    elif corr is not None:
                        prod["OI_CORR"] = corr
                        log.info("%s: OI_CORR %d entries (NDATA %d)", name, n,
                                 corr.meta["NDATA"])
                calibrate.write_l2(out_dir / name, hdr, dict(common, **prod), cards)
                log.info("wrote %s (%d V2, %d T3 rows)", name, len(prod["OI_VIS2"]),
                         len(prod["OI_T3"]))
                if not args.no_pdf:
                    tag = f"{date_tag} {kind if kind == 'SPLIT' else f'AVG{int(args.avg_time)}m'}"
                    report.make_pdf(out_dir / name.replace(".oifits", ".pdf"),
                                    dict(common, **prod), tag)

    if args.timing_json:
        Path(args.timing_json).write_text(json.dumps(timings, indent=1))
    log.info("total %.2f s", sum(timings.values()))
    return 0


def main(argv=None):
    args = build_parser().parse_args(argv)
    setup_logging(-1 if args.quiet else args.verbose, args.log_file)
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
