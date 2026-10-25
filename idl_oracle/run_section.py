"""Run mircx_cal.script up to the end of one section and SAVE its state.

The IDL tree is never modified: lines 1..end of the script are copied into a
generated main program, dialog calls are replaced by scripted answers (listed in
SECTIONS), missing goto targets get stub labels, and a SAVE is appended. IDL runs
under Xvfb so no window reaches the user's screen.

Usage:  python idl_oracle/run_section.py A [--night mystic_2022aug21]
"""
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = Path("/Users/monnier/Subversion/MIRCX/DRS/mircx_cal.script")
SUPPORT = Path("/Users/monnier/Subversion/Users/MIRCX_files")
SUPPORT_FILES = ["mircx_aliasfile.txt", "mircx_calibrators.txt", "chara_xyz.txt"]
RAID = Path("/Volumes/MYSTICRAID6/DATA/MIRCX_MYSTIC_REDUCED")
NIGHTS = {  # name -> directory of pipeline *_oifits.fits (read-only)
    "shepard": RAID / "MIRCX/2023Jul26/oifits_jdm_normal_2024Mar14",
    "mystic_2022aug21": RAID / "MYSTIC/2022Aug21/oifits_jdm_normal_2024Apr02_coh15",
}
NIGHT = "shepard"
for _i, _a in enumerate(sys.argv):
    if _a == "--night":
        NIGHT = sys.argv[_i + 1]
CORPUS = NIGHTS[NIGHT]
STAGE = REPO / "run_outputs" / NIGHT
INPUT = STAGE / "input"      # symlinks to the root *_oifits.fits
WORK = STAGE / "work"        # IDL cwd: copies of support files (aliascheck may append)
DUMPS = REPO / "idl_oracle" / "dumps" / NIGHT
IDL_OUT = INPUT / "MIRCX_IDL"  # where the script writes (dir_l1)
IDL = "/usr/local/bin/idl"
XVFB = "/opt/X11/bin/Xvfb"
DISPLAY = ":99"

# Section boundaries (last script line of each section) for IDL timing prints.
SECTION_ENDS = {"A": 197, "B": 388, "C": 449, "D": 556, "E": 783, "G": 900, "H": 925}
STUBS = Path(__file__).resolve().parent / "stubs"  # library dialogs answered by defaults
# Answers typed at IDL `read` prompts, per night (in order). MYSTIC 2022Aug21: JSDC returns
# two stars near DL Cas (a cluster star first at 0.58', DL Cas second); choose DL Cas.
# Section F answers as used for the stored 2024 products (averaging time, identifier).
F_ANSWERS = {"shepard": (15.0, "JDM"), "mystic_2022aug21": (5.0, "JDM")}
READ_ANSWERS = {"mystic_2022aug21": ["1", "1"]}   # DL Cas, sao 68616: real star listed second

PICKFILE_LINE = ('DIR_mircx_oifits=dialog_pickfile(/dir,path=dir0,'
                 'tit="Choose Directory to Process: ",get_path=get_path)')

SECTIONS = {
    "A": dict(
        end=197,
        subs={PICKFILE_LINE: f"DIR_mircx_oifits='{INPUT}/'"},
        labels=["skip_merge"],
        save=["unmerged_files", "mirc_check", "pionier_check", "dir_l1", "label",
              "nf", "target_string", "uniq_targets", "alias_string"],
    ),
    # Section B writes MIRCX_L1/AIRPATHS/OIFLUX files per target into dir_l1; those
    # files are the oracle. The SAVE keeps the last target's in-memory state.
    "B": dict(
        end=388,
        subs={PICKFILE_LINE: f"DIR_mircx_oifits='{INPUT}/'"},
        labels=["skip_merge"],
        save=["dir_l1", "uniq_targets", "alias_string", "target_string", "outfile",
              "airpaths", "oiflux", "oiflux_spectra", "oi_vis2", "oi_t3", "oi_vis"],
    ),
    # Section C overwrites each MIRCX_L1 file in dir_l1 with its deepcleaned and
    # edge-purged version (backups in dir_l1/ORIGINAL/temp_*); those files are the oracle.
    "C": dict(
        end=449,
        subs={PICKFILE_LINE: f"DIR_mircx_oifits='{INPUT}/'",
              "read,ans_deepclean": "ans_deepclean='y'",
              "read,ans_purge": "ans_purge='y'"},
        labels=[],  # skip_merge: is line 449
        save=["dir_l1", "all_files"],
    ),
    # Section D: flat per-channel arrays of the whole night (after deepclean + purge).
    "D": dict(
        end=556,
        subs={PICKFILE_LINE: f"DIR_mircx_oifits='{INPUT}/'",
              "read,ans_deepclean": "ans_deepclean='y'",
              "read,ans_purge": "ans_purge='y'"},
        labels=[],
        save=["all_files", "prefix_l2", "target_string", "airpaths", "v2", "t3", "vis",
              "tel_alt", "tel_az", "tel_ha"],
    ),
    # Section E: dialogs return their defaults (stubs/): all stars as targets, known
    # calibrators as calibrators; no alternative models. VizieR queried live.
    "E": dict(
        end=783,
        subs={PICKFILE_LINE: f"DIR_mircx_oifits='{INPUT}/'",
              "read,ans_deepclean": "ans_deepclean='y'",
              "read,ans_purge": "ans_purge='y'",
              "read,'Y or <N> : ',dummy": "dummy='N'"},
        labels=[],
        stubs=True,
        save=["targets", "headers", "udh", "udh_err", "sptypes", "listnames", "v2", "t3"],
    ),
    # Section G: transfer function (script lines 784-900, with F's settings). Random
    # draws from the shared streams; internals saved by the patched routine.
    "G": dict(
        end=900,
        subs=None,   # filled per night in build_program (f_subs)
        labels=[],
        stubs=True,
        patched=True,
        save=["targets", "headers", "avg_time", "identifier", "v2", "t3", "v2_xfer", "t3_xfer"],
    ),
    # Sections H-K: block groups, calibrated SPLIT and AVG files (whole script, line 1544).
    # The SPLIT/AVG OIFITS written into dir_l1 are the oracle (snapshot l1_K).
    "K": dict(
        end=1544,
        subs=None,
        labels=[],
        stubs=True,
        patched=True,
        save=["targets", "headers", "avg_time", "identifier", "v2", "t3", "v2_xfer", "t3_xfer",
              "v2_groups", "t3_groups", "oifits_files", "oifits_files_avg", "calfiles"],
    ),
}


# Routines with unseeded RANDOMN/RANDOMU: patched copies read shared draw streams instead.
RNG_ROUTINES = ["MIRCX/DRS/caltables_vis2_v2.pro", "MIRCX/DRS/caltables_t3_v2.pro",
                "MIRCX/DRS/mircx_calibmodels.pro", "MIRCX/DRS/mircx_complex_avg.pro"]
SVN = Path("/Users/monnier/Subversion")
RNG_DIR = REPO / "run_outputs" / "rng"
RNG_NORMAL, RNG_UNIFORM = RNG_DIR / "normal_f32.bin", RNG_DIR / "uniform_f32.bin"
RNG_SIZES = (80_000_000, 30_000_000)   # draws; generous for both nights


def make_rng_streams(seed=20261025):
    """Float32 draw streams shared by the IDL oracle and the Python legacy replay."""
    import numpy as np
    RNG_DIR.mkdir(parents=True, exist_ok=True)
    if RNG_NORMAL.exists() and RNG_UNIFORM.exists():
        return
    rng = np.random.default_rng(seed)
    rng.standard_normal(RNG_SIZES[0], dtype=np.float32).astype("<f4").tofile(RNG_NORMAL)
    rng.random(RNG_SIZES[1], dtype=np.float32).astype("<f4").tofile(RNG_UNIFORM)


def make_patched(dest):
    """Patched copies (never written into SVN): RNG calls read the shared streams; the
    transfer function also saves its internal arrays to $PYCAL_XFER_SAV."""
    dest.mkdir(parents=True, exist_ok=True)
    for rel in RNG_ROUTINES:
        s = (SVN / rel).read_text()
        s = (s.replace("randomn(seed,", "pycal_randomn(").replace("randomn(seed)", "pycal_randomn()")
              .replace("randomu(seed,", "pycal_randomu("))
        assert "randomn(seed" not in s and "randomu(seed" not in s, rel
        (dest / Path(rel).name).write_text(s)
    tf = (SVN / "MIRCX/DRS/mircx_transferfunction.pro").read_text().rstrip().splitlines()
    assert tf[-1].strip() == "end"
    tf.insert(len(tf) - 1, "save, v2_cal, v2_sys, t3_cal, t3_sys, v2_type, t3_type, v2_xfer, t3_xfer,"
              " v2, t3, filename=getenv('PYCAL_XFER_SAV')")
    (dest / "mircx_transferfunction.pro").write_text("\n".join(tf) + "\n")


def f_subs(night):
    """Section F defaults replaced by the night's real choices (dialog stubs return them)."""
    avg, ident = F_ANSWERS[night]
    return {"avg_time=10.; minutes": f"avg_time={avg}", "identifier = 'XYZ'": f"identifier = '{ident}'"}


def stage_inputs():
    INPUT.mkdir(parents=True, exist_ok=True)
    WORK.mkdir(parents=True, exist_ok=True)
    files = sorted(CORPUS.glob("*_oifits.fits"))
    assert files, f"no *_oifits.fits in {CORPUS}"
    for f in files:
        link = INPUT / f.name
        if not link.is_symlink():
            link.symlink_to(f)
    for name in SUPPORT_FILES:
        shutil.copy2(SUPPORT / name, WORK / name)  # fresh copy each run


def build_program(key):
    sec = SECTIONS[key]
    lines = SCRIPT.read_text().splitlines()[: sec["end"]]
    subs = sec["subs"]
    if subs is None:   # sections after E: E's substitutions plus the night's F choices
        subs = dict(SECTIONS["E"]["subs"], **f_subs(NIGHT))
    pending = dict(subs)
    for i, line in enumerate(lines):
        if line.strip() in pending:
            lines[i] = pending.pop(line.strip()) + "  ; ORACLE SUBSTITUTION"
    if pending:
        sys.exit(f"substitution targets not found: {list(pending)}")
    out = DUMPS / f"section_{key}.sav"
    # timing prints after each section boundary (inserted from the end so indices hold)
    for label, end in sorted(SECTION_ENDS.items(), key=lambda kv: -kv[1]):
        if end <= len(lines):
            lines.insert(end, f"print,'PYCAL_TIMER {label}',systime(1),format='(a,f20.3)'")
    pre = [f"!path='{STUBS}:'+!path"] if sec.get("stubs") else []
    if sec.get("patched"):
        make_patched(STAGE / "patched")
        pre = [f"!path='{STAGE / 'patched'}:'+!path"] + pre
    prog = (pre + ["auto=1", "xfer_plot=1", "print,'PYCAL_TIMER start',systime(1),format='(a,f20.3)'"]
            + lines + ["; --- oracle epilogue ---"]
            + [f"{lab}:" for lab in sec["labels"]]
            + [f"save, {', '.join(sec['save'])}, filename='{out}'", "end"])
    path = STAGE / f"section_{key}.pro"
    path.write_text("\n".join(prog) + "\n")
    return path, out


def snapshot_dir(key):
    """Copy of dir_l1 after section `key` ran: the files that section's tests compare to."""
    return STAGE / f"l1_{key}"


def run(key):
    stage_inputs()
    DUMPS.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(IDL_OUT, ignore_errors=True)  # every run starts from the raw inputs
    prog, out = build_program(key)
    out.unlink(missing_ok=True)
    xvfb = subprocess.Popen([XVFB, DISPLAY, "-nolisten", "tcp"],
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    time.sleep(2)
    make_rng_streams()
    env = dict(os.environ, DISPLAY=DISPLAY,
               IDL_STARTUP=str(Path.home() / "mircx_idl_startup.pro"),
               PYCAL_RNG_NORMAL=str(RNG_NORMAL), PYCAL_RNG_UNIFORM=str(RNG_UNIFORM),
               PYCAL_XFER_SAV=str(DUMPS / f"xfer_internal_{key}.sav"))
    log = STAGE / f"section_{key}.log"
    try:
        with open(log, "w") as fh:
            answers = "".join(a + "\n" for a in READ_ANSWERS.get(NIGHT, []))
            subprocess.run([IDL, "-quiet"], input=f".run {prog}\n{answers}exit\n", text=True,
                           cwd=WORK, env=env, stdout=fh, stderr=subprocess.STDOUT,
                           timeout=3600)
    finally:
        xvfb.terminate()
    if not out.exists():
        sys.exit(f"no dump written; see {log}")
    snap = snapshot_dir(key)
    shutil.rmtree(snap, ignore_errors=True)
    if IDL_OUT.exists():
        shutil.copytree(IDL_OUT, snap)
    print(f"dump: {out}\nlog:  {log}\nfiles: {snap}")
    stamps = [l.split()[1:] for l in log.read_text().splitlines() if l.startswith("PYCAL_TIMER")]
    for (a, ta), (b, tb) in zip(stamps, stamps[1:]):
        print(f"IDL time section {b}: {float(tb) - float(ta):8.2f} s")


if __name__ == "__main__":
    run(sys.argv[1])
