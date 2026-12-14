# IDL routine inventory for mircx_cal.script

Generated from a static call-graph scan of `/Users/monnier/Subversion/MIRCX/DRS/mircx_cal.script` resolved over MIRCX/ and Libraries/ (DRS > MIRCX > JDM_Misc > rest priority). Astrolib/Coyote/MPFIT/IUE/CAOS hits are excluded (library replacements or token collisions). XC_Misc utility routines not listed by stage are expected to dissolve into NumPy idioms; confirm per call site.

S4 (transfer function) routines exist twice: the IDL-exact port, frozen in `mircx_pycal/legacy/transfer.py` (oracle tests, `--legacy-quirks`), and the per-cell fixed path in `mircx_pycal/transfer.py` (GUI phase G0, 2026-10-26; `docs/decisions.md`).

| Stage | Routine | Lines | Source | Status |
|---|---|---:|---|---|
| Report | `mircx_reduce_ps` | 802 | `MIRCX/DRS/mircx_reduce_ps.pro` | ported (`report.py`; same pages, block titles match IDL; image-model overlays not ported) |
| Deferred (plots/GUI/fitting/unfinished) | `ploterror` | 302 | `MIRCX/DRS/ploterror.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `dialog_input` | 272 | `Libraries/JDM_Misc/dialog_input.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `oploterror` | 271 | `MIRCX/DRS/oploterror.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `dialog_checklist` | 253 | `Libraries/JDM_Misc/dialog_checklist.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `image_cont_uv` | 227 | `Libraries/JDM_Misc/image_cont_uv.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `mpfit_uniform_ellipse` | 160 | `Libraries/OI-Fitting/mpfit_uniform_ellipse.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `mircx_xfer_t3phi_figure` | 159 | `MIRCX/DRS/mircx_xfer_t3phi_figure.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `sym` | 148 | `Libraries/XC_Misc/sym.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `mircx_xfer_t3amp_figure` | 128 | `MIRCX/DRS/mircx_xfer_t3amp_figure.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `mircx_xfer_v2_figure` | 125 | `MIRCX/DRS/mircx_xfer_v2_figure.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `mircx_smartgroups_helper` | 93 | `MIRCX/DRS/mircx_smartgroups_helper.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `uniform_ellipse_mpfunc` | 50 | `Libraries/OI-Fitting/uniform_ellipse_mpfunc.pro` | todo |
| Deferred (plots/GUI/fitting/unfinished) | `goodplot` | 20 | `Libraries/JDM_Misc/goodplot.pro` | todo |
| Not ported (unfinished IDL placeholder) | `mircx_cvis_transferfunction` | 1057 | `MIRCX/DRS/mircx_cvis_transferfunction.pro` | replaced by `dispersion.py` + the "vis"/"vphi" cells of `transfer.py` (built 2026-10-27, `docs/methods.md` §10; prior art `~/IDLstuff` STS/dispersion scripts ported) |
| S1 OIFITS I/O, merge, flatten | `write_oidata` | 552 | `Libraries/OI-data/write_oidata.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `read_oidata` | 544 | `Libraries/OI-data/read_oidata.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `merge_oidata` | 309 | `Libraries/OI-data/merge_oidata.pro` | ported (D) |
| S1 OIFITS I/O, merge, flatten | `extract_t3data_fast` | 209 | `Libraries/OI-data/extract_t3data_fast.pro` | ported (D) |
| S1 OIFITS I/O, merge, flatten | `extract_t3data` | 197 | `Libraries/OI-data/extract_t3data.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `extract_visdata_fast` | 196 | `Libraries/OI-data/extract_visdata_fast.pro` | ported (D) |
| S1 OIFITS I/O, merge, flatten | `extract_vis2data_fast` | 193 | `Libraries/OI-data/extract_vis2data_fast.pro` | ported (D) |
| S1 OIFITS I/O, merge, flatten | `extract_vis2data` | 178 | `Libraries/OI-data/extract_vis2data.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `mircx_aliascheck` | 132 | `MIRCX/DRS/mircx_aliascheck.pro` | ported (A) |
| S1 OIFITS I/O, merge, flatten | `define_t3data` | 104 | `Libraries/OI-data/define_t3data.pro` | ported (D) |
| S1 OIFITS I/O, merge, flatten | `extract_data` | 102 | `Libraries/OI-Fitting/extract_data.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `define_visdata` | 98 | `Libraries/OI-data/define_visdata.pro` | ported (D) |
| S1 OIFITS I/O, merge, flatten | `extract_data_direct` | 96 | `Libraries/OI-Fitting/extract_data_direct.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `define_vis2data` | 92 | `Libraries/OI-data/define_vis2data.pro` | ported (D) |
| S1 OIFITS I/O, merge, flatten | `concat_oitable` | 90 | `Libraries/OI-data/concat_oitable.pro` | ported (B) |
| S1 OIFITS I/O, merge, flatten | `define_oitarget` | 88 | `Libraries/OI-data/define_oitarget.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `define_oit3` | 88 | `Libraries/OI-data/define_oit3.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `define_oivis2` | 86 | `Libraries/OI-data/define_oivis2.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `define_oivis` | 86 | `Libraries/OI-data/define_oivis.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `define_oiarray` | 76 | `Libraries/OI-data/define_oiarray.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `define_oiwavelength` | 74 | `Libraries/OI-data/define_oiwavelength.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `esopar` | 61 | `MIRCX/DRS/esopar.pro` | ported (A) |
| S1 OIFITS I/O, merge, flatten | `jdm_delvarx` | 51 | `Libraries/OI-data/jdm_delvarx.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `get_fluordate` | 45 | `MIRCX/DRS/get_fluordate.pro` | ported (B) |
| S1 OIFITS I/O, merge, flatten | `ri2at` | 43 | `Libraries/OI-data/ri2at.pro` | ported (D) |
| S1 OIFITS I/O, merge, flatten | `appendcalinfo` | 31 | `MIRCX/DRS/appendcalinfo.pro` | todo |
| (new) covariance | — | — | — | `covariance.py`: low-rank covariance from NS_MI_DIAMERR, Woodbury chi2, OI_CORR expansion (not in IDL) |
| (new) review core (GUI G1) | — | — | `docs/gui_plan.md` §5 | `gui/` flags, commands (undo), session, persist (decisions file, merge, BADFLAG import, resume token), replay (`--decisions`, `NS_MI_CLEANLOG`); synthetic tests (not in IDL) |
| (new) air refractivity | — | — | Colavita et al. 2004 (`docs/references/`) | `airindex.py`: IR refractivity of air with humidity, dispersion, air-path phase; tests against the paper (not in IDL) |
| (new) dispersion model | — | — | `~/IDLstuff/MYSTIC_MIRCx/2024May03_STS_Tests.script`, `mpfit_dphase_wavenumber.pro`, `MIRC/mirc_dispersion_test.script` | `dispersion.py`: VISPHI law (delay-line air plus the atmospheric column from the station heights and the star's altitude, humidity free, fixed air path and fibre term per telescope from STS or calibrators, offset + group delay per record), `NS_MI_GDT`, header cards; `instruments.py`: per-combiner facts; `report.make_dispersion_pdf` |
| K CALINFO | script lines 1504-1535 | 32 | `MIRCX/DRS/mircx_cal.script` | ported + extended (`calibrate.calinfo`; distances, diameters, references match IDL; adds weights, time separation, `NS_MI_CALINFO`) |
| S1 OIFITS I/O, merge, flatten | `ri2at_fast` | 22 | `Libraries/OI-Fitting/ri2at_fast.pro` | todo |
| S1 OIFITS I/O, merge, flatten | `readcalinfo` | 22 | `MIRCX/DRS/readcalinfo.pro` | ported (E, legacy) |
| S1 OIFITS I/O, merge, flatten | `searchcalinfo` | 20 | `MIRCX/DRS/searchcalinfo.pro` | ported (E, legacy) |
| S1 OIFITS I/O, merge, flatten | `mircx_mjd2sec` | 18 | `MIRCX/DRS/mircx_mjd2sec.pro` | ported (B) |
| S2 Conditioning | `deepclean_oifits` | 906 | `Libraries/OI-data/deepclean_oifits.pro` | ported (C, legacy + v1; v1 error cut and lost-fringe test 2026-12-12) |
| S2 Conditioning | `purge_oiwavelength` | 152 | `Libraries/OI-Fitting/purge_oiwavelength.pro` | ported (C, legacy) |
| S2 Conditioning | `oidata_robust_smooth` | 95 | `Libraries/OI-data/oidata_robust_smooth.pro` | ported (C, legacy) |
| S2 Conditioning | `mircx_gdt` | 50 | `MIRCX/DRS/mircx_gdt.pro` | ported (C, legacy) |
| S3 Models, geometry, math helpers | `mircx_calibmodels` | 117 | `MIRCX/DRS/mircx_calibmodels.pro` | ported (G, legacy) |
| S3 Models, geometry, math helpers | `image_t3data` | 74 | `Libraries/OI-Fitting/image_t3data.pro` | todo |
| S3 Models, geometry, math helpers | `uv_uniform_ellipse` | 62 | `Libraries/OI-Fitting/uv_uniform_ellipse.pro` | ported (G, legacy) |
| S3 Models, geometry, math helpers | `image_vis2data` | 51 | `Libraries/OI-Fitting/image_vis2data.pro` | todo |
| S3 Models, geometry, math helpers | `binary_bw_t3data` | 48 | `Libraries/OI-Fitting/binary_bw_t3data.pro` | todo |
| S3 Models, geometry, math helpers | `angle_diff` | 44 | `Libraries/OI-data/angle_diff.pro` | ported (G, legacy) |
| S3 Models, geometry, math helpers | `uniform_ellipse_t3data` | 42 | `Libraries/OI-Fitting/uniform_ellipse_t3data.pro` | ported (G, legacy) |
| S3 Models, geometry, math helpers | `vlti_hor` | 41 | `MIRCX/DRS/vlti_hor.pro` | todo |
| S3 Models, geometry, math helpers | `uniform_disk` | 41 | `Libraries/OI-Fitting/uniform_disk.pro` | todo |
| S3 Models, geometry, math helpers | `chara_hor` | 38 | `MIRCX/DRS/chara_hor.pro` | ported (D; legacy via `astrolib.py` eq2hor chain) |
| S3 Models, geometry, math helpers | `uniform_ellipse_vis2data` | 37 | `Libraries/OI-Fitting/uniform_ellipse_vis2data.pro` | ported (G, legacy) |
| S3 Models, geometry, math helpers | `binary_bw_vis2data` | 35 | `Libraries/OI-Fitting/binary_bw_vis2data.pro` | todo |
| S3 Models, geometry, math helpers | `binary_bw_cvis` | 32 | `Libraries/OI-Fitting/binary_bw_cvis.pro` | todo |
| S3 Models, geometry, math helpers | `wtd_mean` | 27 | `Libraries/OI-data/wtd_mean.pro` | ported (G, legacy) |
| S3 Models, geometry, math helpers | `rad2mas` | 10 | `Libraries/JDM_Misc/rad2mas.pro` | todo |
| S3 Models, geometry, math helpers | `mod360` | 10 | `Libraries/JDM_Misc/mod360.pro` | ported (G, legacy) |
| S3 Models, geometry, math helpers | `mas2rad` | 10 | `Libraries/JDM_Misc/mas2rad.pro` | ported (G, legacy) |
| S4 Transfer function | `mircx_transferfunction` | 1338 | `MIRCX/DRS/mircx_transferfunction.pro` | ported (G, legacy) |
| S4 Transfer function | `mircx_smartgroups` | 156 | `MIRCX/DRS/mircx_smartgroups.pro` | ported (G, legacy) |
| S4 Transfer function | `caltables_t3_v2` | 147 | `MIRCX/DRS/caltables_t3_v2.pro` | ported (G, legacy) |
| S4 Transfer function | `caltables_vis2_v2` | 129 | `MIRCX/DRS/caltables_vis2_v2.pro` | ported (G, legacy) |
| S4 Transfer function | `mircx_t3_calchunkavg` | 89 | `MIRCX/DRS/mircx_t3_calchunkavg.pro` | ported (G, legacy) |
| S4 Transfer function | `mircx_v2_calchunkavg` | 76 | `MIRCX/DRS/mircx_v2_calchunkavg.pro` | ported (G, legacy) |
| S4 Transfer function | `caltables_t3_v2_fast` | 53 | `MIRCX/DRS/caltables_t3_v2_fast.pro` | ported (G, legacy) |
| S4 Transfer function | `caltables_vis2_v2_fast` | 51 | `MIRCX/DRS/caltables_vis2_v2_fast.pro` | ported (G, legacy) |
| S4 Transfer function | `mircx_calc_syserr` | 37 | `MIRCX/DRS/mircx_calc_syserr.pro` | ported (G, legacy) |
| S4 Transfer function | `mircx_uniq_blocks` | 32 | `MIRCX/DRS/mircx_uniq_blocks.pro` | ported (H-K, legacy) |
| S4 Transfer function | `mirc_uniq_blocks` | 32 | `MIRCX/DRS/mirc_uniq_blocks.pro` | todo |
| S4 Transfer function | `mircxblocksplitter` | 30 | `MIRCX/DRS/mircxblocksplitter.pro` | ported (G, legacy) |
| S5 SPLIT/AVG calibration | `mircx_blockavg` | 125 | `MIRCX/DRS/mircx_blockavg.pro` | ported (H-K, legacy) |
| S5 SPLIT/AVG calibration | `mircx_complex_avg` | 50 | `MIRCX/DRS/mircx_complex_avg.pro` | ported (G, legacy); default path AVG uses `transfer.complex_avg_robust` |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `which` | 281 | `Libraries/XC_Misc/which.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `str_replace` | 113 | `MIRCX/DRS/str_replace.pro` | ported (A) |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `ellipse` | 112 | `Libraries/XC_Misc/ellipse.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `shape_trans` | 106 | `Libraries/XC_Misc/shape_trans.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `coo_conv` | 92 | `Libraries/XC_Misc/coo_conv.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `cast` | 67 | `Libraries/XC_Misc/cast.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `default` | 66 | `Libraries/XC_Misc/default.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `one_of` | 63 | `Libraries/XC_Misc/one_of.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `fpu_fix` | 61 | `Libraries/XC_Misc/fpu_fix.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `streq` | 60 | `Libraries/XC_Misc/streq.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `str_match` | 60 | `Libraries/XC_Misc/str_match.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `shape_cocon` | 60 | `Libraries/XC_Misc/shape_cocon.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `isnum` | 53 | `Libraries/XC_Misc/isnum.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `shape_ver` | 52 | `Libraries/XC_Misc/shape_ver.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `m_abs` | 51 | `Libraries/XC_Misc/m_abs.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `sign` | 50 | `Libraries/JDM_Misc/sign.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `rotation` | 47 | `Libraries/XC_Misc/rotation.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `string_vector` | 44 | `Libraries/JDM_Misc/string_vector.pro` | ported (A) |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `nlines` | 44 | `Libraries/JDM_Misc/nlines.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `type` | 39 | `Libraries/XC_Misc/type.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `constants` | 29 | `Libraries/XC_Misc/constants.pro` | todo |
| S9 Utility (XC_Misc etc.; likely NumPy idiom) | `pvector` | 18 | `Libraries/JDM_Misc/pvector.pro` | todo |
