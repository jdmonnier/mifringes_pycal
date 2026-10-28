# Memo: Water-vapour seeing is the floor of MYSTIC K-band differential phases

Claude (Fable 5.1) with John D. Monnier, 2026-10-27. Working notes from the pycal VISPHI calibration thread.
Figure: `../figures/wet_seeing.png`. Scripts: `../scripts/wet_seeing_figure.py`, `k_correlates.py`;
inputs `../data/cache/oct04.pkl`, `compare_nights.pkl` (pycal side), `oct21_pol1.pkl`, `oct21_pol2.pkl`.

## 1. Summary

After the pycal dispersion law (lab air at P, T with one humidity, a fixed path and two fibre terms per
telescope, the outdoor column, a piston and group delay per record), MYSTIC K-band differential phases
keep a residual curvature that is *per telescope*, wanders on 5-30 min timescales, and amounts to
2.5 m of air-equivalent path, 3 deg at the K band edge per record. MIRC-X H-band phases taken at the
same time show no such term. We show that this residual is differential atmospheric water vapour over
the array ("wet seeing"): the slow part of its difference between two telescopes grows with their
physical separation as a Kolmogorov structure function on three nights a year apart, it is identical in
the two Wollaston polarisations, and it is absent in H, which is 11 times less sensitive to vapour in
these units. It cancels in closure phases, cannot be removed by calibrators, and sets the K-band
differential-phase floor per record unless self-calibrated on the target.

## 2. Data

MYSTIC K_PRISM100 (21 channels) and MIRC-X H_GRISM190 (34 channels) on ups And, 2023Oct04, 9 h,
592/620 files; MYSTIC K_PRISM49 (10 channels), ups And, 2022Oct21, Wollaston, each polarisation
reduced separately, 596/603 files; MYSTIC K_PRISM49, 2022Aug21, five calibrators, 53 files. Reduced
OIFITS under `/Volumes/MYSTICRAID6/DATA/MIRCX_MYSTIC_REDUCED/`, sky files `*_oifits.fits` only.
ups And is a symmetric star (UD 1.1 mas), so its differential phase is zero: every residual is
instrument or atmosphere.

## 3. Method

1. Fit the pycal dispersion law to all records of the night (calibrators and ups And), 16-18
   global parameters; take the residual phase per record and channel.
2. Per record, convert the residual curvature (x^2 coefficient of a cubic in wavenumber) to metres
   of lab air using the dry-air curvature per metre; per file, decompose the 15 baseline values into 6
   telescope terms by least squares (zero mean over telescopes).
3. Remove hour-scale trends with a +-30 min running mean (this removes the star's uv-plane
   evolution, slow lab drifts and the per-visit offsets); call the rest the "fast" wander.
4. For every pair of telescopes, the rms of the difference of their fast terms, minus the white
   part estimated from the file-to-file difference (per-file noise), against their separation from
   the OI_ARRAY station coordinates. Same per time lag for the temporal structure.

## 4. Results

| data set | slow difference at 34 m | at 331 m | power-law index | log-log correlation |
|---|---|---|---|---|
| 2023Oct04 MYSTIC K | 0.58 m | 4.79 m | +0.87 | 0.98 |
| 2022Aug21 MYSTIC K | 0.85 m | 2.99 m | +0.54 | 0.88 |
| 2022Oct21 MYSTIC K pol1 | 0.67 m | 3.03 m | +0.69 | 0.98 |
| 2022Oct21 MYSTIC K pol2 | 0.89 m | 3.19 m | +0.62 | 0.98 |
| 2023Oct04 MIRC-X H | ~0 | ~0 | -0.16 | none |
| 2022Oct21 MIRC-X H, either pol | 0.3-0.4 m | 0.65 m | +0.1 | 0.2-0.4 |

Kolmogorov turbulence gives an index of 5/6 = 0.83 below the outer scale. Telescopes 34-66 m apart
wander together (correlation 0.9 between S1 and S2 and between E1 and E2); the distant pairs do not.
The temporal structure function of a 300 m pair rises from 1.4 m at 30 s to 5-6 m and saturates
after 10-20 min; the 34 m pair stays at the 1 m noise floor. The fast scatter of individual
baselines scales with 1/VISAMP (r 0.83) and is measurement noise; the per-telescope wander does not
correlate (|r| <= 0.33 after detrending) with OI_FLUX level or slope, header seeing or r0, group
delay, visibility, pipeline coherence time, or lab/dewar temperatures, and there is no cross-talk
signature between fringe-frequency neighbours (median |r| 0.06 vs 0.13 for non-neighbours).

Converted with the K-band vapour spectral shape, the 300 m differential column is 25-40 g/m^2 rms
(0.03-0.04 mm of precipitable water), i.e. 1.4-2.3 um of differential wet path at the K-band vapour
refractivity (5.7e-8 per g/m^3). Colavita et al. (2004, PASP 116, 876) measured 0.9 um rms of
water-vapour seeing in 15-min intervals on the 110 m PTI baseline (K band, from the scatter of group
delay minus phase delay); scaled to 300 m with the 5/6 law that is 2.1 um. Same phenomenon, same size.

Self-calibration test on 2023Oct04 K: fitting one vapour column per telescope per record (5
parameters per file, Colavita vapour spectral shape) removes 31% of the residual variance
(2.30 -> 1.92 deg); the dry-air shape 22%; free x^2 and x^3 per telescope 47% (2.30 -> 1.68 deg).

## 4b. Prior measurements (nulling papers)

- Colavita et al. 2004 (PASP 116, 876): PTI K band, one 110 m baseline; 0.4 um rms residual of group
  minus phase delay in 15-min intervals, ~0.9 um attributed to water-vapour seeing; comparison with the
  Mauna Kea radio seeing monitor (15-min intervals). No spatial structure function (one baseline).
- Koresko et al. 2003 (SPIE 4838, 625) "Longitudinal dispersion control for the Keck Interferometer
  Nuller" and Koresko et al. 2006 (SPIE 6268) "Water vapor measurement and compensation in the near-
  and mid-infrared with the Keck Interferometer Nuller": the KIN measured the differential water-vapour
  column from the K-band fringe tracker (phase vs group delay) and used it to correct the N-band
  phase; residual 0.32 um rms at N when tracking at K in median Mauna Kea conditions on the 82 m
  baseline, "a factor 2.3 smaller than theoretical predictions" (as quoted by Defrere et al. 2016).
  Timescales "a few seconds to a few minutes".
- Defrere et al. 2016 (SPIE, arXiv:1607.08749; `papers/Defrere2016_LBTI_water_vapor_seeing.pdf`):
  LBTI PHASECam measures H- and K-band phases simultaneously at 1 kHz; the "water term"
  phi_pseudo-K - phi_K (the H-K phase difference) gives the differential vapour column above the two
  apertures and predicts the N-band null variations (their Fig. 4). This is exactly what JDM saw in
  real time at CHARA: tracking at H while the K group delay drifts away.
All of these are single-baseline (82-110 m) or 14.4 m (LBTI). The CHARA measurement adds the
spatial structure function over 34-331 m with six telescopes, the H control at the same time, the
polarisation check, and three nights a year apart.

## 5. Why H sees nothing, and why the earlier "not vapour" conclusion was wrong

In metres of air-equivalent, a vapour column disperses 11 times less in H than in K (vapour share of
the air curvature: 1% in H at 1 g/m^3, 9% in K). The 2.5 m K wander is 0.23 m in H, below H's
per-file noise of 1.2 m. An earlier test in this thread used the weak H-K file-by-file correlation
(0.1-0.3) to argue against a shared atmospheric origin; with H's noise, full sharing predicts exactly
0.2-0.4. The structure function is the test that discriminates, and it is unambiguous.

## 6. Why it is slow

The temporal structure saturates after 10-20 min on 300 m pairs. Wind at a few m/s crosses 300 m in a
minute, so the moisture field has an outer scale of kilometres: large moist and dry parcels drifting
over the array, not frozen small-scale turbulence. This is how humidity is known to behave (and why
radio seeing monitors quote 15-min intervals).

## 7. Consequences

- Closure phases are immune (telescope-based term). The K closure-phase drifts have other causes
  (see HANDOFF.md).
- No calibrator cadence removes it from differential phases (it decorrelates in 5-10 min). It is the
  K floor per record, a few degrees at the band edge, averaging down over an hour.
- It can be self-calibrated on the target because it is telescope-based: one vapour column per
  telescope per record, at the cost of the telescope-based projection of the object's own chromatic
  phase (5 of 15 baseline degrees of freedom per shape). Acceptable for smooth objects, not for
  binaries without a model. Proposed as an explicit pycal option, off by default.
- A dedicated water-vapour monitor (radiometer, or the K-band group-minus-phase delay per
  telescope from the fringe tracker, as done for the Keck Nuller) would make the correction
  independent of the science data.

## 8. Caveats

The "distance from the lab" panel of the figure uses distances from S1 (STAXYZ origin), not from the
lab, so it is not the beam-path test it was meant to be; the argument against a beam-path origin
rests on the E1-W1 (both long pipes, 314 m apart, large difference) vs E2-W2 (both short pipes, 156 m,
smaller) vs S1-S2 (both long pipes, 34 m, small) ordering, and on the pipes being vacuum. Station
coordinates are the OI_ARRAY STAXYZ (S1 at the origin). Air-equivalent metres use the dry-air
curvature at 820 mbar, 290 K.
