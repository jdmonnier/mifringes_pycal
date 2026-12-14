# References

Papers used by the code are cited here by DOI; the PDFs themselves are not distributed
(publisher copyright) and are git-ignored in this directory.

- Colavita, M. M., Swain, M. R., Akeson, R. L., Koresko, C. D., & Hill, R. J. 2004,
  PASP, 116, 876, "Effects of Atmospheric Water Vapor on Infrared Interferometry",
  DOI 10.1086/424472. Table 1 (refractivity of dry air and water vapour, 1.16–13.5 µm)
  and eqs. (3)–(4) are implemented in `src/mircx_pycal/airindex.py`.
- Ciddor, P. E. 1996, Appl. Opt., 35, 1566, "Refractive index of air: new equations for
  the visible and near infrared", DOI 10.1364/AO.35.001566. Dry-air cross-check in
  `airindex.ciddor_dry`.

- Mathar, R. J. 2007, J. Opt. A: Pure Appl. Opt., 9, 470, "Refractive index of humid air
  in the infrared: model fits", DOI 10.1088/1464-4258/9/5/008, arXiv:physics/0610256 (use
  v2: corrected exponents in Table I). Not used by the code. Compared with Colavita in
  `mathar2007_vs_colavita.py` (its K-band water-vapour curvature is 1.8x Colavita's; see
  `docs/decisions.md`).
- For a possible line-by-line water-vapour refractivity of our own (to fill the
  1.75-2.00 um gap in Colavita's table): the HITRAN database, hitran.org; both papers
  above are HITRAN line sums (Mathar: HITRAN 2004, Rothman et al. 2005, JQSRT, 96, 139).
  *(planned, not started)*

## Instrument references (`instruments/`, PDFs git-ignored; re-download from the links)

- Anugu, N., Le Bouquin, J.-B., Monnier, J. D., et al. 2020, AJ, 160, 158, "MIRC-X: a
  highly-sensitive six telescope interferometric imager at the CHARA Array", arXiv:2007.12320.
  Beam train, LiNbO3 birefringence plates, PM fibres, STS (six telescope simulator, §3.11).
- Setterholm, B. R., Monnier, J. D., et al. 2023, JATIS, 9, 025006, "MYSTIC: a high angular
  resolution K-band imager at CHARA", DOI 10.1117/1.JATIS.9.2.025006 (open access via
  par.nsf.gov/servlets/purl/10430480). Dichroics (8 mm Infrasil at 45 deg), PM1950 silica
  fibres length-matched to 23 um typical / 73 um max (AIO), prisms, STST.
- Monnier, J. D., Le Bouquin, J.-B., Anugu, N., et al. 2018, SPIE 10701, "MYSTIC: Michigan
  Young STar Imager at CHARA", arXiv:1807.11569 (design paper).
- Setterholm, B. R. 2023, PhD dissertation (U. Michigan), MYSTIC chapters; local copy only.
- Ibrahim, N., Gutierrez, M., Monnier, J. D., et al. 2024, SPIE, "Recent and Upcoming
  Upgrades for MIRC-X and MYSTIC on the CHARA Array", arXiv:2408.04038.

- Memo (Claude with JDM, 2026-10-27): `memo_K_water_vapour_seeing.md`, water-vapour seeing as the
  MYSTIC K differential-phase floor (structure function with baseline length; Colavita 2004 PTI
  comparison). Master copy in ~/AI/PRIME/docs/.
