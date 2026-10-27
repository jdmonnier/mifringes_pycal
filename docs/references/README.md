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
