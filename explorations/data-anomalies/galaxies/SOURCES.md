# Sources

All fetched on 26 December 2026. `scripts/fetch.sh` holds the exact queries. Sums are the first 16 characters of SHA-256. Terms are as shown by the host where stated; check them before reusing.

| Data | Where | Made by, and how to cite | Terms | Files and sums |
|---|---|---|---|---|
| SPARC rotation curves, 175 galaxies | [Zenodo 16284118](https://doi.org/10.5281/zenodo.16284118), a 2025 copy of the 2016 release (the home site refuses us) | Lelli, McGaugh & Schombert 2016, AJ 152, 157 | CC BY 4.0 | SPARC_Lelli2016c.mrt 5aa0501f6b0d881f; MassModels_Lelli2016c.mrt 9108994b12cc401b |
| SPARC sky positions | VizieR J/AJ/152/157 | Same paper; positions added by CDS | VizieR: free for research, cite the paper | sparc_pos.tsv 4a4dcb902ea3afdc |
| SDSS main galaxy sample, 627,564 galaxies | [SkyServer SQL, DR18](https://skyserver.sdss.org/dr18/) | SDSS Collaboration; Strauss et al. 2002 (sample), Almeida et al. 2023 (DR18) | Public; use the SDSS acknowledgement | g1 c9a535936461372e; g2 8cfad04707737f9e; g3 2d83cdfe9815c0a1; g4 85b022659f4c8752 |
| MaNGA galaxy tables (DAPall, DRPall, Pipe3D) and HI-MaNGA | Same service, DR17 tables | Bundy et al. 2015; Westfall et al. 2019; Sanchez et al. 2022; Stark et al. 2021 | Same | manga.csv e681e82dddfe055d; p3d.csv 5c11aa8f3c2e9453; hi.csv ff69efdcbf143ea9 |
| Wide star pairs, Gaia EDR3, 1,817,594 pairs | [Zenodo 4435257](https://doi.org/10.5281/zenodo.4435257), streamed; we kept 194,058 pairs | El-Badry, Rix & Heintz 2021, MNRAS 506, 2269; ESA/Gaia/DPAC | CC BY 4.0 | wb.npy (our cut) f43a8dabddca7172 |
| ALFALFA hydrogen survey | VizieR J/ApJ/861/49, corrected 2019 version | Haynes et al. 2018, ApJ 861, 49 | VizieR | alfalfa.tsv 8bfc4b5e9309bcf7 |
| Cosmicflows-4 distances, galaxies and groups | VizieR J/ApJ/944/94 | Tully et al. 2023, ApJ 944, 94 | VizieR | cf4.tsv e466cec5ede2cfbe; cf4g.tsv 54c55ac8b2d7c77d |
| SDSS peculiar velocity catalogue | [Zenodo 6824749](https://doi.org/10.5281/zenodo.6824749) | Howlett et al. 2022, MNRAS 515, 953 | CC BY 4.0 | SDSS_PV_public.dat a48cfd9a9a3c27ff |
| 6dF peculiar velocities | VizieR J/MNRAS/445/2677 | Springob et al. 2014, MNRAS 445, 2677 | VizieR | sixdf.tsv 34bb483508349ac3 |
| SLACS strong lenses | VizieR J/ApJ/705/1099 | Auger et al. 2009, ApJ 705, 1099 | VizieR | slacs.tsv 90992b0f77d0b9c7 |

VizieR tables came through the Harvard mirror, vizier.cfa.harvard.edu, because our requests to the Strasbourg site returned "not found".

## Asked for and not used

- The Cosmicflows home database (edd.ifa.hawaii.edu) didn't answer, so we couldn't check the original table.
- The Heidelberg Gaia mirror, TAPVizieR and the GAVO data centre didn't return a clean reply when first tried. ESA's archive answered, but the star-pair catalogue already had what we needed.
- KiDS lensing data (Brouwer et al. 2021) is reachable. We left it out to limit the number of tests.
- Star streams weren't searched.

## Papers opened

- Maddox et al. 2013, arXiv:1305.6154, sections 3.2 to 3.4 and conclusions
- Sadeh, Feng & Lahav 2015, arXiv:1410.5262, passages on systematic tests
- Zhu et al. 2019, arXiv:1901.05616, conclusions
- Howlett et al. 2022, arXiv:2201.03112, sections 2.2, 2.3 and 5.3
- Tully et al. 2023, arXiv:2209.11238, sections 4.2 and 4.3
- Nusser & Tully 2026, arXiv:2608.14265, abstract, plus a word search of the rest
- Ko et al. 2025, arXiv:2508.03569, abstract, plus a word search of the rest

We read the parts listed, not every page. Our literature search was short, so "not found" is weak evidence that something is new.
