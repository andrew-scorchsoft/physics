# Sources

All fetched on 26 December 2026. We hold none of the original files here, only our own results. SPLIT.csv lists supernova names. "No licence found" means we looked and didn't see one.

| Data | Who made it | Where from | Version | Cite | Terms |
| --- | --- | --- | --- | --- | --- |
| Pantheon+ supernovae: distances, stat+sys and stat-only error tables | Brout, Scolnic and co-workers | [PantheonPlusSH0ES/DataRelease](https://github.com/PantheonPlusSH0ES/DataRelease), folder `Pantheon+_Data/4_DISTANCES_AND_COVAR` | `main` branch. SHA-256 of the distances starts 1cb0fc37 and of the stat+sys table abf806d9. Both match the commit 82af1443 already used in this repo | Brout et al. 2022, arXiv:2202.04077; Scolnic et al. 2022, arXiv:2112.03863 | No licence found |
| DES 5-year supernovae, "Dovekie" reanalysis: distances, error table, light curves | Dark Energy Survey | [des-science/DES-SN5YR](https://github.com/des-science/DES-SN5YR), whole-repository archive | `main` branch. SHA-256 of the archive starts d93fffb4 | Popovic et al. 2026, arXiv:2511.07517; Vincenzi et al. 2024, arXiv:2401.02945; Sánchez et al. 2024, arXiv:2406.05046 | Earlier version on [Zenodo](https://doi.org/10.5281/zenodo.12720778) is CC BY 4.0. No licence file found in the current repository |
| DESI galaxy distances, first and second releases | DESI Collaboration, packaged by the Cobaya team | [CobayaSampler/bao_data](https://github.com/CobayaSampler/bao_data) | `master` branch | DESI 2024 VI, arXiv:2404.03002; DESI DR2 Results II, arXiv:2503.14738 | CC BY 4.0 for the DESI measurements. No licence file found in the package |
| Cosmic chronometers (galaxy ages) | Moresco and co-workers | [mmoresco/CCcovariance](https://gitlab.com/mmoresco/CCcovariance) | commit 88141333 | Moresco et al. 2012, 2015, 2016 and 2020 | No licence found |
| Six lensed quasars: lens redshifts and expansion rates | H0LiCOW | Typed from Table 1 and the figures of [Wong et al.](https://arxiv.org/abs/1907.04869). Uneven errors averaged | arXiv version | Wong et al. 2020, arXiv:1907.04869 | Published numbers, quoted |
| Pan-STARRS positions for 175 host galaxies | Pan-STARRS1, hosted by MAST | [MAST catalogue service](https://catalogs.mast.stsci.edu/) | DR2 mean objects | Chambers et al. 2016, arXiv:1612.05560; Flewelling et al. 2020, arXiv:1612.05243 | MAST terms. Check before reuse |
| Union3 (downloaded, not used) | Rubin and co-workers | [rubind/union3_release](https://github.com/rubind/union3_release) | `main` branch | Rubin et al., arXiv:2311.12098 | Licence file included |

## File names the scripts expect

| File in `EXPANSION_DATA` | What it is |
| --- | --- |
| `pp.dat`, `pp.cov`, `pp_stat.cov` | `Pantheon+SH0ES.dat`, `Pantheon+SH0ES_STAT+SYS.cov`, `Pantheon+SH0ES_STATONLY.cov` |
| `des/` | DES archive, unpacked without its top folder. Needs `0_DATA/DES-SN5YR_DES` and `4_DISTANCES_COVMAT` |
| `dr1_desi_gaussian_bao_ALL_GCcomb_mean.txt` and `_cov.txt` | `desi_2024_gaussian_bao_ALL_GCcomb_*` |
| `dr2_desi_gaussian_bao_ALL_GCcomb_mean.txt` and `_cov.txt` | `desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_*` |
| `cc.dat`, `cc_comp.dat` | `HzTable_MM_BC03.dat`, `data_MM20.dat` |

## Refused or down

- CDS XMatch reset the connection, so we used MAST for the Pan-STARRS check.
- GitHub's programming interface was closed to us. Plain downloads worked.

## Papers opened

Brout 2022, Scolnic 2022, Popovic 2026, Efstathiou 2024, Vincenzi 2025, Keeley 2022, Dainotti 2023, Lane 2023, Sah 2024, Sánchez 2024, Kessler 2015, Wong 2020 and Camilleri 2026 (Unite). We searched each for the relevant passages and didn't read them all in full. For Wentao Li's skydex page we relied on an automated summary.
