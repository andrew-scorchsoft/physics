# Sources

All fetched on 26 December 2026. Nothing downloaded is kept in this repo. Scripts read it from a folder named in `HES_DATA`.

| Data | Where | Version | Made by | How to cite | Terms |
|---|---|---|---|---|---|
| Cosmic rays: event summaries, exposure, scalers | [Auger Open Data](https://opendata.auger.org/data.php), files from [Zenodo 10488964](https://zenodo.org/records/10488964) (`summary.zip`, `auxiliary.zip`, `scalers.zip`) | Release 3, 20 March 2024 | Pierre Auger Collaboration | doi:10.5281/zenodo.4487612 | CC BY-SA 4.0. Auger asks us to say it doesn't endorse work done with these data |
| Fast radio bursts | [CHIME/FRB Catalog 2](https://chime-frb.ca/catalogs/catalog2), `chimefrbcat2.csv` | 20251231 | CHIME/FRB Collaboration | [arXiv:2601.09399](https://arxiv.org/abs/2601.09399), doi:10.11570/25.0066 | We found no licence on the catalogue page. Citation given |
| Gamma-ray sources | [Fermi LAT 14-year catalogue](https://fermi.gsfc.nasa.gov/ssc/data/access/lat/14yr_catalog/), `gll_psc_v35.fit` | 4FGL-DR4, v35 | Fermi-LAT Collaboration | Abdollahi et al. 2020, ApJS 247, 33; Ballet et al. 2023, arXiv:2307.12546 | Public NASA data, acknowledgement asked |
| Gamma-ray bursts and flashes | [HEASARC](https://heasarc.gsfc.nasa.gov/) tables `fermigbrst` and `fermigtrig` | Updated 24 December 2026 | Fermi GBM team | von Kienlin et al. 2020, ApJ 893, 46 | Public NASA archive, HEASARC acknowledgement asked |
| Older gamma-ray bursts | HEASARC table `batsegrb` | As served | BATSE team | HEASARC table page | As above |
| Neutrino track events, 2008 to 2018 | HEASARC table `icecubepsc`, through its TAP service in declination slices (each query is cut at 100,000 rows) | July 2021 | IceCube Collaboration | [arXiv:2101.09836](https://arxiv.org/abs/2101.09836), doi:10.21234/sxvs-mt83 | Public, citation asked |

**Downloaded but not tested:** the Swift table `swiftgrb`, the HEASARC table `grbcat`, Auger's 750 m array and very slanted showers, and the [GCN page of IceCube alerts](https://gcn.gsfc.nasa.gov/amon_icecube_gold_bronze_events.html). These are fresh ground for the next search. If you use the alerts page, its April to June 2019 rows are a test stream, not real alerts.

**Refused:** Harvard Dataverse (HTTP 403), which holds IceCube's newer 2008 to 2022 track release and its IceCat-1 alert catalogue.

This research has made use of data and/or software provided by the High Energy Astrophysics Science Archive Research Center (HEASARC).

## Papers opened

- Auger's spectrum paper, [arXiv:2008.06486](https://arxiv.org/abs/2008.06486): gives the array's tilt as 0.2 degrees, downhill at -30 degrees from east.
- Auger's reconstruction paper, [arXiv:2007.09035](https://arxiv.org/abs/2007.09035): "Station elevations range between 1300 and 1600 m above sea level". We searched its text for altitude, tilt and core position and found no altitude correction to the energy. That is a keyword search, not a close reading.
- Abstracts only: [arXiv:1503.05245](https://arxiv.org/abs/1503.05245) (the 187.5 claim) and [arXiv:1302.5141](https://arxiv.org/abs/1302.5141) (Moon contamination in Fermi light curves).
