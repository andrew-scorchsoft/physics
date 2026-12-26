# Where the data came from

All fetched on 26 December 2026. Everything is licensed CC BY 4.0. Downloads are kept outside the repo.

Everything here was made by the LIGO Scientific, Virgo and KAGRA Collaborations (LVK), who run the detectors.

| What | Version | Where | How we used it |
| --- | --- | --- | --- |
| Event catalogue | GWTC, cumulative to GWTC-6.0 (492 events) | https://gwosc.org/eventapi/json/GWTC/ | Dates, loudness, false alarm rates and headline values |
| Posterior samples, O1 to O3a | GWTC-2.1, v2 | https://zenodo.org/records/6513631 | Masses, spins, sky positions and so on |
| Posterior samples, O3b | GWTC-3, v3 | https://zenodo.org/records/22685054 | Same |
| Posterior samples, O4a | GWTC-4.1 | https://zenodo.org/records/20275769 | Same |
| Posterior samples, O4b | GWTC-5.0 | https://zenodo.org/records/20348005 and https://zenodo.org/records/20348006 | Same |
| Posterior samples, O4c | GWTC-6.0 | https://zenodo.org/records/24406113 | Same, plus the summary table used to check our reading |
| Simulated signals put through the real searches | GWTC-6.0 cumulative | https://zenodo.org/records/22286569 | What the detectors can and can't see |

"Posterior samples" are lists of possible values for each event. They show how uncertain each measurement is.

We didn't download whole files, which run to about 150 GB. We read about 1,200 samples per event and 1.0 million of the 2.58 million simulated signals, using partial downloads. Samples come from the waveform model IMRPhenomXPHM, the only one available for every event.

**A trap for anyone repeating this.** In the O4 files the samples are stored in order of how well they fit. Reading a block from the start gives biased values. Our first download had this fault. We caught it before running any test and took samples spread evenly through each file instead.

## How to cite

- The catalogue papers: GWTC-2.1 (arXiv:2108.01045), GWTC-3 (arXiv:2111.03606), GWTC-4.0, GWTC-5.0 and GWTC-6.0 (LIGO-P2600202).
- The simulated signals: Essick and others (2025), arXiv:2508.10638.
- The data portal: "Open Data from LIGO, Virgo, and KAGRA through the End of the Fourth Observing Run", arXiv:2612.24172.

This research has made use of data or software obtained from the Gravitational Wave Open Science Center (gwosc.org), a service of the LIGO Scientific Collaboration, the Virgo Collaboration and KAGRA. Its full acknowledgement, listing funders, is at https://gwosc.org/acknowledgement/.

No server refused us. Zenodo limits requests to 133 a minute.
