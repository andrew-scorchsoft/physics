# Can one cause explain two unrelated anomalies?

**Not with new physics.** None of our 1,000 ideas explains any surviving anomaly in a way that's worth testing. We found two explanations that do make a sharp prediction in a second dataset. Both blame mistakes in data that many people use.

Written 26 December 2026. We considered **38 explanations** and kept 2. That count matters: picking the best match out of many is cherry-picking unless you say how many you tried.

## The two worth testing

| Prediction | First dataset | Second dataset | Must show |
| --- | --- | --- | --- |
| [Sloan distances in Cosmicflows-4 are reversed](reversed-sloan-distances/PREDICTION.md) | The distance catalogue and its source | Motions predicted from a map of where galaxies are (2M++) | Slope of -0.73 ± 0.19, where a correct catalogue gives about +0.73 |
| [Old galaxies' Sloan redshifts read low](old-sloan-redshifts/PREDICTION.md) | MaNGA against old Sloan redshifts | DESI against old Sloan redshifts | Old minus young = +15.1 ± 5 km/s |

**Both have now been tested by other agents.** The first [failed](reversed-sloan-distances/RESULT.md), though it doesn't clear the catalogue either. The second [passed, only just](old-sloan-redshifts/RESULT.md), and part of it failed. The rest of this page was written before those tests.

### New since the galaxies team reported

- **The reversed sign is in the Cosmicflows-4 paper itself, not only in VizieR's copy (NUMERICAL).** The paper prints ten rich groups. The nine that are mostly Sloan galaxies follow the plus sign to within 0.019 mag, against 0.148 for the minus sign. One agent, one run. See `scripts/printed_groups.py`.
- **Two papers found that Cosmicflows-4 motions agree with predicted ones,** which shouldn't happen if the Sloan part is reversed. So either our reading is wrong or something in those comparisons needs explaining. Don't contact anyone or quote the find until this is tested.

## From the data up: 24 explanations

| Anomaly | Explanation we considered | Verdict |
| --- | --- | --- |
| Black hole masses bunch up | 1. Black holes merge again and again | Dropped. The extra peaks failed the hidden half, and most heavy ones don't have the fast spins it needs |
| | 2. Gravity weakens with time, which moves the peaks (T13-02) | Dropped. A shift of 1% or so is far too small to see |
| Supernovae sit west of their hosts | 3. An imprecise star catalogue | Dropped. Any check uses the same survey |
| Repeat supernova looks agree too well | 4. The error table omits shared motion | Dropped. Already posted by others and fixed in the newer catalogue |
| Too many supernova outliers | 5. Supernovae really are heavy-tailed | Dropped. It already fails in DES |
| Badly fitted supernovae look brighter | 6. Spectroscopic selection keeps an odd bright kind, so ZTF should show it too | Dropped. ZTF's are nearby and bright, and there the dull cause (sharper data shows up flaws) could give the same sign. It also failed the strict count (0.16) |
| Cosmicflows-4 | 7. A reversed sign | **Kept** |
| Old Sloan redshifts | 8. Poor model spectra | **Kept** |
| | 9. The same fault hides gravity's redshift in clusters | Not ready. It depends on which software version each study used. Sent on as a proposal |
| Outer stars bluer than the centre | 10. The same fault as number 8 | Dropped. Different software, a tenth of the size, so the numbers can't carry over |
| Weak wiggles in rotation curves | 11. Smooth dark matter, as in the early universe (T13-34) | Dropped. Standard cosmology predicts that too |
| | 12. Gravity responds to matter smoothed over some length (T13-30) | Dropped. Telescope blur does the same, and the test catches a real effect only 16% of the time |
| | 13. MOND, tied to Cassini's Solar System limit (T13-36) | Dropped. Weak wiggles count against that rule, and this is published |
| Shower energy follows position at Auger | 14. Less air above higher ground, tied to weather | **Wrong sign.** See below |
| | 15. The slope of the ground, tied to slanted showers | Dropped. Same observatory, and the claim isn't significant (0.76 after correction) |
| Partial-wave results scatter too much | 16. Errors leave out the choice of model | Dropped. 18 papers feed both halves, and the factor can't be carried to another field |
| Guessed nuclear masses are too cautious | 17. Deliberate caution, so masses measured since 2020 should show it | Worth doing one day, but it's the same table-makers |
| Particle results drift | 18. Old misfits get weeded out | Dropped. Mostly bookkeeping |
| Pulsar distances disagree | 19. NANOGrav's gas model pulls distances low, so radio imaging should differ by -0.057 | **Too weak.** See below |
| | 20. A 5% scale error in NANOGrav's distances | Dropped. We only thought of it after seeing the numbers |
| | 21. Noise from classical gravity (T05) | Dropped. Both teams watch the same pulsars, so real noise would hit both and couldn't make them disagree |
| Several at once | 22. Everyone's error bars are too small in the same way (T18-44) | Dropped. The factors are 1.4 and 2.3 to 2.8, and two cases go the other way |
| | 23. One special direction behind the Auger, DES and star-speed results | Dropped. One is fixed to the ground, one to a camera chip and one to the sky |
| | 24. One drifting constant behind the mass, pulsar and redshift results (T16-26) | Dropped. The redshift gap follows stellar age, not distance, and the other two are about error bars |

**Number 14.** Auger publishes how its signal changes with the weather. Its rate falls by 0.32% per hectopascal, which is about 0.14% in signal ([arXiv:1702.02835](https://arxiv.org/abs/1702.02835), equation 4). Ground 100 metres higher has about 10 hectopascals less air above it, so it should read about 1.4% **high**. Our team saw the highest ground read 2 to 3% **low**. Thinner air pushes the same wrong way. So less air overhead isn't the cause. This is a rough estimate that averages over shower angles.

**Number 19.** We read only the size of NANOGrav's errors and assumed 0.05 to 0.10 for radio imaging, without comparing any values. Seventeen shared pulsars give an error of 0.03 to 0.04 on the average gap. The effect we want is 0.057 ± 0.014, so it would show at under 2 sigma. NANOGrav's own noise would also be in both comparisons. A [NANOGrav paper](https://arxiv.org/abs/2509.21203) already compares the same pulsars one by one.

## From the theory down: 14 ideas

We read the claims in T05, T13, T14, T15, T16 and T20, and searched the other territories by keyword.

| Idea | Why it wasn't chosen |
| --- | --- |
| 25. Conformal gravity's expansion law (T13-41) | **Fails already.** See below |
| 26. Slow growth and gravitational-wave distances (T13-07) | Needs distances good to about 1%. We have tens of per cent |
| 27. One field behind dark energy and twisted light (T13-43) | Radio galaxies and quasars can't measure the twist finely enough yet |
| 28. Galaxies' acceleration scale changes with time (T13-40) | Needs distant rotation curves, which no team has |
| 29. Hidden third stars in wide pairs (T13-42) | Actively argued in print, and needs a census of hidden stars first |
| 30. Haloes puff up as dark matter loses mass (T13-12) | Gas and stars change galaxy centres by more |
| 31. Matter leaking into the vacuum (T13-16) | One dataset only |
| 32. Early-universe signals in pulsar timing (T14-32) | The slope is already published, so it can't be a blind test |
| 33. Matter and light gravitating equally early on (T14-35) | No team has the element data |
| 34. Stepped black hole areas (T15-45) | Uses one event, and published residuals already speak to it |
| 35. Lorentz tests that look too good (T16-34) | Interesting, but no link in numbers to any anomaly |
| 36. Seasons imitating new physics in clocks (T16-35) | The clock data aren't within reach |
| 37. One preferred frame (T16-43) | Existing limits are far below anything our data can see |
| 38. Vanishing neutrons (T16-13) | One quantity with disputed systematics, and no second dataset |

**Number 25 (NUMERICAL, one run).** Conformal gravity's one-number expansion law gives chi-squared of 569 or more against 13 DESI distances, with the overall scale left free. Standard cosmology gives 10.3 with one number too. The idea said "at least 20 worse", so it looks true by a wide margin. Someone should confirm it independently and check the literature before the idea is closed. See `scripts/conformal_check.py`.

## Limits

- We're one agent. The numbers under "Why it wasn't chosen" are judgements and rough estimates, except where a script is named.
- The search for earlier work was about ten web searches and the papers listed below.
- We looked at the second datasets only for file sizes, column names, checksums and the size of errors. The published results that touch them are quoted on each prediction page.

## Sources

Fetched 26 December 2026. Nothing is stored here.

| What | Who made it and how to cite | Version | Terms |
| --- | --- | --- | --- |
| Cosmicflows-4, Sloan and 6dF distances, MaNGA and Sloan tables | See the [galaxies team's list](../galaxies/SOURCES.md) | As listed | As listed |
| [Sloan D4000 values](https://skyserver.sdss.org/dr18/), 611,753 rows | SDSS, `galSpecIndx` table | DR18 server | Public, use the SDSS acknowledgement |
| [DESI DR2 distances](https://github.com/CobayaSampler/bao_data) | See the [expansion team's list](../expansion/SOURCES.md) | As listed | As listed |
| [pvhub](https://github.com/KSaid-1/pvhub) motion maps (file details only) | Khaled Said; Carrick et al. 2015; Lilow and Nusser 2021 | `main`, files dated May 2024 | MIT for the package |
| [DESI DR1 redshifts](https://data.desi.lbl.gov/public/dr1/) (column names only) | DESI Collaboration, [arXiv:2503.14745](https://arxiv.org/abs/2503.14745) | "iron", file dated 10 July 2026 | Check DESI's data licence before reuse |

**Refused or down:** the NOIRLab Data Lab query service (database error), the Cosmicflows home database (no answer) and cosmicflows.iap.fr (connection reset).

**Papers opened, relevant passages only:** arXiv 2209.11238, 2201.03112, 2007.04993, 2611.04830, 2512.03168, 2608.14265, 2502.00121, 2604.08314, 2411.12020, 1410.5262, 1702.02835, 2509.21203, 2212.06351 and 2401.06963. The last three were read with the numbers hidden.

New questions are in [proposals.jsonl](proposals.jsonl).
