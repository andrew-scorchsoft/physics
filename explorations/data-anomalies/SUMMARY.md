# What the anomaly search found

**No new physics.** Six teams ran at least 362 tests on public data and locked 31 claims. Of those, 18 passed on hidden data. A separate AI referee reran them and recomputed the main ones. Everything that held up looks like a fault in the data, an error bar problem or something already known. No human specialist has checked this.

## Verdicts

| Pattern | Verdict | Why |
| --- | --- | --- |
| Sloan distances in Cosmicflows-4 look reversed | **Worth a closer look** (likely data fault) | Two surveys that agree with each other are entered with opposite signs. The follow-up test on galaxy motions failed and can't settle it. [DESI's newer distances](matches/reversed-sloan-distances/DESI.md) seemed to agree with the list, but [a separate check](matches/reversed-sloan-distances/CHECK.md) confirmed the fault in the published copies. DESI probably used a corrected one. We've asked an author |
| Older Sloan redshifts read low for old galaxies | **Worth a closer look** (data fault) | DESI agrees, by about 10 km/s. The cause isn't shown, and part of the prediction failed |
| DES supernovae sit west of their hosts | Boring | The released positions are off on some camera chips |
| Repeat supernova measurements agree too well | Known | The error table leaves out shared motion |
| Too many supernova outliers | Known | Already published. Not seen in DES |
| Badly fitted supernovae look brighter | Nothing there yet | Doesn't survive correction |
| Weak wiggles in rotation curves | Known | Already published. Our test is weak |
| Outer stars bluer than the centre in MaNGA | Known | Software effect |
| Hydrogen-rich neighbours share line width | Nothing there yet | Doesn't survive correction |
| Star speeds lean to one side of the sky | Boring | Probably small colour errors |
| Black hole masses repeat at a ratio of 1.84 | Known | Two or three ordinary bumps do as well |
| Auger energies depend on where showers land | Nothing there | Not significant. The evidence that altitude causes it is weaker than we said |
| Partial-wave results scatter too much | Known | Errors leave out the choice of model |
| Guessed nuclear masses beat their errors | Boring | The typical miss is small, but a few big ones make up for it |
| Particle results drift from earlier ones | Boring | Mostly how old results get weeded out |
| Pulsar distances disagree between teams | Known in kind | Error bars slightly too small. Odds weaker than first stated |

## Did one cause explain two unrelated things?

No. We tried 38 explanations and tested two. The Cosmicflows-4 one failed. The Sloan redshift one passed, but the same suspect redshifts are in both comparisons, so it isn't independent.

## What to do next

1. Get the original Cosmicflows-4 table and check the sign. Don't publicise it before then.
2. Refit some old Sloan spectra with different template spectra.
3. **Confirmed by PDG on 30 December 2026 ([M01](../../OUTBOX.md#m01)).** Andrew reported the S042R16 Belle II entry error on 26 December; PDG confirmed the factor of 100 and reported updating the database entry, average and fit. [Details](precision-numbers/README.md#a-confirmed-correction-to-the-2026-particle-tables). The corrected public release still needs readback.
4. Next time, push each locked claim before opening the hidden half. This time the order rests on file dates and the teams' word.

Details are in the [referee's report](referee/REPORT.md).
