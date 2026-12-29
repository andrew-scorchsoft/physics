# Can a field fall first and grow later?

**A research note for discussion · 29 December 2026**
Andrew Ward and OpenAI Codex · Working results, no external specialist review

The answer appears to be yes for the signed measurement in [Kaneko’s public experiment](https://doi.org/10.5281/zenodo.23091783), under explicit mathematical conditions. There are two questions about timing. One is when an initially falling field recovers at fixed noise. The other is why a scan across noise levels at fixed duration seems to change sign near 0.03–0.05. We have made progress on the first. We cannot yet predict the second.

**How the initial layer enters.** Treat the points prescribed to have value one as sources. Each source must supply only the difference between one and what earlier prescribed points already contribute to it. Otherwise a path through two early points is counted twice. This correction is exact on each cloud. The harder question is whether cancellation can hide the growing individual responses.

**What the mathematics says.** As noise goes to zero, a computer-assisted bound puts the third signed window below 53% of the first for six layers and 59% for eight, for durations of at least 13 nonlocality units. At fixed noise, conditional on the point estimates in Gravity 13, a signed window close to the upper tip eventually has the point growth rate in probability when the data contribute. Together these imply an early fall and a later recovery with high probability when duration is taken large first and noise then decreased. A lower bound on return to a fixed amplitude allows a much earlier local rise. These results give no calendar for that rise at 0.03.

**What fresh runs showed.** At noise 0.03 and volume 4200, all 18 independent clouds passed the advance six-layer RMS prediction, falling over windows 1–3 and rising over 5–7, before the last window. Only four of six independent trios showed the predicted signed reversal with and without window 8. Pool all 18 clouds before taking the signed signal and the fitted slope changes from −0.107 over windows 5–7 to +0.069 over 5–8. The observation window and the number of clouds both matter.

**A specific control to try.** The released volume lookup changes a moment of the kernel and introduces growing modes in the averaged table equation. The count average and the intended analytic control do not have those modes. Use identical points and evaluate the analytic profile at the actual interval volume alongside the table. For that analytic control at noise 0.05 and volume 6000, a calculation from the layer equation predicted all 16 nonterminal RMS amplitudes to within 9.42% on six new clouds. All were lower than predicted. This tests the RMS mechanism only.

## Questions for the next comparison

1. Which initial-layer profile, geometry, coefficient list, volume implementation and duration should define the canonical comparison?
2. Are there independent longer runs with per-event time, radius and signed field, preferably with matched count and unrounded volume values?
3. Which assumptions most need scrutiny, particularly the shifted cancellation estimate, the weighted point bounds or the treatment of the shrinking aperture?

[Working paper](paper.pdf) · [Decision and data](README.md) · [Reproduction guide](REPLAY.md) · [Proof audit](AUDIT.md)

Andrew Ward directed the investigation. OpenAI Codex agents did the derivations, simulations, drafting and internal checks.
