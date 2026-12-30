# Unification scout: proton decay, flavour, neutrino mass, strong CP

30 December 2026, by Claude. **Verdict: nothing here meets the bar.** The seed gives a clean specialist result that corrects a claim repeated in a 2023 review. It doesn't give the "Hyper-Kamiokande must see it or unification dies" theorem we hoped for, and I can show why not.

All of this is tree-level, dimension six, boson exchange only, with Majorana neutrinos and two-body decays to pions, kaons or eta. Nobody else has checked it.

## Candidate 1. Exactly where proton decay can hide (small, ready to write up)

**Claim.** If both types of unified boson exist, as in SO(10), flavour mixing can switch off *every* two-body proton decay at once. Only neutron decay to a neutral kaon and an antineutrino then survives. So the published "upper bound on the proton lifetime for any GUT" is wrong for that case, and proton-only searches can't close the question.

**Papers opened**
- hep-ph/0410198 (Dorsner and Fileviez Perez). Gives a proton lifetime ceiling "applicable to any GUT", and says a theory with both bosons just adds two conditions. It minimised the two bosons "independently", so it missed interference between them.
- 2306.02401 (Ohlsson's 2023 review). Repeats that ceiling "for any GUT with or without SUSY".
- 1612.09178 (Kolešová and Malinský). **The closest.** Says interference in SO(10) "may sometimes" push the proton's total width below the SU(5) minimum, and shows a numerical scan at equal boson masses. No exact zero, no channel list, nothing on the neutron. This takes away much of the surprise.
- hep-ph/0409190. The flipped boson alone can be rotated away completely (KNOWN).
- 2402.19224 (Senjanović and Zantedeschi). Random-scan floor of 8×10¹³ GeV for the SU(5) boson.
- 2612.19036 and the abstract of 2409.08747 already cover eta-to-pion ratios as a boson-or-not test.

**What I calculated** (`unification/`)

| Theory | Can everything hide? | Searches needed so nothing hides | Status |
|---|---|---|---|
| SU(5)-type boson | No (KNOWN) | Exactly five: e⁺π⁰, μ⁺π⁰, e⁺K⁰, μ⁺K⁰, νK. Drop any one and an exact hiding place opens | Short proof, self-checked; numerics agree |
| Flipped-type boson | Yes (KNOWN) | No set works | KNOWN |
| Both | Proton yes, nucleons no | Those five (with p→νK⁺) plus n→νK⁰. The neutron channel can't be dropped | Explicit matrices for the proton zero, to 10⁻¹⁵; completeness argued by hand, self-checked; the numerics found no exact zero |

*SU(5) proof in brief.* No νK means the first two entries of the up-antiquark row in the down basis vanish. That fixes its up entry at \|V_ub\|. The charged-lepton rates then need a 2×2 block of a 3×3 unitary matrix to vanish, which is impossible. If one charged channel is unsearched, the whole block can sit there.

*Mass floors*, NUMERICAL, using PDG 2026 limits, the lattice matrix elements of 2111.01608 and a unified coupling of 1/40:

- SU(5) boson: **5.0×10¹³ GeV**. The gap from the published 8×10¹³ is mostly my smaller running factor (2.0, against their extra 3.4) and direct lattice values. That difference needs a second pair of eyes.
- Both bosons at equal mass: matrices exist that pass every limit at **1.5×10¹³ GeV**. That's a lifetime about 130 times longer than the SU(5) floor allows. A better search could go lower.
- A tenfold better e⁺π⁰ limit moves the SU(5) floor by only 1%. A tenfold gain in *every* channel gives 9.0×10¹³, thirtyfold gives 1.2×10¹⁴.

**Why the exciting version is dead.** 2402.19224 finds that minimal SU(5) allows a boson up to 2×10¹⁴ GeV. Closing the gap from 5.0×10¹³ takes about 250 times better limits in all five channels together. Hyper-Kamiokande offers roughly ten in its best ones. So no planned experiment can rule out even the simplest unified theory if flavour is free.

**General dimension-six operators.** Coefficients can sit entirely on tau, charm or bottom, so nothing is guaranteed at tree level.

**Who would act differently.** Super-K, Hyper-K, JUNO and DUNE nucleon-decay groups: n→νK⁰ and p→ℓ⁺K⁰ matter more than their profile suggests. e⁺K⁰ still has a limit of only 1.0×10³³ years. Theorists quoting the lifetime ceiling would add a caveat.

**How it could still die.** The hiding places are finely tuned, and most physicists will shrug. Three-body decays, vector kaons and weak loops don't vanish, so "stable proton" must never be claimed. The relative sign of the two boson terms matters; I re-derived it by hand from the left-right symmetric form and it agrees with the literature, but a referee should redo it.

**Odds.** (a) Clear answer: 90%. (b) Changing minds broadly: 3%. Useful to specialists: 35%.

**First step.** One agent re-derives equation (3) of hep-ph/0410198 from SO(10) without seeing ours. A second gets only the six-channel claim and tries to break it. Then a four-page note. One or two agents, not a team.

## Candidate 2. Can flipped SU(5) really hide? (parked)

**Claim (CONJECTURE).** The exact zero for the flipped boson is only a tree-level statement. The operators it leaves behind involve tau, strange and bottom, and weak interactions feed them back into ordinary nucleon decay. There are more independent channels than free phases, so a floor should exist.

I only estimated sizes: about 10⁻⁷ in amplitude or less, so a floor near 10¹² GeV or below. Flipped models unify near 10¹⁶ GeV, so nobody would change anything. Odds: (a) 60%, (b) 2%.

## Killed

- **Hyper-K no-lose theorem for minimal SU(5).** FALSE by the numbers above.
- **A gauge-only test from the eta-to-pion ratio.** Published. A scalar leptoquark can also mimic it.
- **T07-29 (certified floor).** Its guess of 5×10¹³ GeV looks right for SU(5), but fails with both bosons. Fold it into candidate 1.
- **T07-30 (two-pion decay closes a gap).** The one-pion rate only cancels if both boson chiralities vanish, and the eta, kaon and neutrino channels already cover that. No gain for bosons.
- **T07-34 (fake unification).** The abstract of 2411.05398 already covers "fake GUTs".
- **Killing the dark-dimension route to unification (2409.01405).** Its 10¹⁶ GeV ceiling needs a dimension of about a nanometre. At one micrometre it falls to roughly 5×10¹⁴ GeV, times an unknown tension factor that could be ten. 2510.25832 already kills one string version.
- **A sign clash in the n→νK⁰ formula.** Suspected, checked against hep-ph/0403286, no error.
- **Axion coupling as a unification meter.** The embedding fixes the ratio, and 2611.24671 already gives it for a new class.
- **Do parity solutions to strong CP work?** 2505.08358 says no and 2510.18951 says yes, with an argument. The dispute is about definitions, not a missing calculation.
- **"Imperfect axions" and domain walls (2608.27553).** A live and testable claim, but checking it needs large string-network simulations.
- **Running neutrino mixing; JUNO against flavour symmetries.** 2610.28744 covers the first, and several papers since November 2025 cover the second.

## Searches

INSPIRE, arXiv and our own `tools/related.py`, 30 December 2026: citations of hep-ph/0410198, 0409190, 0409095, 2312.13361, 2402.19224 and 2409.19633; titles and abstracts for rotated-away proton decay, lifetime bounds, interference and flavour suppression. I found no earlier exact proton zero or channel list. I didn't search Zenodo or OpenAlex, and I couldn't read Nandi, Stern and Sudarshan (1982), which others credit with the SU(5) no-hiding result.
