# Gravity 47: referee report 1

30 December 2026, AI referee (Claude). I worked from the paper and the sources named below, not the proton notes. Scripts: `ref_operators.py`, `ref_search.py` and `ref_floors.py`.

**Confirmed**

- **Operators.** A separate oscillator construction gives equal size, a relative plus sign and the printed flavour matrices. The cancellation is allowed. For equal masses the plus sign also follows from Pati–Salam symmetry and Fermi statistics.
- **Kaon signs.** Table VIII of 2111.01608, isospin, and eq. (D.4) of 2605.17525 agree with eq. (4).
- **Theorems 1 to 3.** Each step holds. A search from random starts found no counterexample, and minimality holds for exact zeros.
- **Numbers.** 5.2e15, 3.0e14 and 1.0e39 years follow by hand. My own floor for X alone was 5.6e13. For both bosons it was 1.5e13, and the paper's optimum gives 1.43e13 in my amplitudes.
- **The neutron limit.** 7.8e32 years is for K0. Super-Kamiokande divide by all generated K0 decays, so no factor of two is needed. PDG 2026 doubles it only for K0_S.
- **The factor of four is real.** The 2005 inputs give 1.55e39. Using g²/2M² gives 6.2e39, the 2007 value.
- **Quotations** from the three papers I was asked to open are word for word.

## Required

**1. The exact zero doesn't break the published ceiling.** The 2005 abstract bounds the *total* proton lifetime. At the exact zero, p → ν̄Kπ survives. With the widths in 2605.17525 (eqs. B.2 and C.10), its rate is 5 to 160 times *larger* than the smallest X-alone two-body rate for r from 0.3 to 14, and about 20 times at r = 1. So the proton there dies sooner than the ceiling allows. The conclusion survives through section 5: at the near-zero the total rate is about 30 times *below* the X-alone minimum. In the abstract, replace "So a published ceiling … when both bosons act." with:

> "At a nearby point, where a small two-body rate is left, the proton's total lifetime is about 30 times longer than X alone allows at tree level. So a published ceiling on it, described as 'applicable to any GUT', doesn't hold when both bosons act. At the exact zero itself, three-body decays keep the lifetime below that ceiling."

In section 8, replace "The two-body width can then be zero, so there's no ceiling of that kind." with "The two-body width can be zero, but three-body decays then dominate. The ceiling on the total lifetime fails at the near-zero of section 5." Fix the README too.

**2. "The published ceiling stands for X alone" is false.** Case (c) of the 2005 paper isn't the minimum. Mixing its cases gives a total rate 1.7 times lower with that paper's own chiral coefficients (`ref_search.py`, part F). Replace with: "For X alone a ceiling exists, but the published one compares three special cases. Our search finds a rate about 1.7 times lower."

**3. The loop estimate describes a correction that doesn't remove the zero.** The V_td top loop acts on the quark-doublet leg. It replaces d_i and u by Zd_i and Zu, with one Z. The proof of Theorem 2 uses only linear independence, so the zero moves and stays exact. An arbitrary Z works too. In the one-loop Standard Model equations (1405.0486, eqs. 3 and 4), the other Yukawa terms need a light singlet's Yukawa coupling. Replace the "Loops" bullet with:

> "**Loops.** At fixed matrices a top loop puts back light operators at about 4×10⁻⁴. Most of that sits on the quark-doublet legs and only moves the zero. What can remove it is a correction that doesn't factorise, such as Yukawa loops at the unification scale. We haven't calculated those."

Change the sentences on the 1.4e13 floor, and the first open question, to match.

**4. The six-channel list is misleading as a search list.** "The pion–antineutrino channels are never needed" is true only for exact zeros. At r = 1 there are matrices where the six channels' combined amplitude is 1.1×10⁻⁶ K₁ GeV², while p → ν̄π⁺ is unsuppressed (0.16). There the six reach only about 7e12 GeV, and p → ν̄π⁺ reaches 1.3e15. The quoted 1.9×10⁻⁵ silently includes p → ν̄π⁺. Replace the sentence with: "The pion–antineutrino channels aren't needed to exclude exact zeros. They matter in practice: without them the six amplitudes can fall to 1.1×10⁻⁶ K₁ GeV² with p → ν̄π⁺ unsuppressed." In section 5, say which channels the 1.9×10⁻⁵ covers.

**5. The title oversells.** The body gives a hidden neutron lifetime over 100 times today's limit, and near-zeros in every channel. "Can't hide" is true only of exact, tree-level, two-body zeros. The title doesn't say so. Suggested: "Two-body proton decay can vanish at tree level in SO(10), but not together with neutron decay". Subtitle: "Exact zeros of gauge-boson exchange, and the six channels that exclude them".

**6. State the authors' assumptions.**

- The 2005 authors gave a reason. After "independently", add: "They gave a reason: 'in general the associated gauge bosons and couplings have different values'. That doesn't exclude our case, which needs no equality."
- They didn't switch X' off. They set its contributions to zero with two flavour conditions. Say that.
- Add that the 2023 review assumes decay "induced by superheavy gauge bosons X with mass M_X", which can be read as one kind of boson.
- Give the ceiling's factor (0.003 GeV³/α)².

**7. Missing prior work.** Fan, Liao and Ma, 2605.17525 (v2, 1 December 2026), section 4.2, say that directions exist where two-body kaon–antineutrino decays are suppressed while the πK modes survive. That's the hadronic half of this paper's zero. They also give the widths. Beneito et al., 2312.13361, section 3.2, discuss flat directions too. Cite both and replace the 1% estimate. At r = 1, p → ν̄Kπ has a lifetime of about 1.3×10⁴⁰ (M_X/10¹⁶ GeV)⁴ years, within leading-order chiral theory.

**8. Credit figure 1 of 1612.09178 properly.** Its SO(10) bar already reaches about 10⁴³ years, against 10⁴⁰ for SU(5). So the ceiling's failure was already visible there. Say so: "Their figure 1 already shows SO(10) lifetimes about a thousand times above the SU(5) maximum."

## Optional

- Name the ten limits, and say the eta channels were left out. It hardly matters: the relevant matrix element is small.
- Say that Barr's sentence concerns a model with extra 5 + 5̄ fermions.
- Footnote 7 of 1612.09178 already discusses vector mesons. Cite it beside the K* bullet.
- Gauge loops are flavour-blind, so by the same argument they should only shift K₁ and K₂.

## Is it a tuned curiosity?

Largely, and the paper says so honestly, including the 1 per cent stability test. The 10 + 126-bar + 120 fit shows only that the Yukawa structure doesn't forbid the region. Scalars, seesaw scale and thresholds are openly left out. Light Dirac neutrinos do spoil the zero, as stated. An expert would still value Theorem 2 and the corrected scope of a ceiling that reviews repeat.

## Verdict

**Major revision.** The operators, theorems and mass floors are right. The headline inference about the ceiling isn't supported by the exact zero, and points 2 to 4 are wrong or misleading as written. Text and a few numbers can fix them. The changed passages need a fresh reader.
