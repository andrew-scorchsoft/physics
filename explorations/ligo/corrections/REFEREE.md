# Referee report: the scalar Gauss-Bonnet causality bound in arXiv:2410.10973

AI referee, not checked by a physicist. 26 December 2026. I tried to break the claim. Before I opened the authors' README or scripts I had written down the mixing potential, the published-formula numbers, the eigenchannel delays (-1.980, or -2.105 against the mean GR delay), and crossings at 6.6e-4, 7.5e-4 and 4.9e-6 (the last from gamma = 0.99). The fixed-packet column and the V21 algebra came after, to explain a mismatch at small alpha J.

## Verdict

| Claim | Verdict | Label |
|---|---|---|
| A. The second-order expansion has failed where the bound is set | **Holds** | NUMERICAL |
| B. -2.10 direct, -16.2 published formula, -2.12 first order | **Holds with a fix**: say which delay is meant | NUMERICAL |
| C. alpha < 6.6e-4 at the paper's settings, -0.9995 at the crossing | **Holds with a fix**: only at gamma = 0.9 | NUMERICAL |
| D. A delay linear in the coupling is in Serra et al. 2205.08551 | **Holds** | KNOWN |
| Headline "about 60 times too tight" | **Fails as an unqualified statement** | see fix 1 |

## What the paper says

Checked: arXiv v4 (2 September 2025) source, the v1 to v3 sources, and the JCAP 08 (2025) 086 record. Crossref lists no erratum.

- Section "Causality constraints", sGB subsection: "alpha <~ 1.1 x 10^-5", for c1 = +-1, from scalar modes at gamma = 0.9. The bound is read where the resolvability line (omega times advance = 1) meets the validity line.
- The validity condition is written alpha << 1/(omega GM)^2. The bound comes from the point where that becomes an equality. At gamma = 0.9 this means alpha J = 30, with J = l(l+1).
- The paper diagonalises the 2x2 potential matrix, but expands the eigenvalues to order alpha^2 (appendix, before the delta V expressions). It says these grow as l^4. We found no statement that the expansion needs alpha J to be small, and no footnote on it.
- Gamma = 0.9 is described as giving "relatively tight constraints". The paper does not claim the bound is independent of gamma.
- It states its other limits fairly: small alpha, and published doubts about infrared causality.
- The main conclusion, that a detectable window exists, does not suffer. At gamma = 0.9 a weaker bound makes that window wider.

## My results

**Equations.**
- From the action, at high frequency, the scalar and one graviton polarisation mix with potential +-3 A0 alpha J/x^5 (r_g = 1). This matches the claim.
- I also derived the full order-alpha scalar equation from the action by computer algebra. It matches the printed V21 to 15 digits at three test points (`scripts/referee_derive.py`). I checked V12 only at large l and through conservation of flux.

**Published number.** The paper's formula gives 1.13e-5 at l = 1628. A direct run there gives -0.13, not -1.

**Direct run at l = 100, gamma = 0.9.** Method: two-channel Numerov, full S-matrix, delay matrix Q = -i S^dagger dS/d omega (`scripts/referee_scatter.py`).

| alpha J | Eigenchannel minus GR scalar | Largest advance of any fixed mixed packet | Published formula | First order |
|---|---|---|---|---|
| 0.1 | -0.0002 | -0.0071 | -0.0002 | -0.0071 |
| 1 | -0.0187 | -0.0709 | -0.0180 | -0.0706 |
| 3 | -0.122 | -0.213 | -0.162 | -0.212 |
| 10 | -0.592 | -0.707 | -1.80 | -0.706 |
| 30 | -1.980 | -2.102 | -16.2 | -2.117 |

Halving the step and doubling the outer radius changes nothing at the fourth decimal.

**Corrected crossing.**

| gamma | l | alpha, fixed-packet definition |
|---|---|---|
| 0.9 | 212 | 6.6e-4 |
| 0.95 | 449 | 1.4e-4 |
| 0.99 | 2365 | 4.9e-6 |

With the eigenchannel-minus-GR-scalar definition, gamma = 0.9 gives 7.5e-4 at l = 199.

## The five attacks

1. **Equations.** Correct.
2. **Order alpha^2 terms.** Negligible. Adding the printed order alpha^2 potentials moves -2.102 to -2.106 at l = 100, and -0.9995 to -0.9999 at l = 212. The two-derivative structure of the theory also limits the leading high-frequency correction to alpha^2 J, not (alpha J)^2, once the mixing is solved exactly.
3. **Which state.** This matters, and the authors' text misses it.
   - The published formula is right for alpha J up to about 1, to about 4 per cent at l = 100, if "delay" means the eigenchannel minus GR scalar.
   - The linear law at small alpha J is a different quantity: the change in delay of one fixed mixed packet.
   - At alpha J = 30 all definitions agree to about 6 per cent, so A to C survive.
   - A purely scalar incoming packet gets no advance (+0.03 at l = 100, +0.003 at l = 212). Only a prepared mixture of scalar and graviton does.
4. **Scanning and energy.** Scanning l at fixed gamma gives one crossing. The answer falls without limit as gamma nears 1. At gamma = 0.99 the corrected bound is *tighter* than the published 1.1e-5. It also moves if << is read as a real margin, not an equality.
5. **Numerics.** Two unrelated integrators agree to about 0.05 per cent.

## Required fixes, with wording

1. Replace "The published bound ... looks about 60 times too tight" with: "At the settings used by Nie et al. (gamma = 0.9, validity condition saturated), solving the mixing without expanding in alpha l(l+1) gives alpha < 6.6e-4 in place of 1.1e-5. The number depends strongly on gamma: at gamma = 0.99 the same method gives 4.9e-6. So we do not claim that couplings between 1.1e-5 and 6.6e-4 are causal."
2. In the table, label the column "largest advance of any fixed scalar-graviton packet, relative to GR". Add: "For alpha J up to about 1 the published formula is accurate for the eigenchannel delay it describes." In `LOG.md`, the line saying the advance grows as alpha from alpha J = 0.1 needs the same note.
3. "Never arrive early by more than one wave cycle" is wrong. The test is 1/omega, about one sixth of a cycle. Rename the "one cycle" test.
4. Replace "we did not include them" (second-order terms) with the numbers in attack 2.
5. Add: "A purely scalar packet shows no resolvable advance. The bound applies to a coherent mixture."
6. Add a gamma = 0.99 row to `results/sgb_corrected_bound.csv`.

## Printed slips in 2410.10973

Neither affects the quoted number.
- In delta V_1^(0), both factors [(J-2)x+3] in the denominators should read [2(J-2)x+3]. With that change it equals the paper's own matrix eigenvalue to 12 digits at three points.
- The last term of V_22,2 has lost a factor log[1 + 3/((J-2)x)]. The same factor looks lost in V_11,2. With the log restored, the V_22,2 identity above holds. Without it, V_22,2 grows as J^4 and does not.

## Earlier work

- **2205.08551 (Serra et al.)**, section "Non-minimal scalar-tensor trilinear interactions": diagonalises the scalar-graviton phase matrix and finds a delay linear in the coupling, for large impact parameter. Its matrix entries agree with our weak-field limit. Its printed eigenvalue is 4 times smaller than those entries imply. Nie et al. cite this paper, but only in a general list on asymptotic causality.
- INSPIRE lists 7 works citing 2410.10973. I searched the sources of 2507.11426, 2510.06813, 2512.10890, 2605.21584 and 2611.39472 for the citation. None corrects the bound. I did not open the two theses.
- 2611.39472 (November 2026), "IR causality" subsection, says the problem "requires an analysis of the coupled propagation channels and their scattering time delays". It does not do one.
- 2610.28721 cites the paper once, in a general list. Its abstract argues that a different bound, on ringdown decay times, needs angular momentum beyond the valid range.
- We found no earlier correction. Searched 26 December 2026: arXiv listing, INSPIRE citations, Crossref and the web, for infrared causality, scalar Gauss-Bonnet time delay, scalar-graviton mixing, comment and erratum.

## Is a short comment justified?

Yes, if narrow. The defensible point: the l^3 growth of the scalar advance stops near alpha l(l+1) of order 1, so the quoted bound does not follow from the paper's own equations and criterion. A replacement number should be given only with its gamma.

It should credit Serra et al., say that the published equations are right, and say that the detectability window gets wider at gamma = 0.9. One further point, CONJECTURE until someone runs it: with N equal scalars the graviton couples to one combination with strength sqrt(N). The bound should then tighten by about N, where the paper says it stays the same.

A physicist should check it, and the authors should be asked first.

## What would change my mind

- A statement from the authors that their delay means something other than the three definitions above.
- A mistake in V12 at order 1/l that breaks the agreement at l = 200.
