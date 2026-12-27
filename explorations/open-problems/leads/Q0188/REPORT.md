# Q0188 attack report (27 Dec 2026)

Labels: KNOWN = in print, NUMERICAL = my own numerics, ARGUMENT = my own reasoning, not refereed.

## Verdict: SMALLER, about 50%
Do not spend several days on "is it zero for the 2026 models". The structural answer has been in print since 1998, and the KKS integral
turned out to be an afternoon's work, already roughed out here (nonzero). Worth 1-2 days: referee and normalise that integral, fix its sign, write the no-go.

## 1. Does the one-loop reason carry over? No (ARGUMENT, two lines, plus one published lemma)
- Genus-two sectors: (a1,a2;b1,b2) with [a1,b1][a2,b2]=1. (1,1;h,h') is allowed for ANY h,h', abelian or not, space group or point group.
- It keeps only supercharges fixed by both h and h'. Supercharges are V_L + V_R, two det-1 4-dim reps (4D type II).
- Loophole in "none by construction": two particular elements must break everything. Suppose every element fixed something in V_L although no
  vector is fixed by all. Then the claim could fail. Groot Nibbelink et al 1710.09237 (their Conjecture on det-1 4-dim representations; checked for all 6d crystallographic point
  groups and all groups to order 500; "exclude cyclic", trivially fine) says this cannot happen for det-1 4-dim reps.
- So: no left supercharge => some h fixes no left one; no right => some h' fixes no right one; (1,1;h,h') is unprotected. Holds for the whole class
  (4D, both sides broken in the untwisted sector, honest spin lifts). Left point groups that are not 6d-crystallographic and have order >500 rest on the conjecture.
- Torsion/phases: symplectic pairing of (1,1;h,h') is 0, so discrete torsion gives phase 1; modular images carry covariant phases, so an orbit cannot cancel itself.
- "Unprotected" is not "nonzero". For KKS I checked nonzero (below). For Z3xZ3, Z4xZ4 and the 17 non-abelian models it is NOT shown.
- KKS sectors by hand: G=Z2xZ2 on the torus, 256 sectors. eps=f-twist, alpha=g-twist. Breaking sectors: pairing +1 (O+, 90 sectors, one modular orbit of (1,1;g,f));
  pairing -1 (O-, 120 sectors: one handle carries (g,f)). O- chiral blocks are nonzero (order tau^4) but the lattice sum is zero: f reflects p_L,
  while in the g-twisted sector p_L is shifted by sqrt2/4 and is never 0, and an untwisted handle passes no momentum. This settles (ARGUMENT) the point ADP left open in sec 8.8.
- Odd spin structures: 6 (KKS) or 4 untwisted fermion zero modes, only 2 supercurrents, so zero.

## 2. In print? Yes for the core (KNOWN)
- KKS sec 3: "At two loops the orbifold algebra itself does not automatically ensure the cancellation... we run into twist structures like (1,1;f,g)...
  this diagram involves both f and g twists, and therefore has the information about the full supersymmetry breaking". Sec 5 reduces all breaking twists to it.
- Shiu-Tye hep-th/9808095 (last section): canonical forms (f,g,1,1,...) and (f,1,g,1,...).
- Iengo-Zhu hep-th/9912074: nonzero integrand; "no indication that the final integration over the moduli should vanish".
- ADP sec 8.8: O+ blocks nonzero, "the sectors for this block all satisfy the homotopy relation, no cancellation should be expected".
- Satoh-Sugawara-Wada 1512.05155: repeats ADP, asks for their own model at two loops.
- 2602.07113 sec 1 and 7 says ADP blamed the failure on the lack of a sector-by-sector structure. ADP's O+ statement says otherwise. That misreading is why the question looks open.
- Not found in print: the general no-go for the class stated outright, and any integrated value.

## 3. Computable? Yes for KKS, no (not by us in days) for the rest
| Ingredient | Status |
|---|---|
| Chiral measure, Z2 twist | ADP sec 1.2, eq labelled chiralmeasure in the source (printed number not checked); after GSO only the Xi6 term survives (the KKS block formula in sec 1.2 and 8.7). Reproduced numerically: tau^2 (O+), tau^4 (O-), 0 for alpha=0,eps |
| Left-right pairing K | The screen said the promised paper was not found. It exists: hep-th/0402134, sec 6 (K from one-loop degenerations), sec 5.3 (f,g). For O+ K is a plain untwisted trace |
| Lattice, dims 1-4 | theta4(2 tau_eps)^4 = theta3^2 theta4^2(tau_eps), so by Schottky the Prym period drops out |
| Lattice, dims 5,6 | genus-two Narain sums with phases (-1)^{m1+nR2}, (-1)^{m2+nL1} |
| Domain | Gottschling; volume check gives 0.1148 = pi^3/270 |
| Non-separating cusp | integrand ~ Im Omega22 against (Im)^-3: converges. No unphysical tachyon: left NS -1/2 is lifted by shift 9/16 to +1/16 |
| Separating cusp | finite; one-loop massless tadpoles vanish |
| Supermoduli | genus 2 even spin is projected (Donagi-Witten problem starts higher). Witten 1304.2832 sec 3.2: super-period projection can miss a term at the separating node when a (1,1) bottom-component operator has a one-loop vev. D'Hoker-Phong 1307.1749 sec 7-8 did the analogous check for SUSY models. NOT checked for KKS: main physics gap |
| Z3, Z4 twists | ADP sec 4 gives only the general formula; no published theta-constant Z_N block with supercurrent correlator found |
| Non-abelian h,h' | needs non-abelian covers; no usable formula found |

NUMERICAL (chk.py, full.py, integ.py, run.py, an.py here):
F = detY * L * conj(R) * Lat5 * Lat6,  L = th[d3+]th[d3-]th[d4+]th[d4-] * Sum_d <alpha|d> Xi6[d] th[d]^2 th[d+eps]^2 / Psi10, R = same with eps<->alpha.
F is invariant under the stabiliser of (1,1;g,f) including C=2 elements; the 90-coset sum is Sp(4,Z) invariant to 1e-15 for all six generators, real,
and POSITIVE at every one of 8463 sampled points (minimum 2.5e10). Integral over F2 with d3X d3Y/detY^3: 4.72e9 +- 0.08e9 (statistical), raw units,
dropping 1/(16 pi^6)^2, 1/|G|^2, volumes and g_s; Im Omega11>2.5 left out, large Im Omega22 extrapolated linearly (few % systematic).
So KKS Lambda_2 is nonzero after integration, not just pointwise, unless a boundary term cancels it. Physical sign NOT fixed. One method, one author, no referee.

Silent-error spots: spin-structure signs in Xi6; K phases/order of chiral reflection (0402134 sec 4.1); boundary term; overall sign; cancellation below double precision at Im>5 (seen, cost me a wrong run).
Independent checks: single-Z2 control must vanish; separating coefficient from one-loop tadpoles; cusp coefficient from one-loop two-point functions; rerun in hyperelliptic variables or with multiprecision.

## 4. Would views change?
Nonzero: barely; experts expect it. It removes the KKS family as candidates and corrects the reading in 2602.07113. Zero would have been a shock, and the positive integrand rules that out for KKS (modulo the gap).
Better versions, in order: (a) no-go for the whole 4D class plus the KKS number and sign; (b) leading separating coefficient for Z3xZ3 etc. from genus-one data, showing nonzero integrands without the genus-two Z3 measure;
(c) finding a two-loop zero: the class no-go says it cannot be sector-by-sector. None is a unification-level step.

## 5. Rivals
INSPIRE (citations of KKS, ADP, Iengo-Zhu, both 2026 papers, 1307.1749) and arXiv searches to 27 Dec 2026: no two-loop vacuum-energy paper found. Closest: 2611.00209 (Angelantonj, Leone, Perugini, Oct 2026) does genus-two Z2xZ2 vacuum amplitudes using ADP, bosons only, for discrete torsion, and promises a follow-up on topological deformations; 2612.19257 (Dec 2026, Madrid group) is on anomalies. Either could do this quickly.
