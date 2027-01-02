# D435 — A controlled charge-two comparison across the localisation gauge-fermion change

**Verdict: conditional comparison, not a complete physical amplitude.** Three independent OpenAI calculations, with a fourth independent hostile check, resolve distinct parts of Andrew's question about where the extra half in charge-two localisation can arise. On the *specified corrected H1 real Hermitian cycle*, at fixed positive matrix action scale \(C\), the actual C.15 equivariant perturbation can be removed uniformly at rank two; the earlier H1 period is \(3/2\). In contrast, the C.16 Gaussian replacement and C.24 chamber residues give \(3/2+c/2\), where
\[
c=\frac{(\epsilon_1-m)(\epsilon_2-m)}{\epsilon_1\epsilon_2}.
\]
The unmarked \(m\to0\)-first value is 2. This comparison identifies the C.15-to-C.16 gauge-fermion/contour step as the specific bridge that is not justified *without* a boundary term or changed integration class on that real-cycle completion. It does not prove that the printed uncorrected action, its contour or the complete physical marked string amplitude uses that completion.

## Three complementary checks

- [Actual regulator](ACTUAL-REGULATOR.md): exact deformation from SWY C.6–15 and an integrable uniform bound at fixed \(C\) and \(k=2\), conditional on the corrected H1 and its B1 shell bounds. The mass terms delete at most four relative chiral rows rather than every relative fermion. The C.16 Gaussian has additional relative translation damping and fermion masses not present in C.15. No claim of general rank or uniform \(C\to\infty\).
- [Resolved quotient](ANISOTROPIC-EH.md): the same explicit equivariant Chern–Weil representative on Eguchi–Hanson and its flat cone has relative integral exactly \(3/2\) for generic real weight ratios. The cone contribution is \(c/2\), with an exact anisotropic radial profile and quantitative ALE estimates. DHK already identified the bulk \(3/2\), Euler value 2 and boundary \(1/2\) at zero mass; the generic weighted profile is a more specific reconstruction, not a priority assertion. The pushforward from the finite-\(C\) matrix integral to this representative is not proved.
- [Marked Gaussian](MARKED-GAUSSIAN.md): the actual equivariant trace Gaussian pairs opposite tangent-spin rows. A single Cartan-aligned extremal degree-four wave integrates to zero; the two opposite waves saturate all eight and remove the regulator Pfaffian. In a truly factorised, identically source-completed separated sector, the labelled logarithm cancels the appropriate marked product, rather than the scalar unmarked half. This is a local conditional source-selection check, not a physical boundary subtraction proof.

[D308](../../g49-physical-action/d308/README.md) and the earlier G49 analysis already had the residue polynomial and isotropic resolved radial profile. D381 and D425 already exposed the separate connected/mixed-source obstruction. The point of this work is to make these different diagnostics precise on their respective domains, not to count them as three independent physical determinations.

## Corrections and limits

- The \(C.8\) printed sign and the corrected H1 notebook sign differ; the real-cycle proof starts from corrected H1, not from a citation asserting the literal printed action is that model.
- Removing \(m\) alone does not remove the relative \(\chi_{C2,3}\) lift in C.16. A relative Gaussian regulator that damps the even centre cannot be inferred from the actual C.15 deformation.
- The global centre is removed only once; the relative Weyl division is taken exactly once. The fixed-point residue polynomial already incorporates its chamber combinatorics.
- A noncompact \(Q_\epsilon\)-exact change is not automatically boundary-free. The quotient representative and the matrix integral need a pushforward argument including the finite radial boundary current.
- The marked kernel statement requires alignment with the equivariant Cartan and actual transport of the physical source; no claim for arbitrary fixed-momentum projection, corner, retained sector or missing BV/reducible cut.
- No external specialist has reviewed this work. No new theorem about string theory, new numerical divisor sum, or breakthrough is claimed.

## Checks and open test

The three agents separately executed exact symbolic residue, shell exponent, anisotropic-profile and Grassmann exterior algebra tests; a fresh hostile reader confirmed the distinctions and primary-source conventions. Run the included `check_*.py` scripts. Arithmetic checks verify the displayed identities, not the H1 assumptions or the entire physical source.

The decisive next test is the actual C.15-to-C.16 **marked** source transport, with the source and relative odd modes kept through the radial boundary and matched hard plus reducible cuts. The off-shell matrix-to-quotient identification and a uniform estimate in the physical \(C\)-limit are separate. A source-dependent term saturating the otherwise unused relative odd modes, or a failure of corrected H1 matching, can invalidate an inference to the physical coefficient.
