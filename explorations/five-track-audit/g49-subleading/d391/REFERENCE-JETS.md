# D391: marked normalisation and a recent independent reference-sector benchmark

1 January 2027. Independent native Dot calculation. This is a source-transport diagnostic, not an absolute evaluation of the charge-one D3 coefficient or a claim of new physics. No specialist has reviewed it.

## A direct adjacent result that genuinely uses source-labelled subtraction

Billò, De Lillo, Frau, Galvagno, Lerda and Vallarino, *N=2 Instantons at Large N*, [arXiv:2612.02647v1](https://arxiv.org/pdf/2612.02647v1), §§1.1, 2.2, 3, 4: a D(-1)/D7/O7/D3 system, not SWY's flat D3 system. Equations (1.9), (2.33), (3.10) identify the extra instanton factor with the **actual** no-D3 partition function Z(0) and define the four-dimensional partition Zinst=Z(N)/Z(0). At finite equivariant parameter this separation is a proposal tested against several integrated-correlator constraints, not a general all-background equivalence theorem. Equation (3.12) differentiates *all* factors in (3.11), including Z(0), even though it is independent of the D3 Coulomb parameters. This is a concrete physical example where dropping the marked reference factor would be incorrect.

Use their q0=16q conversion (4.3), epsilon parameters (2.22)-(2.23), and leading charge-one reference free energy (4.2a). Let
```
epsilon=(i b, i/b, m-i(b+1/b)/2, -m-i(b+1/b)/2)
P=epsilon1 epsilon2 epsilon3 epsilon4
N=epsilon1²+epsilon1 epsilon2+epsilon2²-epsilon3 epsilon4.
```
At m=0, b=1, P=1, N=-2. The charge-one free energy after rescaling is -8q mu1 mu2 mu3 mu4 / P. Thus its unmarked value at mu_i=0 vanishes, but the four distinct mass-source marks give exactly -8q, agreeing independently with (4.4c). Subtracting merely the unmarked reference would miss this coefficient completely. The charge-two/four quadratic mass terms in (4.2b,d) also independently give
```
partial_mu_i² log Z(0) = (N/P)(q² + 3 q⁴/2) + ...
partial_m² (N/P)|0 = 6; partial_b² (N/P)|0 = -2.
```
They reproduce the mixed fourth-source rows (4.4d,e): 6q²+9q⁴ and -2q²-3q⁴. These are genuine known results, independently differentiated here. Note q is their gauge-theory instanton counting parameter, not an identification with the D379 instanton phase Q1.

The analogy extends to a genuine marked logarithm. [Billò et al. 1105.1869v1](https://arxiv.org/pdf/1105.1869), (3.16), (4.7)-(4.12), have a source for the nonperturbative D7 axiodilaton profile. In their notation the lowest transverse multipole in the top-component variation is
```
delta_bar Z_k |_{pbar^4}=4 pi i pbar^4 k Z_k .
delta_bar log Z |_{pbar^4}=4 pi i pbar^4 q partial_q log Z .
```
The second follows from the first by Leibniz and `tr(chi^0)=k` (4.11); for k=2, the marked logarithm yields 2Z2-Z1² rather than 2Z2, exactly as (4.8)-(4.13). This is a useful check of fixed-charge connected bookkeeping, not the ordinary real-axion LSZ insertion: the source is a top component and has pbar^4 suppression; the D7 zero-mode content, orientifold and chiral F-term problem differ from the unprotected D3 D⁴F⁴ coupling.

## Exact two-jet quotient identity for the real-dilaton route

Let s be an independent dimensionless dynamical real-dilaton mark, normalised so a matched family would depend on y exp(s) at fixed Einstein scale. For any differentiable two-jet A(y,s), define
```
D=y partial_y
R1[A]=(partial_s-D) A
R2[A]=(partial_s²-partial_s-D²+D) A .
```
At s=0 the R2 operator is precisely the real-dilaton double-minus-single discrepancy relevant to D389, conditional on full real-axion Ward and averaging both mixed chiral orders. If A is an actual background pullback A0(y exp(s)), these vanish. We make no such assumption while deriving the following.

For A=B C,
```
R1[A]=B R1[C]+C R1[B]
R2[A]=B R2[C]+C R2[B]+2 (B_s C_s - D B D C).
```
In particular, for a reference factor B and normalised response C=A/B,
```
R2[C] = (R2[A] - C R2[B] - 2 B_s C_s + 2 D B D C)/B.
```
The cross-term is exact and cannot be omitted merely because the reference is independent of the hard external fields. This explicitly distinguishes a physical subtraction (both mark jets transported) from dividing by an unmarked reference.

An important check: if B and A are charge generating series normalised to neutral constant 1, dividing or subtracting their logarithms does **not** remove a universal frozen per-instanton fugacity H. Both series change under q→Hq, so the connected k-charge coefficient of the ratio or log ratio changes by H^k. Absolute universal normalisation remains required (the independent pure bulk R⁴ check in D383 addresses that, within its scope). A ratio of individual nonzero-charge coefficients is instead another observable and should not be mistaken for the physical connected amplitude.

A sharper normalisation diagnostic comes from a neutral reference or normalisation error. For C=exp(2 pi i x - 2 pi y exp(s)), take
```
B=1+beta/√y+alpha s/√y+gamma s²√y/2.
```
At s=0, the enhanced component of R2[BC] is
```
[Q1 √y] R2[BC] = gamma - 4 pi alpha - 2 pi beta.
```
The exact lower term is -(alpha+3beta/4)Q1/√y. Thus even if the unmarked normalisation is exactly 1 (beta=0), a source-only singly marked discrepancy alpha/√y, or a directly joined doubly marked discrepancy gamma√y, shifts the apparent enhanced coefficient. With D379's common remaining assumptions, c_half=-E/(2 pi), so the enhanced diagnostic shift corresponds to c_half shift 2 alpha + beta - gamma/(2 pi). A reference factor in the *denominator* must be handled with the inverse quotient identity; one cannot transfer the positive signs from the multiplier case. The polynomial jet is a countermodel, not a candidate additional string vertex. Its physical importance is that every subtracted reference/collar/collective-mode normalisation must have both actual marks compared in the same chart: an unmarked vacuum match alone cannot even guarantee that its error is subleading in y. Any physical identification remains D390's task.

## Prior scope and search

Searches on 1 January 2027: arXiv/indexed references under D3 instanton, open-closed SFT normalization, chiral profile/source, geometric soft theorem, exact mixed higher derivative, FI localization, source jets, and finite equivariant reference factor; web-indexed Zenodo and GitHub queries returned no close independent D3 extension (not comprehensive coverage). Repository `tools/related.py` with supersymmetric local supervertices, Wess-Zumino modular anomaly, noncommutativity instanton, nonlinear supersymmetry, Coulomb branch; `rg` found strongest earlier bridges in D309, D367 LITERATURE, D369, D379, D383, D389. D383 already excluded universal frozen normalisation with ordinary pure-bulk R⁴ and considered measure transport; D309/D367 already exclude uninserted Q-exactness as a proof. Do not repeat these as findings.

Primary PDF files opened (22 total; relevant formula ranges read for the nearest, abstracts/scope and selected sections for the others, not complete line-by-line independent audits):
* [hep-th/0011247](https://arxiv.org/pdf/hep-th/0011247) §4 (4.1)-(4.9), (1.13): finite g0/FI matrix-model localization and noncompact caveat, not all string corrections; [hep-th/0002011](https://arxiv.org/pdf/hep-th/0002011) (4.10), (4.28), (5.4)-(5.17): explicit leading mixed source/tensor, not a quantum source change theorem.
* [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) §§3,5: actual leading D3 target and allowed mixed D-term; [1503.02077v3](https://arxiv.org/pdf/1503.02077v3) §§2.4,3: lower protected couplings and D3 soft displacement; [1508.00554v3](https://arxiv.org/pdf/1508.00554v3) abstract/§3: Coulomb-branch non-Abelian gauge theory instanton effective action, not finite-alpha' isolated D3.
* [2612.02647v1](https://arxiv.org/pdf/2612.02647v1) §§1.1,2.2,3,4; [1105.1869](https://arxiv.org/pdf/1105.1869) (3.16),(4.7)-(4.13): the source-labelled positive controls above.
* [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §1 point 9 explicitly leaves open the background independence of mixed open-closed superstring field theory; [2101.08566v2](https://arxiv.org/pdf/2101.08566v2), [2104.11109](https://arxiv.org/pdf/2104.11109), [2104.15110](https://arxiv.org/pdf/2104.15110) abstracts/normalization scopes: D-instanton absolute normalization and multi-instanton pure backgrounds, not the required marked mixed collar; [2205.00609](https://arxiv.org/pdf/2205.00609) pure IIB D-instanton perturbation §6, no D3; [2407.06278](https://arxiv.org/pdf/2407.06278) §§2-4 formal charge-sector amplitudes/fugacities and instanton rather than fixed-brane backgrounds; [2506.00120v2](https://arxiv.org/pdf/2506.00120v2) §3 and Appendix D physical RR description already checked in D389.
* [2403.12142](https://arxiv.org/pdf/2403.12142) §3 geometric scalar soft theorem; [2504.12371](https://arxiv.org/pdf/2504.12371) one-loop soft scalar scope; [2607.27322v1](https://arxiv.org/pdf/2607.27322v1) §§3–4, App B,D all-loop scalar EFT factorisation with a *matched hard operator*; none independently constructs the full mixed-dimensional open/closed quantum source family.
* [2103.04921](https://arxiv.org/pdf/2103.04921) abstract/introduction: classical worldsheet localization of induced boundary deformations, no absolute quantum marked measure; [2612.39791v1](https://arxiv.org/pdf/2612.39791v1) (21) bosonic open-closed Euler identity; [2612.39804v1](https://arxiv.org/pdf/2612.39804v1) §4 superstring ghost-dilaton representative and vertical integration obstruction: already D383/D389.
* [2612.27028v1](https://arxiv.org/pdf/2612.27028v1) (3.68)-(3.71), protected M5 bulk-brane couplings, explicitly distinguishes D⁴F⁴. [2612.31208v1](https://arxiv.org/pdf/2612.31208v1) §5.2 explicitly leaves unprotected D⁴F⁴ completion open; this is not an independent resolution.

Some sources were only scope-screened. No complete physical result surfaced; no novelty claim. The actual D7 comparison is new to this local scout, not new to literature. The transfer is an exact diagnostic for how to test source-labelled subtraction, not evidence that the D3 defect is nonzero.

Run `python check_reference_jets.py`: all exact symbolic statements above pass. No external outreach or repository mutation.
