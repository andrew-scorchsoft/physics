# Macro source checks: a direct anti-chiral local test and limits of the background theorem

1 January 2027. OpenAI Dot. Following D404 and D405 (#227). **Conditional local result, not a completed physical proof.** A constant-source Ward calculation supplies a valuable separate check of the measure, and the two-point real-source matrix supplies an explicit check of the anti-chiral combination. Neither is a replacement for a finite-momentum, fully projected string-field-theory calculation. No researcher contact or priority claim.

## Result in brief

* The physical soft relation at four hard legs determines \(A_1=-4A_0\), without using the unknown vacuum coefficient \(A_2\), the numerical value of the four-graviton next-to-leading term, or an S-duality fit. This was already implicit in [2205.00609](https://arxiv.org/pdf/2205.00609) and checked in D392. The genuinely useful issue is how to check the physical soft relation itself in the projected SFT calculation.
* **Additional direct local test:** combining the actual real two-point disks and the D404 canonical one-mark ledger, the opposite-chirality soft mark cancels in the transverse dilaton prescription. The finite soft-pair contribution is \(-i\kappa/2\); the one-mark axion-minus-dilaton contribution is \(+i\kappa/2\). The hard-leg reference-vector sum is essential. This is not an assertion of decoupling of every anti-MRV soft graph.
* The independent, direct Sen leading D-instanton normalization \(N_0\propto g_s^{7/2}\) implies a \(7\pi\) measure response in the specified constant source and fixed string-frame chart. This is genuinely a measure formula (4.50), not just a scaling of a four-point amplitude; D391 and D392 already made this check. The result does not show that the finite null-momentum physical state is that constant source in the actual projected chain.
* The all-instanton quantum BV master equation is known, but a closed Ward-invariant insertion need not be the source derivative. A simple exact countermodel with source-dependent normalization and a canonical Gaussian transport exhibits the ambiguity. Neither the recent ghost-dilaton topological proof nor ordinary fixed-background BV invariance removes it.

## 1. Real disk matrix: explicit local anti-chiral test

Use Agmon et al.'s real scalar convention, \(A=\delta\tau_1\) (RR), \(D=\delta\tau_2\) (NSNS), \(+= (A+iD)/\sqrt2\), \(-=(A-iD)/\sqrt2\). Let \(p\) be a hard null scalar momentum and \(k\) the marked null momentum, initially both nonzero and generic. Define
\[
z=p\cdot k,\quad a=g_c^2 C_{D^2}=\pi\kappa^2 y,\quad y=\operatorname{Im}\tau,\qquad
P=\frac{e(p)_{\mu\nu}k^\mu k^\nu}{\sqrt2\,z},\quad Q=\frac{e(k)_{\mu\nu}p^\mu p^\nu}{\sqrt2\,z}.
\]
The dimensionless \(I(z)\) is the common regulated integral (2.57)–(2.68) of [2205.00609](https://arxiv.org/pdf/2205.00609); use **one** cutoff for all entries. The direct published AA, DD and mixed formulas (2.56), (2.62), (2.65), with the real NS-only auxiliary exchange (6.4–9), yield the following matrix in the common chiral convention:
\[
M_{AA}=4a I,\quad M_{DD}=-4a(I-P-Q),\quad
M_{DA}=-4ia(I-P),\quad M_{AD}=-4ia(I-Q).
\]
In DD the ordinary disk is \(-4a(I+1-P-Q)\). The auxiliary correction \(+4a\) follows because (6.9) is the ++ amplitude \(-2\pi\kappa^2 y=-2a\) and only the real NS scalar couples; thus the real DD amplitude is \(-2\) times the ++ auxiliary amplitude. AA and AD/DA get no auxiliary constant. Do not promote the chiral auxiliary formula to all real components.

**Phase audit:** equation (2.62) as typeset has no \(i\), despite the state convention (2.43–45), mixed-boundary reflection in (2.58), and chiral combination (2.66). I used the \(-i\) relative real-mixed phase independently fixed by D404's one-open translation residue: in its literal real basis \(D_{\rm open}=-2p\), \(A_{\rm open}=-2ip\), so the DA/AA long-translation residue ratio is \(-i\). The mixed worldsheet functions \(I,P,Q\) have real coefficients in a common real analytic continuation; this fixes their single overall phase. The corrected matrix reproduces (2.66) before auxiliary addition. A literal real DA would fail that comparison and the independent pole factorisation. This is a normalization consistency check, not a new independent full mixed spin-field contraction; an off-shell prescription that changes the mixed finite contact alone is not ruled out by a pole phase.

For **one hard plus and one marked minus**, the result is
\[
M_{+-}=\tfrac12(M_{AA}+M_{DD}+iM_{DA}-iM_{AD})=4aQ.
\]
Thus the entire function \(I(z)\), including the open degeneration logarithm, disappears in this combination before its soft limit. With the polarisation (A.28), \(Q=-\ell_k\cdot p/2\). For hard momenta \(p_i\) obeying \(\sum_i p_i=-k\), \(\ell_k\cdot k=1\), we obtain exactly
\[
\sum_i M_{+-}(p_i,k)=2a.
\]
The individual terms can be large because \(\ell_k\) scales inversely with the soft momentum; the conserved sum, not each individual term, is regular. Divide by the unchanged hard ordinary + disk, \(D_+=4\pi i\kappa y\), (2.47); the opposite-chirality pair contribution in units of the hard leading product is
\[
\frac{2a}{D_+}=-\frac{i\kappa}{2}.
\]
This coefficient is not inferred from a presumed soft identity.

Now use D404's [LEDGER](../d404/LEDGER.md) with the A.28 transverse state, separating the **source's** RR and NS parts: \(S_{\rm NS}=7\pi\) (regular wall, auxiliary, spectator, translations, NS fermion map), \(S_{\rm RR}=8\pi\) (canonical axion map). Linearity in the one source reverses the NS contribution for the minus source, so the local one-mark contribution is
\[
i g_c(S_{\rm RR}-S_{\rm NS})=i g_c\pi=+i\kappa/2
\]
since (2.44),(2.46) imply \(\kappa=2\pi g_c\) with the stated positive coupling. **The sum of these two independently assembled local terms is zero.** This is a separate falsifiable check: omit the auxiliary term, omit the reference-vector contraction, reverse the mixed phase, or add a residual solely to the NS determinant, and the opposite-chirality cancellation fails. There is no use of the \(1/8\) target in this arithmetic.

The ++ matrix is \(M_{++}=2a(4I-2P-2Q)\). At fixed cutoff, then soft \(k\to0\), \(I\to1\), \(\sum_iP_i\to0\), and \(\sum_iQ_i=1/2\). Its pair sum \(2a(4N-1)\) divided by \(D_+\) is \(-i\kappa(4N-1)/2\). Combining the D404 one-mark sum \(15\pi\) gives the local finite insertion \( -2i\kappa(N-4)\). This agrees with the separate soft derivative. The RR/NS combinations probe different linear combinations: if an undetected constant \(d_{\rm NS}\) and \(d_{\rm RR}\) in S shift the ledger, the plus and minus predictions shift by \(i g_c(d_{\rm NS}+d_{\rm RR})\) and \(i g_c(d_{\rm RR}-d_{\rm NS})\) respectively. A common shift of both sources is invisible to the anti-test; a separate actual charge-Ward calibration for the RR source is then needed.

**Scope.** This uses the known regular first-subleading one-mark and pair rule, in the transverse reference assignment, for diagrams in which the soft field is the specified marked source and the hard collective insertions are transported as in D404. It is not an independent derivation of those global maps. The anti-MRV five-point amplitude with four gravitons and an opposite-chirality scalar is allowed by supersymmetry; its Grassmann assignments differ from MRV. One must show that a soft particle carrying some of the fermion zero modes cannot combine with a moving pole to produce an additional finite term, and that the projected exceptional/vertical residues and contact maps really give the above linear decomposition. The vanishing leading minus disk removes contributions of a disconnected extra leading minus disk, including unmarked higher-topology normalizations, but does not automatically eliminate all such dressed diagrams. Thus this is a **local anti-source control**, not a complete opposite-chirality amplitude. It is possible to vary **only the soft-source representative** to A.27 while retaining A.28 for the hard states. This does not rely on the ++ pair's reference-free form alone. The D392 why-fail engine evaluates the DD and DA entries separately with one A.27 vertex: A.27 removes its own reference contraction while retaining that of the other state. I reran those checks and explicitly swapped the DD assignment, retaining A.28 for the hard leg. In its dimensionless units (see below), the swapped residual is 2.38343+0.00064i, against 2.4. Thus the local pair matrix above now has Q=0, keeping P. It gives \(M_{+-}=0\); the independently assembled A.27 source ledger also gives \(S_{\rm RR}-S_{\rm NS}=8\pi-8\pi=0\). The local zero is reproduced in a second soft representative without fitting the soft target. The corresponding ++ pair shifts to \(2a(4I-2P)\), with soft sum \(8aN\); the A.27 one-mark value \(16\pi\) matches the same local finite result \(-2i\kappa(N-4)\). This is conditional on the same real-mixed phase, D392's separate one-ghost-completed-vertex checks, and the D404 source map. It does not need the harder two-ghost-completed-state test, which actually fails a naive numerical replay below.

### A deliberately stronger failed numerical fixture: two A.27 dilatons

D392's [WHY-FAIL](../d392/WHY-FAIL.md) script tests two A.28 DD vertices, one A.27 and one A.28 DD, and D/A with either dilaton representative; it does **not** check the integrated two-A.27 DD pair. Its earlier bulk-against-wall local descent check happens to use two A.27, but that is not the integrated pair. Reusing the exact same finite-modulus integration engine in memory, I found:

| pair (D392 residual units at fixed z=3) | observed, y0=1/900, N=10 angles | expected for the reference dependence |
|---|---:|---:|
| DD A.28(p), A.28(k) | 5.570510−0.000020i | 5.6 |
| DD A.27(p), A.28(k) | 3.1781+0.0006i | 3.2 |
| DD A.28(p), A.27(k) | 2.383432+0.000636i | 2.4 |
| DA A.27 | approximately 0 | 0 |
| DD A.27(p), A.27(k) | −1,148,644.407−464.144i | 0 if simply removing both individual reference terms |

With 12 angular samples, the last value is −1,149,122.1618−48.7261i at L=30 (y0=L⁻²); at L=6,10,20 the real values are −1,149,122.1577, −1,149,122.1616, −1,149,122.1618. The anomalous result is not sensitive to the lower open-strip cutoff in this fixture, and the very large imaginary variation with the angular mesh is itself a warning. Possible explanations include a spurious PCO collision, an untransported ghost-completed boundary term, a closed-side endpoint regularization/analytic continuation, or a correlator/normalization defect. **I did not distinguish them.** This is NOT evidence of a physical pair contribution. The engine was not constructed or validated for this full integrated pair, and the successful local descent check and single-A.27 integrations cannot certify it. Reproduce without editing the old script:

    from pathlib import Path
    src=Path('explorations/five-track-audit/g49-subleading/d392/check_why_fail.py').read_text()
    exec(src.split('# 3. theta map.')[0])
    print(a2dd(VD(p,lp),VD(k)), 'target', 4*a)
    print(a2dd(VD(p),VD(k)))
    for L in (6,10,20,30):
        print(L,a2dd(VD(p),VD(k),y0=L**-2.,N=12))

Run from the repository root. The existing variable a here is the D392 kinematic contraction, *not* the coupling normalization a above. No correction was inferred from this failure. A dedicated actual two-A.27 pair calculation with spurious-pole-safe placements and full corners remains an excellent next falsification test if a result purports to be representative independent.

## 2. Why the macro soft theorem is informative but not a new result

The leading prefactor and first correction in [2205.00609](https://arxiv.org/pdf/2205.00609) (3.5),(3.7) give, at the lowest momentum degree, \(R_N=K_Ne^{2\pi i\tau}y^w[1+b_N/y+O(y^{-2})]\), \(w=N-4\), \(b_N=16C_1^{(N)}/\pi\), \(K_{N+1}/K_N=4\pi i\kappa\). With \(D_w=iy\partial_\tau+w/2\), the (3.9) physical soft relation gives
\[
\frac{R_{N+1}}{4\pi i\kappa y R_N}
=1-\frac{w}{2\pi y}+O(y^{-2}).
\]
It follows that \(C_1^{(N+1)}-C_1^{(N)}=-w/32\). In the topology-polynomial form (1.12),
\(C_1^{(N+1)}-C_1^{(N)}=N A_0 + A_1\). At \(N=4\), the physical soft test is just \(4 A_0+A_1=0\). The original paper's direct \(A_0=-1/32\) (6.13) then gives \(A_1=1/8\), regardless of \(A_2\). No knowledge of the next-to-leading four-point coefficient is needed. This is algebra implicit in that paper and D392 REVIEW-CLOSURE; not novel.

A useful quantitative measure of the failure in an independently computed physical one-soft amplitude is
\[
\lim_{y\to\infty}y\left[\frac{R_{N+1}}{4\pi i\kappa y R_N}-1+\frac{w}{2\pi y}\right]
=\frac{16}{\pi}\left[N A_0+A_1+\frac{N-4}{32}\right].
\]
At the already benchmarked \(A_0=-1/32\), this defect is \(16(A_1-1/8)/\pi\), independent of N. An unresolved common D404 S-ledger error \(\delta S\) shifts it by \(\delta S/(8\pi^2)\). This test is more directly targeted than fitting \(C_1^{(4)}\), which cannot distinguish single-mark and zero-mark defects.

In a covariant real frame define the dimensionless derivative components \(X=iy\partial_{\Re\tau}+w\), \(Y=y\partial_y\) on a weight-(w,-w) form. The connection term in \(X\) is the canonical U(1) transport; ordinary derivative at fixed T-covariant external tensor is only the charge phase derivative. Then \(2D_w=X+Y\), and the antiholomorphic derivative with the corresponding weight is \(-X+Y\). On \(R_N=e^{2\pi i\tau}y^w H(y)\), the latter gives just \(e^{2\pi i\tau}y^w yH'(y)\), of relative order \(1/y\) for a differentiable expansion \(H=H_0+H_1/y+\dots\). There is no leading \(y\) or first finite constant term. At \(N=4\), if one independently establishes fixed-charge soft axion response \(X R_4/R_4=-2\pi y+o(1)\) and the actual opposite-chirality insertion has no O(1) term, the desired chiral response follows by addition, **without assuming the physical dilaton soft theorem**. A finite constant deficit in the minus amplitude is a more direct control than the large chiral classical one. Section 1 makes this control concrete on the local diagrams, while openly leaving the physical soft-state completion unresolved.

The constant axion Page-charge phase follows from fixed charge. Its identification with the finite-momentum physical RR state still requires the potential source and the matching of degeneration regions. [MSV 1907.10632](https://arxiv.org/pdf/1907.10632) includes the separate RR potential disk tadpole in the doubled formulation; its regular field-strength insertions are not generally that potential. D346/AXION and D391/REVIEW-AXION already discuss this distinction. For a hard on-shell amplitude also include external-leg soft transport and all pole/contact terms. A vanishing contribution close to a fixed stub is not proof of a vanishing limit after integrating its neighbours.

## 3. Independent constant-dilaton calibration; what it does and doesn't fix

[Sen 2104.11109v3](https://arxiv.org/pdf/2104.11109) is decisive about the leading **measure** in a particular frame. Eqs. (4.46)–(4.50) exhibit \(g_o^{-10}\) from translations, \(g_o\) from dividing the actual rigid gauge coordinate volume, and \(g_o^{16}\) from expressing the R coefficients in the interaction-state basis \(\tilde\chi=g_o\chi\). These multiply to \(g_o^7\), hence \(N_0\propto g_s^{7/2}\). The proof uses the actual zero-mode/gauge integrations and the all-massive trace cancellation. It is not merely the scaling of the external four-graviton amplitudes in (1.2). The thimble multiplier is treated in §5 and is constant on the neighbourhood where this saddle persists.

At fixed string-frame collective coordinates and interaction-state coefficients, this implies
\[
\delta\log N_0=\tfrac72\,\delta\log g_s.
\]
In the transverse D404 complex single-insertion convention the NS part \(i V_{\delta\tau_2}/\sqrt2\) has \(\delta\Phi=2\pi i g_c\): indeed the independently calibrated weak metric perturbation has \(h=4\pi g_c e\) (D404 sign bridge) and \(\operatorname{tr}e=2\sqrt2\); the real dilaton conversion is \(\delta\Phi=\operatorname{tr}h/4\) in this normalisation. Multiplying by \(i/\sqrt2\) gives the stated variation. Accordingly the logarithmic prefactor mark is \(7\pi i g_c\). This matches the transverse NS ledger **without any reference to 1/8** and with the ghost factor counted once. The computation and its conditional interpretation were already presented in D391/PURE-SINGLE-MARK and D392/REVIEW-CLOSURE §2.

There are two important frame cautions:
* Sen (1.1) observes that changing the four-graviton result from string to Einstein frame removes \(g_s^{7/2}\) from the total leading coefficient. That conversion involves the external tensor, momenta, collective coordinates, and normalization. One may not add \(7\pi i g_c\) to the already converted full physical leading Einstein-frame coefficient. Likewise changing the representative from the transverse A.28 source to A.27 changes the trace map and pair contacts; the D404 A.27 NS ledger is \(8\pi\), not \(7\pi\).
* The derivative is of the *leading* prefactor after factoring the empty disk charge exponential. A subleading multiplicative vacuum normalization \(1+B/y+\dots\) has a derivative suppressed by \(1/y\) relative to the leading prefactor response; one does not need its value to test the first finite mark. This power separation presumes smooth asymptotics of the derivative, and the actual identification with the source; it does not bound a finite-momentum insertion outside the transported chart.

A complete constant-source proof would show the same integrated regulated density in Sen's physical \( \tilde\xi,\tilde\chi\) coordinates and in Agmon's chart as the source is varied. The global map, exceptional states and measure are precisely what are not known in D404/D405. The factor \(7/2\) is an independent desired measure response; it is not permissible to define the remaining projected correction as whatever number produces it, then call that a direct computation.

## 4. Why a background-independence theorem alone doesn't close the gap

[Sen, 2407.06278](https://arxiv.org/pdf/2407.06278) (published 2025), (2.1–4), derives the BV equation for each fixed background by pushing forward the open-string fields; the derivative in their BV integral vanishes when the integration is complete. Section 2 explicitly removes retained physical zero modes from internal propagators, restores the exceptional field contribution, and integrates zero modes at the end. Equations (2.6–8), (3.1) then combine target-space-connected instanton terms. This is important primary support for the correct chain architecture. It is not a formula for its field-dependent pushforward at a physical external source.

Schematic formal identity: let \(\rho\) be the BV semidensity, \(\Delta_{\rm tot}\rho=0\). In a smooth Darboux chart, an infinitesimal canonical transport with odd generator \(G\) has semidensity derivative \([\Delta_{\rm tot},G]\rho=\Delta_{\rm tot}(G\rho)\) (fix the direction of \(G\) with the chosen transport). Integrating over the open gauge-fixing Lagrangian \(\mathcal L_R\) gives
\[
\int_{\mathcal L_R}\Delta_{\rm tot}(G\rho)
=\Delta_{\rm closed}\int_{\mathcal L_R}G\rho
+\int_{\mathcal L_R}\Delta_{\rm open}(G\rho).
\]
The final term is an actual total-derivative boundary on a finite regulated open integration. In a complete, well-controlled cycle it vanishes after transport, or is canceled between matching cells. The derivative of the transported source density can also contain explicit variation of \(\rho\) and the physical insertion's cohomology class. Vanishing of the above boundary is not by itself an identity of the explicit insertion with the background parameter derivative.

This distinction can be made exact without string approximations. In a simple even coordinate \(x\) and its BV odd antifield \(x^\ast\), take the density on \(x^\ast=0\)
\[
\rho_j(x)=e^{d j}(1+bj)\frac{e^{-(1+bj)^2x^2/2}}{\sqrt{2\pi}},
\quad 1+bj>0.
\]
It has \(\Delta\rho=0\) with the flat Darboux \(\Delta=\partial_x\partial_{x^\ast}\), and a smooth complete canonical scaling \(x\mapsto(1+bj)x,\ x^\ast\mapsto x^\ast/(1+bj)\) at every \(j\). At \(j=0\), all choices of \(d\) have identical normalized density. The transport contribution to \(\partial_j\rho|_0\) is \(b(1-x^2)\rho_0=b\partial_x(x\rho_0)\); it integrates to zero on the whole line. Yet \(\int\rho_j=e^{dj}\), and the derivative is the arbitrary \(d\). On a finite cut \([-R,R]\) the transport contributes \(2bR\rho_0(R)\) and must be matched explicitly. This is an exact countermodel to an inference from fixed-source QME, regular measure transport of coordinates, or complete endpoint cancellation alone to the absolute source response. Here \(j\) is an external test parameter, not a dynamical BV scalar; the example does not contradict a genuine string Ward theorem in which the scalar source is identified dynamically. Its purpose is to isolate the missing hypothesis. The same freedom is present at first instanton order: a scalar multiplying a quantum-BV-closed first-order deformation, independent of BV variables, preserves the linearized master equation for each background. A full background-field relation excludes arbitrary variations of that factor, but the QME alone does not.

The older [Sen–Zwiebach hep-th/9311009](https://arxiv.org/pdf/hep-th/9311009) §4–8 treats the genuinely action-weighted measure in bosonic closed SFT, not the projected open instanton sector. [Sen 1711.08468](https://arxiv.org/pdf/1711.08468) explicitly uses the closed 1PI interacting equations of motion (3.24–26), avoiding a separate measure derivation, and works with marginal SCFT deformations. [Bergman–Zwiebach hep-th/9411047](https://arxiv.org/pdf/hep-th/9411047) the ghost-dilaton theorem treats the coupling shift rather than an ordinary marginal SCFT field. These results do not by concatenation prove the finite-stub open-closed superstring scalar insertion theorem on the D-instanton contour.

### Recent primary literature supplies a precise additional limitation

[Fırat 2612.39791](https://arxiv.org/pdf/2612.39791), (20),(21), derives the dilaton's topological weighting in closed bosonic theory and gives the bosonic open-closed extension with effective Euler degree
\[
\chi_{\mathrm{eff}}=2-2g-b-n_c-n_o/2 .
\]
Each open puncture contributes two quarter-turn boundary corners, explaining the \(-n_o/2\). The counting is consistent with NS/R-independent sewing: self-sewing two open punctures decreases the unpunctured Euler characteristic by one (whether adding a boundary or adding a handle and removing one boundary), while \(n_o\) drops by two. Sewing two components has the same additive result more generally; closed sewing costs two and removes two closed punctures. Thus the Euler weight respects sewing. But the derivation (21) is explicitly for \(2g-2+n_c+b+n_o/2>0\), whereas the **unmarked annulus** whose ghost-dilaton mark we want has \(g=0,b=2,n_c=n_o=0\), equality, and residual automorphism volume. The empty disk is also outside that inequality. The formal zero Euler degree does not establish their ghost/collective measure or its NS/R projected corner. Moreover, the R sewing picture jump and compensating vertical forms must still be addressed for the superstring extension. The numerical side terms in D405 are not recoverable just from this topological formula.

[Mamade 2612.39804v1](https://arxiv.org/html/2612.39804v1), §4 (4.3–5), resolves the superstring ghost-dilaton sign by a BRST-exact term and produces a convenient representative matching bosonic antighost forms. Decoupling presupposes consistent vertical integration and degeneration treatment; the paper points out that ghosts/PCO effects can invalidate a naive vanishing argument and need compensating contributions. It does not prove the physical A.28/A.27 soft dilaton on the open D-instanton annulus with an explicit projector. This recent adjacent result provides useful support for *why* the missing terms are plausible and an independent sign prescription, not the common finite coefficient.

## 5. Best remaining positive test

Proceed on the actual common regulated cycle using the same external-state transport for all of:
1. The chiral N=4→5 soft ratio, where vacuum \(A_2\) and the four-point NLO constant cancel.
2. The opposite-chirality source computation in §1, especially the two-A.27 DD fixture, all actual mixed matrices, and the terms where the soft particle consumes collective fermions or sees a moving pole. It is important to compute the actual RR/NS decomposition instead of merely subtracting two answer-fitted \(\delta\tau\) calculations.
3. The constant-source Sen normalization derivative in its string frame, checking the same 10+16+rigid-gauge coordinate pushforward and explicitly accounting for the external-leg and Einstein-frame changes. Retain the finite BV boundary term in each regulated cell and demonstrate that its pushforward cancels in the complete cycle.

If these three independent physical tests hold, the one-mark constant follows without a fit to 1/8. The local anti-source cancellation and the known measure derivative make this a sharper target and a useful independent review of D404/D405. They do not remove the common finite physical projected-chain gap. No direct full result or new mechanism of D3 half-order cancellation follows.

Run check_independent_route.py for the real pair algebra, κ1 distinction, source-residual and opposite-chiral normalization and the BV countermodel. The script verifies these exact algebraic identities, not a worldsheet integral.
