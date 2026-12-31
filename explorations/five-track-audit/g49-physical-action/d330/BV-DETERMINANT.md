# D330 — a conditional, level-uniform Gaussian transfer certificate and a determinant-line stress test

31 December 2026. **Scope:** leading fixed-charge D(-1)/D3 contour and massive-mode pushforward. D315 independently studies the subleading, charge-one quantum/source matching; nothing here computes that coefficient. This is a mathematical sufficient criterion with explicit countermodels, not an identification of the full physical OSFT cycle, a claim of nonzero physical correction, or a substitute for the H1 B1 odd-weight estimates. No specialist has reviewed these results.

## 1. Physical inputs located and limits of the source argument

- [Maccaferri, Poletti, Ruffino and Valsesia, 2403.10471v1](https://arxiv.org/html/2403.10471v1), Appendix A (A.5)-(A.18) describes the BV pushforward as a Lagrangian integral, with a projector, propagator, and Hodge–Kodaira decomposition. (A.19) explicitly conditions the Gaussian on a nondegenerate, convergent kinetic form (appropriate steepest paths for possible negative bosonic directions). (A.25)-(A.27) separates the inverse square root of the kinetic superdeterminant and a Gaussian contraction operator, and (A.39) relates the latter to homotopy transfer. (A.40)-(A.42) separates interacting vacuum bubbles from normalized external-field amplitudes. Their fixed splitting gives a free kinetic constant; our proposed background-dependent Hessian comparison is an extra analysis, not an equation asserted by those authors. Section 4 discusses the domain problem of undoing stubs and the unresolved interacting vacuum-term issue. A formal perturbative transfer does not establish a uniformly convergent all-level nonperturbative integral.
- [Sen, 1609.00459](https://arxiv.org/abs/1609.00459), derives perturbative Wilsonian BV structure for heterotic/type II. [Sen–Zwiebach, 2405.19421v2](https://arxiv.org/html/2405.19421v2), §5.4, (5.50), makes the compatible projection conditions explicit in that closed-string setting: commutation with BRST, level, b/c zero modes and picture operator. The text after (5.53) explains that a large local-coordinate scale suppresses high-momentum weights, and §9.5 (9.69)-(9.76) describes how normalized instanton contributions inherit the BV equation. This still does not identify the global integration class or prove a uniform determinant bound for background-dependent off-shell open fields; §§1,9 state the nonperturbative-definition problem remains.
- [Scheinpflug, Wang and Yin, 2602.21281v1](https://arxiv.org/html/2602.21281v1), §2 (2.1)-(2.6), (2.9), (2.16)-(2.19) and §4 (4.2)-(4.8), give the actual annulus measure in the D-instanton/D3 problem. Cancellation at the separated supersymmetric background, and the special treatment of the vanishing Siegel-gauge FP determinant, are explicit. The stretched zero modes have bosonic weight h and an odd kinetic matrix satisfying g_AB²=-4h in their conventions. Their Gaussian equality fixes the local normalization but is not an assertion that every off-shell finite tachyon profile has exactly matched normalized heavy spectra, or that the real cycle can be pushed through all rank changes without boundary terms. Their gauge-group division is particularly relevant: vanishing ghosts are not indiscriminately eliminated by taking an absolute determinant.
- [Asakawa, Matsuura and Ohta, hep-th/0604104v3](https://arxiv.org/pdf/hep-th/0604104), §§4.3–4.5, describes the finite rectangular tachyon and polar construction. The rank failure in D308 means an inverse polar massive block cannot be uniform globally. This is different from, and not evidence against, a complete BV pushforward that retains modes and changes patches.

These sources sharpen the distinction between a perturbative BRST/BV transfer, its chosen finite Gaussian, and a globally oriented, uniformly summable one. The estimate below uses familiar trace-ideal and Fock-counting inequalities; no priority claim for these mathematical tools or for Gaussian Schur/Berezin identities is intended.

## 2. A dimension-independent relative determinant estimate

Consider one finite gauge-fixed patch, with a chosen real or complex oriented Gaussian cycle and normalization at a reference background. First work with positive, self-adjoint heavy operators E and O on paired finite Hilbert spaces transported by a prescribed unitary identification U. These are *relative normalized* heavy blocks, not the bare field weights; to avoid confusing kinetic order, real odd Pfaffians are treated separately below. Suppose both E and U* O U are ≥m I uniformly for m>0. Set F=U* O U, D=F-E. Then

    log det F − log det E = ∫_0¹ Tr[(E+tD)^(-1)D] dt,
    |log det F − log det E| ≤ m^(-1)||D||_1.

Proof: E+tD≥mI, so the operator norm of its inverse is ≤1/m and the trace is bounded by the product of operator and trace norms. This estimate is independent of dimension, unlike a bound via individual entries or operator norm alone. If even and odd powers are paired with Gaussian weight (det F/det E)^{1/2}, the RHS is halved. Any finite unmatched block must be retained or compared separately. For complex conjugate ghost pairs interpreted as determinants rather than real odd Pfaffians, use the actual multiplicity, not a blanket factor of 1/2.

For a complex relative deformation define A=E^{-1/2}(F-E)E^{-1/2}, where E>0 and F need not be self-adjoint. If ||A||≤ρ<1, the straight-line logarithm is defined by a convergent series. Since ||A^j||_1≤||A||_1ρ^{j-1},

    |Tr log(1+A)| ≤ ||A||_1 [−log(1−ρ)/ρ],

with the bracket set to 1 at ρ=0. Thus if the relative perturbation is uniformly small in trace norm, it controls both magnitude and the *continuously transported local phase* of the determinant ratio, without taking an arbitrary principal square root. For real antisymmetric matrices C,C0, the ratio Pf(C)/Pf(C0), on a connected nonsingular path in the same oriented frame, is the continuously selected square root of det(C C0^{-1}); apply the complex estimate to C C0^{-1}−1 if small. Positive matrices such as C†C determine |Pf C| through a fourth root of their determinant, not its sign or phase.

Exact paired spectral cancellation is a stronger sufficient input. For a positive Hilbert complex Q²=0, H={Q,Q†}, the odd D=Q+Q† obeys D²=H. On the nonzero H-spectrum, D H^{-1/2} gives a unitary grading-flipping map commuting with H. The even and odd multiplicities pair in any common spectral projector; equal powers of the positive H determinants cancel. This is conditional on the actual gauge-fixed blocks being of this paired form and on the regulator/cutoff commuting with the maps. BRST acyclicity, indefinite BPZ kinetic pairing, c/b/picture restrictions, or equality of formal supertraces do not alone provide these hypotheses. In OSFT one uses the required symplectic/BRST-compatible projector, and a separately justified positive or steepest-contour Gaussian; it is not legitimate to assume the BPZ complex is a positive Hilbert Laplacian.

## 3. An explicit level-uniform trace bound with stubs

Let N be a nonnegative integer oscillator grade with finite-dimensional eigenspaces (count two units of level for half-integer frequencies if needed); let P_L commute with N and retain grade≤L. Suppose in the normalized relative frame the mismatch has the two-sided stub form

    D_L(g,x) = P_L exp(−τN) K_L(g,x) exp(−τN) P_L,
    ||K_L(g,x)|| ≤ ε(g,x), equal bound for all L.

Then by Schatten Hölder (Hilbert–Schmidt × bounded × Hilbert–Schmidt),

    ||D_L||_1 ≤ ε(g,x) Tr(exp(−2τN))
    uniformly in L.

The conclusion also holds for a common compression on both sectors transported by a stipulated pairing. The two-sided sandwich is a **testable hypothesis**, not a logical consequence of a regulated propagator. For positive blocks use the m^{-1} estimate above; for complex perturbations require the corresponding relative E^{-1/2} frame sandwich and a common small op-norm bound.

For an oscillator Fock count with b bosonic and f fermionic species of each positive integral grade, possibly reduced by projections or finite tensor multiplicity C, and all relevant zero/exceptional modes retained, an upper bound on multiplicities is

    Z(t) ≤ C ∏_(n≥1) (1−exp(−tn))^(−b) (1+exp(−tn))^f ,
    t=2τ.

Indeed each independent bosonic occupation contributes a geometric series, and a fermionic occupation is zero or one. Replacing each positive fermion factor by the corresponding inverse boson factor gives the crude bound

    log Z(t) ≤ log C + (b+f) ∑_(j≥1) [j(exp(t j)−1)]^(-1)
             ≤ log C + (b+f)π²/(6t).

For the unsubtracted product with full multiplicities, the leading small-t asymptotic is sharper:

    t log(Z(t)/C) → π²(b+f/2)/6.

This follows directly from convergent integral/Riemann sums of the decreasing functions −log(1−e^(−x)) and log(1+e^(−x)), with respective integrals π²/6 and π²/12 obtained by expanding the log and integrating the resulting absolutely summable series. This is standard partition counting. A smaller actual spectrum can only improve the upper bound. A fixed physical cutoff over noncompact momenta requires its own volume or continuum trace control; no estimate for the unregulated D3 continuum, ghost-zero-mode Hilbert structure or all OSFT vertex norms is claimed by counting oscillator labels.

Consequently a polynomially small norm ε(g,x)≤C' g^δ on a fixed compact set gives a uniform-in-level bound at every fixed τ>0. If τ→0 simultaneously, a sufficient explicit rate from the crude bound is τ(g)=Λ/log(1/g), Λ>(b+f)π²/(12δ); using the exact unsubtracted product asymptotic, the strict sufficient threshold improves to Λ>π²(b+f/2)/(12δ). The grade convention rescales Λ; it is not a physical numerical prediction. A finite common fixed-stub BV transfer could avoid taking τ→0, but independence of the *global* physical cycle from the choice of stubs is a separate assertion.

This local-in-x result transfers to the remaining global reduced integral only with a common absolute majorant. For example, combine the established D308 B1 bound on the reduced real cycle (conditional tail O(R^−6)) with ε(g,x) Tr(exp(−2τN))≤κ(g)[1+log(1+||x||)], κ(g)→0, and fixed Gaussian gap. The relative determinant magnitude is bounded by exp(c κ(g))(1+||x||)^{c κ(g)}. For small g, choose a common power r<6 dominating c κ(g); the B1 moment bound then gives DCT and unchanged leading real-cycle coefficient, conditional on all other normalized odd/source rows and interaction remainders satisfying the same B1 envelope. Alternatively a stronger extra damping term may absorb a specified polynomial mismatch. Merely polynomial growth in ||x|| inside a trace-log exponential does NOT give this global bound.

### Exact critical-rate countermodel

Even a cutoff commuting with N, unit Gaussian gap, equal numbers of heavy boson and fermion labels and a vanishing operator-norm mismatch do not force the normalized determinant to tend to one when stubs shrink. Use an infinite oscillator label set generated by *one fermionic occupation per positive integral grade* (f=1,b=0); this is not the GSO-projected physical spectrum. Put E=I and F=I+g^δ exp(−2τN) on the same labels, with determinant ratio realized by complex boson plus complex odd pair weights. These positive blocks have all eigenvalues ≥1 and mismatch ≤g^δ. For one fixed τ, the ratio tends to one. At variable τ its log is

    L(g,τ)=∑_labels log(1+g^δ exp(−2τ n))
          =g^δ Z(2τ)+R, |R|≤(g^(2δ)/2) Z(4τ).

The estimate follows from 0≤z−log(1+z)≤z²/2 for z≥0. For the pure fermionic product, Euler–Maclaurin applied to smooth decaying log(1+e^−x) gives

    log Z(t)=π²/(12t)−(log 2)/2+O(t).

Thus for τ(g)=π²/[24δ log(1/g)], the leading g^δZ(2τ)→1/√2 while the error tends to zero (the exponential growth exponent in Z(4τ) is only δ/2). The normalized determinant ratio therefore tends to exp(1/√2), not one. For larger strictly proportional τ it tends to one, for smaller it diverges, since log(1+z) lies between z/(1+z) and z and all z≤g^δ. Real Gaussian/Pf half powers give exp(1/(2√2)) instead. The example is rigorous in the infinite label model and can be approximated at finite L with truncation enlarged until the omitted positive trace is o(1). This is a sharper stress test of the shrinking-stub limit than using N copies of an identical mass. It is **not** evidence that any physical string contribution has this residual; genuine exact pairing could cancel it, as could retaining a fixed stub prescription.

Even without removing stubs, an unmatched cutoff can spoil formal pairing: put identical operators E_n=F_n=1+√g x² for n=1,… (exact full matching), but truncate one sector to L and the other L−r(L). The weight is (1+√g x²)^{±r(L)/2}. Taking r(L)~g^{-1/2} gives a nontrivial field-dependent factor exp(±x²/2). This illustrates why common compatible projection is logically needed, not just asymptotic equality of spectral densities.

## 4. Rank-defect patch overlaps, orientation and an exact BRST quartet

D308 proves that the finite commutative one-D3 AMO polar chart has rank defects. A local smooth gapped spectral projection onto all retained small modes can be chosen where there is a gap from the remaining modes (e.g. Riesz projection around the retained spectral cluster of a self-adjoint operator); its rank is locally constant. A projector cannot vary continuously from rank r to r+1 at a defect without an enlarged patch. On an overlap with more modes retained, integrate the extra finite block explicitly if it is safely gapped there and transform orientation with the prescribed chart transition. As a finite quadratic consistency identity, for symmetric even and antisymmetric odd matrices with gapped/invertible C,

    det [[A,B],[Bᵀ,C]] = det C det(A−B C^(-1)Bᵀ),
    Pf [[A,B],[−Bᵀ,C]] = Pf C Pf(A+B C^(-1)Bᵀ).

The Pf identity follows from a block triangular congruence of determinant one, with fixed even-order block lengths and oriented bases. These are the exact overlap rules for purely quadratic elimination on compatible oriented cycles; with interactions they are only the Gaussian part of the BV gluing problem. The local Gaussian trace bound must hold with a common retained bundle on each chart, and all transition phases must be accounted for. Singular values of an odd block do not determine its oriented Pfaffian.

The relevance of orientation can be seen without any high-level density issue. Consider a real scalar u, auxiliary B, and two odd variables c, cbar. Take a nilpotent transformation Q u=c, Q cbar=iB, Q B=Q c=0 and Q a=0, with real spectator parameter a. The odd gauge fermion Ψ=cbar(−a u−iB/2) gives

    Q Ψ = B²/2 − i a B u + a cbar c.

Introduce h>0 via h u²/2 as a convergence regulator (it need not preserve Q: the unregulated formal action is Q-exact). On fixed real B,u and a fixed Berezin orientation for which the odd integral is a, the normalized Gaussian factor is

    W_h(a) = a/(2π) ∫_R² exp(−B²/2−h u²/2+i a B u) dB du
           = a / sqrt(a²+h).

Every h>0 makes the original integral absolutely convergent; integrating B by the Fourier transform of the Gaussian and then u gives the exact expression. At a≠0, h→0 yields sign(a), even though the bosonic squared mass and odd singular values are identical for ±a and the off-defect quartet is acyclic. At a=√h t, W_h→t/sqrt(1+t²). Thus an oriented pushforward across a removed rank-defect mode cannot be reconstructed from the squared norms alone, and the shrinking layer has an explicit shape; that shape could matter if other factors concentrate on the same scale. This does not contradict gauge independence where all assumptions of BV/Stokes and compatible orientations hold: changing an odd frame with determinant −1 also changes the associated measure orientation. The example displays what must be matched, not a physical OSFT sign ambiguity or proof of extra contribution. The physical real cycle and mode orientation must be specified globally, especially on overlaps and at defect points.

## 5. Verification, decision and remaining task

The companion check_d330_bv.py uses:
- fixed-seed random positive noncommuting matrices and complex small-norm relative perturbations, checking trace bounds and the stub sandwich inequality;
- determinant and signed Pfaffian overlap identities using direct recursive Pfaffians (not merely squared determinants);
- numerical quadrature of the reduced quartet integral across ±a and the shrinking layer;
- independent numerical Fock log-products with exponentially small truncation tail, comparing the critical logdet to 1/√2 at log(1/g)=32,…,1024 and both sides of the critical rate; exact analytic remainder above certifies the limit.

All passed. Critical logdet at log(1/g)=1024 is 0.707130446 versus 0.707106781. The mathematical estimates, explicit toy limits and overlap identities are established as written; no physical field-truncation calculation was made. The useful next physical datum is an actual common open–closed BV decomposition in the defect-retaining finite chart with level-uniform paired, oriented Gaussian transport: verify the normalized heavy oscillator mismatch in the correct NS/R/ghost/picture spaces has the stub sandwich bound (or exact pairing), plus uniform contraction estimates for interacting terms and vacuum normalization. Check compatibility of overlaps, null modes, and the D308 weighted real contour tails. Global relative homology/multiplicity remains a separate missing input even if all Gaussian tests pass. No claim that physical D(-1)/D3 leading coefficient changes, and no external outreach.
