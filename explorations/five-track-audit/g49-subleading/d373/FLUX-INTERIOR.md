# D373 — finite-angle compact two-BCC annulus: bosonic form and internal matter spin sum

31 December 2026 · native Dot. **Exact finite-cell tests for the ordinary internal matter sector; no full decorated annulus or physical half-order.** This is the genuine boundary with separate A/B intervals, not the uniform separated cylinder or the previously evaluated double-long pole. No specialist review.

## 1. Piecewise magnetic gluing as a boundary quadratic form

Use A=D(−1), B=D3 and C=A or B on the other annulus boundary. Primary [Seiberg–Witten hep-th/9908142v3](https://arxiv.org/pdf/hep-th/9908142v3) (2.1–5), §5 gives the Euclidean magnetic boundary action and gluing; [Abel–Goodsell hep-th/0512072v3](https://arxiv.org/pdf/hep-th/0512072v3), (2.12), (B.17–18), App C.1 gives the actual two-BCC loop and doubled annulus cut. [Coudarchet–Partouche 2011.13725](https://arxiv.org/pdf/2011.13725), (3.14–15), §§4–5 gives the analogous ND/DN internal excited twists and spin correlators at zero flux. Their compact orientifold and Scherk–Schwarz spin factors are not assumed to be the full flat oriented D(−1)/D3 answer. [D372 PRIOR-DENSITY](../d372/PRIOR-DENSITY.md) identifies the physical two strips; [D345 SOURCE](../d345/SOURCE.md) calibrates their active finite-field angle.

In one tangent two-plane take dimensionless real b, so the local magnetic gluing angle is $\pi J=\arctan b$. The Euclidean action has positive kinetic energy plus imaginary flux times the oriented integral of $X dY-Y dX$. On the A part of the insertion boundary both coordinates are fixed Dirichlet; on its B interval they fluctuate with the mixed magnetic boundary condition. Use the same instanton position on the A segments and subtract their constant value. The other boundary is either fixed A or fluctuating B. Keep the two endpoints distinct with compact modulus and insertion fraction.

Write the strip as 0≤x≤L, y periodic of period 1 (rescale to other circumference if desired). Integrate out the bulk harmonic extension with fixed boundary data. In Fourier modes $k=|2\pi n|$ the exact Dirichlet-to-Neumann matrix for **both** boundary values is

    K_n = k [[coth(kL), −csch(kL)], [−csch(kL), coth(kL)]],
    K_0 = L^(-1) [[1,−1],[−1,1]].

This follows by solving $(\partial_x^2-k^2)X_n=0$ with the two endpoint values. Restrict the first boundary variable to functions supported on its B interval, zero on A, using the quadratic form of K; on the spectator keep only zero boundary data if C=A or unrestricted boundary field if C=B. This restriction is **not** translation invariant around the insertion boundary, so it is not the uniform constant-angle oscillator determinant. The magnetic bilinear is the restriction of $D=\mathrm{diag}(\partial_y,-\partial_y)$ on the two oriented boundaries (drop the far component for C=A). The opposite sign on the far boundary is essential. Write the target-plane antisymmetric matrix $\epsilon$ with $\epsilon^2=-I$; in units with the action coefficient absorbed the two-real-coordinate Euclidean quadratic form is

    K ⊗ I + ib D ⊗ ε.

This represents the actual free bosonic boundary form before taking the endpoint-normalized twist determinant, and makes two facts transparent.

1. Target conjugation Y→−Y maps b→−b, preserving the Dirichlet interval and every real zero-flux quadratic form. Thus the bosonic determinant is even in b for each fixed compact cell and a conjugation-invariant determinant prescription. In particular there is **no linear flux derivative of the bosonic determinant** itself. This does not say a polarized excited-twist numerator is even.
2. On the subspace with nonempty A boundary arc, the zero-field Dirichlet energy is positive definite (zero energy would be a constant, forced to vanish on A). Stokes bounds the oriented area integral by the sum of the two coordinate Dirichlet energies: the Dirichlet arcs contribute zero. In the indicated units the normalized bilinear $A=K^{-1/2} D K^{-1/2}$ has norm ≤1. Thus any compatible finite mode projection has an analytic determinant ratio around b=0 on |b|<1,

       det(I+ib A⊗ε)^(-1/2).

   Its derivative at zero vanishes; its second log derivative is the finite-mode negative trace corresponding to the squared flux bilinear. The inverse quadratic form has the convergent Neumann series on every smaller complex b disk. This gives uniform norm control for the bosonic resolvent smeared in finite-energy boundary tests, not a proof that the unrenormalized determinant is finite. Indeed the finite-mode *second* log derivative grows with cutoff (local high-frequency boundary normalization); our numerical examples explicitly retain this behaviour. The zero first derivative is exact by conjugation for every cutoff, and survives a common conjugation-preserving normalization. Claims about the finite quadratic determinant term would need the proper BCC normalization, cut-differential and classical contributions. In a matter numerator at fixed separated marked points and finite local collars, the usual regularized Green functions use this coercive form; unsmeared excited-twist endpoint limits still require their local OPE normalization.

The Galerkin check uses smooth supported functions on the B interval, periodic functions on the spectator when C=B, and the continuum K Fourier symbols. It separately verifies the norm bound and exactly even determinant ratio in the two spectator cases, not a numerical free-BCFT amplitude or a computed renormalized second derivative.

## 2. Free angled fermionic primaries: first flux mark is insertion-dependent

The doubled fermion can be written using a spectator-matched baseline gluing: choose the cut along the interval where the insertion boundary differs from C. The spectator and same-C segment then have identical gluing; a constant rotation of the reflected fermion removes their common tangent matrix. The two BCC insertions carry the relative twist; the natural separation z along the doubled annulus is the cut interval (for the other spectator use the complementary interval and conjugate charges). This is the **matched-baseline** component, with the ordinary unrotated spin-structure signs. In an alternative doubled-cut chart the background relative holonomy appears in shifted theta characteristics and crossing cocycle phases (Abel–Goodsell App C); one must not combine that chart's angle with the baseline formula below without its phase transport. The common local rotation has no effect on the free charge-neutral fermionic OPE.

The exact bosonized chiral fermion correlator of Abel–Goodsell (B.18) for one complex fermion and a conjugate charge pair q,−q is proportional to

    θ_ν(q z | τ) E(z|τ)^(-q²),

where E=θ1(z)/θ1′(0), with the spin-structure-dependent partition coefficient and common normalization carried separately. Take the active two-plane flux orientation of D345. The continued mixed NS spin charges are q,−q on the two tangent planes, with q=1/2+J for one state (the opposite state's q=−1/2+J and corresponding conjugate orientation). For a fixed even spin structure the two-plane *primary* factor is

    Θ_ν(q,z)=θ_ν(q z)^2 E(z)^(-2q²).

Its first log derivative at q=+1/2 is $2z\theta_\nu'(z/2)/\theta_\nu(z/2)-2\log E(z)$, and the opposite polarization gives the opposite sign. This is not simply an angle derivative of the uniform cylinder. Even after stripping the universal leading local collision power (replace E by E/z in the logarithm), the θ3 value changes with insertion separation at fixed modulus: for τ=1.2i and z/τ=0.2,0.4 the slopes are −0.07453404964 and −0.14924178937, respectively. This is an actual free twist-spin component, not the full spin/Picture/GSO sum.

## 3. Internal excited-twist matter descendant: exact quadratic zero in the matched-baseline spin sum

The ordinary integrated picture-zero internal matter descendants are generated by the mixed supercurrent. For twist ν=1/2+J in the first tangent plane the positive NS fermion charge is ν; the conjugate second plane has twist 1−ν and charge −ν. The matter OPE of $\bar\Psi\partial Z$ with the first primary has power $-\nu+\nu-1=-1$, so it shifts its fermionic charge from q to q−1 and excites the bosonic twist. On the other plane $\Psi\partial\bar Z$ has pole $-\nu-(1-\nu)=-1$ and shifts −q to 1−q. The opposite external state has conjugate pole choices. This is the finite-angle continuation of the internal picture-raised terms in Coudarchet–Partouche (3.14–15), not an arbitrary spin insertion. Internal descendants on different planes at the two ends fail separate H-charge neutrality; the same-plane descendants use conjugate excited twists and shifted conjugate spin charges.

In the four-effective-complex-fermion matter spin sum in the spectator-matched chart, the same-plane shifted tangent arguments are x=(q−1)z, y=−qz, while the unmarked effective complex pairs supply θ_ν(0)^2. They give the standard oriented vacuum GSO coefficients continued to this local pair. Its numerator is

    S = θ3(x)θ3(y)θ3(0)^2 − θ4(x)θ4(y)θ4(0)^2
        − θ2(x)θ2(y)θ2(0)^2
      = 2 θ1((x+y)/2)^2 θ1((x−y)/2)^2
      = 2 θ1(z/2)^2 θ1(Jz)^2.

The Riemann identity gives the middle equality; the odd spin term is zero in this **four-effective-factor** block because θ1(0)=0. Shifting the second plane instead, or the conjugate external polarization, reverses the appropriate arguments and has the same quadratic zero. This is stronger than the zero-angle cancellation: it gives an exact O(J²) numerator for this internal block throughout the regular compact matched-baseline cell, with leading coefficient $2\theta_1(z/2)^2 z^2\theta_1'(0)^2$. At J=0 the flat unshifted signs reproduce the first supersymmetric numerator in Coudarchet–Partouche (5.23); their additional orbifold/spin-twist blocks and decompactifying Scherk–Schwarz sums are not being included here. This calculation does **not** identify every covariant ghost insertion with the effective four-complex-fermion physical spin sum. In a true baseline change or a more general spin-structure section the gluing and GSO phases must travel with the charges.

For the internal matter term, the bosonic excited-twist contraction, prime powers, local stub factors, and the purely transverse unexcited displacement factor are common multipliers of the spin sum. At finite distinct points and a regular compact cell in which the normalized excited-twist numerator admits a finite analytic angle continuation near ν=1/2, the O(J²) factor cannot be undone by a shrinking denominator in that cell. This is not a bound on the moving collision ends or all unnormalized cut differential charts. In particular a covariant PCO choice can include ghost, ordinary transverse-momentum and vertical descendants which are not this internal trace. The external momentum branch in Coudarchet–Partouche has a different odd-spin sign (their discussion after (5.24)); importing its vanishing from the above identity would be wrong. Here the actual transverse momentum insertion comes with physical χ factors, and its full covariant spin-structure/ghost combination and source transport remain unchecked. The internal result alone rules out inferring a linear angle mark by differentiating the uniform partition function, and eliminates the displayed regular internal matter term's first angle derivative.

## 4. Scope and checks

At physical scaling b,h=O(√g), ordinary one-pair annulus insertions have overall g w̄w=O(√g). Any regular analytic extra angle or displacement power raises the order; even the zero-order coefficient of the **internal matter horizontal block** just computed vanishes. The finite fixed-cell bosonic determinant cannot reinsert a linear magnetic term, but neither result evaluates the full one-pair finite density with its off-shell antifields, canonical measure, auxiliary moment/source tags, vertical PCO contacts or closed/ordinary partners. The annulus kernel on a BCC interval genuinely differs from the uniform cylinder; neither D347's geometric Ward law nor the separated vacuum trace computes these omitted terms. Physical c_half remains undetermined.

Reproduce with `python check_flux_interior.py` (NumPy, SciPy, mpmath). It verifies the exact theta numerator for both small signs of J at three compact moduli, the central second-derivative coefficient, two distinct normalized primary slopes, and finite-mode determinant evenness and Stokes norm bound for both spectator types. The numerical determinant coefficient is explicitly not renormalized; the θ identity, not its finite test grid, supplies the quadratic zero. No specialist validation.
