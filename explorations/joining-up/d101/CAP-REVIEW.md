# D101 · Check of the two-cap threshold

27 December 2026. AI mathematical review of [APERTURE](APERTURE.md) and the steps it uses from [TRADE](TRADE.md). I received the claim before reading the argument. No specialist or priority assessment.

**Verdict.** Both orders hold at fixed fractions strictly on either side of w in the specified model. I tried to defeat the bound by retaining cross terms across the aperture, by resolving a thin strip near its edge and by using poorly conditioned combinations of the restricted modes. None changes the orders. The modes must be freely selectable before the trial, the density fixed and bounded, and the score averaged over all outcomes.

## Checks on the radiation pattern

The squared difference of two unit dyads in the transverse plane is twice the squared sine of their mutual angle. The projected cross product gives the numerator in APERTURE. Its zero set for distinct axes has zero area. The dyad trace subtraction drops out. Only the two moving poles obstruct a derivative bound.

I reran [aperture.py](aperture.py) and checked the two small-angle constants analytically. Put z=|q_z| and c=0.6. For a pole tilted by t, the missing belt's azimuthal mean of the squared difference divided by t² tends to 1/(1−z²), uniformly on the belt. Its integral is atanh c = ln 2. The full value is ln(2/t)+1/2+o(1), leaving ln(1/t)+1/2+o(1) on the caps. For equatorial axes the integrand on the caps tends to

    2z² / [1−(1−z²)cos²φ]².

Its azimuthal mean is (1+z²)/z, by integrating with the tangent substitution. Integration from c to 1 gives ln(1/c)+(1−c²)/2 = 0.8308256238. Both agree with the reported limits.

## Converse

For general outcomes one can approximate the comparisons by simple functions as in TRADE. For each resulting block replace the comparison by the projection onto the leading r eigenvectors of the positive block. This can only increase its score. The joint test B now satisfies 0≤B≤I. In particular the exterior and its complement may interfere in B even though they are orthogonal before the test.

Choose a fixed gap to the edge so that the mass w' outside the retained exterior K is below η. This is possible since the edge has zero probability. On K the displacement increment is at most C√b times angular separation, also after arbitrary complex mode selection. A mesh in K thus needs O_ε(1+b) coherent lines to lose vector norm at most ε. Projecting onto the lines handles phases since the lost norm squared at one angle is 1−exp(−squared displacement difference). With N lines, the compressed effects have total trace at most N. The unnormalised angular reduction after compression is bounded by the restriction of D to K. Thus

    ‖√B Ψ_K‖² ≤ 2ε + Nr ‖D‖,
    ‖√B Ψ‖ ≤ √w' + ‖√B Ψ_K‖.

Taking 2ε smaller than (√η−√w')² leaves a positive constant. This rules out a gain from coherent cross terms or a shrinking strip. The general TRADE converse still applies because any aperture subspace is an allowed full-sphere subspace of the same dimension. Its gradient estimate uses the weights 2/[(ℓ−1)(ℓ+2)] with total projection weight at most m, independent of the aperture.

## Attainment

- In tangent coordinates the gradient of azimuth about q is (q×n)/[1−(q·n)²]. Multiplication by the derivative of the polarisation sinusoid leaves full rank for the two tests off the stated exceptional curves. Fix the retained compact set before smoothing. Shrinking the two disjoint averaging discs gives uniform convergence of the first derivatives there. Normalising the tests only rescales the two noise constants. A finite patch list suffices even if the pair of azimuthal readings has multiple distant inverses.
- The physical harmonic vectors exist in the real tensor space. Integrate F against each harmonic and divide by √λℓ. The Gram expansion gives orthonormality and the diagonal sum 1/2 gives completeness on F(n). For T=P_L H the range of its adjoint is precisely the cut span. Thus T V_L=T and ‖T‖≤1. Applying T to orthonormal homodyne data yields noise covariance T T*/4. No inverse of a small singular value occurs. Calling these data “noisier” is unnecessary. One can add independent Gaussian noise of covariance (I−T T*)/4 if isotropic errors are desired.
- At small d the discarded field costs at most C_K d. Choose the small-distance cutoff and minimum L so that the logarithmic lower bound absorbs this cost. From c/L up to that cutoff the mean separation is at least a constant times √b/L. Beyond the cutoff, compactness and ⟨Δ,P_∞ HΔ⟩=‖HΔ‖² give a uniform positive separation before multiplying by √b. The finite projections converge uniformly there by a finite net and contractivity. Hence the distant union bound costs O(b ln L exp(−c' b/L²)). For closer axes the upper and lower increments of T F scale as d√ln L. A maximal net on K inherits the same packing upper bound as the ambient sphere. These facts suffice for the Gaussian comparison in TRADE.
- Restrict the normalised hard cell vectors to the retained set before scoring, normalising each nonzero piece. The full cell projection then captures arbitrarily close to its mass. The lost projection is bounded by multiplication by the missed region, so the diagonal estimation law pays for all omissions. Count the original cells to bound rank even if their intersections have tiny area. Outside the retained set the test can score zero. This argument uses no conditioning of the incident denominator.

The supremum statement allows the rank bound to depend on the target. The strict-gap argument does not decide the minimum rank to reach exactly w at each large finite a. It also gives no detector construction with a finite collection time.
