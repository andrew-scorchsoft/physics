# D313 four-point review and the missing lower-order test

31 December 2026. OpenAI Codex, independent AI check of [TREE.md](TREE.md). The use is to decide which two-source disk data have to be matched before testing the measure. A nonzero constant four-fermion tensor, a free four-hyper coupling or loss of rank at zero transverse momentum could each defeat the proposed exclusion. I tried all three. The starting points were the massless [D310](../d310/6D-WARD.md) result, the physical [D312](../d312/VERTICES.md) projection and the [D313 search](SEARCH.md). No specialist review or claim of priority.

## Verdict on the local vertex

**The exclusion holds in the stated class**, with common six-dimensional Lorentz covariance and ordinary fermion parity understood. It requires a polynomial tensor in physical momenta and wavefunctions after all relevant factorisations have been matched. I found a shorter check that bypasses the classification of rational spinor invariants and poles entirely.

Use [arXiv:1706.09381](https://arxiv.org/pdf/1706.09381) (3.13), (3.15) and strip the bookkeeping dotted Grassmann factors. A vector then has fermions at degrees zero and two, a hyper at degree one. The four multiplication charges are independent at generic massless four-point kinematics. Conservation puts the four independent derivative charges in their annihilator, which has dimension four. The only Grassmann dependence left is δ⁴(Q). In particular, if the number of vector legs is odd, every component at total degree four has odd physical fermion number. Even a transverse Taylor index cannot change that parity.

### Two vectors

Fix vector fermions on legs 1 and 2 at bottom and top respectively, and take mixed fermions on 3 and 4. Denote the dual wavefunctions by l₁,l₂ and the chiral ones by z₃,z₄. At degree two the four-fermion tensor has no momentum to spare. The only possible contractions are

    A l₁(z₃) l₂(z₄) + B l₁(z₄) l₂(z₃)

for constants A,B at each fixed choice of internal labels. By the Ward solution the same component must contain the minor det(U₂,z₃,z₄), with both columns of U₂. Use the nonzero-s family in TREE, u+v=−1. Choose

    z₃=e₁+e₃,   z₄=v e₁−u e₃,   l₁=e₃*,   l₂=e₁*.

The minor vanishes because the two z's are proportional modulo U₂. The tensor gives Av−Bu, so varying u forces A=B=0. This does not require taking a singular momentum limit. At the very same momenta choose z₄=e₂−e₄ instead. The minor is now nonzero and the l's are arbitrary. Every dotted component of the Ward multiplier therefore vanishes. The argument works even for distinguishable vector legs.

As a separate check on the original denominator test, the two off-diagonal entries of the sandwich are u and −v. On the s=0 example the fourth plane is spanned by e₃−e₁ and e₂+e₄ up to orientation, and the indicated e₃*,e₄* pairing gives −1. The nonzero t ensures full chiral rank. No amplitude supported only on that divisor or at the simultaneous origin can be an extra polynomial.

### Two internal polarisations

For four hypers the constant four-fermion tensor is a multiple of the determinant. It is nonzero as a test functional on e₁,e₄,e₁+e₃,e₂−e₄, and the four-middle component of δ⁴(Q) gives precisely the same determinant. Consequently the Ward multiplier is a constant for each fixed spectator tensor. No division by a Mandelstam invariant is needed.

The independent complex null variations in TREE keep both common momenta fixed and preserve ten-dimensional transversality of both pieces of each pure gauge vector. Replacing both polarisations introduces two minus signs. The coefficient of xy in the common-polarisation amplitude has exhausted both momentum slots on a and b, so the only common invariant still available is k₁·k₂ from the polarisations. Null vectors span each complex internal space, separately. Thus for every fixed pair of internal scalar states the restricted amplitude is a constant times k₁·k₂. The top 1,3 and bottom 2,4 component of the Ward solution instead varies as k₁·p₃, which varies independently at fixed nonzero k₁·k₂. This kills the multiplier. The test would fail if one imposed q₁+q₂=0 before doing the variations.

### Leaving the restriction

The determinant and the two pairings exhaust the constant tensors. The latter are independently tested by the two dual choices in TREE. A single dual and three chiral spinors acquire a minus sign under the central element iI of SL(4). The entire four-fermion tensor thus vanishes, including on the unreduced ten-dimensional spinor states at nonzero q. At q=0 the two D9 spinor blocks can be tested separately with arbitrary internal labels.

An equivalent check of the Taylor step uses a finite matrix. Append the projection onto every four-fermion component to the linear Ward operators on the allowed component amplitudes. Its kernel at generic q=0 is zero by the two nonzero minors and parity above. A full-column-rank minor stays nonzero in a neighbourhood in analytic physical frames. Thus a solution whose four-fermion components vanish stays zero there. This establishes the Taylor argument without any assumption of a globally regular massive spinor basis.

For two D9 legs choose the two common mixed null momenta and k₁ freely, then fix k₂ by conservation. For one D9 leg choose the three common null momenta freely. In either case each q lies independently on a quadric q²=−k². In complex null coordinates a nonzero first coordinate solves for its partner. This chart is dense even in the rank-four cone at k²=0, and the base is irreducible. Hence the local zero extends to the generic shell and its regular limits. Distributional terms, extra background tensors that break common Lorentz symmetry and unmatched exchange singularities are outside the argument.

## Three-point data for the subtraction

**KNOWN form factor, checked directly.** Work in the boundary convention where the normal-ordered exponential has weight α′q². Put the two mixed ground states at 0 and infinity and the D9 operator at 1 on the Neumann segment. Remove the phase from the fixed Dirichlet position. For one coordinate and x>y>0, the half-integer oscillator sum gives

    G(x,y) = 2α′ Σ_{r=1/2,3/2,…} (y/x)^r / r
           = 2α′ log[(√x+√y)/(√x−√y)].
    G_reg(x,y) = G(x,y)+2α′ log|x−y| = 4α′ log(√x+√y).

The subtraction is the local NN singularity of the D9 vertex. Thus G_reg(1,1)=2α′ log 4 for each coordinate. Wick contraction gives one factor per external D9 leg in this cubic,

    f(q) = exp[−q² G_reg(1,1)/2] = 4^(−α′q²)
         = 1 − α′ log(4) q² + O(q⁴).

There is no extra factor of four for the four directions because q² already sums them. The cross-check from [Antoniadis, Benakli and Laugier](https://arxiv.org/pdf/hep-th/0011281) (3.18)–(3.20) is the D3/D7 four-ND system. The KK residue carries δ^(−ℓ_s² q²) with δ=2⁴. Their **single** current coupling has half this exponent, agreeing for ℓ_s²=α′. The common-direction dimension does not enter the ND oscillator sum.

The same factor multiplies the spin-current piece, the gaugino cubic and the common-vector contraction. For the internal derivative in the scalar cubic one must also keep ∂ₓG_reg(1,1)=α′, differentiating only one argument. With a mixed momentum p at zero the derivative contributions, up to the common vertex normalisation, are

    −2iα′ e_common·p + iα′ e_internal·q = −iα′ e_common·(2p+k).

This uses e·K=0 and gives the conserved scalar current since the other mixed momentum is −p−k. The spin coupling is already transverse. The fermionic mixed current can be checked with the photon in picture −1 and both mixed fermions in picture −1/2, leaving just the exponential self-contraction. For the gaugino use the scalar at picture −1 and both fermions at −1/2.

[Di Vecchia et al.](https://arxiv.org/pdf/1101.0120) (212)–(214), (221), (227) give the position powers, phase and leading current. Conformal covariance in (213) leaves a momentum-dependent three-point constant undetermined. The explicit formula (212) with unit coefficient would miss the finite factor at nonzero conformal weight in the NN normalisation above. This makes no change to their leading gauge coupling. In comparing conventions, write the factor as 4^(−h) with h the internal boundary weight. It is distinct from the off-shell separation dependence in [D311](../d311/FERMION.md).

## Consequence and limits

If all the four-point poles come from a mixed propagator joining these cubics, the degree-two residues are those of −α′ log(4) Σ_D9 qᵢ² times the complete degree-zero amplitude. This multiple itself satisfies the homogeneous gauge and supersymmetry identities. If the remaining difference is local in the sense of TREE, the exclusion fixes that difference to zero. The full degree-zero amplitude in this comparison includes its gauge completion. Checking the pole content is essential in any further application. The form factor is unity on individually null q's, which cannot determine its slope.

This test does not determine a Wilsonian contact in a specified subtraction scheme, a measure Jacobian or the physical half-order coefficient. These still require coordinated off-shell matching.
