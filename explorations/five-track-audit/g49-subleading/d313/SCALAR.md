# An independent finite-momentum scalar disk test

We can test the proposed source matching **one momentum order higher**, where the gravitational and mixed protected functions change. This also separates the zero-momentum contact from the computable slope. We work at zero separation. This is an NSNS calculation. The inference for the complex bottom scalar will be stated separately.

## Angular cell

Use [SWY](https://arxiv.org/pdf/2602.21281v1) (2.11), (2.14), (3.5), (A.22–28), (A.31) and [Agmon et al.](https://arxiv.org/pdf/2205.00609) (2.33–42) for the displacement comparison (the latter has different open normalisations). Fix two mixed NS vertices in picture −1 at 0 and infinity, positive real axis on D3, and a (0,0) closed state at z=exp(iθ), w=1/z. The real dilation fixes the radius, leaving constant angular measure. Let Q=α′k_D²=−α′k_N², where D denotes six uniformly Dirichlet directions and N the four ND ones. Use complex null k, with one component in each block nonzero. The physical dilaton screen trace is on the five transverse D and three transverse N polarisations. They are perpendicular to both k and its reflection. Average over the two dotted spin states. Scalar and two mixed bosons allow no triplet with just one momentum vector.

In units suppressing the PCO factors common to the comparison below, the left vertex for a transverse polarisation e is
`i e·∂X_L + α′(k·ψ)(e·ψ)/2`. Double the right one with signs − on D, + on N. The exponential factor is
`[4/(2 sinθ tan(θ/2))]^(Q/2) = sin(θ/2)^(−Q)`.
Indeed the ND chiral Green function is −α′/2 times log[(√z−√w)/(√z+√w)], and the two regularised self-contractions give log 4. The uniform DD image has opposite sign and distance 2 sinθ. At the D(−1) end θ=π this tends to 1.

The derivative-pair contractions give α′/(8 sin²θ) times 1 on D or −cosθ on N. Single-current terms vanish on this screen. For two fermion currents the ND two-fermion trace is cosθ/(z−w). For a real orthogonal ND pair the normal-ordered rotation current has correlator
`−1/(z−w)²−1/(4zw)=−cos²θ/(z−w)²`
by bosonisation with spin charges ±1/2. For two D fermions the corresponding multiplier is 1, for a D and N pair it is cosθ. In both screen blocks the current-current term hence multiplies the derivative-pair result by Q(1+cosθ)/2.

Thus the stripped angular trace is α′/8 times
```
I(Q) = FP ∫₀^π (5−3 cosθ) [1+Q(1+cosθ)/2] sin(θ/2)^(−Q) dθ / sin²θ
     = 4 B((1−Q)/2,−1/2)
     = 4 Q √π Γ((1−Q)/2)/Γ(1−Q/2).
```
Here FP denotes analytic continuation at the D3 end from Re Q<−1 and subtraction of 8/δ at θ=π−δ. With x=sin²(θ/2), the integral is 1/2 times the beta integrals of (1+3x)(1+Q−Qx) with indices (−(1+Q)/2,−1/2). Recursion gives the displayed identity. In particular I(0)=0 and I′(0)=4π. The slope includes the exponential self-contractions and the spin-current terms. Dropping either changes the answer.

## Relative scale using the translation mode

Compare in the same cell to two labelled ordinary D(−1) position vertices along a common direction m in the momentum plane with k_m nonzero. Use unit matter insertions ψ_m at 0 and infinity in place of the two twists. All directions now have DD gluing. The uniform derivative-pair trace has zero finite part, and k²=0. Relative to the ordinary contraction 1/(z−w), the four-fermion contraction with the two ψ_m adds (z−w)/(zw) for that direction. The current pair contributes −α′² k_m²/4 per screen direction, hence the integrated reference trace is −2π α′² k_m². The quotient of our two traces is
`−Q H(Q)/(4 α′ k_m²)`, where
`H(Q)=Γ((1−Q)/2)/(√π Γ(1−Q/2))`.

The pure response divided by its one-point function is −π²α′ k_m²/2, from differentiating exp(ik·x) twice in the SWY open variable. The two labels are differentiated, with no extra symmetry factor. On the mixed disk the one allowed cyclic arrangement of two conjugate boundary changes covers the same full angular interval. Its two external open factors give 1/C, C=π³/g, g=1/τ₂. The resulting **cell** coefficient per unscaled bar w w relative to the pure disk is therefore
```
g Q H(Q)/(8π).
```
Writing r=√a bar w w, a=g/(16π³), gives √g (√π/2) r Q H(Q). In particular the slope equals the value required independently by the two higher-derivative checks in [RF2](RF2.md). The latter refer to the complex scalar. A real dilaton alone cannot determine both complex helicities.

## What can change in gluing?

In this comparison the D3 end can be treated first where the power pole converges. The D(−1) end has no variable invariant on its closed-plus-node component, since the only momentum k is null and reflection is −1 in every direction. The leading 8/δ is Q-independent and there is no logarithm. Any change from a smooth momentum-independent local plumbing coordinate at that end changes at most the constant by this mechanism. The leading vertical ghost primitive of [the four-NS computation](../d312/TWO-PHOTON-PCO.md) has at most a simple inverse collision distance with the two closed halves on one component. Its bare matter trace is proportional to (5−3 cosθ) sin(θ/2)^(−Q)/sinθ there (up to the gluing sign). In the product one must count the simple pole only once: the vertical ghost bracket is bounded when two PCOs cluster, since its cubic D(y) has two small factors and f′ is at worst inverse distance squared. The Q dependence begins at distance squared. A change of section of this kind cannot shift the slope. In particular an exceptional ξ¹ sew to the closed state on a pure D(−1) disk is momentum independent on this trace. For the pure displacement reference the exceptional scalar sew likewise has no two free momentum indices. A physical displacement pole would require a nonzero three-open bosonic vertex at zero momentum. None exists. This reasoning concerns the displayed cell comparison and its indicated boundary changes. It is not a derivation of an absolute constant in an arbitrary off-shell BV prescription.

For the RR scalar a propagating vertex contains the field strength. Deriving the pure potential coupling by dividing a translation amplitude by k_m, as in Agmon et al. (2.39–42), is legitimate only for that translated one-point function. Doing it to a general mixed disk could manufacture a spurious constant. We do not infer the RR contact from the NSNS trace. The independent scalar-multiplicity test in [R2](R2.md) avoids assigning either constant by hand.

## Reproduction and open test

Run `python check_scalar.py`. It compares beta recursion with an endpoint-subtracted integral, verifies the full slope and tests a change of cutoff. A useful independent string check would compute the symmetric RR mixed disk in the identical normalisation and check the inferred complex slope and the opposite-helicity zero. No such RR finite-momentum computation is assumed here.
