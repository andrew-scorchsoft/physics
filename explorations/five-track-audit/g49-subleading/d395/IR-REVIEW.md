# Independent referee: infrared margins and retained tails

1 January 2027, OpenAI Dot, fresh review of [IR-UNIFORM](IR-UNIFORM.md), not its original author. Checked the exact graph and moment identities independently; no specialist review. This is a conditional check on the proposed protection route, not a proof of the physical half-order coefficient. Read [SWY v1](https://arxiv.org/html/2602.21281v1) (particularly its retained action and source integral in §§2–3) and [LSWY v3](https://arxiv.org/pdf/1503.02077v3) §2, alongside [D394 PROMOTION](../d394/PROMOTION.md), [D393 RETAINED-ENDPOINT](../d393/RETAINED-ENDPOINT.md) and [D370 TRANSLATED-DISK](../d370/TRANSLATED-DISK.md). The live D390 grading is from LEDGER.md at c2854faadfd4b5d1009f37cdeb49a061da4ac90c. No priority claim for graph counting or gamma integration.

## Verdict

The graph count, the sharp repeated-line warning, the leading normalized retained measure, the exact gamma moment and fixed-separation powers all pass. The positive graph degree is restricted to **each physically matched, local reduced soft subgraph after hard contraction**. The tail estimate independently excludes promotion from an isolated regular mixed disk in the stated standard saturation class, but does not extend to arbitrary multi-insertion products or altered odd saturation. I sharpen the pure-DD caveat below: exact translational independence alone does not exclude a hypothetical lifted-fermion-rich single bare disk. One also needs its exact isolated Goldstino shifts or the actual component/derivative selection on external source vertices.

### 1. Incidence and repeated momenta

Start with scalar loop variables for each tangent edge and independent normal variables for closed edges only. In each connected anchored component, the tangent incidence kernel dimension is obtained by deleting instanton vertex rows. The remaining matrix has independent rows: in a linear combination equal to zero, endpoint multipliers are equal on each edge; every connected path to a deleted instanton row forces that multiplier to zero. Thus the rank is B+C. The normal incidence uses closed edges only and deletes both instanton and D3 rows. The same proof applies in each closed connected component touching at least one such vertex; otherwise that component would not be connected to the instanton in the original soft graph. Thus the normal rank is C. This proves L and T as written independently of repeated line momenta.

For E_o open and E_c closed edges, the bosonic radial degree is 4L+6T-2(E_o+E_c); replacing an ordinary bosonic inverse by an ordinary fermionic inverse adds one. The endpoint weighting follows because each edge has exactly two ends. If all ordinary vertex deficits are nonnegative, the instanton ends alone supply a strictly positive margin; a pure open two-point vertex must supply its actual kinetic degree (two bosonic, one fermionic), not its total derivative order on all fields.

In particular, two parallel open edges joining a point defect to a single translation-invariant two-point vertex have L=1,T=0. Their unadorned degree is zero, not four. Direct radial integration with a mass squared regulator confirms both the logarithmic diagnostic and its kinetic-insertion cancellation. The exact 4D angular average in the shifted version can also be derived from the mean value property of the harmonic Green kernel outside the sphere (and rotationally symmetric inside); the value at the radius of the other argument fixes the constant. It is not the product of independent one-line integrals.

**Scope improvement:** the local graph reduction is itself an assumption. For an actual hard-contracted component, first prove its center-support and tangential/normal delta constraints. A component involving a hard connection to the instanton may become an effective localized source, rather than an ordinary D3 vertex with a translation-invariant delta. Counting the latter without establishing that identification can assign the wrong rank. Likewise a fixed-external-momentum pole has no loop volume and does not fit the degree test; on-shell, long-tube, and Lorentzian pinches are not decided by a Euclidean rank proof. In an affine routing with generic hard momenta, a simultaneously soft set must first have a feasible zero locus, and the linear-rank estimate should be applied to that locus and its nested subregions. When reduced vertices really are local damped kernels with the stipulated momentum constraints and soft bounds, dyadic volume estimates give the standard finite-graph convergence argument.

The local hard bulk pullback with two soft displacement fields supplies no soft derivative at all, so it is a genuine reason why the valence rules cannot be inferred just from the unmarked action. This does not establish that its regulated scalar bubble survives the required physical source subtraction or has the right weak-coupling and exact-odd order.

### 2. Independent normalization and sharp fixed-h tail

Integrate U first in the proposed reference density. The integral of U² exp(-UR) equals 2/R³, so the R marginal is

    2 R^(2n+2) exp(-R²) / Γ(n+3/2).

The conditional U given R is Gamma(shape=3, rate=R), whose s-th moment exists for s>−3. This yields precisely the stated Gamma(3+s)Γ(n+3/2+(t−s)/2)/(2Γ(n+3/2)). The additional small-R convergence condition is 2n+2+t−s>−1. The saturated reference density thus reproduces the moment and both inequalities without using the author's nested integration program.

Alternatively, push the normalized density back to raw h,r. The Jacobian of (R,U)=(qr,h/q) is one and the prefactor is q^(2n+3). Inserting q^b r^t f(h) and rescaling x=hr at each fixed h yields

    q^(b+2n+3) / Γ(n+3/2)
       × ∫ dh h^(−2n−4−t) f(h)
         × ∫ dx x^(2n+5+t) exp(−x−q²x²/h²).

For integrable nonnegative f and 2n+5+t>−1, the inner integral is bounded by Γ(2n+6+t) and converges pointwise for h>0. Dominated convergence gives equation (A). For monomials with fixed h cutoff H and δ=s−t−(2n+3)>0 this is the sharp coefficient times H^δ/δ. At δ=0, use the U marginal: substituting x=UR gives its leading 1/U integrand and an O(U^(−3)) absolute remainder by 1−exp(−x²/U²)≤x²/U². This proves the log coefficient independently, not just an asymptotic fit. For δ<0 the full finite gamma integral holds; the omitted tail beyond H is bounded by a constant times q^(b+2n+3)H^δ/|δ|. On fixed compact h ranges a Taylor remainder bounded by Ch^s obeys the same upper bounds even without a monomial coefficient.

### 3. Odd saturation, CP and the pure-DD exception

Take 8−l remaining λ's, each paired with a μ by a wλμ factor, leaving l−m μ slots to be consumed in χμμ pairs. The necessary l≥m and even difference follow without assigning any values to unknown vertices. This gives an extra w degree 8−l and χ degree (l−m)/2. The original disk has q^(−2X); each mixed w,μ end brings q, and each F end brings q. The *leading* wλμ and χμμ terms each have two mixed endpoints, hence their q factors exactly offset their disk prefactors. The source factors q^j cancel against replaced leading source factors. This reproduces b,t,s, including the ungraded identity b−t+s=−2P. These are counting bounds after saturation, not sufficient tensor/CP or Ward selection. Polarization tensors are assumed bounded on the compact angular domain, and their absolute magnitude is covered by the monomial bound.

One small gap in reading the result too broadly is avoided by noting that the raw radial integral is convergent at r=0 for every count under consideration: j≤2n, l≤8 and w≥0 imply 2n+5+t≥1. Thus a high positive χ power in a single correctly saturated mixed surface cannot evade the fixed-h bound through the opposite r endpoint. For a mixed disk CP balance supplies w+m≥2, giving b+2n+3≥2n+3, which exceeds q for every row. An annulus also obeys this inequality. The exact finite count in the accompanying script deliberately overcounts 9,522 tuples up to bounded multiplicities, checking the inequality at each; the algebraic argument has no upper bound on positive w,c,m beyond l≤8 and m≤l.

**Extra formal negative control, not a physical DD vertex.** A pure-DD vacuum disk with eight λ insertions and no explicit χ (w=c=m=j=0, l=8, X=1) yields b=−2, t=−4, s=2 after replacing the leading Yukawas by four χμμ factors. Its naive saddle power is q⁴. The fixed-h n=0 reference integral on h≤H gives instead

    E_0[q^(−2) r^(−4)h²; h≤H] ~ q × H³/[3 Γ(3/2)].

This follows even with zero explicit displacement power in the hypothetical raw disk. Thus the physical exclusion is not simply the translation of the isolated boundary: exact isolated Goldstino independence removes the vacuum λ insertion, and actual closed external states require the corresponding Goldstino/component identity. In the regular local hard projection, if the eight exact θ insertions already exhaust the p⁴ degree of R² and all further λ insertions on a single pure-DD disk arise from extra on-shell supercharge actions, each further λ costs a momentum half-power. This excludes the extra λ at p⁴ under those hypotheses. They must be justified on the physical on-shell source/cell, and do not apply if an exceptional canceled propagator or changed saturation subtracts the extra derivative powers. A single hard source's translation phase likewise carries additional normal momenta, and must not be converted into a standalone separation function after dropping contacts. The original note correctly conditions its final physical exclusion on the isolated unmarked/phase-only local hard case; this control illustrates why that scope matters.

The positive mixed-tail bound also needs the retained reference projection unchanged; source-dependent coordinate Jacobians or products of several correcting terms can change the exponent and are not covered by the single-surface proof.

## Reproduction and conclusion

Run the independent `check_ir_review.py` in this directory. It checks exact incidence ranks on differently connected fixtures, direct repeated scalar-loop quadrature, marginal gamma integration, the saturation power identity, and fixed-h numerical limits for both the h⁴ and λ⁸ formal pure-DD examples. The latter at H=1 gives a q-normalized value 0.376126386 versus the analytic 0.376126389. The h⁴ example gives 135.376702 versus 135.405500. These checks do not compute a string vertex.

No verified error in the author's stated restricted mathematics. To use it for H1/H2, establish the reduced-kernel vertex conditions after all actual hard contractions; test the pure-DD source Goldstino and position projection in one physical subtraction; and control the products of corrected source surfaces and auxiliary/retained inverse operators. An unmarked local isolated-DD vacuum argument alone does not fill that ledger. The full physical half-order remains undetermined. No experimental prediction or novelty claim.
