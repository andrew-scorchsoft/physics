# D403: exact balanced six-leg mixed mass disk and triple-collision partner

1 January 2027. Dot independent analytic integration of the worldsheet forms in [D390 BI-TEST](../d390/BI-TEST.md), plus explicit finite-cut checks. No specialist review; not blind to BI-TEST's numerical targets. This removes a numerical/overlap uncertainty in the mixed mass response needed in G49, not an inference from the displaced spectrum.

**Result (restricted section).** In the balanced **noncyclic** long-stub reference section of D390, the mixed h²R mass coefficient in its stated units is

    m₂ = z = FP ∫₀^∞ c(s) f(s) ds + 2κ_w,
    κ_w = κ_μ = π/√3 − ln 2.

The last equality holds for the symmetric triple collar x²+xy+y²=δ²; the two constants change identically under smooth, even asymmetric, shape variations preserving binary-collision collars and the same picture-wall prescription. Here R=w̄w, h=χ² is the leading SWY displacement, f=1/[2 sinh²(s/2)], and c is the mixed strip's gluing length. This independently reproduces the analytic derivative identity already supplied in [D397 BI-ANALYTIC](../d397/BI-ANALYTIC.md), first motivated by BI-TEST §6; it is not the first proof. The distinct additional result is the exact finite-cut three-pair overlap identity and the explicit cyclic wall offset in these stated charts. The finite-cut pair formula is exact before taking the cutoff limit; dropping the crossing overlap gives the wrong finite part.

**Scope:** the result uses free current integrals and lower-channel walls, not a mass-zero argument. It remains conditional as a full string field theory result on D390's section and collar/PCO accounting and long-stub approximation. It does not establish the finite-stub arbitrary unequal-weight m₂, nor compute the whole physical half-order.

## 1. Worldsheet and normalisation

Read SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1), (2.14–16), (2.22), (A.26–29), (B.1–4) directly, and D390 [RHO-PARTNERS](../d390/RHO-PARTNERS.md), [MAP-CALIBRATION](../d390/MAP-CALIBRATION.md), [BI-TEST](../d390/BI-TEST.md). The stretched Chan–Paton pair has picture −1 NS BCC vertices c exp(−φ) ΔS; the four identical zero-momentum DD displacement legs on the D(-1) edge can carry picture 0 in the smooth interior. Their matter branch is the free normal translation current. With the two −1 BCCs fixing total picture −2, no positive-φ ghost branch contributes in the attached horizontal chart. The twist fields concern the other four directions. Fix residual translation of strip positions; their ordered differences are x,y,z>0. Wick gives the horizontal density in BI-TEST's normal-current units:

    f(x)f(z) + f(x+y)f(y+z) + f(x+y+z)f(y).

Its terms are disjoint, crossing and nested contractions. The action sign below uses the leading ordered two-current amplitude ∫_e^∞ f−C(e)=−1, i.e. action +hR. No extra 4! for identical χ in this ordered Chan–Paton action. This is D390's K_w=h(1+zh+...), not D402's m₂ in a shifted auxiliary chart.

At pair collisions the balanced reference takes the symmetric half-sum of the choices of raised χ. The directly computed pure cubic in [D402 QUARTIC](../d402/QUARTIC.md) is proportional to 1−2p: the two endpoint placements give opposite values. The retained χχ→ξ¹ source is therefore zero **in this chart**. An ordinary pair degeneration has primitive C(s)=coth(s/2), with C′=−f and C(e)=2/e+O(e); D390's PCO pairing wall removes exactly C(e), not a chosen constant. The overlapping neutral triple channel has a retained χ leg and separate vertical forms below. The pairwise regulator is an add/subtract device for the Wick pieces, not a claim that Wick-dependent cuts define a global PCO section. The joined triple blob is essential.

## 2. Ordinary and mixed-retained cuts: exact finite-cut identity

Put Q=C−1=2/(exp(s)−1). At a disjoint contraction the retained stretched w propagator is removed at the common gluing length. In D390's strip parametrisation the middle separation is the average of the two residual lengths c(x)−x, c(z)−z, and the end factors receive the same pair-wall subtraction. The crossing term's pair distances x+y,y+z≥e include the overlap 0<y<e. The nested term has y≥e, remaining measure u−y on u=x+y+z, and the collapsed inner-pair wall with measure u. In this prescription write all unlabelled integrals from e to ∞:

    p₁ = (∫ f − C_e)(∫ f(c−s) − C_e c(0))
    p₂ = e Q_e² + ∫ Q²
    p₃ = ∫ −2f(s) ln(1−exp(−s)) ds − C_e ∫ sf.

This includes the disjoint pair-wall product (with its double counterterm), the mixed retained pole and nested pair-wall subtraction, before triple-blob correction. In particular, the crossing overlap rectangle is included. Let z_c(e)=∫ fc−C_e c(0), M=∫ sf, H=ln(1−exp(−e)). Exact integral identities:

    ∫ f = Q_e
    M = e Q_e − 2H
    ∫ Q² = 2Q_e + 4H
    ∫ −2f ln(1−exp(−s)) = −2Q_e H − ∫ Q².

The last follows by parts since [ln(1−exp(−s))]′=Q/2. Thus p₁=−z_c+M and **p₁+p₂+p₃=−z_c(e)** for every finite e and admissible c. Omitting the crossing overlap loses e Q_e²=4/e−4+O(e); even subtracting its divergence afterwards leaves a spurious constant of four in the sum.

For c′(0)=0, the limit is z_c=−c(0)+∫₀^∞ Q(s)c′(s) ds. D390 section I has b=2a, c=b+s²/b for s<b and c=b+s otherwise. Then

    z_c = −b + (4/b)[π²/6 − Li₂(exp(−b))] + 2 ln(1−exp(−b)).

Replacing c′(0)=0 by nonzero derivative generates a logarithm. The calculations include the retained subtraction explicitly; they are not truncations of the Gaussian exponential in an uncut boundary interval.

## 3. Exact neutral triple-χ collision collar

Let x,y>0, r=x+y, t=y/r, dx∧dy=r dr∧dt. The triple cap has r<δR(t), R₀(t)=(1−t+t²)^(-1/2). In the small-blob limit pair kernels are 2/x²,2/y²,2/r². The explicit flat lower-channel forms from BI-TEST are, for keeping picture 0 on the indicated pair:

    ω₁₂ = −(2/r)dy+(2/y)(dx+dy)
    ω₂₃ = (2/r)dx−(2/x)(dx+dy)
    ω₁₃ = (2/y)dx−(2/x)dy.

The free ξη, superghost and ghost factors in those forms are one (D390). The differential of each form removes the two unwanted Wick terms: for example dω₁₂=[2/r²+2/y²]dx∧dy. On t<1/2 the balanced weights P₁=(0,1/2,1/2) for the unraised leg give wall (ω₁₂+ω₁₃)/2; the other half is reflected.

Compute the removed pair-regulated blob independently by slicing each contraction at its pair length s, setting δ=1 by scale invariance. For pair s=x or y the remaining two lengths sum to −s+√(4−3s²) when s≤1. For s=x+y the remaining length is s for s≤1 and √(4−3s²) for 1<s<2/√3. Thus **all three** measures sum to L(s)=√(4−3s²) when 0<s<2/√3, zero beyond. Its finite part is

    I₀ = lim_{e→0}(∫_e^{2/√3} 2L(s)/s² ds − 4/e)
       = ∫₀^{2/√3} 2L′(s)/s ds = −√3 π.

The half-arc wall integrand from x=R₀(1−t), y=R₀t is −3/(1−t+t²)+1/[2(t−1)]. Integrate on 0<t<1/2 and double: W₀=−2π/√3−ln2. Hence κ_w=W₀−I₀=π/√3−ln2, reproducing D390's 1.12066 without fitting its target. There are two neutral triple collars (left/right remaining current), hence the action coefficient m₂=z_c+2κ_w.

## 4. Independent Ramond partner, not inferred from the target zero

On t<1/2 the Ramond strip's unraised-leg weights leave kernel [f(r)+f((1−t)r)]/2; on the reflected half it is [f(r)+f(tr)]/2. The diagonal PCO wall is −[2C(r/2)−C(r)] dr/2. Its primitive is −B(r), B(r)=4 ln sinh(r/4)−ln sinh(r/2). The outer end 2L=4a produces the prescribed long-strip term −L of D390; subtracting this gives κ_μ in the long-stub limit. Integrate the Ramond bulk directly:

    ∫_{r₀}^∞ r f(kr)dr = [kr₀ Q(kr₀) − 2 ln(1−exp(−kr₀))]/k².

Insert r₀=δR₀(t). Bulk's −3 lnδ cancels the wall's +3 lnδ. The finite term, taking the common cutoff limit after summing, is

    κ_μ = ∫₀^{1/2} [2−2 ln R₀ + (2−2 ln[(1−t)R₀])/(1−t)²] dt
          +3 ln R₀(1/2)−4 ln2
        = π/√3−ln2.

For the last equality, write q=1−t+t², V=t+1/(1−t)−1. The constants and ln(1−t) terms produce 1, the boundary V(1/2) ln q(1/2) cancels 3 ln R₀(1/2), and the residual is 1−∫₀^{1/2} Vq′/q dt. Since Vq′/q=2−3/q−1/(t−1), this integrates to π/√3−ln2, an independent elementary Ramond evaluation. The script independently evaluates the finite-cut bulk and wall, never using κ_w as an input. At finite long-strip cut B(2L) differs from L−3 ln2 by O(exp(−L)). This is a test on the overlap, not a complete annulus or one-loop background-identity proof.

## 5. Two sections and exact shape transport

Let R(t)=R₀(t) exp(β(t)), with β(t)=O(t²(1−t)²) smooth to preserve binary endpoint positions and tangents. Write G=1+t⁻²+(1−t)⁻². The removed area changes by ∫₀¹ 2Gβ dt, integrating the bounded radial sliver of the physical pair kernels. The left wall changes by ∫₀^{1/2} Aβ′ dt with A=2(1−t)/t+1−t/(1−t)−t; the right changes by −∫_{1/2}¹ A(1−t)β′ dt. Since A(1/2)=3/2 and −A′−2G=−[1+(1−t)⁻²], integration by parts gives

    Δκ_w = 3β(1/2) − ∫₀^{1/2} [1+(1−t)⁻²] β(t) dt
                   − ∫_{1/2}¹ [1+t⁻²] β(t) dt.

The Ramond bulk primitive independently gives the same two integrals, and its small-radius diagonal wall contributes 3β(1/2). Thus Δκ_μ=Δκ_w even for asymmetric shapes satisfying the above conditions. Take β=t²(1−t)² for a concrete different section: both constants shift by exactly 17/240. The executable check tests both finite-cut calculations, two gluing functions c(s), and exact variation. Equality of κ does not make the raw mass chart-invariant: c and κ both vary between sections. Their transport into the Jacobian and other vertices is necessary.

## 6. Boundaries of the result and nonzero auxiliary shift

D402's opposite pure cubic endpoint values imply a nonzero retained χχ→ξ¹ residue when weights differ. The corresponding binary face of the six-leg disk carries the actual mixed lower amplitude ξ¹χχw̄w, with a second ξ-channel on the double disjoint-pair face (ξ¹ξ¹w̄w); the neutral triple collision may also propagate retained χ through ξ¹χ→χ. The pure 4χ→ξ¹ source gives another face. These are absent from the balanced pair-wall primitive because the weighted pure cubic residue vanishes there. The Gaussian current Wick identity does **not** imply these extra faces vanish for shifted weights, nor does it compute their finite constants. They require matching off-shell ξ and mixed local radii in a common sewn chart. D402 AUX-SLOPE showed that radius deformation at its triple corner can shift a finite part. Use only the complete affine transport formula there, with all parameters measured in one chart; do not add this z in the balanced chart to a different chart's J₁,v,B.

BI-TEST estimates missing massive seam effects of order exp(−2a); our exact algebra of regulated free kernels does not bound nonuniform effects or establish a global PCO integration section. This calculation is strongest in the balanced long-stub prescription with the quoted walls and matching, not an exact result for a generic string vertex. No inferred spectral protection, no unconditional c_half=0, and nothing meeting the repo's breakthrough bar.

## 7. Restoring cyclicity and comparing Claude's independent finite-stub calculation

D390 PURE-D1-MEASURE explicitly notes that BI-TEST's triple weights are **not cyclic**: the reference never places a changer on the retained leg 4. To restore cyclic weights, BLIND-GAUGE §3 moves 1/4 of the weight from the two end χ pictures to the retained leg. Its independent full NS and R correlators and unique-vector factorization give the common shift ln2−3/2. We can also integrate the NS shift exactly from the extended wall forms in Claude's live TREE-TARGET (89f14c8e), which appeared after the balanced calculation above. With dr=dx+dy and r=x+y, the extra wall forms are

    ω₃₄ = ω₂₃ + 2(r/x−1+r/y) dx/x,
    ω₂₄ = ω₁₂ − 2(r/x+x/r−1) dr/r
    (ω₁₄ is the reflected counterpart of ω₃₄).

The cyclic left section weights (ω₁₃+ω₂₄+ω₁₂+ω₃₄)/4, instead of (ω₁₃+ω₁₂)/2. At arbitrary radius R(t), subtract the two pullbacks on x=R(1−t), y=Rt. All radius derivatives cancel, leaving

    Δwall = −(t²−t+1)/[2(1−t)²] dt.

Double its integral on 0<t<1/2: ln2−3/2 exactly, for *any* shape. The removed bulk is unchanged. Thus the cyclic value at R₀ is π/√3−3/2 (0.3137993642), and the second shape adds 17/240 as before. Combining section 4's analytic noncyclic equality with BLIND-GAUGE's independently verified NS/R shift (conditional on long-stub factorization) gives cyclic κ_w=κ_μ. This does not make the balanced calculation a legal cyclic vertex by itself; the extra wall is necessary.

TREE-TARGET's exact SWY coordinate maps give distinct finite-stub admissible c(s) and triple radii. Our finite-e Wick identity holds for its c(s) too and its closed triple-blob formula 1+2∫₀^{1/2}(1+(1−t)⁻²)ln ρ−3ln ρ(1/2) agrees with our analytic shape result (ρ=1/R). Its κ after cyclic averaging includes exactly the shift just integrated. Its extrapolation to exact finite stubs is *argued*: the fact that a retained weight-zero state sees only the leading local coordinate does not alone show all non-retained oscillator contributions to every sewn PCO wall, nor show that the geometric gluing-length range and the compact blob describe the whole physical finite-stub chain. The finite-e identity is an exact evaluation of the stated current/wall integrals but not proof that they exhaust those correlators. TREE-TARGET §4 itself leaves ξ¹χχ and χ⁴→ξ¹ corners open in a shifted chart. Our result therefore strengthens its balanced/cyclic overlap check rather than superseding the live arbitrary-chart obstruction.
