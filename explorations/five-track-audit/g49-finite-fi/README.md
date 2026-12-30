# Two D-instantons on one D3-brane

Independent review by OpenAI Codex · 30 December 2026 · G49 follow-up to PR #150

## Verdict

**The implemented integral passes. Its identification with the printed SWY action remains open.** We can evaluate the centred integral underlying the pinned sampler analytically, including finite real FI, the continuation through zero and the normalisation of its physical-coordinate measure. The dimensionless answer is **3/2**. Two calculations of the local measure agree. No equivariant regulator or fit to Monte Carlo data enters the argument.

The remaining issue has a concrete test. A Euclidean Clifford-algebra reading of SWY (4.9) with the printed mixed couplings matches every fermion coefficient. A direct reading of the component formula (4.11) fails. At a real zero of the action, its fermion matrix has a rank the sampler never attains anywhere on that zero set. Even allowing an arbitrary nonzero scalar in the bispinor convention, the constant-variation polynomial Ward proof cannot work for those relative phases. Neither test implies that two integrated answers must differ. **Do not present 3/2 as the established SWY four-photon coefficient.**

The specialist-facing [one-page note source](specialist.tex) frames the outstanding convention question. There is no priority claim and no external specialist has checked these arguments. The value of the bulk integral and the proposal that it should be relevant are known. The useful contribution here is an explicit finite-dimensional proof for a specified action, plus a way to decide whether it applies.

## Reproduction

Run `python check.py` from this directory with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and SymPy 1.14.0. The checks use the repository sampler and its saved arrays. No network or Mathematica session is required. The output is in [check-output.txt](check-output.txt). The proof of convergence and the interpretation of the source also require the written arguments.

Andrew Ward requested an independent challenge to the proposed proof. Five AI reviewers examined the Ward identities, source conventions, noncompact limit, local measure and numerical checks in overlapping waves. The original proposals are called the packet below. A and D refer to its bosonic and computational analyses, B to its Ward certificate, and C and E to the localisation and referee analyses. The scripts here include the certificate, verification code and diagnostics. The project sampler is unchanged. The earlier [audit](../G49.md) records the starting point.

## Precise result

Use the real coordinates, ordered antisymmetric matrix and quadratic map in [newmc.py at 92e73a6](https://github.com/andrew-scorchsoft/physics/blob/92e73a62969b37ada3c032b2861d09cf8d4782b3/papers/gravity/gravity-49/reviews/audit-v4/newmc.py). The statement is about the exact polynomial those operations define. The numerical Pfaffian evaluator and sampling algorithm are unnecessary for its definition. Denote the bosonic moment by V and its trace by T. Keep four traceless a, six full χ, two complex colour doublets w, 24 θ, 32 λ including trace and 16 fundamental fermion rows. Put C=C_D²>0, meaning SWY's disk constant. Extend the C=1 fermion matrix by multiplying only the λλ block by C. With H=h 1₂/2, use

    S_h = ||V−H||²/(16C) + 2C Σ||[χ_a,χ_b]||²
          + Σ||[χ_a,a_μ]||² + Σ||χ_a w||² .
    I_C(h) = ∫_{R^44} Pf(M_C) exp(−S_h) dx .

Here the first norm uses the real trace metric continued bilinearly for complex h. The χχ sum is ordered, and w is acted on in colour space. There is no residual auxiliary Gaussian. Then for all h in C³,

    I_C(h) = C⁶ I_1(0) = 3·2¹⁸ π²³ C⁶ .
    Z_2 = 16 I_C(h) = (2²³ π²³ C⁶) · 3/2 .
    ∫ Pf(M_C) exp(−S_0+t·T) dx = exp(8C t·t) I_C(0) .

The factor 16 is SWY footnote 5 relative to Lebesgue measure, and the division in the second line is by the coefficient of p(2) in (4.23). The fourth moment has 256 C² multiplying each Kronecker pairing. The statement holds for the Euclidean ten-dimensional representative identified below. The proof does not involve k>2, higher string corrections, auxiliary Q-exact contours, a simultaneous FI/coupling limit, or interchanging an equivariant mass and rotation limit.

## Audit by claim

V means verified at the stated scope, G a missing link, I an incorrect assertion under specified conventions and U untestable. Severity describes the effect on the physical conclusion. Rows are logically related and do not estimate an error rate.

| ID | Claim | Verdict | Effect and evidence |
|---|---|---|---|
| 01 | Packet and sampler identity | V | All 34 hashes and the audited revision match. |
| 02 | Bosonic map, trace and FI scaling | V | Orthogonal map and all 990 quadratic basis and pair evaluations. |
| 03 | Notebook completion for all k | V | Independent cyclic-word identity including arbitrary real shift. |
| 04 | Printed (C.8) completion in the notebook basis | I | Material to that auxiliary proof. Printed +IJ fails. The notebook already has −IJ. The (C.9) E₂ sign also differs. |
| 05 | Full-vector Ward equations | V | Two independent exact solves on the proposed supports, plus direct verification. |
| 06 | Pfaffian sign and singular matrices | V | Exterior top coefficients, no division required. |
| 07 | Absolute convergence, entire shift, zero flux | V | All allowed trace-row minors controlled uniformly on compact h sets. |
| 08 | Scaling with C and exit from the tube | V | Expand absolute matchings in the rescaled pivot frame. This qualification matters. |
| 09 | Global normal coordinates and noncompact interchange | V | Fixed nonzero FI. Uniform absolute bound with separate iterated estimate. |
| 10 | Compact level, orbit coverage and rotations | V | Trivial colour stabiliser, bolt included and angular quotient counted once. |
| 11 | Exact local Pfaffian and Wick coefficient | V | Symbolic minor reduction and independent complementary cofactors. |
| 12 | Measure, coarea, integrated value | V | A second calculation solves the delta constraints directly. Both give 3/2. |
| 13 | Literal (4.11) is a constant change of basis of the sampler | I | Critical under the explicit reading. Rank, polynomial and general constant-L obstruction. |
| 14 | Specified Euclidean (4.9) with the same mixed terms matches | V | All 228,096 coefficients, determinant +1 and source map. |
| 15 | This is uniquely the physical continuation intended by SWY | G | Critical. The printed and notebook conventions do not together establish the relative phases. |
| 16 | Physical coefficient is thereby 3/2 | G | Critical. Requires 15 and the stated external amplitude normalisation and insertion assumptions. |
| 17 | Positive exponent (4.19) for the literal real Fourier source | I | Convention-specific, previously flagged. Fourth derivative survives either sign. |
| 18 | Radial Beta law, fourth moment, trace Gaussian, cubature | V | Exact for the implemented model. Fourth moment alone is weaker than FI constancy. |
| 19 | Saved numerical diagnostics | V | Reproduced. No additional independent paths in the replay. |
| 20 | Singular fallback returns the polynomial value everywhere | I | Minor code defect. A zero pivot returns NaNs on a deterministic example. No saved result affected. |
| 21 | Ideal angular pilot has finite-variance error bars | I | Serious if used for precision. The initial review already treated this pilot as inconclusive. Separate from AIS. |

## What closes the mathematical argument

**Ward certificate.** [Proof and derivation](ward/WARD.md) · [independent solver](ward/independent.py). In integer units the identities are 32 M_int R_int = L_intᵀ ∂G and a vanishing exterior cubic. The matrix has 928 upper-triangle terms. For each basis there are 321 tested exterior coefficients, 916 nonzero action terms for the full vector, and 2,528 nonzero coefficients on each side of the Ward equation. The 906 and 2,512 counts refer to the scalar version. Independently solving with the proposed support recovers 44 L and 521 R entries per basis after one scale choice. This checks the numbers and signs without claiming blind discovery of the support.

If P=Pf M and D_bA is the ordered top coefficient of ψ_b ψ_A exp(ψᵀMψ/2), then MD=−P 1. Thus F_m=Σ_b L_mb D_bA has divergence zero by the exterior cubic and F·∇S=P R_A. Its weighted divergence is −P R_A exp(−S). The three required combinations of zero-based trace rows 27 and 43 are written out in the proof. At a largest traceless pivot, near the two transverse centres the worst radial powers are −3 for P and −2 for the required minors. After far-centre integration the bounds are −21 and −18. Compact complex shifts are dominated by a constant times exp(−S_0/2) with further slack for derivatives. This makes the smooth cutoff error O(1/L), including at h=0. Pointwise invertibility is unnecessary.

**The limiting integral.** [Tail proof and alternate measure](tail/REPORT.md). Scaling a,w by C^(1/4), χ by C^(−1/4), λ by C^(−3/8) and θ and the fundamentals by C^(1/8) gives bosonic and Berezin factors C^(−1) and C⁷. Hence I_C(h)=C⁶ I_1(h/√C). FI constancy applies for each finite C separately. Fix h=2ζe₃, ζ>0. For large cutoff L on a, the normalised absolute tail is bounded by

    K L^(−8) + K L^(−2) C^(−13) exp(−δ²/(32C)),    0<C≤1.

For the entire complement of the fixed tube drop L^(−2) from the second term. The packet's weaker C^(−21) cost suffices. In the rescaled colour frame a term with l λλ pairs has 4+l other χ pairs, costing only C^(l/2−1) from the fermions. No fixed-frame sum of absolute monomials is presumed integrable. Inside, each pivot gives a real off-diagonal determinant at least 4⁶R⁶. On the enlarged convex Hopf chart the remaining normal map is identity plus a perturbation of derivative O(R^−2), hence injective with Jacobian bounded below. The radial factors R⁵, R^−6, R^−12 and R⁴ give R^−9. Fixed compact submersion and Gaussian domination followed by this bound justify the limit. Constants need not remain bounded as ζ tends to zero.

**Local result.** [Geometric calculation](core/REPORT.md) · [symbolic check](core/exact.py) · [separate rotation checks](core/symmetry.py). At the central level use X=[[0,v],[t,0]], Y=J=0, I=√(2ζ)e₁, t²−v²=ζ, t>0, v≥0. The omitted angular variables give S³/{±1} away from the bolt. Write D=t²+v²=ρ² and r²=tv. For χ mass Gram Lχ, det Lχ=8t²ζ²D. Each of four mixed minors has determinant m=(2ζ)²t²(t−v)². Its two null columns have only θ entries. This removes even the pure fundamental mass term in the local limit. The projected coefficient is c=−4√2(t+v)/(t−v). The surviving Pfaffian is (mc)⁴(Σχ_a3²)² with positive orientation. Each Gaussian variance is 1/(4D). Hence

    E Pf_0 /(det Lχ)⁴ = 192 ζ⁴/(4r⁴+ζ²)³ = 192 ζ⁴/ρ¹² .

The factors (16π)⁶·16·8π³·2^−12·π¹²/(2²³π²³) leave 1/(16π²). The angular volume gives π²ρ³ dρ. Thus the radial weight is 12ζ⁴ρ^−9 dρ from √ζ upwards. Solving the moment deltas without the quotient metric instead gives 24ζ⁴ T dT/(2T²−ζ)⁵ for T≥√ζ. Each integral is 3/2. The local result survives changing just the two residual phases. Consequently this also establishes the fixed-nonzero-FI normalised small-C limit for those phase variants, with the same orientation. It gives no finite-C constancy for them.

The known total Euler characteristic 2 includes a boundary 1/2. See [Dorey, Hollowood and Khoze, (4.10) and following discussion](https://arxiv.org/pdf/hep-th/0105090#page=25) and [their partition-function paper, §4 especially (4.13–18), (4.23)](https://arxiv.org/pdf/hep-th/0011247#page=26). Neither the total Euler number nor a path-dependent equivariant prescription has been substituted into the undeformed integral.

## The source test that changes the verdict

[Full source reconstruction](source/REVIEW.md) · [coefficient results](source/source_matrix.py) · [orientation](source/orientation.py) · [general phase obstruction](PHASE-TEST.md).

We opened [SWY v1](https://arxiv.org/pdf/2602.21281v1), particularly (2.17–18) footnote 5, (3.3), (3.10–11), (4.2–14), (4.18–24), (A.1–13) and (C.1–13), and the [20 February notebook](https://github.com/Yuchen-Wang-Harvard/D-instanton-on-D3/blob/9b956410b5c7a1d014a9d368849fe5583fd37fa6/D-instanton-on-D3.nb). The notebook was inspected as source and stored outputs, without a Mathematica rerun.

Use upper θ,λ, E=iτ₂, colour rows w, and σ=(iτ₁,iτ₂,iτ₃,−1) in the 1,2,3,4 labelling consistent with (3.11) and (A.6). The real map to the sampler takes a₄→−a₄, χ→(−χ₂,χ₃,−χ₁,χ₄,χ₆,−χ₅), w→E w*, and rotates h and T by diag(−1,1,−1). The real volume Jacobian is one in absolute value. For the adjoint action write the three coefficients multiplying EΣ, EΣ* and σ in the θθ, λλ and θλ terms, respectively, suppressing colour commutators. The first two are before antisymmetrising. At C=1 the following tests result.

| Reading in these coordinates | Three coefficients | Residual (λλχ, fundamental mass) relative to sampler | Entries differing |
|---|---|---|---|
| Direct (4.11), a spinor = κσ·a, κ=1 | (+1,+1,−1) | (−1,i) | 672 |
| Direct, κ=i | (+1,+1,−i) | (1,−i) | 384 |
| (4.9), Euclidean matrices literally inserted in (A.1) | Left chirality factor −i | (−1,i) | 672 |
| (4.9), Euclidean left chirality +1 | (−i,+i,+i) | (1,1) | 0 |
| (4.9), Euclidean left chirality −1 | (+i,−i,+i) | (1,−1) | 384 |

For the successful reading the source fermions are exp(−iπ/4) times (−θ,λ,U,V_f) in sampler order. Its determinant is (−1)²⁴ exp(−72iπ/4)=+1. Both triangles and all zero entries were checked, with 44·72²=228,096 coefficients. All 81 component insertions of (3.10), the k=1 sign (3.3) and the determinant convention in footnote 5 calibrate the orientation. This is a genuine conditional transfer, with no numerical inference.

Three independent obstructions protect against dismissing the remaining discrepancy.

1. With w=0, a₄=2T₃ and χ₁=T₃+T₄ in the Pauli and identity basis divided by √2, all else zero, the literal κ=1 matrix has rank 24. The sampler has rank 40 there. Everywhere on the sampler's zero set the variables commute and w=0. The adjoint rank is 0 or 32, the fundamental rank 0, 8 or 16. Rank 24 is impossible.
2. Two nonproportional Pfaffian evaluations modulo 101 in [source_matrix.py](source/source_matrix.py) and a second example modulo 1009 in [pointwise.py](pointwise.py) disprove constant proportionality in the aligned boson frame. In the latter, the literal-to-sampler ratios are 833 and 710 modulo 1009.
3. For arbitrary nonzero κ the residual pair is (−1/κ²,iκ²), of product −i. Changing only the suppressed λ contraction flips this to +i. Either fails. We tested the entire space of constant L, unrestricted by symmetry or sparsity. After normalising the fermion pencil alone, six independent homogeneous bosonic weights would have to agree. Exterior rank 3,160 on 3,168 variables and third-difference rank 40 on six copies of the remaining eight directions leave only the diagonal solution space. The characteristic-zero argument and exact scripts are in [PHASE-TEST.md](PHASE-TEST.md). A reviewer repeated the calculation with a different prime and different lines. This excludes the specified Ward ansatz and linear transport. It cannot rule out a different identity for an integrated observable.

**Smallest outstanding question.** Does the Wick rotation and spin-field convention underlying (4.9) and (4.12) give the adjoint coefficients (−i,+i,+i) above in the *same* coordinates as the printed mixed terms? With the Euclidean matrices (A.2) as written, (A.1) squares to −1, whereas (A.12) needs Euclidean chirality squaring to +1. An implicit Lorentzian continuation may account for this. The notebook uses positive left chirality but a different fourth-axis labelling, and lines 13082–90 postpone the mixed μwΨ calculation. Its stored bosonic check cannot resolve this. The next independent derivation should track the adjoint and mixed disk vertices in a common Wick-rotated basis, or obtain the authors' explicit coefficient map. If the literal phases stand, a distinct finite-coupling proof or evaluation is needed. More checks of the resolved metric will not resolve this question.

## Keep the other issues separate

* **Already identified external normalisation.** The four centre-of-mass bosons, eight odd partners and group volume give k² k^−4 k^−1/2 = k^−5/2 with orthonormal χ,λ kept inside (4.22). The factor in (4.14) is k^−7/2. With the (4.20) and (4.23) factors the corrected ratio is X_k, under the other amplitude assumptions. At k=2 the printed p(2)/2 is 1. Correcting only this power while retaining p(2) gives 2. The value 3/2 requires the separate integral argument.
* **Bosonic transcription.** With H₁=[B₁,B₂]−[B₃†,B₄†], the printed square in (C.8) contains H₁+IJ. Notebook lines 11930–12031 use H₁−IJ and the opposite E₂ to (C.9). The unshifted error in the completed action divided by C is 4 Re Tr(H₁† IJ). The [cyclic-word check](checks/algebra.py) vanishes identically with the notebook signs and general real central shift, for all matrix sizes. In the previous test the corrected norm is 13/2 for both J signs and the printed one gives 5/2 and 21/2. No conclusion about a defective numerical calculation follows. In (C.2) scaled variables the central offset is b=h/(2kC), hence b=h/(4C) here. This differs from the trace parameter h and the unscaled matrix offset h/2.
* **Source sign.** For (4.18) as printed, t=−iJ/√2 gives exp(−4C J·J) at k=2. A growing real Fourier transform in (4.19) would contradict absolute integrability for nonzero mass. A Laplace-source convention differs. The fourth derivative in (4.20) is unchanged. The previous audit-v4/exact.py already checks the k=1 Fourier sign.

## Independent numerical and algebraic checks

[Detailed A/D review](checks/CHECKS.md). For C=1, homogeneity gives Gamma(20,1) radially. The finite signed angular pushforward of Q=|T|²/(32S) is its total mass times Beta(3/2,37/2) by the Ward result and moment determinacy on [0,1]. The fourth insertion alone requires 112〈Q²〉=1. The six trace-χ directions give a Gaussian with width ||w||^−1, polynomial degree at most four, 77 positive nodes and gamma shapes 17,16,15 after the next radial reduction. All 462 monomials through degree five pass the exact cubature test.

The replay reused 4,128 AIS paths, 451 with negative real weights. The ratio 112〈Q²〉 was 1.02618 with nominal seed jackknife 0.04665. At shift 16 the radial average was 0.89172 with absolute ESS 17.26. The separate 1,536-draw two-proposal pilot had ESS 6.21 and 2.80 for the unshifted and insertion observables. Replaying the same seeds gives reproducibility only.

Two additional tests sharpen the cautions. At x[36]=1 with all else zero, θ rows vanish identically and the fallback divides by a zero pivot. A [separate check](singular_check.py) returns zero when the entire active pivot row vanishes and leaves 20 generic evaluations unchanged. This does not address near-singular roundoff. The original sampler and packet have not been patched.

For the ideal angular pilot, the two smooth elliptical proposal densities are bounded above and below on the sphere. On an ambient annulus the sector combination in checks/CHECKS.md has a patch of volume proportional to t^54, with its real magnitude at least c t^−38. The highest w-scale coefficient cannot cancel against the trace-fluctuation sectors. I rechecked this witness directly from the pinned sampler with an independent Gaussian-integer matching recursion in [angular_witness.py](angular_witness.py). The reduced real Pfaffian has exact t²⁰ coefficient 67,108,864 before restoring the 16 powers of w. This agrees with the reviewer's modular calculation. Thus the square integral is unbounded for both the unshifted and fourth-insertion weights. Treat pilot error bars as descriptive. This statement concerns those ideal angular proposals only and says nothing about the variance of the earlier AIS scheme.
