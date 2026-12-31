# A scalar measurement of the projected current

Use [D375 FLAG](../d375/FLAG.md) conventions throughout, **zero based**. Four open multiplets, then bulk 4 and 5, carry spectator weights (4,0) on the two bulk legs. Retain active degree twelve. Select full top on 4 and full bottom on 5. For each flavour list the two occupied brane slots, in addition to slot 4. The new row is

    X = 01 01 12 12,    λ₀ = λ̃₀ = 0.

These are a transverse displacement, a photon, the conjugate displacement and the other photon. The ten hard pair invariants in lexicographic order on the first chart of FLAG are 30, −70, −28, 68, −52, −8, 30, 128, −6, −92. No collinear hard channel is being sampled.

On the unique symmetric degree-eight polynomial, in FLAG's normalisation, the four-flavour contractions give

| Row | Value |
| --- | ---: |
| X | 681984 |
| S₀ with λ̃₀=(1,0) | 172800 |
| S₀ with λ̃₀=(0,1) | 881280 |
| J using λ̃₄=(2,−12) | −10229760 |
| T with both bulk scalars soft | 95232 |

For each input (i,j,4) and output (r,s,4), sum over the common surviving leg. Multiply the square minor on the remaining input by the angle minor on the remaining output and the two cofactor signs. Multiply the four flavour factors, signed in flavour-major order, then sum the three brane metric pairings. [check_displacement.py](check_displacement.py) checks the value by the full exterior action and by polarisation of the metric contractions.

An independent hard-momentum simplification gives

    X = 4 ⟨14⟩² [35]² Σ_{i=1}³ [i4]² ⟨i5⟩².

In the two-form notation of D375, block 01 has only 0j entries ⟨14⟩[j4]. On hard momentum conservation block 12 has (12,13,23) entries [35] (⟨35⟩,−⟨25⟩,⟨15⟩). The three pairing squares in the quartic each use two copies of each block. Polarisation gives 24/6=4. The script also checks this formula on the second chart.

By the one-dimensional result these are identities of linear functionals on **every** such polynomial. With the same overall normalisation of the whole multiplet,

    (S₀(e₁), S₀(e₂)) = (75/296, 765/592) X,
    J = −15 X,      T = (31/222) X.

Thus a nonzero enhanced correction would have a bosonic signature in an ordinary brane Goldstone theorem. In the units and scalar orientation of [SOURCE-TEST](../d375/SOURCE-TEST.md),

    c_half = X/(56832π) − δ/(7936π).

In this formula use H=⟨01⟩²[23]²=4 on the T fixture, the quantity called K in FLAG. Thus H Σs²=3968. In [COMPARISON](COMPARISON.md) we use SWY's K=H/4, with K Σs²=992. The displayed X, J and δ for the normalised experiment divide the physical response by the charge-one coefficient in H units (π⁴ after stripping M⁻⁸ and wave factors). If dividing instead by 4π⁴ in K units, divide all three rows by four and the two denominators become 14208π and 1984π. This does not change the raw polynomial table or its row ratios.

Here δ means the shift in T itself. A possible nonpolynomial part must be taken out of all rows together before using this formula. The two fermion entries refer to the whole regular output. A separately defined current with an explicit direct lower action moved to the other side of its equation can differ by [04]L in individual entries.

## Why the translation source can be tested directly

In an embedding coordinate X^I(x), the zero-momentum insertion is variation of the position of the plane. Translating all centres by a constant a^I multiplies an amplitude with incident bulk waves by exp(i a·Σr), with r the normal momenta. This is a change of integration variable for an integrated D-instanton centre, with **relative** cutoff and cycle translated along with it. It leaves the relative gauge orbit, the exceptional integral, all collision loci and all incidence data unchanged. The same identity holds on a generating functional with labelled wave packets, with disconnected vacuum pieces divided out, before differentiation.

Differentiating gives the brane soft theorem [Lin, Shao, Wang and Yin](https://arxiv.org/pdf/1503.02077) (2.47). Its constant includes the scalar wavefunction normalisation, which is immaterial here. Choose the two bulk normals in a real four-plane and the two scalar polarisations proportional to e₅ ± i e₆ in the complement. The soft factor is identically zero, **including for nonzero unequal normals**. One need never multiply an infinite forward amplitude by zero. At zero normals SU(4) covariance allows this conjugate pair to be chosen as 12 and 34.

The distinction between a background variation and a soft wave matters. Keep generic hard momenta. A moving tree pole could join the soft leg to a brane particle through an absent abelian three-open coupling, or to a bulk scalar through B₁,₂. In the latter case neither 8+2+j nor 2+j equals 8 for an internal degree j from 0 through 4. This works before the parallel limit. In an Einstein embedding the leading scalar kinetic term is the expansion of the τ-independent tension. There is no τ ∂X ∂X kinetic conversion or single-X tension derivative from which to get a finite inverse-propagator attachment. At higher order the translation identity is applied to the **full** regular amplitude including all cancelled denominators. Normal-frame and continuum issues are separate from this local statement. See [PRIOR](PRIOR.md) and [BOUNDARY](BOUNDARY.md).

## Where this stops at degree ten

Take the same X on the first and primed hard charts of D375. In FLAG's three-column basis the two rows are

    ( −93533184,      63903744,  62161920)
    (1583572032, −14999738112, 687288240).

Their kernel is spanned by v=(6,1,8). This is the entire kernel of all leading displacement tests. Indeed [D376](../d376/WARD.md) §2 gives a nonzero T for a seed with brane multiplicities 1,1,3,3 in every term. At vanishing soft spinors no supercharge can change the occupation of that leg to two. Thus the kernel has dimension at least one. In our basis T v = 22118400. The leading scalar test would give a false uniqueness claim at this order.

One more bosonic row suffices for the **polynomial** problem. On chart one use p₀=t λ₄ λ̃₅ with the spinors on the right taken at t=0. Keep all open hard data fixed and solve anew for the two bulk dotted spinors. Take the linear term B of the same component. This is a null direction orthogonal to both bulk momenta. The exact row, including recoil, is

    B = (−70898688, 902780928, −272044800),
    B v = −1698969600,        T v / B v = −16/1229.

The determinant with the two leading rows above is −276459961258345978920960000. Since the leading soft polynomial vanishes identically on v, a change of recoil by a tangent motion of the hard chart cannot change B v.

There is a reason to test this direction. The infinitesimal tilt of the flat brane, X^I=ε n^I u·x, inserts a first soft derivative in an embedding description. For parallel hard bulk scalars their tangential variations vanish and their normal variations are proportional to n^I u·p_b. For u=λ₄ λ̃₅ both vanish. A rigid Lorentz rotation leaves their scalar polarisations unchanged. The intrinsic brane frame is carried with the plane. This kills the orbital variation of a differentiable lower amplitude. It **does not** show that a pole-subtracted physical derivative equals the action of this rotation. Even a regular local representative of a removed pole can have a nonzero linear term. The p¹⁰ residues through B₁,₄ at p¹⁰ and B₂,₂ at p⁸ in [D378 WARD-SOURCE](../d378/WARD-SOURCE.md) are genuine extra data. The leading D⁶F⁴ coefficient has no determination from this test alone.
