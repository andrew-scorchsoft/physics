# D363 · Which mixed states carry Fourier charge one?

**Decision.** In a physical string spectrum the restriction to torus momentum q=±1 does not follow from first Fourier charge. The oscillator level varies across the p sum. For a level-only weight we find an exact sieve over oscillator mode numbers, a positive answer in every q sector for the perturbative twelfth helicity trace, and a sharp failure of absolute convergence if this trace alone is used in the mass logarithm. With actual unitary transition probabilities the entire heavy **production** tail instead obeys [the transfer bound](ASYMPTOTIC.md). These statements concern different observables.

## Levels and signed weights

Use [D362's units](../d362/WRAPPED-MIXED.md). Fix (p,q)≠(0,0), d=gcd(|p|,|q|), τ=x+iy, integer w and W=|w|. With an orientation chosen, the primitive string type is (p/d,q/d) in the convention p−qτ. Its winding around the IIB circle is d. The momentum on that circle is w, the fully wrapped M2 charge. [Schwarz](https://arxiv.org/pdf/1307.5795) §2 (11–14) gives

    N_L−N_R = dw,   min(N_L,N_R)=0 in the BPS sector,
    N = d W,    M = 2π|p−qτ|/√(A y) + W √(2π T₃ A).

Flipping the relative orientation swaps the excited chiral sector. The additive mass follows by level matching and chiral saturation. The tension of a primitive string (a,b) is √(2π T₃/y)|a−bτ|. Its noncompact excitations need not be heavy as A shrinks, and their masses and vertices do not follow from the formula above. A pure KKB particle has (p,q)=0 and W>0. It is the 256-state bulk KK multiplet with M=W/R_B, not a further localised 256-state brane particle. The pure KKA multiplet has W=0, also 256 states, of different chirality. See [de Wit–Lüst](https://arxiv.org/pdf/hep-th/9912225) (5–11), §3. A mixed state has only eight preserved bulk supercharges. The [neutral M5 projector test](../d362/WRAPPED-MIXED.md) has no common invariant spinor with a separated wrapped M2 of either sign. These counts describe the bulk representation.

Here is an independent one-plane derivation of the perturbative count. Choose 2J the rotation generator with vector weights ±2 and six zeros, and spinor weights ±1 four times each for either chirality. Let t track 2J via exp(t 2J), and ξ track the level. The graded character of either ground factor is

    C(t)=2 cosh(2t)+6−8 cosh(t)=(2 sinh(t/2))⁴ .

The eight boson oscillators at each positive mode n use the vector weights, and the eight fermions use the spinor weights. With only one side excited, the signed one-string character at fixed N is

    Z_N(t) = C(t)² [ξᴺ] ∏_{n≥1}
       (1−ξⁿ exp(t))⁴(1−ξⁿ exp(−t))⁴ /
       ((1−ξⁿ)⁶ (1−ξⁿ exp(2t))(1−ξⁿ exp(−2t))) .

The log of the oscillator product is Σ_{n,l≥1} ξ^(nl) C(lt)/l. Since C(t)=t⁴+O(t⁶), this yields for N>0

    [t^j] Z_N = 0 for j<12,       [t¹²] Z_N = σ₃(N)=Σ_{l|N} l³ .

This is the known twelfth helicity supertrace in units of the smallest mixed multiplet. The ground N=0 sector gives [t⁸]Z₀=1. The boson factor matters here. Compare [Bossard–Pioline](https://arxiv.org/pdf/1610.06693) (2.12–15), using a rotation in one noncompact plane and the same perturbative chiral oscillator count. A physical unitarity sum over final states uses the **ordinary** character at zero angle, obtained here at t=iπ, where the extra spin sign removes the grading:

    D_N = 256 [ξᴺ] ∏_{n≥1} ((1+ξⁿ)/(1−ξⁿ))⁸ .

| N | States D_N | D_N/4096 for mixed levels | Twelfth trace for mixed levels |
|---|---:|---:|---:|
| 1 | 4096 | 1 | 1 |
| 2 | 36864 | 9 | 9 |
| 3 | 245760 | 60 | 28 |
| 4 | 1347584 | 329 | 73 |

Thus q=±1, W=1 has precisely one minimal perturbative mixed multiplet per (p,q,w), with 2048 states of each statistics. Its character is C(t)³. Higher levels illustrate why even a signed count knowing the index would lose transitions. The raw count is for a free single string in a perturbative duality frame. It cannot simply be continued to a count of stable one-particle poles at all couplings. Nonprimitive threshold states, pairing into long multiplets and multiparticle channels require separate treatment. The examples q=1 for every W and W=1 for every q already have primitive total charges. The bulk B₁₂ is not an established brane weight even there.

## Exact shear arithmetic at finite labels

For q=r>0 write p=a+rj with 0≤a<r, and z=j+a/r−x. For a weight f(N) multiplying a common kernel H_r(z) and no other p dependence, the coefficient of exp(2πikx) after the p sum is

    C_f(r,W;k) ∫_ℝ dz exp(2πikz) H_r(z),
    C_f(r,W;k) = Σ_{a mod r} exp(−2πika/r) f(W gcd(a,r))
               = Σ_{d|r} c_{r/d}(k) f(Wd).                       (1)

Here c_n(k) is the Ramanujan sum over units modulo n, including c₁=1. This follows by unfolding each residue and grouping the a with common gcd. For a constant f it is r f if r divides k and zero otherwise, explaining the q=±1 restriction in the unit-weight charge-one calculation. For two opposite values of q one must respect the chosen orientation and any symmetry factors. No factor of two has been inserted in (1).

Writing μ for the Möbius function and resolving coprimality by inclusion–exclusion gives

    C_f(r,W;1) = Σ_{l|r} μ(l) f(Wr/l),
    C_f(r,W;k) = Σ_{e|gcd(r,k)} e C_f(r/e,W;1).                  (2)

For the full one-plane character f(N)=Z_N(t), this has a direct state interpretation. Fix level Wr. Configurations in which **every occupied oscillator mode number** is divisible by l are in spin- and statistics-preserving bijection with configurations at level Wr/l, by division of mode numbers. Ground factors are unchanged. Therefore (2) at charge one retains exactly configurations whose occupied mode numbers have no common prime factor dividing r. This is a statement about the arithmetic coefficient after unfolding, not an individual-particle superselection rule. For the ordinary count all of these weights are positive. For instance r=2, W=1 gives D₂−D₁=32768, rather than zero. The surviving unsigned count grows at least exponentially in √(Wr): for m=floor(√(Wr)) and Wr sufficiently large choose any subset of modes 2,…,m in one boson species and fill the unused level with mode 1. All choices pass the sieve.

For the twelfth moment f(N)=σ₃(N), prime powers give the closed form

    C₁₂(r,W;1) = r³ Σ_{h|W, gcd(h,r)=1} (W/h)³ .               (3)

Indeed if a prime has exponents i>0 in r and j≥0 in W, the difference of divisor sums is p^(3(i+j)). At i=0 its factor is σ₃(pʲ). This proves (3), including the lower bound (rW)³. At W=1 and general positive k, (2) gives r³ σ₋₂(gcd(r,k)). The joint Dirichlet series gives a useful all-charge check. In Re s, Re t >4,

    Σ_{r,W≥1} C₁₂(r,W;k) r⁻ˢ W⁻ᵗ
      = σ_{1−s}(k) ζ(s−3) ζ(t−3) ζ(t) / ζ(s+t−3).              (4)

To see this set W=h n in (3) and sum n, then enforce (h,r)=1 using μ. Finally sum the factors e in (2). These half-planes are sharp for absolute convergence with real positive powers, by the lower bound along the two axes. In this product class each extra r³ from a residue such as the one below raises the required exponent of r by three. This is not a zeta prescription for a divergent physical amplitude.

### Two distinct tests

1. The spin-independent crossed elastic pole product in [BULK](BULK.md) under its simple-pole assumptions has the q=1 coefficient per polarisation given there. For a sum over equal-weight spin states at q=r multiply it by r³ C_f(r,W;k). The r³ follows because m³ is homogeneous of degree three in |p−qτ|, and the polynomial pieces have only zero-frequency support in the specified distributional projection. For the free spectrum use f=D_N, and for the helicity derivative use f=σ₃(N). The bare supertrace vanishes at t=0. This checks an actual factorisation datum, not a physical double-pole continuation to the production region. Neither raw degeneracies nor an index determine the production probabilities.
2. In [D362's scalar logarithm](../d362/WRAPPED-MIXED.md) the positive-k transform of log M² in (1) is `−exp(−2πky) R_y(W α/r,k)/k`, with α=A√(T₃/(2π)) and R_y the ratio in D362 (2). The upper and lower relative bounds in D362 hold unchanged after replacing its b by W α/r. With (3) there is no suppression by the arithmetic weight. At any fixed r,y the band 1≤W α/r≤2 contributes at least a constant times r⁷ α⁻⁴ at k=1 after stripping the common exponential, as α→0. Indeed R_y≥erfcx(2√π)>0 there, and there are order r/α terms of weight at least r³(r/α)³. At fixed α,r the W sum already diverges since the ratio falls only as 1/W. This failure persists at r=1, without relying on nonprimitive total charges.

A comparison is [1712.02793](https://arxiv.org/pdf/1712.02793) (3.5–7), where the bulk protected calculation supplies a mass- and charge-dependent numerator as well as the index. There is no reason to use that numerator or the formal regularisation of a different observable here. The failure of these two extrapolations coexists with the real-energy unitarity bound because the latter applies to a full scattering probability with its actual energy dependence.

## Replacing a level-only weight by one physical pair observable

There is a more general projection that does not require a universal oscillator insertion. Assume exact SL(2,ℤ) covariance of the complete scattering probabilities in fixed noncompact Einstein units, including a covariant prescription for any degeneracies. Use one physical partial wave of the identical scalar channel in [ASYMPTOTIC](ASYMPTOTIC.md), with a smooth energy average of bounded support v≤v_max. Tag the two-particle final state by opposite nonzero torus charges and opposite circle momenta. Sum over all actual stable polarisations of the selected BPS multiplets, setting an absent channel to zero. This is an exclusive cut (or a consistently resolved variant with a covariant projector), not a postulated index. Define U_{d,W}(τ) as its contribution to Im f_J for the torus charges ±(d,0), summing both choices of the sign of w on the positively oriented leg for W>0. Each unordered pair occurs once. Its T transformation leaves these charges fixed, so U is periodic in x. The neutral initial scalar and an inclusive final spin sum avoid modular helicity phases.

For a primitive direction (a,r) with r>0 take a matrix with bottom row (−r,a) and top row (l,j), al+rj=1. It sends (a,r) to (1,0) in the p−qτ convention. The transformed seed argument is

    τ' = −l/r + 1/[r²(z−iy)],     z=a/r−x.

Hence the entire selected orbit at fixed d,W has coefficient

    U_k(y) + Σ_{r≥1} Σ_n S(−k,−n;r) ∫_ℝ dz
        exp(2πi [kz + n z/(r²(z²+y²))]) U_n(y/[r²(z²+y²)]) ,    (5)

where U_n(Y) is the nth axion Fourier mode of this one physical seed at Y and S(m,n;r)=Σ_{a mod r, (a,r)=1} exp(2πi(ma+n a⁻¹)/r). The separate U_k is the direction (1,0). To derive (5), first group coprime a in residue classes modulo r and unfold the x interval as in (1). The integer l is a⁻¹ modulo r. Fourier expansion in the transformed x' gives the stated Kloosterman sum. This is ordinary Poincaré-series arithmetic, compare [2005.07793](https://arxiv.org/pdf/2005.07793) App. B. The charge transformation and primitive string orbit are the [IIB duality dictionary](https://arxiv.org/pdf/hep-th/9508143). The use on an exact brane scattering observable is conditional. For a continuous periodic seed on the relevant compact patches, take the n sum in the Fejér sense. With insufficient regularity retain the original finite residue sum of U(τ') instead of invoking convergence on a curve.

At finite A and v_max only finitely many charges and bounded z contribute: in the transformed frame the threshold requires 2πd/√(A Im τ') + W√(2πT₃A) ≤ √v_max/2. In particular rd≤√(A v_max)/(4π√y). For every r>0 the transformed inverse coupling is at most 1/(r²y). Thus the pair sector with nonzero second torus momentum does **not** reduce to a weakly coupled fundamental string calculation at large y. A change of duality frame to make that seed perturbative generally changes the charge again. Nonzero seed harmonics and the q=0 term are additional reasons that the one-dimensional shear log cannot serve as a physical formula. By (2) of [ASYMPTOTIC](ASYMPTOTIC.md), even this full orbit has no surviving production tail in the smeared probe as A→0. The seed may still help test finite-area transition calculations. It does not describe other light channels, or determine virtual effects in them.

Run `python -B check_spectrum.py` for independent integer Fock counts, angular moments, residue and divisor identities, the band test and direct numerical unfolding of a finite-support seed. These checks do not evaluate the unknown production matrix, its finite-energy virtual effects or the common hard conversion.
