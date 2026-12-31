# D378 second wave — actual genus-two raw NSNS numerator and a primary hyperelliptic measure correction

Targets the two-open/two-bulk p8 source of D377/D378 with both scalar halves in fermion-strength insertions, beyond the restricted four-W block of MIXED-WORLDSHEET. **Result:** there is a nonzero disconnected even-spin, five-fermion-bilinear/one-bosonic-current coefficient, despite an exact vanishing of the all-six-bilinear trace in the same NSNS polarization. It is not the BRST/supermoduli completed open amplitude and does not determine the mixed source coefficient or the relation g40=2g31. Implementing the spin sum also revealed a separate reproducible missing factor in a primary formula, detailed below. No modular-duality fitting or external contact.

## 1. New primary bridge for actual six-chiral matter correlators

D'Hoker, Hidding and Schlotterer (DHS), [2211.09069v2](https://arxiv.org/pdf/2211.09069v2), *Cyclic products of Szegő kernels and spin structure sums I: hyper-elliptic formulation*, give six-point spin sums in Theorem 6.9 and Corollary 6.13, and five-point sums (6.16),(6.23). These are the disconnected chiral matter fermion bilinear sums using the supersymmetric even-spin measure. They do not claim the fully slice-completed six-point scattering amplitude; the connection to that future calculation is discussed after their (6.12). They are a way to evaluate a definite part of the RNS counterpart of the six-chiral pure-spinor calculation, including configurations with both scalar halves as field strengths. The missing contributions include supercurrent/PCO-induced connected terms and the RR scalar's spin fields. The same caveat applies to the use of closed-double even-spin weights as the standard local real lift on an open half (D377).

For a smooth real genus-two double take six distinct real branch points u_a, y²=∏(x−u_a). Each even spin structure is a partition A|B into two triples, with s_A²=∏_{a∈A}(x−u_a), s_B²=∏_{b∈B}(x−u_b), s_A s_B=y. DHS (2.26) gives the fermion kernel stripped by the common local square-root differentials:
    
    Kδ(i,j) = [s_A(i)s_B(j)+s_B(i)s_A(j)]/[2(x_i−x_j)].

A graph with two fermion insertions at every participating point acquires the spin-structure-independent factor ∏_i y_i^−1 after restoring the stripped local differential coefficients. This is valid away from branch collisions and coincident positions.

### A primary formula translation issue

DHS (I.18) states Υ8[δ]=θ[δ]^4 Ξ6[δ] as the sum of three terms; each term is θ[δ]^4 times a symplectic-pairing sign times three theta constants to their fourth powers. Their signed Thomae table (I.15) converts each fourth power into (det σ)^−2 times the pair of triplet Vandermondes of total branch degree six. Thus (det σ)^8 Υ8 has branch degree 24. In the displayed hyperelliptic translation (I.20), a cyclic summand for A=(a1,a2,a3), B=(b1,b2,b3) is printed as

    F = (a1−a2)^4(a2−a3)(a3−a1) ∏_{i<j}(b_i−b_j)^2
        × ∏_k (a1−b_k)(a2−b_k).

This is degree eighteen, not 24. The missing factor is ∏_k(a3−b_k)^2 in that summand. To see this directly, the three theta factors for a fixed pairing a1,a2 have partitions {a1,a2,b_k}|{a3,b_l,b_m}, k=1,2,3. Every (a3−b_k) occurs in the latter triple for the two other values of k, hence exactly twice. All other factors and multiplicities in F follow immediately. The sign convention for the full sum is fixed by the known four-cycle normalization (6.15); with the explicit signed Thomae table used in our script, (I.18) gives the **negative** of the corrected cyclic expression with F as written above. We use (I.18) and (6.15), not the printed I.20 sign alone. No sign was inferred from our target amplitude.

A concrete falsification of the literal printed expression's asserted A↔B invariance: take A=(-3,-2,2), B=(-1,1,3). The printed cyclic sums are 73,728,000 and −58,982,400 respectively. After inserting the missing factor per summand they instead both equal −13,271,040,000 (before the common sign). The script also enumerates the assignment of the six odd half-characteristics to branch labels; using I.15 and I.18 directly gives the corrected polynomial term-by-term (30 exact symbolic equalities checked, after one common sign convention). Three unrelated branch fixtures, including complex branch points, check all ten values. The corrected weights pass the exact partition-exchange and no-insertion sum; cycle sums C2 and C3 vanish at the sampled points, C4 agrees with (6.15) fixing the overall sign, and 68 independent five-cycle and (3,2)-cycle-product comparisons against the paper's compact (6.16),(6.23) agree to 60 digits. This establishes an apparent typographical omission in I.20 itself (the paper's other cycle formulas pass), not an assertion that their physical calculations used erroneous weights. The source PDF was opened at the displayed formula, which indeed lacks the factor. This small correction is independently useful to users implementing the direct hyperelliptic spin sum; no contact with authors has been made.

## 2. Exact helicity NSNS trace selection on the parallel-null slice

The target bulk3 spectator-top is the product of identical spin-one helicities opposite to the two open photons. Bulk4 axiodilaton has an NSNS trace polarization plus RR scalar. For the NSNS trace on parallel null momentum, choose the eight physical transverse polarizations in the ten-dimensional vector product. Two lie in the brane spatial transverse plane (D=+1 on the reflected half), six are geometric normal directions (D=−1). The normalized trace is their signed sum divided by sqrt(8). Use the actual zero-picture holomorphic vertices (in an overall common open-string rescaling)

    U_i = [e_i·∂X + c_f (k_i·ψ)(e_i·ψ)] exp(i k_i X),

with c_f the standard convention-dependent nonzero prefactor, factored out in comparing a fixed number of bilinears. The isolated fermion block at m bilinear vertices is the Pfaffian of the 2m×2m skew matrix of pairings

    A_ab = v_a·v_b Kδ(i_a,i_b),

where (v_{2i},v_{2i+1})=(k_i,e_i) in each bilinear vertex. Same-vertex contractions are normal ordered away. The PFaffian expands the full fermion combinatorics for these insertions, not just one arbitrarily selected cycle. It is still only the disconnected matter contribution before supercurrent and ghost completions.

For exact momentum tests use generic COM scattering with mostly-plus signature, analytic parameter t real and sinθ=2t/(1+t²), cosθ=(1−t²)/(1+t²). The outgoing physical momenta are (1,0,0,±1), (−1,−sinθ,0,−cosθ), (−1,sinθ,0,cosθ). Split the last two into equal halves at conjugate points, so there are six chiral momenta. Choose complex circular helicities for the open photons and opposite helicity for both bulk3 halves; this is the usual analytic helicity choice, with the names of the two signs interchangeable by CPT. The scalar trace basis is the two real transverse polarizations in the brane directions and the six unit normals. The check uses rational t and treats every Kij as an independent antisymmetric formal variable; no spin sum or particular Green function is assumed.

* **All six bilinears:** exact Pfaffian polynomial has 35 nonzero monomials for either brane transverse scalar polarization, with opposite coefficients. Each normal polarization is identically zero (one normal tested; all identical by SO(6)). Thus the bare entire NSNS trace vanishes before the spin sum, for all generic angles and all Kij, not just at a numerical sample.
* **Five bilinears, one bosonic current:** select the bare ∂X insertion at label i. Its chiral Wick contraction with an exponential j contributes e_i·k_j times ∂_i ln E(i,j) (with the common sign and i from the chiral free scalar OPE; see DMPS 2006.05270 (3.9)). The exact polynomial trace of this coefficient vanishes for all j if i is either brane photon 1,2 or either scalar half 5,6. It is **nonzero** if i=3 or 4, the two opposite-helicity graviton halves. For i=3,j=1 it has ten nonzero Pfaffian monomials; for example the coefficient of K12 K14 K25 K46 K56 is −16t²/(1+t²)² with unnormalized circular polarizations (all labels one-based). Here both scalar halves are in the fermion bilinears, so this explicitly evades the previous all-four-W restriction. It is a momentum-degree-six term (five bilinears each supply one momentum; the boson Wick contraction supplies one more). Multiplication by the first Koba–Nielsen term supplies two further momenta at p8.
    
These exact combinatorial tests are in check_mixed_spin_selection.py; the vanishing of the six-bilinear block is not a general amplitude protection theorem. In particular it does not exclude terms containing two supercurrent insertions, or RR and odd-spin sectors.

## 3. Actual planar compact sample for the nonzero five-bilinear coefficient

Use branch points (-3,-2,-1,1,2,3), and points
     
    x1=4, x2=1.5,
    x3=.2+.7i, x4=conj(x3),
    x5=2.5+.9i, x6=conj(x5).

Use the branch y(x)=∏_a sqrt(x−u_a) analytic from the upper half-plane, then the conjugate reflected branch on points 4,6; boundary points are the upper limiting values. These are two ordinary boundary insertions and two reflected interior pairs on the dividing real three-boundary half, not six independent boundary positions. At θ=π/2, unit-normalized circular polarizations and trace divided by sqrt(8), the direct spin sum of the five-bilinear Pfaffian coefficients, stripping the overall (det σ)^2 and the common vertex normalizations but restoring the y_i factors, yields

    current leg 3, exponential leg 1:
        −0.00001869944614036473152046733
        +0.0000449718708078255752763496 i
    current leg 3, exponential leg 2:
        opposite
    current leg 3, any other leg:
        0.

The reflected leg 4 has the conjugate coefficients. Momentum conservation is independently checked (the sum over exponential labels is zero). Thus a nonzero coefficient multiplies the genuinely distinct prime-form derivative difference ∂_3 ln(E(3,1)/E(3,2)) in this raw disconnected section. Its simple poles have opposite residues at two distinct points. It cannot be dropped on the grounds that every NSNS trace vanishes, or that the old four-point compact kernel suffices. This is not a computed full interior correlator: the prime-form derivative's loop-momentum companions and all other allocations, including currents on the reflected factor and source/collar repair, must be combined to produce a gauge/homology-invariant result. It is not a claim that the reflected sum survives integration. The direct ten-spin sum was crosschecked against every five-cycle and (3,2) factorized cycle-product formula on the participating sets (68 checks), rather than accepting one numeric Pfaffian method. The exact helicity polynomial proves a nonzero kinematic coefficient before spin sum, and the well-conditioned numerical spin sum with independent compact-cycle formulae shows it survives that **restricted** spin sum. No full RR polarization projection, no BRST slice completion, no modulus integral and no physical sign/normalization of the complete p8 interaction are claimed.

## Decision

The six-chiral calculation cannot be circumvented by simply imposing a four-W selection rule: a concrete bare NSNS five-bilinear coefficient survives though the all-bilinear one does not. It supplies a required independent check for a future full mixed p8 computation. The spin sum machinery of DHS is a useful positive bridge; the associated apparent missing degree-six factor in their printed I.20 is separately checkable. The most economical next actual step is the full real slice-completed six-point correlator, with the two current/PCO companions and the scalar RR partner, followed by the physical lower-source projection in the g40/g31 basis. Reproduce with check_mixed_spin_selection.py and check_mixed_numerator.py. No specialist validation.
