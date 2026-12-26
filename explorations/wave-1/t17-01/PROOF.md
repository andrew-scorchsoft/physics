# Proofs

Status: PROVED here, by AI, with no outside review. Sections 1 and 2 are mostly known material, marked as such.

## 0. Setting

**Groups.** G is an absolutely simple real Lie group, meaning its complexified Lie algebra is simple. H = SL(2,C) x K maps into G by any homomorphism, regular or not. SL(2,C) is the double cover of the Lorentz group. K is a compact group containing the Standard Model algebra su(3)+su(2)+u(1). It could be the Standard Model group itself, SU(5), Spin(10) or Pati-Salam.

**Matter.** R is any finite-dimensional representation of G, irreducible or not. Write R* for its dual and χ_L, χ_R for the characters of the Lorentz types (2,1) and (1,2).

**One family.** F is the usual 15 or 16 left-handed states. Neutral singlets drop out of F - F*. As K-characters,

    F - F* = ± ∏_j (e^{v_j/2} - e^{-v_j/2}),

where ±v_1, ..., ±v_5 are the weights of the 10 = (3,1)_{-1/3} + (1,2)_{1/2} + conjugates. This is the 16 minus the 16bar of Spin(10).

**Clean chirality.** The chiral excess D = R - R*, restricted to H, is

    D = χ_L X + χ_R Y,   X = N (F - F*),   N ≠ 0.

So every unpaired piece has spin 1/2, and the left-handed unpaired pieces are exactly N families. Everything else comes in dual pairs or is self-dual. Y is not assumed.

If D has any other piece, that piece has no invariant mass term with anything else in R. Bringing in the conjugate field doesn't help: the proof below shows that conjugation sends D to ±D, so the total excess is 2D or 0. A clean spectrum is therefore the usual "families plus things that can be made heavy", with Lorentz symmetry and K unbroken.

## 1. Lemma 1: the factorisation (KNOWN)

Let n = 2m, let V be the n-dimensional vector representation of so(n), with weights ±w_1, ..., ±w_m, and put

    E(V) = ∏_i (e^{w_i/2} - e^{-w_i/2}).

*For every finite-dimensional R of so(n) there is a virtual character P of so(n+1), restricted to so(n), with R - R* = E(V) P. If R is irreducible with highest weight λ and isn't self-dual, then m is odd and P is ± the irreducible so(n+1) character with highest weight λ - (1/2, ..., 1/2).*

**Proof.** If m is even, every R is self-dual. If m is odd, R_λ* = R_λ', where λ' has the sign of λ_m flipped. Take λ_m > 0 and l_i = λ_i + m - i. In Weyl's formula for D_m the flip changes the sign of only one of the two determinants, so

    R_λ - R_λ' = det(x_j^{l_i} - x_j^{-l_i}) / ∏_{i<j} (x_i + 1/x_i - x_j - 1/x_j).

Weyl's formula for B_m has the same numerator when μ_i + m - i + 1/2 = l_i, that is μ = λ - (1/2, ..., 1/2). Its denominator is the one above times ∏(x_j^{1/2} - x_j^{-1/2}) = E(V). ∎

For spinor-type λ this is in Koike, math/0502397, section 2. It is an identity of characters, so it can be restricted to any subgroup.

**Consequence.** Restrict to a maximal torus of H and expand about the identity. If some w_i vanishes on H then E(V) = 0. If not, E(V) starts at degree exactly m, with leading term ∏ w_i. So **R - R* vanishes at the identity to order at least n/2**.

## 2. Without gravity (KNOWN since November 2026)

*If matter in any representation of so(n) gives N ≠ 0 net families and no other unpaired pieces, then n = 10.*

The excess N(F - F*) starts at degree 5, since the sum of (6Y)^5 over a family is 4320, not 0. So n/2 ≤ 5. The Standard Model has rank 4 and n/2 must be odd, so n = 10. ∎

Agrawal, Nee and Reig (2611.24671, section S3) already give this argument, in the form "the nonzero fifth SM trace requires a degree-five invariant". It settles what Fonseca (1504.03695, section 3.5) found by scanning SO(14), SO(18) and SO(30).

## 3. Theorem 1: with gravity, only fourteen dimensions work

**Theorem 1.** *Let the complexification of G be so(n), and let R have clean chirality with N ≠ 0. Then:*

1. *n = 14, and V restricted to H is (2,2) + 10. The 10 has the standard hypercharges.*
2. *Y = -X.*
3. *If R is irreducible over the complex numbers, it is one of the two half-spinors, and N = ±1.*
4. *G is locally Spin(3,11), Spin(1,13), Spin(7,7) or Spin(5,9), up to swapping p and q. If K contains SU(5), only the first two are possible.*

**Proof.**

*Y is ±X.* V is the complexification of a real representation for Spin(p,q), and is a quaternionic one for SO*(2m). Either way it is equivalent to its complex conjugate. Let σ be complex conjugation of characters on H. It swaps χ_L with χ_R and sends K-characters to their duals. It permutes the weights of V, so it sends E(V) to ±E(V). It fixes P, because so(n+1) characters don't change when the x_j are permuted or inverted. So σ(D) = ±D. Since D* = -D and χ_L, χ_R are self-dual, X* = -X and Y* = -Y. Hence σ(D) = -(χ_R X + χ_L Y), which gives Y = ±X.

*Rank.* D ≠ 0, so n = 2m with m odd. The simple factors and the centre of H's complexified algebra are the two sl(2)'s, sl(3), sl(2) and u(1), when K is the Standard Model group. Each acts non-trivially in D, so none is in the kernel of H → G. (For larger K, restrict to the Standard Model subgroup first.) So G has rank m ≥ 6, and so m ≥ 7.

*Degree.* Let ±a/2 and ±b/2 be the weights of (2,1) and (1,2). The excess D = N(χ_L ± χ_R)(F - F*) starts at degree 5 with the plus sign and degree 7 with the minus sign, because

    χ_L - χ_R = 2cosh(a/2) - 2cosh(b/2) = (a^2 - b^2)/4 + ...

By Lemma 1 it starts at degree at least m ≥ 7. So the sign is minus and m = 7.

*The embedding.* Compare leading terms. For some non-zero constants c, c',

    c ∏_{i=1}^{7} w_i = c' (a+b)(a-b) v_1 v_2 v_3 v_4 v_5.

Factorisation into linear forms is unique, so after relabelling w_1 ∝ a+b, w_2 ∝ a-b and w_{i+2} ∝ v_i. These seven directions are different. Now V is a genuine representation, so its weights form complete strings.

- *Lorentz.* In units of twice the spin, w_1 = c_1(1,1) and w_2 = c_2(1,-1), with c_1 and c_2 positive integers. If c_1 ≥ 2, lowering a gives the weight (c_1 - 2, c_1), which is in none of the allowed directions. So c_1 = 1, and likewise c_2 = 1. That is one copy of (2,2).
- *Colour.* The Weyl group makes the three coloured weights c(t_i + y), with t_i the triplet weights. Integrality makes c a positive integer up to conjugation. If c ≥ 2, lowering gives the weight (c-1)t_1 + t_2 + cy. For c ≥ 3 its colour part is in none of the allowed directions. For c = 2 its colour part is -t_3, but its charge 2y has the wrong sign and size to be proportional to t_3 + y, since y ≠ 0. So c = 1, which also fixes the hypercharge.
- *Weak.* The same argument as for Lorentz gives one doublet with |Y| = 1/2.

So V = (2,2) + 10. Then E(V) = ±(χ_L - χ_R)(F - F*), and dividing gives P = ±N on H.

*Irreducible R.* By Lemma 1, ±P is an honest irreducible character of so(15). On H it is the constant |N|, so H acts trivially. The kernel of an irreducible representation of a simple algebra is 0 or everything, so this so(15) representation is trivial. Then λ = (1/2, ..., 1/2) up to the last sign, and |N| = 1.

*Real forms.* For SO*(14), V restricted to H would be quaternionic. But (2,2) is of real type and appears once, which is impossible. For Spin(p,q), the (2,2) contributes signature (1,3) or (3,1). The coloured part contributes a definite form of size 6 and the weak part a definite form of size 4, each of either sign, because K is compact and each is irreducible over the reals. Up to an overall flip that gives (3,11), (1,13), (7,7) and (5,9). If K contains SU(5), the 10 is irreducible over the reals and must be definite, leaving (3,11) and (1,13). ∎

All four occur: branching the half-spinor gives (2,1)x16 + (1,2)x16bar.

## 4. Corollary: what is being counted

In Theorem 1, D is the excess of a complex representation R. A field can be of two kinds.

- **Real field** (Majorana-Weyl or any other real representation), with R its complexification. The (1,2) part is the conjugate of the (2,1) part, so the field holds N left-handed families.
- **Complex field** valued in R. The conjugate of its (1,2) part is a separate set of left-handed particles. The total is X - Y = 2X, so 2N families.

**Corollary 1.** *One irreducible multiplet of any kind holds at most two net families, never three.*

- *p - q ≡ 0 mod 8, that is Spin(3,11) and Spin(7,7): half-spinors are real. A real one holds one family, a complex one holds two.*
- *p - q ≡ 4 mod 8, that is Spin(1,13) and Spin(5,9): half-spinors are quaternionic, so no reality condition is possible and one holds two.*

This agrees with Nesti and Percacci's counts of one for SO(3,11) and two for SO(1,13).

**Corollary 2.** *In Spin(1,13) and Spin(5,9), the net family number is even for any matter whatever, however many multiplets there are.* So three net families need Spin(3,11) or Spin(7,7).

**Proof.** The element -1 of Spin(p,q) is the image of a 2π rotation in SL(2,C). Tensor-type pieces of R therefore contain only whole-number spin, so by cleanness their excess vanishes by itself. For p - q ≡ 4 mod 8 the spinor-type irreducibles are quaternionic: p and q are odd, so they are self-conjugate, and each sits once in (half-spinor) x (a real tensor representation, that of highest weight λ minus the half-spinor's). They therefore appear an even number of times in the complexification of any real representation. So P is twice a virtual character, and N is even. A complex field counts 2N, which is even anyway. ∎

## 5. Theorem 2: which simple groups are left

**Theorem 2.** *Let G be any absolutely simple real Lie group containing SL(2,C) x K as above, with matter in any finite-dimensional representation. If the chirality is clean and non-zero, then G is one of the four groups in Theorem 1, or its complexification is sl(n).*

**Proof.** B_n, C_n, D_{2k}, E7, E8, F4 and G2 have only self-dual representations, so D = 0. D_{odd} is Theorem 1. That leaves E6.

E6 can't contain the algebra at all. The map from sl(2)+sl(2)+sl(3)+sl(2)+u(1) must be injective, as in the rank step above. The image has rank 6, so it contains a Cartan subalgebra of E6, and its roots form a subsystem of E6's roots. That needs an A2 and three mutually orthogonal roots orthogonal to it. All A2 subsystems of E6 are conjugate, and the roots orthogonal to one form A2 + A2. That contains at most two orthogonal roots. ∎

The sl(n) case is a real escape. Take V = 3(2,1) + 16 for SL(22,C). The antisymmetric square is

    Λ²V = 3 (2,1)x16 + 120 + (Lorentz tensors that are neutral under Spin(10)),

and 120 is self-dual. So the 231 of SL(22,C) holds exactly three net SO(10) families and nothing else unpaired. This is SU(19)'s 171 = 3(16) + 120 + 3(1) with Lorentz added. SL(22,C) isn't absolutely simple, but the point is the same: SL-type groups aren't restricted. For an absolutely simple example, the 192-dimensional fundamental of SL(192,R) holds three families simply because (2,1)x3(16) has 192 real dimensions. The gauge anomalies of these examples have not been cancelled.

## 6. Theorem 3: a half-spinor never repeats itself

**Theorem 3.** *Let H be any group mapping to Spin(2m) in any way. Restricted to H, the multiplicities in S+ - S- are either all zero or have greatest common divisor 1.*

**Proof.** E(V) is, up to a unit, ∏(1 - e^{w_i}). Each non-zero factor is a Laurent polynomial with coefficients of greatest common divisor 1. By Gauss's lemma so is the product. Going from weight multiplicities to irreducible multiplicities is an integer change of basis with integer inverse, so it keeps the greatest common divisor. ∎

For m odd, S- = S+*. So the unpaired part of a half-spinor is never two or more copies of the same thing, for any gauge group and any definition of a family. This isn't special to the Standard Model.

## 7. Where it stops

**Counting only spin 1/2 makes the claim false.** Drop "clean" and look only at the (2,1) part. These embeddings are exact counterexamples:

| Group size | Vector representation | Net spin-1/2 families per real multiplet | What else is unpaired |
| --- | --- | ---: | --- |
| so(22), such as SO(7,15) | (2,2) + 2(2,1) + 2(1,2) + 10 | 3 | (3,2), (3,1) and mirror images |
| so(22), such as SO(3,19) | 3(2,2) + 10 | 5 | (4,1), (3,2) and mirror images |
| so(30), such as SO(11,19) | (2,2) + (2,4) + (4,2) + 10 | 3 | many, up to spin 7/2 in one factor |

The last two keep the usual link between spin and statistics; the first doesn't. By hand, for the second: (χ_L - χ_R)^3 contains χ_L^3 → 2χ_L and 3χ_Lχ_R^2 → 3χ_L, so 5.

**A confining extra force evades it.** SO(18) → SO(10) x SO(5) gives 3(16,1) + (16,5) + 2(16bar,4). Under SO(10) x SO(5) this is chiral but isn't clean. If SO(5) confined, the three singlets would be left. This is Wilczek and Zee's idea. The theorem says some such helper is compulsory.

**Assumed throughout:** four dimensions, linear finite-dimensional representations, and Lorentz x K left exactly unbroken as a subgroup of G. Extra dimensions, orbifold projections, infinite towers and copies added by hand are outside it.

**Not covered:** complex groups regarded as real ones, such as SO(n,C). Their complexification isn't simple.
