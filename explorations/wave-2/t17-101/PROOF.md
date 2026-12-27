# Proofs

Written by one AI agent on 26 December 2026. **No specialist has checked it.** A second AI agent read it line by line ([REFEREE.md](REFEREE.md)) and rechecked many steps with its own code. These parts changed or were added after that, and no fresh referee has read them:

- Theorem 3, case 2: the step showing that λ' can't divide α_s now compares spreads. The referee supplied the argument.
- Theorem 8, shape I: the sentence that rules out y₁ = y₂. The referee supplied the argument.
- The introduction to Theorem 9, and the remark after it that N is even. The referee supplied the remark.

The referee didn't check `rank3.py` in detail (the number 3,584), or Theorem 6's list of ways to get three beyond reading its proof. "Wave 1" means [PROOF.md of T17-01](../../wave-1/t17-01/PROOF.md).

## 0. Setting

**Groups.** G is a real Lie group containing the image of H = SL(2,C) x K. SL(2,C) is the double cover of the Lorentz group. K is compact and contains the Standard Model algebra su(3)+su(2)+u(1), so we may restrict to that. The map can be any homomorphism.

**Matter.** Take every field together with its complex conjugate. This gives a real representation. Write M for its complexified character on H. Let σ be complex conjugation: it swaps the two Lorentz halves and sends K-characters to their duals. Then σ(M) = M.

**Unpaired part.** D = M - M*. Write χ_L and χ_R for the characters of (2,1) and (1,2), F for the usual family, and

    E = F - F* = ± ∏_{j=1..5} (e^{v_j/2} - e^{-v_j/2}),

where ±v_j are the weights of the 10 of SO(10): three coloured ones t_i + η with η the hypercharge part, and two weak ones ±w/2 + Y/2. Matter is **clean with N families** if

    D = N (χ_L - χ_R) E.

Here N is the physical number of left-handed families, with conjugates counted. (Wave 1 counted a complex field before adding conjugates. That's why the usual complex half-spinor counts as two here.)

**Scalars never obstruct.** A Lorentz piece of type (j,j) in M comes with K-content Z that is its own conjugate, so its own dual, because K is compact. Only pieces with unequal Lorentz halves can be unpaired. This corrects the spark of T17-101, which thought spin-0 pieces in the 16bar were left over.

**Notation.** a, b, w are twice the third spin components, so (2,1) has weights ±a/2. In χ_L - χ_R the first term is (a² - b²)/4, so clean matter with N ≠ 0 has D starting at degree exactly 7 at the identity.

**Unique factorisation.** Characters live in the ring of Laurent polynomials with integer coefficients, which has unique factorisation. The seven factors 1 - e^v of (χ_L - χ_R)E, with v = (a±b)/2 and v_1, ..., v_5, are different primes, because each v is primitive in the weight lattice.

## 1. Theorem 1: a compact Cartan subgroup forbids families

**Theorem 1 (PROVED).** *If G has a compact Cartan subgroup, then D = 0 for every matter content. This covers SU(p,q), SO(p,q) with p and q not both odd, SO\*(2m), Sp(p,q), Sp(2m,R), E6(2) and E6(-14).*

**Proof.** On a compact torus every weight takes imaginary values, so complex conjugation inverts it. A finite-dimensional representation is fixed by its character on that torus. So the conjugate of R is the dual of R. M is its own conjugate, hence its own dual, and D = 0. For SU(p,q) the diagonal matrices are such a torus. ∎

For SU(p,q) this is just the statement that the invariant hermitian form identifies the conjugate of V with V*. If V contains (2,1)Z it also contains (1,2)Z, whose conjugate is a mirror. The list of groups is the textbook one. It agrees with wave 1, whose four SO(p,q) groups all have p and q odd. The key step is KNOWN: Proposition 2.8 of Kalinov, Vogan and Xu ([1809.03533](https://arxiv.org/abs/1809.03533)) gives the Hermitian dual, and for a connected group with a compact Cartan subgroup it says that every finite-dimensional representation is its own.

## 2. Theorem 2: SO(n,C)

SO(n,C) is regarded as a real group. Its complexified algebra is so(n) + so(n). V₁ is the vector restricted to H and V₂ = σ(V₁). Irreducible complex representations are R = R_λ ⊠ R_μ, with character λ(V₁) μ(V₂).

**Theorem 2 (PROVED).** *Let matter of SO(n,C) be clean with N ≠ 0. Then n = 14, and up to swapping the Lorentz halves V₁ is one of*

1. *10 + (2,2), the usual one;*
2. *10 + (2,1) ⊗ τ, where τ is a homomorphism K → SU(2): trivial, the weak doublet, or a pair of opposite hypercharges;*
3. *6 + (2,1) ⊗ (weak doublet) + (1,2) ⊗ (hypercharges ±1/2).*

*Here 6 is the colour triplet plus antitriplet and 10 = 6 + (weak doublets with Y = ±1/2). In every case one complex half-spinor is clean, with N = ±2 in case 1 and N = ±1 in cases 2 and 3.*

**The products.** Wave 1's Lemma 1 gives R_λ - R_λ* = E(V)P_λ for so(2m), with E(V) = ∏(e^{w_i/2} - e^{-w_i/2}). If m is even or n is odd everything is self-dual. Otherwise P_λ is 0 or ± the irreducible so(n+1) character with highest weight λ - ½. So

    D = E(V₁) P₁ + E(V₂) P₂.                                         (1)

**Size.** K and the Lorentz algebra act non-trivially in D, and V₁ and V₂ agree on K, so K embeds and n/2 ≥ 4. Each E(V_i) starts at degree n/2 or is zero, and D starts at degree 7. So n = 10 or 14.

**Colour.** V₁ must have no zero weight, or E(V₁) = E(V₂) = 0. An octet has zero weights, and a sextet needs 12 dimensions, leaving 2, too few for the weak and Lorentz groups. So colour appears as 3 ⊗ M plus its conjugate. If dim M = 2, M carries at most one of the weak and Lorentz algebras, and the 2 dimensions left over carry neither. So V₁ = 3_η + 3bar_{-η} + U, with U orthogonal of dimension n - 6. U must carry both the weak and Lorentz algebras.

**n = 10 fails.** A 4-dimensional U must be (2,1) ⊗ weak doublet or its mirror. Hypercharge then acts only on the triplets. The weights of V₁ are ±x_1, ±x_2, ±x_3, (±a±w)/2, and those of V₂ are the same with b for a. The Weyl reflection x_1 → -x_1, x_2 → -x_2 can be done in both factors at once. It fixes every representation of so(10) + so(10), and leaves a, b, w alone. So D is invariant under it. But the leading term of D is N(a² - b²)/4 · x_1x_2x_3 (w² - Y²)/4 up to a constant, with Y proportional to x_1 + x_2 + x_3, and it isn't invariant. So N = 0. ∎

**n = 14: leading terms.** Both products in (1) contain the three colour factors t_i + η. Unique factorisation of the degree-7 term fixes η to the family's value. Let p be the product of one weight from each pair of U and p' its mirror image. We need constants with

    c₁ p + c₂ p' = (a² - b²)(w² - Y²).                                (2)

Write A = a², B = b², W = w², Q = (charge)². The possible pieces of U with no zero weight are: (2,2); (2,1)⊗doublet; (1,2)⊗doublet; the doubles 2(2,1), 2(1,2) and 2(doublet) with opposite charges ±q; pairs of charges; and 8-dimensional pieces, namely (4,1)⊗doublet, (2,1)⊗(weak quartet), (2,1)⊗doublet with charges ±q, their mirrors, and pieces carrying only one or two of the three algebras. Those containing both the weak and a Lorentz algebra are:

| U | p up to a constant | Does (2) hold? |
| --- | --- | --- |
| (2,2) + doublets of charge ±q | (A-B)(W-Q) | Yes, with Q = Y² |
| (2,1)doublet + doublets of charge ±q | (A-W)(W-Q) | Yes: p - p' = (A-B)(W-Q), Q = Y² |
| (2,1) of charge ±q + doublets of charge ±q' | (A-Q)(W-Q') | Yes: p - p' = (A-B)(W-Q'), Q' = Y², any q |
| (2,1)doublet + (1,2) of charge ±q | (A-W)(B-Q) | Yes: p - p' = (A-B)(W-Q), Q = Y² |
| (2,2) + (2,1)doublet | (A-B)(A-W) | No: matching W forces an A or B term |
| (2,1)doublet + (1,2)doublet | (A-W)(B-W) | No: p = p' |
| (2,1)doublet + two pairs of charges | (A-W)QQ' | No W on the right |
| (2,1)doublet twice, or with (2,1) of charge ±q, or any 8-dimensional piece | contains A² | No: A² can't cancel |

The first four rows are cases 1 to 3. `verify.py` check C repeats this by machine for 618 candidates.

**All of them work exactly.** Write χ_τ for the character of τ, and χ_w, χ_q for the doublet and the charge pair e^{±Y/2}. Then

    case 1: E(V₁) = (χ_L - χ_R) E
    case 2: E(V₁) = (χ_L - χ_τ) E,   E(V₂) = -(χ_R - χ_τ) E
    case 3: E(V₁) = (χ_L - χ_w)(χ_R - χ_q) E₆,   E(V₂) = -(χ_R - χ_w)(χ_L - χ_q) E₆,   E = (χ_w - χ_q) E₆

up to common signs. A half-spinor and its conjugate give D = E(V₁) + E(V₂). In case 2 the sum is (χ_L - χ_R)E at once. In case 3 it is the identity

    (L - w)(R - q) - (R - w)(L - q) = (L - R)(w - q).   ∎

**Corollary (PROVED).** *If a 2π rotation acts on every irreducible multiplet of SO(14,C) as a plain +1 or -1, only case 1 is left. Then N is even for any matter, so three families are impossible.*

**Proof.** The rotation must act on V₁ as ±1. In cases 2 and 3 it acts as -1 on part of V₁ only. In case 1, V₁ = V₂ on H and σ fixes each half-spinor there. Half-odd-integer spin comes only from R_λ ⊠ R_μ with one of λ, μ of spinor type and the other of tensor type. Such a representation isn't its own conjugate, so it appears in M with its conjugate R_μ ⊠ R_λ, which has the same restriction. So D is twice a sum of terms E(V₁)P with P an integer combination of characters, and N = 2P. A constant P is an integer. ∎

## 3. Theorem 3: no irreducible multiplet of SO(14,C) holds three

**Theorem 3 (PROVED).** *Let R = R_λ ⊠ R_μ be irreducible, and let R and its conjugate be clean with N ≠ 0. Then R is a half-spinor of one of the two factors, and N = ±2 in case 1, ±1 in cases 2 and 3.*

Let λ' stand for the character of λ on V₂. Then, with P's as above,

    D = (λ-λ*)μ' + λ*(μ'-μ'*) + (μ-μ*)λ' + μ*(λ'-λ'*).                (3)

If λ isn't self-dual, λ = A + ½ up to the sign of the last entry, where A is a dominant weight of so(15) and P_λ = ±χ_A. Similarly μ = B + ½.

**Cases 2 and 3.** Restrict to the subtorus where E(V₂) = 0 but E(V₁) ≠ 0: χ_R = χ_τ in case 2, and χ_R = χ_w in case 3. There V₂ has a zero weight, so λ' and μ' are self-dual, and (3) becomes E(V₁)(P_λ μ' + P_μ λ'). Also (χ_L - χ_R)E = ±E(V₁) there. So

    P_λ μ' + P_μ λ' = ±N.                                             (4)

- *One of λ, μ self-dual.* Then a product of two honest characters is constant, so both are constant. The torus acts non-trivially in both vectors, and a simple algebra has no other proper ideals, so μ is trivial and A = 0. This is the half-spinor.
- *Neither self-dual, same signs.* Both products are constant, so μ' is constant. But μ isn't trivial. Contradiction.
- *Neither self-dual, opposite signs.* Then χ_A μ' - χ_B λ' = ±N.
  - *Case 2.* Expand in characters ch_s of the first Lorentz half, on which λ' and μ' don't depend: χ_A = Σ α_s ch_s and χ_B = Σ β_s ch_s, with characters α_s, β_s of K. Then α_s μ' = β_s λ' for s > 0 and α_0 μ' - β_0 λ' = ±N. Eliminating μ' gives ±N α_s = λ'(α_0 β_s - β_0 α_s). Suppose A ≠ 0. Then some α_s with s > 0 isn't zero, so λ' divides Nα_s. Pick a direction in K's torus. The largest weight of λ' is (A+½)·s', where s' is the sorted list of the sizes of V₂'s weights, ending in 0. The largest weight of α_s is at most A·s'. That's because its list has (τ/2, τ/2) where s' has (τ, 0), and the second majorises the first. Both characters are self-dual, so each smallest weight is minus the largest. Now compare the spread between largest and smallest weight. (Largest weights alone aren't enough, because the quotient could have a negative one.) Spreads add in a product of Laurent polynomials, so a non-zero multiple of λ' has spread at least 2(A+½)·s'. But α_s has spread at most 2A·s', which is smaller whenever s' ≠ 0. So λ' can't divide it, a contradiction. Hence A = 0, and B = 0 likewise. Then λ and μ are the two opposite half-spinors, and (4) reads ±N = ±(μ' - λ') = ±E(V₂) = 0.
  - *Case 3.* For a direction in the subtorus let s and s' be the sorted sizes of the weights of V₁ and V₂. The largest weights of the two products are A·s + (B+½)·s' and B·s + (A+½)·s'. Both are positive, so they must be equal: (A - B)·(s - s') = 0 for every direction. The vectors s - s' span all seven dimensions (`verify.py`, check D, exact). So A = B. Since V₂ has a zero weight, λ' = μ', and the left side is 0.

**Case 1.** Now V₁ = V₂ on H, σ fixes the characters, and D = 2(λμ - λ*μ*). With N' = N/2, dividing by E(V₁) gives P_λ μ + λ* P_μ = ±N'. The first two bullets go through as before. For opposite signs, χ_A μ - χ_B λ* = ±N'. Choose a direction whose orientation makes the last entries of μ and λ* negative. (Reversing the sign of a - b swaps the orientation, so both occur.) Equating largest weights gives 2(A_7 - B_7)s_7 = 0, so A_7 = B_7. Then A and B are both integral or both half-integral, and λμ is of tensor type. A 2π rotation acts trivially on V₁, so it fixes D. But it changes the sign of (χ_L - χ_R)E. So N = 0. ∎

## 4. Theorem 4: the other complex groups

**Theorem 4 (PROVED).** *Let G be a complex simple group regarded as real. If its matter can be clean with N ≠ 0, then G is locally SO(14,C) or SL(n,C).*

**Proof.** The groups of type B, C, D_even, E7, E8, F4 and G2 have only self-dual representations. SO(n,C) is Theorem 2. That leaves E6(C).

*Where Lorentz goes.* Project H's complexified algebra to the first e6. K embeds. The two Lorentz sl(2)'s can't both embed, since wave 1's Theorem 2 shows sl(2)+sl(2)+sl(3)+sl(2)+u(1) doesn't fit. So one of them, say the b half, acts trivially on the first factor, and the a half on the second.

*Which sl(2).* The centraliser of K's rank-4 torus has semisimple rank at most 2 and contains the a half. So the a half is a root sl(2), the diagonal of two orthogonal root sl(2)'s, or the principal sl(2) of an A2.

- *Principal in A2.* All spins are whole numbers, so there is no spin 1/2 and N = 0.
- *Diagonal.* Its centraliser has dimension 22 (check E) and is so(7) + u(1). An su(3) in so(7) acts on the 7 as 3 + 3bar + 1, so only a u(1) commutes with it. There's no room for su(2).
- *Root.* Its centraliser is sl(6), and 27 = (2, 6bar) + (1, 15). K sits in sl(6) as 6 = 3 + 2 + 1 with some hypercharges, because the only other six-dimensional choice, (3,2), leaves no room for hypercharge.

*Degree.* D is odd under duality. The invariants of E6 have degrees 2, 5, 6, 8, 9, 12, and duality changes the sign of those of degree 5 and 9. So the degree-5 part of D is c₁I₅ + c₂I₅', where the prime means the second factor. The degree-7 part is a combination of I₅I₂, I₅I₂', I₅'I₂ and I₅'I₂'. Let p_r be the power sums of the 6. From the 27, with spin component s = a/2,

    I₅ = 10 p₂p₃ - 12 p₅ - 20 s² p₃,    I₂ = 6 p₂ + 12 s².

Let J₅ and J₂ be the same expressions with s' = b/2 for s. The second factor has the opposite K-weights, so I₅' = -J₅ and I₂' = J₂. σ(D) = D makes the degree-7 part α(I₅I₂ - J₅J₂) + β(I₅J₂ - J₅I₂). It must be a multiple of s² - s'² times ∏v_j. The term α contains s⁴p₃, and p₃ ≠ 0 because of colour, so α = 0. What is left is

    144 β (s² - s'²) (p₅ - (5/3) p₂p₃).

On the colour torus alone p₅ = (5/6)p₂p₃, so the bracket is -(5/6)p₂p₃ ≠ 0. But ∏v_j vanishes there, because the weak weights do. So β = 0, the degree-7 part is zero, and N = 0. ∎

Together with wave 1: **a simple real group with clean families is locally Spin(3,11), Spin(1,13), Spin(7,7), Spin(5,9), SO(14,C), SL(n,R), SL(n/2,H) or SL(n,C).** For SL types this only says what isn't excluded.

## 5. SL groups with matter of rank at most two

V is the n-dimensional vector and W its conjugate. Matter is any number of V, Λ²V, S²V and duals. For SL(n,C) we also allow V ⊗ W, which is a real representation (hermitian matrices). Net numbers are γ, α, β and δ. A negative number means duals. δ counts real copies, so one complex field in V ⊗ W counts as δ = 2.

**Anomaly-free** means that the cubic trace over all fields vanishes on each factor of the complexified algebra:

    α(n-4) + β(n+4) + γ + δn = 0.                                     (5)

This is a formal condition on G. The Standard Model's own anomalies vanish for whole families anyway. Put p = α+β and q = α-β, so γ = 4q - (p+δ)n.

### Theorem 5: SL(n,R) and SL(n/2,H) give multiples of four

**Theorem 5 (PROVED).** *For SL(n,R) and SL(n/2,H), let the whole-number-spin part of V be self-dual (for example, no pieces like (3,1)). If matter of rank at most two is anomaly-free and clean, then 4 divides N. So three families are impossible.*

**Proof.** Now V is its own conjugate as an H-representation. Matter is a real representation of G, so M is an integer combination of V, Λ²V, S²V and duals with (5) and δ = 0. Split V = V₊ + V₋ by the 2π rotation and put O = V₋ - V₋*. The part of D that changes sign under the rotation is

    O · Q = N(χ_L - χ_R)E,    Q = pV₊ + γ.

At the identity Q = p(dim V₊ - n) + 4q = 4q - p dim V₋. V₋ is a sum of pieces (j,k)Z plus conjugates with jk even, so 4 divides dim V₋ and 4 divides Q at the identity.

Q divides N times a product of seven different primes. So, up to a unit, Q = ±c∏_{v∈S}(1 - e^v) with c dividing N. Q is invariant under the Weyl group, so S is a union of the Lorentz pair, the colour triple and the weak pair. Q is self-dual, so |S| is even. Q is fixed by σ but the Lorentz factor changes sign, so the Lorentz pair isn't in S. That leaves S empty or S the weak pair. (The unit is then trivial by self-duality.)

If S is the weak pair, Q = ±c(χ_w - χ_q). Then p times the number of weak doublets in V₊ and p times the number of e^{Y/2} singlets have opposite signs. Both numbers are at least zero, so that's impossible. So S is empty, Q = ±c, 4 divides c, and c divides N. ∎

*Example.* SL(64,R) with V = (2,1)16 + (1,2)16bar and matter Λ²V + 60V* is anomaly-free with 60 families.

### Theorem 6: SL(n,C) does give three

**Theorem 6 (PROVED).** *Let V = (2,1)A + (1,2)B + C with A and B self-dual K-representations. Matter of rank at most two is clean with N families exactly when*

    (p - δ)(A - B)(C - C*) = N E.                                     (6)

*For N = 3 the solutions are, up to signs and mirror images, with k·m·|p - δ| = 3:*

- *type I: A - B = k neutral singlets, C - C\* = m(F - F\*);*
- *type II: A - B = k(weak doublet - charges ±1/2), C - C\* = m(4 - 4bar), where 4 = (3)_{1/6} + (1)_{-1/2} is the quartet of Pati-Salam's SU(4).*

**Proof.** The spin-1 pieces are Λ²A, S²A, AB and so on, all self-dual. The spin-1/2 pieces from V are self-dual. Λ²V and S²V each contain (2,1)AC + (1,2)BC, and V ⊗ W contains (2,1)(AC* + BC) and its conjugate. Adding conjugates gives (6) as the coefficient of χ_L - χ_R. Then use unique factorisation as in Theorem 5. A - B is self-dual, so it is ±k times the product over an even Weyl-invariant set of the v_j, which is empty or the weak pair. The weak pair gives χ_w - χ_q. The remaining factors give C - C*: E, or E/(χ_w - χ_q) = 4 - 4bar up to sign. ∎

So in this class *the three always comes from a three somewhere*: three net copies of matter, three more Lorentz doublets of one kind in V, or three net copies in C. When condition (5) is added, γ is fixed and nothing else changes.

**Explicit anomaly-free sets (PROVED, exact branching in `verify.py`, second method in `check_independent.py`).** V₁₂ = (2,1)⊗doublet + (1,2)⊗(charges ±1/2) + 4 and V₂₀ = V₁₂ + 2(4).

| Group | V | Matter | N | (p-δ, k, m) |
| --- | --- | --- | ---: | --- |
| SL(12,C) | V₁₂ | 2Λ²V + S²V* | 1 | (1,1,1) |
| SL(12,C) | V₁₂ | 6Λ²V + 3S²V* | 3 | (3,1,1) |
| SL(12,C) | V₁₂ | Λ²V* + 2S²V + one complex (V⊗W)* | 3 | (3,1,1) |
| SL(20,C) | V₂₀ | 3Λ²V + 2S²V* | 3 | (1,1,3) |
| SL(20,C) | V₂₀ | Λ²V + 16V* | 3 | (1,1,3) |
| SL(21,C) | 3(2,1) + F | Λ²V + 17V* | 3 | (1,3,1) |
| SL(22,C) | 3(2,1) + 16 | Λ²V + 18V* | 3 | (1,3,1) |

In V₁₂ and V₂₀ the unbroken group can be the whole of Pati-Salam's SU(4) x SU(2) x SU(2).

### Theorem 7: without V ⊗ W, something must appear three times

**Theorem 7 (PROVED).** *Take SL(n,C) with only V, Λ²V, S²V and duals (δ = 0), and any V. If the set is anomaly-free and no multiplet appears three times or more, then |N| ≤ 2.*

**Proof.** The net numbers lie between -2 and 2. V must hold colour, weak and Lorentz groups, so n ≥ 7. Equation (5) then leaves only α = ±2, β = ∓1, γ = ±(12 - n), with 10 ≤ n ≤ 14, apart from sets with nothing unpaired. (`verify.py` check H lists them.) So |p| = 1.

Write V = Σ L⊗Z_L over Lorentz types L. A spin-1/2 piece in V⊗V needs one L with half-odd-integer total spin and one with whole-number spin. Any such L⊗L' contains (2,1) or (1,2) at most once in total. Such cross terms appear once in Λ²V and once in S²V, so their net coefficient is p. Let z be the total dimension of the Z_L of the first kind. Those L have dimension at least 2. So the net spin-1/2 content has at most

    |p| z(n - 2z) + |12 - n| z

states. Its largest value for 10 ≤ n ≤ 14 is 32, at n = 14 and z = 4. N families need 15|N| charged states, so |N| ≤ 2. ∎

The third row of the table shows that this fails once V ⊗ W is allowed.

### Theorem 8: twelve is the smallest n

**Theorem 8 (PROVED, by exact computer search plus the argument below).** *With matter of rank at most two, in any numbers, an anomaly-free clean SL(n,C) set with N ≠ 0 needs n ≥ 12, and n = 12 works.*

**Proof.** For a given V, D is linear in (p, q, δ) once (5) fixes γ. `scan_sl.py 11 -v` lists all 754 choices of V with n ≤ 11 with hypercharge ignored and any Lorentz content, and solves for a non-zero N exactly. Twelve survive. Up to mirror images, conjugates and a neutral singlet they are two shapes. We now add arbitrary hypercharges. By scaling take N = 3.

*Shape I, n = 11:* A = 1_{y₁} + 1_{y₂}, B* = 2_{y₃}, C = 3_h. The only lepton doublet is γB*, and it must appear three times, so γ = ±3. The only charged singlets are γA, and they must give three of charge 1. So {y₁, y₂} = {ε, 0} with ε = ±1. (The other option, y₁ = y₂ = ε, would need γ = ±3/2.) The colour antiquarks must come from p(3_{h+ε} + 3_h) - δ(3_{h-ε} + 3_h) = -3(3_{2/3} + 3_{-1/3}). So either δ = 0, p = -3 and h ∈ {2/3, -1/3}, or p = 0, δ = 3 with the same h. The quark doublet gives h - y₃ = 1/6 in the first case and h + y₃ = 1/6 in the second. Zero trace of hypercharge on V reads 2ε - 4y₃ + 3h = 0. The four possibilities give 2ε = 0, -1, -4 and 3. None is ±2.

*Shape II, n = 10 or 11:* A = 1_{y₁} + 3_h, B = 0, C = 2_{y₃} (+ 1_{y₄}), and (p, q, δ) is proportional to (2, 2, -1). The spin-1 part Λ²A = 3bar_{2h} + 3_{h+y₁} must be self-dual, so y₁ = -3h. Zero trace then gives y₄ = -2y₃. The quark doublets are 6(3,2)_{h+y₃} - 3(3,2)_{h-y₃}, which is three copies of (3,2)_{1/6} only if y₃ = 0 and h = 1/6. Then every colour triplet without weak charge has hypercharge ±1/6, so there is no antiquark with 2/3. ∎

At n = 12 the search over hypercharges up to 1 in steps of 1/6 finds V₁₂ and its mirror images only. That uniqueness is NUMERICAL, since other charges weren't tried.

### Theorem 9: with the right link between spin and statistics, nothing is left

In every example above except SL(64,R), V mixes half-integer and whole-number spin. Then the gauge field, which lies in V ⊗ V*, has components of half-integer spin, and Λ²V puts scalars and spin-1/2 particles in one multiplet. In the SL(64,R) example V has only half-integer spin, so the gauge field is fine, but the left-handed fermions in Λ²V have whole-number spin. So there are two rules to impose, one on V and one on the fermion multiplets.

**Theorem 9 (PROVED).** *Suppose a 2π rotation acts on V as a plain +1 or -1, which is the condition for all gauge bosons to have whole-number spin. Then an SL group with fermions only in half-integer-spin multiplets of rank at most two, and these anomaly-free, has N = 0.*

**Proof.** If V has whole-number spin there are no half-integer spins at all. If V has half-integer spin, every rank-two multiplet has whole-number spin, so the fermions are V and V* only. Condition (5) makes their net number zero, so D = 0. ∎

**The second rule is needed.** An earlier README said that the condition on V is enough by itself. That is **FALSE**. The referee's counterexample is SL(32,C) with V = (2,1)⊗16 and matter 28V + Λ²V*. The cubic sum is 28 - (32 - 4) = 0. Λ²V = (3,1)⊗120 + (1,1)⊗S²(16), where the 120 is self-dual and scalars never obstruct. So N = 28, clean.

*Remark, supplied by the referee and unchecked since.* With the condition on V alone, N is still even at rank at most two, so three families are impossible. If V has whole-number spin, N = 0. Otherwise every rank-two multiplet has whole-number spin, so all spin-1/2 pieces come from the net γ copies of V. Then γ((A - B) - (A - B)*) = N·E, and E has a coefficient ±1, so γ divides N. By (5), γ = -(α(n-4) + β(n+4) + δn). Every piece of V has even dimension, so n is even, and so are γ and N.

**At rank three Theorem 9 isn't true.** *Example (PROVED).* Take V = (2,1)⊗16, so n = 32, and T = V + V* + W + W*. Then Λ²V = (3,1)⊗120 + (1,1)⊗S²(16). Adding its conjugate gives a self-dual character, because 120 is self-dual and scalars never obstruct. T is self-dual and equal to its conjugate. So Λ²V ⊗ T with its conjugate has D = 0. All its spins are half-integer, but its cubic sum is (n-4)·4n = 3584, since T's own cubic sum vanishes. Therefore 3584 copies of V plus one copy of the dual of Λ²V ⊗ T are anomaly-free, with 3584 families. `rank3.py` finds no smaller number for this V at rank three. Three families would need other multiplets. We don't know whether they exist.

**Corrected on 27 December 2026, after the referee read this section.** The first sentence is **FALSE**: an [exact set](../../joining-up/one-group/scripts/check_512.py) has 512 families. The last question now has an answer. With integer-spin gauge bosons, three families are impossible at every rank ([proof](../../joining-up/one-group/README.md)).

## 6. Higher rank, without the spin condition

**PROVED by exact branching** (`verify.py` check G and `check_independent.py`). Take V = (2,1) + 5 + s singlets, with SU(5) unbroken. Λ^rV has only spin 0 and 1/2, and its spin-1/2 part is Λ^{r-1}(5 + s).

- *SL(7,C), s = 0:* V + Λ²V* + Λ³V is anomaly-free and holds exactly one family. No group with fewer dimensions has room for the Lorentz and Standard Model groups in V.
- *SL(16,C), s = 9:* V + Λ²V + Λ³V + Λ⁴V + 2Λ⁵V* + Λ⁶V is anomaly-free and holds exactly three. Nothing appears three times, and V has just one Lorentz doublet and one 5.

This is the analogue of Georgi's SU(11) set, where no multiplet repeats. We searched sets with this V in which no antisymmetric multiplet repeats, and found none with three families for 7 ≤ n ≤ 26.
