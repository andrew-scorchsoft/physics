# G49 B6 supplement: canonical local density and normalization, 31 December 2026

Conditional on H1 and the common corrected spinor/kinetic convention used in the existing finite-dimensional fermion pencil. This proves the local algebra independent of k. It does not prove that H1 is the physical string-field action, global contour, or common physical Berezin orientation. It also does not prove off-level domination.

## 1. Exact horizontal kernel

Use σ=(1,iτ1,iτ2,iτ3), EPS=[[0,1],[-1,0]] as in local/eh_limit.py and local/k3.py (both PR #154). Work in bold SWY (C.2–C.4) variables with canonical rescaling of the fundamental fermions below. Set z1=X0+iX3, z2=iX1−X2, so a spin matrix has columns (z1,z2) and (−z2†,z1†). Choose I=w2, J=w1†. The real flat metric is Tr|dz1|²+Tr|dz2|²+|dI|²+|dJ|². Let h run over the Hermitian generators, trace normalization 1. With the corrected common phase convention the constraint matrix D has rows (suppress indices of h by writing matrix values):

D1(θ,μ,μbar)=[z1,θ2]−[z2,θ1]+iμw1†−iw2μbar,
D2(θ,μ,μbar)=−[z1†,θ1]−[z2†,θ2]+iμw2†+iw1μbar.

These identities follow directly from contracting the adjoint fermion with EPS and a, and the two mixed terms (with w lowered by −EPS) as in the code. They are dimension-independent matrix identities, not a sample. Under the complex unitary map
(θ1,θ2,μ,μbar) ↦ x=(δz1,δz2,δI,δJ)=(θ1,θ2,iμ,−iμbar),
D1 is d([z1,z2]+IJ), and D2 is Hermitian orthogonality to the complex gauge vector ([h,z1],[h,z2],hI,−Jh). The latter follows by moving h through the trace. Thus the common kernel of D is exactly the complex horizontal tangent E, with complex dimension n=2(k−1) after removing translation trace. Define the anti-linear quaternionic isometry
j(x1,x2,u,v)=(-x2†,x1†,-v†,u†).
Direct substitution gives D(jx)=(D2(x)†,−D1(x)†), so the constraint maps are quaternionic up to the fixed output convention. On the central moment level, moment equations give vanishing cross-pairing of gauge directions with their three complex structures, whence DD†=L⊕L, where L is the real positive gauge Gram matrix. D†(DD†)^−1/2 is a unit isometry of the heavy subspace; j preserves the horizontal kernel. Choose all frames in quaternionic pairs. Coordinate phase factors i^k(−i)^k=1 per SU4 flavor; ordering permutations of the four flavor copies cancel in the overall determinant, as do permutations of two-component pairs. The heavy subspace and tangent frame changes are quaternionic unitary with complex determinant one in compatible frames. A fixed overall Berezin ordering convention is still required; this does not select the physical orientation.

Rotate to positive FI with rank-one stable Hilbert-scheme branch (J=0 identically, standard rank-one ADHM). Along that branch horizontal tangent dJ=0, hence μbar=0 on E, and the mixed χμbarμ Yukawa term vanishes after restricting to zero modes. For the adjoint piece K_h(x,y) in the actual pencil, the explicit EPS contraction gives Tr(x2[h,y1]−x1[h,y2]) which is −ω(x,h·y), where ω(x,y)=Tr(x1 y2−x2 y1)+u_x v_y−u_y v_x. The fundamental part of ω(x,h·y) is also zero since x,y tangent have δJ=0. Thus on E the canonically normalized symmetric bilinear is precisely minus the holomorphic moment Hessian, for arbitrary k. Minus cancels in the Gaussian square.

The FI rotation may be chosen within the common SU(2) acting on dotted spinor and moment triplet; determinant one for its complex doublets and real SO(3) triplet. The level measure and four flavor Jacobians do not acquire a continuous phase. A disconnected choice of basis, physical contour orientation or transverse gamma continuation is outside this argument.

## 2. Heavy Gaussian factors

SWY v1 (C.2–C.4) (https://arxiv.org/html/2602.21281v1) rescale mixed odd variables to bold variables. In the common corrected C.3 kinetic convention the adjoint symmetric Gamma contraction supplies factor 2C in constraint term, while the fundamental mixed term has C times i. Rescale each of the 8k bold mixed odd components by 2 to match the factors: bold μ=2μ_can and likewise μbar. The inverse Berezin determinant is 2^(−8k). The fundamental bosonic measure (SWY footnote 5 d^4w) supplies 2^(2k); combined β=2^(−6) per fundamental index. These constants assume the original SWY measures; a physical measure derivation is separate.

For each flavor A=1..4, D†(L⊕L)^−1/2 identifies the λ-paired complex heavy hypermultiplet directions, so DA=(L⊕L)^1/2. The heavy skew block has offdiagonal ±2C DA, yielding a Pfaffian (2C)^(2k²) det L times fixed exterior-order sign. The ordering sign per flavor is (−1)^(m(m−1)/2), m=2k². Raising to the fourth power removes it. Thus (2C)^(8k²) det L^4. Real normal and χ Gaussian integrations supply (π/C)^(9k²/2), detL^(−3/2−3), and free orbit supplies Vol U(k)detL^(1/2). Total det L power exactly zero.

## 3. Quartic coefficient from the Gaussian

Let Sg_c be the six antisymmetric SU(4) matrices η_r (r=1,2,3) and i etabar_r, η/etabar the opposite self-dual 't Hooft triples (as in local/k3.py). Their completeness is sum_c Sg_c,AB Sg_c,CD = 2 ε_ABCD (possibly an overall orientation sign; flipping it does not affect the top power below). With K_h as above, J_c=C sum_{ABij} Sg_c,AB K_hi j ψ^A_i ψ^B_j. Integrate real χ with Cχ^TLχ: exp[sum_c J_c^TL^−1J_c/(4C)]. Hence exponent is (C/2) sum_{ABCDijkl} ε_ABCD P_ijkl ψ^A_i ψ^B_j ψ^C_k ψ^D_l, P=K L^-1 K. Reordering by the four flavor labels cancels the epsilon sign. There are 24 permutations, eight for each pair partition of four indices; K is symmetric, and the pairing is symmetric. Thus exponent is 4C S_ijkl ψ¹_i ψ²_j ψ³_k ψ⁴_l with S=P_ijkl+P_ikjl+P_iljk. This is an exact exterior-algebra identity, all n.

## 4. Derive R from full Gauss–O'Neill equation, not a sectional example

Let the real unit quaternionic blocks be (x,Ix,Jx,IJx); complexified vectors v=(x−iIx)/sqrt2, v'=(Jx−iIJx)/sqrt2 and Jv,Jv' antiholomorphic. The complex orthonormal *Hermitian* basis (v,v',Jv,Jv') has determinant +1 relative to the oriented real basis: group columns into (v,Jv') and (v',Jv), permutation even, determinants −i and i. Consequently the transformation determinant for Euler Berezin and form variables is +1; regrouping across blocks in pairs also even. The real bilinear metric complexification pairs v_i with Jv_j by minus the canonical symplectic form in an orthonormal symplectic E-frame.

Write G_h=i h·(as gauge generator), B_α(x,y)=g(I_α G_hx,y), α=0,1,2,3, I_0=Id. Bilinear quantities below include adjoint index h; products mean L^-1 pairing. B_0 skew, B_s s=1..3 symmetric because G_h commutes with complex structures. The exact flat-ambient Gauss/O'Neill curvature, in R(x,y,x,y)=section convention, is
R(x,y,z,w)=sum_(s=1)^3[B_s(x,z)B_s(y,w)−B_s(y,z)B_s(x,w)] + 2 B_0(x,y)B_0(z,w)−B_0(y,z)B_0(x,w)−B_0(z,x)B_0(y,w).
This follows from second fundamental form −sum_s I_s l L^-1 B_s and horizontal O'Neill tensor −l L^-1 B_0, signs cancelling in products.

Set P_ij=B0(v_i,Jv_j)=±i K_ij in the canonical frame; P symmetric. For x=v_i,y=Jv_j,z=v_k,w=Jv_l: B_J on pair of holomorphic or antiholomorphic vectors is −P, and B_K=B_{IJ} is respectively −i or +i times B_J. Thus the s=J,K contribution is 2P_ik P_jl; mixed J/K pairings vanish. For s=I, same-type pairings vanish and BI(y,z)=iP_jk, BI(x,w)=iP_il; term equals +P_il P_jk. The O'Neill terms give +2P_ij P_kl+P_il P_jk, since B0(z,x)=0. Sum is 2(P_ij P_kl+P_ik P_jl+P_il P_jk)=−2S_ijkl. The hyperkähler curvature is type (1,1) for each complex structure, so antisymmetry in both spin pairs gives R_{αiβjγkδl}=−2ε_αβ ε_γδ S_ijkl. Vanishing same-type pairs and the calculated mixed components determine every curvature component; no appeal to uniqueness of a sectional component.

## 5. Euler Berezin equality arbitrary E

Euler = Pf(Ω/(2π)), Ω_ab=(1/2)R_abcd ξ^cξ^d. Pfaffian as Berezin top coefficient of exp[(1/2)η^a Ω_ab η^b/(2π)]=exp[R_abcd η^aη^b ξ^cξ^d/(8π)]. Substitute the spin decomposition above. Each contraction ε supplies factor 2 on the odd labels, total four; exponent −S_ijkl η¹_iη²_jξ¹_kξ²_l/π. The determinant-one block basis ensures top coefficient evaluates in the same real volume orientation. Relabel four ψ's as η¹,η²,ξ¹,ξ², preserving grouped order. The top term for n=2(k−1) has exactly n quartics, so the quotient of the two coefficients is (−4πC)^n=(16π² C²)^(k−1), including sign because n even. This also holds when the Euler density vanishes: polynomial identity, not division by a nonzero sample. Thus
fibre = C^(2k−2)(16π²)^(k−1) e(g).
Combining with the factors in §2, C.4 prefactor 2^(−5k²+8k) C^(−2k²−2k+2), Vol U(k)=2πsqrt(k)Vol(SU(k)/Z_k) gives exactly the PR exponents 2^(3k²+6k−3), π^(9k²/2+2k−1), C^(3k²/2), sqrt(k) and group volume.

## Scope

Canonical spinor-to-moment pairing, all-k heavy determinant and Euler polynomial now have explicit derivation within the common corrected fermion convention. Physical identification of that convention with SWY (C.3) as corrected, the exact full quartic action, global measure/ordering of the physical amplitude, uniform off-level domination and all noncompact estimates are separately required. Do not claim independent specialist review. The constant is conditional on the same real Gaussian coefficient C and SWY normalizations; an allowed extra U(1) term can change it. No new numerical runs were needed for these finite-dimensional identities.

