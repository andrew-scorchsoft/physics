# Independent compact calculation at k=2 and one D3

**Pass for the implemented integral.** This is a local proof and a calculation of its integral over the whole resolved space. To identify the original physical number also requires (i) equality of the source action, measure and orientation with the implemented ones, (ii) finite-C Ward constancy and (iii) uniform control of the noncompact limit. No priority or specialist validation claimed. This review addresses the previous conditional gap in explorations/five-track-audit/G49.md. A wrong orientation, missed branch or factor in the angular volume would defeat the comparison even if five sample points agreed.

I read SWY arXiv:2602.21281v1 directly, especially p.7 footnote 5, (3.3), (4.5–8), (4.10–14), (4.22–23), (C.1) and the pinned newmc.py at 92e73a62969b37ada3c032b2861d09cf8d4782b3. Before opening the C packet I chose a different representative with diagonal I I† and a 10 by 8 minor reduction. The packet uses triangular X instead. My result below uses no fit to its values. Here C means the positive disk constant and ζ>0 the matrix shift, so the total trace shift is 2ζ in direction 3. The metric on every real adjoint is Tr(dA²), with the usual Euclidean metric on the real and imaginary parts of w. The extra 16 in the measure is external to that metric.

## Orbit and geometry

In sampler order let X=a4+i a3, Y=a2−i a1, I=w[0] as column, J=w[1]†. This map is a real isometry by the trace norm. Writing Z=Σ sigμ aμ gives rows (X,Y†) and (−Y,X†). Direct Pauli contraction of quad gives

    M3=[X,X†]+[Y,Y†]+II†−J†J
    (M1−iM2)/2=[X,Y]+IJ.

At M3=ζ1, other M=0, the traces require |I|²=2ζ+|J|² and JI=0. Take I along e1, so J is along e2ᵀ. If J≠0, taking traces of the complex equation against X,Y forces both lower left entries zero, then M3,11≥|I|²>ζ. Thus J=0. The commuting traceless X,Y are proportional since the centraliser in sl2 of any nonzero element has dimension one (Jordan form), and they cannot both vanish. Undo an undotted SU(2) rotation to put Y=0. With I=q e1, q=√(2ζ), write X=[[u,v],[t,−u]]. Then |t|²−|v|²=ζ and u t*−v u*=0 force u=0. The residual colour diag(1,exp(iβ)) and the overall phase of X allow t>0,v≥0. Write

    D=t²+v²=ρ²,  r²=tv,  ρ⁴=4r⁴+ζ²,  f=1−ζ²/ρ⁴.

The eigenvalues are ±r and the representative has the same invariants as the packet's upper triangular one. Recover all solutions up to colour by (X,Y)=(n1 X0,n2 X0), n a complex unit two-vector, X0=[[0,v],[t,0]]. The column of lower entries fixes n up to phase and fixes t. The upper entries require equality of the opposite colour phases whenever v>0. Hence exactly n∼−n for ρ>√ζ, and the entire Hopf circle collapses at v=0. The actual colour stabiliser is trivial even at v=0, since fixing I and X0 e1 fixes the basis. The bolt is CP¹, and decreasing v continuously to zero retracts the quotient onto it. There is no extra Weyl or centre factor.

### Symmetries, including fermions

For undotted U and dotted V in SU(2) and colour G in U(2), use Z→U Z Vᵀ followed by colour conjugation, w→VwGᵀ, χ→GχG†. U=[[a,b],[−b*,a*]] rotates (X,Y) to (aX−bY,b*X+a*Y), preserving both moment equations. V rotates all three moment components together via V†τV because the first row of Z transforms as a spinor and the Pauli contractions have the same ordering. These are real isometries. Define R_ts=Tr(G†T_t G T_s) in the orthonormal colour basis T=(τ1,τ2,τ3,1)/√2. This is a real rotation fixing the trace. The transformed sampler matrix is P F Pᵀ with

    Pθ=U⊗1₄⊗R_traceless, Pλ=V⊗1₄⊗R,
    P56:64=1₄⊗G, P64:72=1₄⊗G*.

Indeed U ε Uᵀ=V ε Vᵀ=ε and εV*=Vε. Every commutator matrix transforms by R and Rᵀ, and the two λ–fundamental tensors use T w and Tᵀ ε w* in colour notation. Their columns acquire Gᵀ and G† respectively. These formulas hold on all fields including the λλ term. det P=1 since the conjugate pair cancels and the other determinants are one. Thus the Pfaffian and Gaussian integral are invariant under every change used here, without assuming a modulus replaces the Pfaffian.

### Mass, coarea and volume

L is the Gram matrix of the gauge tangents i([T,X],[T,Y],TI,−JT) in the flat real metric. It equals the single-χ quadratic form in the action. At the representative it is block diagonal with entries 2t(t−v),2t(t+v) and block [[3t²+v²,ζ],[ζ,ζ]]. Hence

    det L=8 t² ζ² D,   (L⁻¹)33=1/(2D)    (one-based colour).

The real differential of M has Gram 4 diag(L,L,L). For explicit verification, differentiate the real moment to [dX,X†]+[X,dX†]+dI I†+I dI†, the half-complex one to H=[X,dY]+I dJ, then project H+H†, i(H−H†), dM3 onto T. Summing over real orthonormal X,Y directions T1..3,iT1..3 and fundamental directions e_j,i e_j gives the stated matrix by multiplication (exact.py checks every component). Symmetry transports it globally. Thus submersion and uniform positive mass on compact portions hold including the bolt. The normal coarea multiplier is 2⁻¹²(det L)^(−3/2), while the colour orbit volume is Vol U(2)√det L.

For the quotient metric the radial derivative is horizontal by reality and off-diagonal form. Its squared length is dt²+dv²=dρ²/f. At n=(1,0), dn=(iα,β), α real, β complex, the Y tangent has norm squared D|β|² and is horizontal. The phase tangent iX has squared norm D, and only diagonal colour acts in its direction. Minimising over diag(g1,g2) gives the residual norm

    min [(1−g1+g2)²v²+(1−g2+g1)²t²+q²g1²] = D−ζ²/D.

There are no mixed products of the three parts. Therefore for unit round S³ forms σ_i with σ3 the Hopf form,

    ds²=dρ²/f + ρ²(σ1²+σ2²+f σ3²),   ∫angular dvol=π²ρ³ dρ.

The last factor uses S³/{±1}. Near ρ=√ζ=b, the transverse metric has leading form ds²+4s²σ3² with s=√(b(ρ−b)), and phase period π, so the bolt is regular.

## Exact leading Pfaffian

At C=0 all 32 λ rows must pair into the other 40 rows. The four remaining pairs are χ-linear. Work in the actual order of linear(), with the top θ,λ,μ-type blocks of sizes 24,32,8,8. For each of four internal A the non-λ rows are the two θ triples followed by the first and second fundamental doubles. Its mixed block B against the two λ quadruples is

    [ −ad(X)_3×4             0             ]
    [     0                −ad(X†)_3×4      ]
    [ −(T_s I)_s             0             ]
    [     0                 (T_sᵀ I)_s     ]

where ad(X)_ij=Tr(T_i [X,T_j]). The 0-based rows (0,2,3,5,6,7,8,9) have determinant m=q⁴t²(t−v)². Two null columns of Bᵀ have only θ components, one (iα,1,0) on the first triple and one (−iα,1,0) on the second, α=(t+v)/(t−v). Replacing the two omitted directions with these vectors is a unit-determinant shear. All denominators stay nonzero for every finite ρ including the bolt.

Reorder to all pivot rows by A, then all λ by A and spin, then the two residual rows by A. The permutation is even (explicit list computed in exact.py). Pairing all λ to pivots gives (−1)^(32·31/2)m⁴=m⁴. The projected θθ tensor for each colour g is the restriction of −2 ε⊗ad(T_g) to the two null columns, because linear returns M−Mᵀ. This vanishes except g=3, where it is c τ1 with c=−4√2 α. Fundamental mass terms vanish on the null columns. Grouping the residual directions by spin is even (6 transpositions). Their matrix is [[0,cW],[cW,0]] with W=Σ χ_a3 S_a, W antisymmetric. The block Pfaffian sign is (−1)^6=+1. Direct 4 by 4 evaluation gives Pf(W)=−Σχ_a3². Therefore, pointwise on the representative,

    Pf₀=(mc)⁴(Σ χ_a3²)².

No inverse of a full fermion matrix occurs. The six independent third components have variance (L⁻¹)33/2=1/(4D) after normalising exp(−χᵀLχ). Their squared radius has second moment 6·8/(4D)²=3/D². Thus exactly

    E Pf₀ / (det L)⁴ = (mc/det L)⁴ · 3/D² = 192 ζ⁴/(4r⁴+ζ²)³.

The pointwise sign is for the sampler. The Gaussian μ convention in SWY footnote 5 and k=1 (3.3) fixes the usual orientation. Exchanging the even θ and λ blocks, reversing all 72 rows, or switching the two eight-component fundamental blocks costs sign +1. Verification of the literal source spinors belongs to the separate mapping check.

## Normalisation and Euler comparison

Use (4.22) divided by the prefactor of p(2) in (4.23), i.e. 2²³ π²³ C⁶. In (4.5–6) SU(2) is a three-sphere of radius √2, so Vol SU(2)/Z₂=2√2 π² and Vol U(2)=8π³. SWY p.7 footnote 5 defines the single w doublet Gaussian as (2π)²/det, hence 16 times Euclidean measure for two colours. The 12 normal variables with weight exp(−|M−H|²/(16C)) give (16π C)⁶. The six χ matrices give π¹²(det L)⁻³ times the normalised expectation. On a compact cutoff submersion gives a finite atlas and a uniform positive lower mass near the level. After scaling normal coordinates by √C, Gaussian domination of the finite polynomial applies, since the χ quartic is nonnegative. Contributions outside a fixed tube and removal of compact cutoffs require the separate tail argument. Combining all factors gives

    (16π)⁶ · 16 · 8π³ · 2⁻¹² · π¹² /(2²³π²³) = 1/(16π²)
    density = E Pf₀/(16π²(det L)⁴) = 12ζ⁴/(π² ρ¹²).

Direct integration against π²ρ³ dρ from √ζ to infinity gives 3/2. Equivalently the raw Euclidean integral without the w factor has coefficient 3·2¹⁸ π²³ C⁶ if the Ward and limit steps hold. This normalisation of the centred integral is separate from the external centre-of-mass power in (4.14).

To check the Euler interpretation take dσ1=2σ2∧σ3 cyclically and orthonormal e0=dρ/√f, e1,2=ρσ1,2, e3=ρ√f σ3. Put A=√f/ρ and B=(2−f)/(ρ√f). The torsion-free connection has ω10=ω23=A e1, ω20=ω31=A e2, ω30=ω12=B e3. Cartan's second equation gives Ωi0=Ωjk=b_i ζ²/ρ⁶ (e0∧ei−ej∧ek) cyclically with b=(2,2,−4). Contraction gives Ric=0 and |Riem|²=4·2·2·24 ζ⁴/ρ¹². The computed form is exactly |Riem|²/(32π²) dvol. Total Euler characteristic is 2 by retraction, leaving 1/2 as the limiting Gauss–Bonnet boundary contribution. No equivariant deformation or exchange with its mass limit is used.
