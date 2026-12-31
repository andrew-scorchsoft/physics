# D369: the actual leading centred charge-one cohomological complex and source compensation

**Scope.** Exact algebra of the leading SWY D(-1)/D3 action, not a calculation of the fractional-order physical string vertices. This supplies an explicit consistency check for the leading auxiliary completion and the source-transport hypothesis of D367, not a proof of its extension to the complete hard section. The companion `check_complex.py` verifies the identities using exact exterior algebra and symbolic integration.

## 1. Source and centred complex

Primary sources: [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.24–2.26), App A.6–7, A.16–21 and C.2–13; [Dorey–Hollowood–Khoze, hep-th/0011247v2](https://arxiv.org/pdf/hep-th/0011247v2) §4, especially (4.1–9),(4.13–14); [hep-th/0105090](https://arxiv.org/pdf/hep-th/0105090) §4. The last two exhibit the ADHM scalar supercharge with gauge closure, but do not equate its finite-coupling protected index to the unprotected hard amplitude. We use the action in SWY C.3, not an extrapolation of the index.

At k=1, remove the translational multiplets B1,B2 and their partners and the associated χ_1..4. Their E_1..4 are zero after centring; the decoupled normalized auxiliary Gaussians can also be removed. The remaining auxiliaries are seven real variables: H_R, the complex H,Hb, and complex pairs K,Kb and Lb,L. The latter four real variables are Gaussian auxiliary fields, not additional physical boundary-changing zero modes of SWY §2.2.

Use I,Jb=J† of gauge charge +1 and Ib=I†,J of charge −1. Let z=B3, v=B4, P=φ, and let zb,vb,Pb denote conjugate partners. The odd variables p,pb,q,qb,a,ab,b,bb,t,tb,u,ub,c,cb,d,eta stand respectively for μ_I,μ_I†,μ_J†,μ_J,μ_K,μ_K†,μ_L†,μ_L,Θ_3,Θ_3†,Θ_4,Θ_4†,χ_C,χ_C†,χ_R,η.

| first | Q(first) | Q²(first) |
|---|---|---|
| I,Jb | p,q | P(I,Jb) |
| Ib,J | pb,qb | −P(Ib,J) |
| z,zb,v,vb | t,tb,u,ub | 0 |
| Pb | eta | 0 |
| c,cb,d | H,Hb,Hr | 0 |
| a,b | K,Lb | P(a,b) |
| ab,bb | Kb,L | −P(ab,bb) |
| P | 0 | 0 |

All neutral components of Q² vanish; on each charged component Q²=P times its charge. The divergence of Q in the independent coordinates is zero termwise. In particular, Q² on the reduced physical μ_K cannot be computed by merely replacing K with E_K and treating QE_K as Pμ_K. At w=0,z=v=0, arbitrary P, the projected operation has only the two charged scalar-fermion pairs closing this way. The missing two pairs are exactly the charged auxiliary completion. This explains why a projected-current rank-two test does not disprove the *leading extended* scalar complex. It does not produce the physical higher-order completion.

Set r=I Ib+J Jb, E_R=I Ib−J Jb, E_C=IJ, Ecb=Ib Jb, E_K=zI−vb Jb, Ekb=zb Ib−vJ, E_Lb=vI+zb Jb, E_L=vb Ib+zJ. With the k=1 SWY C.8 sign convention, E_C=IJ; changing its sign by rotating the complex auxiliary doublet has no consequence at k=1 and this observation does not repair the general-k sign issue.

An explicit centred gauge fermion is

```
V = -d(Hr-2Er)/4
    -(cb(H-2Ec)+c(Hb-2Ecb))/2
    -(ab(K-2Ek)+a(Kb-2Ekb))/2
    -(bb(Lb-2Elb)+b(L-2El))/2
    -(pb Pb I-p Pb Ib+qb Pb Jb-q Pb J)/2 .
```

The off-shell action is S=C QV (C=π³τ₂). It is exactly Q-closed. Completing the shifted imaginary auxiliary Gaussian cycles gives

```
S_bos/C = Er²/4+Ec Ecb+Ek Ekb+Elb El+P Pb r
        = r²/4+(P Pb+z zb+v vb)r .
```

For instance Hr=Er+i h_R and H=Ec+i(h1+i h2), Hb=Ecb+i(h1−i h2) with real h. The corresponding complex charged shifts work identically. This checks the sign and coefficient against the physical bosonic C.3.

## 2. Explicit spinor matching, not a dimension count

C.2 rescaling w_raw=√(2C) w, μ_raw=2^(−3/4)√C μ, λ_raw=2^(1/4)Ψ and χ=X/√2 converts SWY (2.26) to C.3. In units C, the fermions are −i μbar Σ_a X^a μ/2 + i(μbar w_lower+barw_lower μ)Ψ.

The printed C.7 charged-spinor identification must be used with its own dotted index and charge conventions. In the independent coordinates above, a literal identification of the upper μ column with positive charge alongside w_lower=(Ib,J) would not give a gauge-neutral first Yukawa term unless one also changes the ordering/conjugation convention. Rather than assuming a transcription error, we give an explicit equivalent k=1 basis and match every kinetic and Yukawa monomial.

Let col=(a,b,p,q), row=(pb,qb,ab,bb), A the signed antidiagonal 4×4 matrix with signs (1,−1,−1,1), s=(1+i)/√2. Take μbar=√2 s col, μ=√2 s row A and w_lower=(Ib,J), barw_lower=(Jb,−I), choosing the corresponding dotted epsilon. In the physical six normal directions take the proper oriented permutation (X5,X7,X9,−X6,−X8,−X10) for Re(z),Re(v),Re(P),Im(z),Im(v),Im(P). The cohomological charged kinetic matrix multiplying row M col is

```
M = [[ zb, vb, Pb,  0],
     [-v,   z,  0, Pb],
     [ P,   0, -z, vb],
     [ 0,   P, -v,-zb]]
```

Its determinant is (P Pb+v vb+z zb)². The SWY A.16–21 Σ matrices in the stated orientation obey i(−iΣ·X)=−M^T A; the phase and anticommutation give the required physical kinetic action. With ell=(1+i)/2, the map of the eight neutral odd variables to Ψ^(dotα)_A is

```
dot1: (ell tb, ell ub, ell(-d+eta)/2, -ell c)
dot2: (-ell u, ell t, -ell cb, ell(d+eta)/2).
```

The script solves the linear matching conditions independently and verifies the complete resulting Grassmann polynomials. The neutral map has determinant 1/32 and the charged fermion map determinant 16. The real normal rotation has determinant +1. In SWY's complex differential conventions the three normal pairs and two charged bosonic pairs contribute magnitudes 1/8 and 1/4, respectively. Together with the Berezin factors 32 and 1/16, the ratio is 1/16; the C.4 k=1 prefactor 8 C^−2 becomes the C.13 k=1 1/(2 C²) prefactor. The contour orientation and free auxiliary normalizations must still be those of the chosen SWY prescription; this is a leading relative-measure check, not a new derivation of the absolute string measure.

## 3. Physical SU(4) phase, closure and cohomology

The scalar Q transforms by a character under the phase subgroup of SU(4) normal spin rotations. In this basis take diag(r1,r2,h,h) with r1 r2=h^−2 and put w=r1 h, so r2 h=w^−1. Both physical spinors with upper index transform in 4, and Ψ lower in its dual; the charged scalar I,J transformations are trivial. P has weight h², Pb h^−2, z and vb w, zb and v w^−1. p,pb,q,qb carry h; a,bb carry h^−1 w, ab,b h^−1 w^−1. t,ub have h w, tb,u h w^−1. The neutral c,cb,d,eta carry h^−1; Hr,H,Hb are invariant, K,L carry w and Kb,Lb w^−1. Direct monomial tests verify Q has weight h, V weight h^−1 and S neutral; the bosonic and fermionic weights each multiply to one, so there is no phase Jacobian.

On the polynomial gauge-invariant complex, the contracting homotopy taking each second member of a doublet back to its first, and annihilating P, gives {Q,K}=N counting all paired coordinates. Consequently a Q-closed polynomial equals f(P) plus a Q-exact polynomial. Phase neutrality excludes powers of P other than a constant. This excludes nonconstant neutral cohomology only for the displayed polynomial extended complex. For a genuine relative √g correction one must establish that its action/measure and hard source are represented by this complex, rule out nonpolynomial singular extensions, and justify integration by parts; none follows from this algebra alone.

## 4. Exact first-order source-transport benchmark

D367 PROOF §4c (branch claude/peaceful-brahmagupta-p8z7ry, observed head 23463a008d9e909d61e667ee96f5ce932f4c6be9) claims cancellation for complete gauge-invariant phase-neutral Q-closed regular insertions coupled by the common flux-shifted auxiliary complex. The source transport condition is essential even in the actual leading complex.

Use dimensionless saddle variables (C scaled out); the weight r corresponds to a relative √g perturbation before scaling. Consider the neutral gauge fermion deformation V→(1+εr)V, so the action correction is exactly Q(rV). Integrate the auxiliaries before the fermions; at first order, the seven scaled Gaussian determinants give −7r/2, the saturated eight charged-neutral Yukawa factors give +8r, and the additional (Qr)V_red gives r/2 by exact matrix trace. The leading charged-neutral 8×8 mixing matrix Y has det Y=r⁴/2, and tr(Y^−1 δY)=r/2 for the extra term. Charged-only quadratic terms cannot survive after saturating all eight neutral fermions. Integrating the six normal bosons gives −3r, and the quartic action gives −r³/4. Thus

```
Delta_0 = 2r-r³/4,
dmu_0 proportional to r² exp(-r²/4) dr × angular measure.
```

A neutral partition function has vanishing correction, as it should. But if a fixed independent physical flux weight is *not* transported and one asks for a moment with weight r^(2n), the relative change is

```
<Delta_0>_n = -n <r>_n,
```

since <r³>_n/(4<r>_n)=n+2. In particular the n=2 correction is nonzero. This is an actual-leading-complex witness of why untransported observables cannot be claimed protected merely from Q-exactness of a bulk deformation.

Now couple the **same** Q-complex to a constant aligned physical FI source. With D315 physical J in exp(J E_R,raw) and a=1/(16C), let j=J/√a, so in the saddle-rescaled variables the physical weight is exp(j Er/2). Shift the real moment map Er→Er−j, equivalently

```
V_j=V-j d/2; QV_j reduced = S_0-j Er/2+j²/4.
```

The physical hard-source generating function has the external constant exp(j²/4) removing the last completion square. For an infinitesimal deformation of the whole gauge fermion, V_j→(1+εr)V_j, that constant is held fixed. A new exact matrix check gives tr(Y^−1 δY)=r/2−j Er/(2r). The full insertion is

```
Delta_j=2r−r³/4 + j Er(r−1/r)/2 − j²r/4.
```

This differs from the naïve untransported correction by two definite source terms. For uniform direction Er/r in [−1,1], the coefficient of j^(2n) in the leading weight from exp(j Er/2) is proportional to r^(2n)/(2^(2n)(2n+1)!). Relative to this coefficient, the linear extra term gives 2n(r−1/r), the quadratic term gives −2n(2n+1)/r. Their expectation is exactly

```
2n<r>_n −4n(n+1)<1/r>_n = n<r>_n,
```

since <r>_n=4(n+1)<1/r>_n. It cancels the naïve −n<r>_n for every n≥0. The n=2 hard moment therefore receives exactly +2<r>_2 compensation, not a merely formal Ward identity. The script verifies the flux shift, additional determinant term and radial identities symbolically. The complete model has zero first-order response at every fixed j, consistent with the source-inclusive Q-exact primitive.

The critical physical question is not whether such compensation is algebraically possible (it is), but whether the **actual** finite hard mixed-disk and annulus source plus physical measure arises from Q(rV_j), or the more general source-inclusive Q-exact insertion in D367. Neither our benchmark nor the leading action proves that. The explicit physical charge complex is established at leading order in an equivalent auxiliary basis; the matched full BV complex, flux extension and uniform subtraction at O(√g) remain open. No physical vanishing or nonvanishing verdict is claimed here.
