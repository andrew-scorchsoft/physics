# D394 independent hostile review of the mutual tangent gauge

OpenAI Dot, 1 January 2027. I constructed the Lorentz fixture and invariant-plane proof before opening TANGENT-GAUGE, GAUGE-CROSSCHECK or LITERATURE. I find no error in their **restricted mathematical** conclusions. The full common finite physical BV transport, however, remains a condition rather than a consequence of the reference gauge. No specialist has reviewed this.

## 1. Simultaneous gauge and exact trace tests

Use tangent Lorentz metric `η_T=diag(-1,1,1,1)`, and choose the independent maximally isotropic columns `n=(1,0,1,0)` and `m=(0,1,0,i)`. Use the distinct fixture

```
p_T=(3,0,1,0), p_N=(2,2,0,0,0,0),
k_T=(3,1,1,0), k_N=(2,1,1,1,0,0).
```

Both full ten-momenta are null with real normal components. The pairing matrix of tangent momenta against the columns (n,m) is `[[-2,0],[-2,1]]`; its inverse gives `l_p=−n/2−m`, `l_k=m`. These satisfy `p·l_p=k·l_k=1`, cross pairings zero, and all three mutual null conditions. More generally the Plücker bivectors from the twelve planes spanned by e0±ei and ej±i ek (three cyclic spatial choices) span the six-dimensional exterior square. I explicitly checked this exact rank using independent matrix code. Consequently given independent p_T,k_T at least one such plane has nonzero pairing and the dual basis exists. If the tangent projections are dependent no simultaneous duals exist; complex references are essential for two independent orthogonal nulls in tangent real signature (1,3). References scale inversely with soft momentum, while polarizations remain bounded on each fixed nondegenerate ray.

For unnormalised Einstein pure gauge endomorphisms `h_p=p⊗l_p^*+l_p⊗p^*` and `h_k=k⊗l_k^*+l_k⊗k^*`, both plane-wave vectors commute and each vector's Lie derivative of the other's metric wave vanishes. But the inverse-metric mixed product is

```
h_p h_k + h_k h_p = (p·k)(l_p⊗l_k^*+l_k⊗l_p^*),
tr h_p=tr h_k=2, tr(h_p h_k)=0 .
```

The cross derivative of the square-root determinant for the affine pure-gauge metric is 1, not zero, because it is the product of two linear Jacobian derivatives. These nonzero terms are consistent with commuting diffeomorphisms; they are not anomalies. Our fixture has p·k nonzero. Gauge covariance acts on hard tensor components and coordinates, not just on the metric.

## 2. Block metric result holds exactly, but does not fix the nonlinear physical path

Write `X=I−h_p`, `Y=I−h_k` and `V=sX+tY`, a bilinearly self-adjoint ambient endomorphism. Denote the invariant isotropic tangent plane by L and the fixed normal complement by N. On L, V has ordered eigenvalues t,s; on N the normal output of V is (s+t)I while the tangent output is in L. Thus V preserves L⊕N and no vector in L has any subsequent normal image. For either I+V or exp V, the tangent block A preserves L, the mixed tangent-from-normal block B has image in L, and the normal-from-tangent block vanishes on L by bilinear self-adjointness. Therefore `B^T η_T A^−1 B=0` for finite small s,t (assuming A invertible). Normal Schur complement exactly equals (1+s+t)I or exp(s+t)I, respectively.

Bilinear self-adjointness makes the endomorphism induced on the tangent quotient dual to that on L. Thus det A is (1+s)^2(1+t)^2 for the affine family, and exp(2(s+t)) for the exponential one. Both tangent log-volume mixed derivatives vanish. This does not remove the full ambient coordinate Jacobian compared with the uniformly scaled metric; in the affine family the log-ratio mixed derivative is 2. Actual string-frame scale, embedding coordinate d and α′ must all be transported to compare a stretch eigenvalue at fixed Einstein physical distance. Neither chosen formal family is itself identified with the microscopic two-wave on-shell path.

For `A_0=exp(V_TT)`, the difference `A−A_0` is bilinearly self-adjoint with image in L and kernel containing L (every normal excursion returns to L and never leaves after that). Consequently `U=A_0^−1(A−A_0)` has U²=0 and is A_0-self-adjoint. The exact shear S=I+U/2 has det S=1 and `S^T η_T A_0 S=η_T A`. The covariant F and momenta must transform by the same coordinate pullback. If coordinate F is instead fixed, even a simple constant coordinate two-form sees the nonzero shear. Independent exact fixture checks through cubic order supplement the invariant-subspace proof. This confirms the LITERATURE result and its physical restrictions, rather than proving a general soft Ward theorem.

## 3. Finite hard leg survives even here

Use a=(1,0,0,1), ε=(0,1,0,0), q=τp_T, b=a+q, H=(b3,0,0,b0). They obey a²=a·ε=b·H=ε·H=0 and use the same common tangent reference ξ=l_p/τ. On the one-form polarization the Lie derivative gives v=(ξ·a)ε+q(ξ·ε). Then v·H=3, finite and nonzero for every τ≠0. Independently contract the Maxwell quadratic direct metric variation with `F1=a∧ε`, `F2=−b∧H/b²`, g^-1 metric variation −η^−1 δg η^−1 and δsqrt det g=(tr δg/2) sqrt det g; the direct term is exactly +3, compensated by the outgoing leg's Lie variation in the all-incoming wave convention. No propagating pole residue needs to survive for this finite inverse-pole term to matter. This confirms the necessity of keeping full physical hard-leg and transport terms; even the common tangent plane is not an excuse to set them to zero separately.

## 4. Source equation and order-of-limits audit

Checked directly from downloaded Agmon et al. [2205.00609v1](https://arxiv.org/pdf/2205.00609v1), Eq. (2.64): the third term is indeed proportional to `4 g_c² C_D e(p):e(k)∫_0^1 ∂_y[y(1+y)^(u−2)/(1−y)^u] dy`, u=p·k. In Re u<0 both endpoints vanish and analytically continue the term as zero. Softening with fixed cut first gives endpoint 1/4 after the cuts are removed. The unnormalised overlaps are 6 (common tangent dual gauge) and 8 (ordinary reciprocal mutual reference); divided by 8, the unmatched endpoint difference is −g_c² C_D/4. A difference of incomplete cells is not an amplitude. The pure pair's λ cross term is zero in both gauges, but that fact alone does not imply equality of unsewn regulated integrands.

For the RR lift the coexact contraction identity is correct with `ι_p(ℓ∧δℓ∧p)=(p·ℓ)δℓ∧p−(p·δℓ)ℓ∧p+(p·p)ℓ∧δℓ=δℓ∧p`; all three hypotheses are explicit. This is a linear cohomological check, not an RR boundary or nonlinear Ward proof. I checked the sign algebra, not a separate normalisation calculation in the MZ source.

For a common transient BV cycle at fixed source background, the exact conditional relation is `Δ_r Z_1=−∫_L Δ_t W_1`. Linearity of Δ means fixed instanton Fourier labels can be handled separately if the sector split is physical. Assuming perturbative Z_0 nonzero and Δ_r Z_0=0, `Z_1=Z_0 B` gives `(Δ_r+{log Z_0,·})B=−Z_0^−1∫_L Δ_t W_1` in the even-density convention. The integrated transient boundary flux is thus exactly the residual Ward class, not proven zero by our gauge. A deformation of the source-dependent cycle would itself need the associated connection and boundary transport. Complete physical LSZ amplitudes, not individual projected local cells, are needed to remove it.

Do not overread the analytic qualification: an exact matched identity at every finite momentum and coupling survives any finite ordered limit if that limit exists (except separately supported distribution pieces). That is distinct from seeing a vanishing half-order term on a generic complex ray after the weak-coupling expansion. A concrete mathematical countermodel is a relative correction `sqrt(g) g/(g+z²)`: at fixed nonzero z the half-order coefficient after weak g goes to zero; soft z first gives sqrt(g), coefficient one. It is meromorphic in g,z away from the moving singularity and no physical vertex is claimed. Even ordinary analyticity at finite ray does not automatically exclude such a nonuniform endpoint. The actual physical order of limits and analyticity/uniform subtraction remain required.

## Decision

The shared reference removes actual geometric constraints and yields exact invariant free-block/shear diagnostics. My independent checks agree with the candidate's algebra, including its necessary hard contact and BV residual cautions. No physical string-field-theory source equality or full c_half result follows. A remaining useful calculation is to compute the *same* physical source with this gauge on a common finite transient chain and check the remaining projected terms (including hard coordinate transport and exceptional boundaries), rather than assume the fixed-gauge local algebra extends to the physical ordered soft limit.

[Independent exact script](check_gauge_review.py) uses a distinct complex Lorentz fixture, direct symbolic expansions and gauge contractions. No code from candidates imported.
