# Final mathematical check of the two drafts, 27 December 2026

I compared the Gravity 30 TeX with separated.md, refsep.md, the underlying Gravity 27 equations and incoming.md. I rederived the signs and checked the mass residual, speed identity, compact speed derivative and collar cancellation by symbolic substitution. I also checked Gravity 29's revised start and estimates against its theorem. This is an AI mathematical review with access to the arguments. It does not assess publication priority or provide external specialist review.

SHA-256 of the texts examined

- collision-paper/manuscript.tex — afff08f6a8e1f9a650aad82c923c8ad6ff57cc3a99ba9305691143e96ce17832
- absorption/claim.tex — 6dac5fb73b4fe1e76a96bc93cdb3bb4a9a504fd749ddb7a945da8925b3c1eb69
- absorption/proof.tex — 0778659b50dd0e4aa59093fe5a0e3fa5ed29d8ec825ebfebabc7adbb5554b84a

**Verdict.** I found no mathematical regression or missing estimate in the stated regimes. The earlier typesetting failure in Gravity 30's compact transport display was fixed in the checked source. The rendered transport has the required signs. The argument supports a family of regular events in a fixed spherical theory with a discrete background parameter. It gives neither a singularity in one spacetime nor an optimum.

## Gravity 30

With the stated metric, the sign of the potential source in both null transport laws is negative. The source for the ray speed is positive. At fixed radius the flux derivative is

    J_r = −τ² J/(2r) − (B/D)τ τ_v + r² F_χ φ_v/2.

Differentiating the constraint for μ_r gives the same expression with J replaced by μ_v. No division by B is needed at the tube. Direct substitution gives L(B/D) = −B_r (B/D) + θ²/(2rD). With x=1/r and c=−B, c_x = D f_x/2 − Dμ + Dδq/(2x). The cancellation is important for spatial derivative estimates. The possible angular Einstein residual after trace reversal has zero coefficient by the radial Bianchi identity.

The fixed-boundary restart controls displacement of the old profile by its first derivative and the short travel distance, preserving strict outflow. Pullback to y=x/X_* has stationary endpoints and only inner integration variables y'≤y. The derivative bounds for the quadratures survive this change, with the scalar ODE appended. Continuous dependence on the finite interval for each parameter pair allows an extra ray from the initial collar. This makes the sample interior without assuming a width uniform in ε. The fixed-time linear comparison uses an inner radius strictly above b and below the limiting ray through T. It requires no long-time control of the linearisation error.

The mass balance bounds both entry fluxes by a constant times ε² before V. Reflection of the label converts the two envelope integrals to one-sided convolutions in opposite directions. Both have L² norm at most d before multiplication by 2/b. The gap 2d/b<1 absorbs the coupled terms. Cauchy–Schwarz gives sup Z=O(ε) from the uniform entry bound on ζ without a pointwise early bound on the incident derivative. At age s the radial loss in −log D is at most a constant times ε²/z(s)². The collar identity q₀−1−(r−b)²=2r(r−b) gives the claimed B_r estimate. Integrating the error in log(ρ/k) costs the same ε²/z(s)². Since ε/z(V)=ε/d+δ/2 the order of choices closes the estimates.

At λ=0, u=−ω gives ζ=rR₋/2, hence positive reflection. In the inverse source construction the radial flow has speed f/2, matching the time range 2(l−y). The weighted ordered integral gives a global H¹ bound before the cutoff. This matters because the error after T uses the energy ceiling for the whole early profile. The tail integral of k² is z(T)³/6. Choosing T before ε therefore preserves a positive reflected amplitude of order ε. The early energy is positive by uniqueness. Gravity 27's finite-window bound supplies the mass scale through V. The optional mass-dependent schedule can be computed from the initial data alone.

On the late strip, the old labels have total absolute ζ at most C√(δε), and the new ones contribute at most Cw(ε+√w β). Bounding B and B_r first by radial integration avoids assuming a lower lapse here. The weighted square integral then bounds −log D uniformly. The order w small, A large, η small, ε small keeps the angular potential bounded and the plateau derivative positive. Along the selected ray the strictly positive H=B/D gives strict radial decrease. Its source yields displacements bounded above by K[η w ε²+(η w)² β²] before the plateau and below by c ℓ² β² on a plateau interval of length ℓ. These place a unique crossing on the plateau. The inverse metric has g^{uv}=−1/(Dρ), so −(∇χ)²=2ζθ/(Dρr²) is positive and of order ε^(−1/2). The magnitude of the gradient grows as ε^(−1/4). The Ricci scalar tends to minus infinity since the remaining trace terms stay bounded. The mass excess there remains O(ε). Setting ε=Kλ gives contraction of order λ^(−1/2) at fixed K. Taking λ=o(ε) gives the separate claim about the ratio of transit times since Vλ/π→0.

## Gravity 29

Only the inverse system starts from quiet data. Its nonzero forcing gives m>0 before the switch for all sufficiently large d in the compact tuning family. The cutoff agrees to all orders at the switch and the incident mass quadrature agrees there by the flux identity. This gives strict forward outflow on a neighbourhood of the restart data. The inequality m'≥−D(1)τ(1)²m²/2 preserves positivity on each bounded continuation. The lower proof quantifies over existing smooth solutions and needs no general forward existence assertion at m=0.

The inverse barrier gives the stated near and far integrals. The transfer coefficient is c(1)+∫₁^∞c_r=1/2. A switch of width d^(−3) with θ=O(d^(−1/2)) costs O(d^(−4)) in M. For a terminal Dirichlet profile the weighted norm at the switch is O(d^(−1/2−α)), so α>1/2 suffices over bounded lags. For finite ds→γ, the terminal derivative on the tube after the cutoff is −g(1)/(2√d)+o(d^(−1/2)). This produces the scaled cost γg(1)²/8. The lower transfer, including the compact-strip integrating factor and far-field error, gives ∫G²=8E and the same terminal cost. Dividing by E yields the stated Rayleigh quotient. The continued-input extension at zero lag explicitly fixes E=I(d), which is the energy used in its lower bound.
