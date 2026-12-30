# Referee t1: trial certificate and Termonia lift

## Claim 1 (trial certificate): HOLDS
**(a) Principle.** B1's K, KM and constraints agree with A2's gauge-unfixed action: phi=-t/6 in e^{2phi} is B1's phi=-tr H/3; both give
K = 1/4[|H|^2+(trH)^2/3]+1/12|a|^2 up to the overall factor 2, manifestly positive (A2 lowest eigenvalue 0.5 at all 32 points).
- Not a gauge fake: the trial is K-orthogonal to the gauge orbit (1e-12). Adding a random gauge transformation leaves the action numerator unchanged (<=6e-10).
- Not a conformal-factor fake: phi is eliminated by the traceless (mu nu) equation, the wrong sign cancels (12/36-4/6+1/4=-1/12), and the trace equation holds on the trial (1e-9 or better).
- Expanded in A2's 15 physical octets, the trial has total weight 1 and 93-99% overlap with the single mode below -4 (gaugeinv.log).
- The only residual conformal compensator has m^2L^2=5, so it cannot matter.
- Logic: the operator is self-adjoint on the 15-dim physical space with K>0, so quotient < -4 forces an eigenvalue < -4.

**(b) Second implementation** (transfer.py, cmp2.py). The trial was mapped to A2 through an explicit algebra isomorphism found by brute force, with flux sign and scale matched.
16 points per component: worst relative difference 9.7e-13 (triangle), 3.5e-11 (boomerang). 60 points per component: 2.4e-10, 1.6e-11 (medians 1e-14).
A 15/15 (18/18) rational function has 31 (37) free coefficients, so this fixes the function numerically. It is not an exact second proof.

**(c) Signs** (signs.py). From trialq.json, by Moebius-transformed coefficient signs (Fractions) and separately by sympy Sturm counts:
- triangle, m in [2913/100, 68]: N+4.1D<0, D>0, no zeros. Also with 4.133; with 4.134 it fails (2 roots), so sup is in (-4.134,-4.133).
- boomerang, m in [2, 68645/10000]: N+4.2D<0, D>0, no zeros. Also with 4.208; fails with 4.21. The right end must be tight: on [2, 6.87] the 4.2 bound fails just outside the physical interval.
- Coverage (cover.py): Res_m(y,z parametrisation) is exactly const x Sigma, and the two exceptional fibres (y=1/3, 15/64) are covered, so no background is missed.

**(d) Smaller integers** (simple_cert.py, simpleq.json; e1=1, d(v)_i=v_j-v_k, x=beta/a, e3=a1a2a3, psi=0), about 100 times smaller:
- triangle: tau=74-100a; p=-1+3a^2; s=-5d(x)-11x d(a)+12d(beta)-24a d(beta); delta=-7 Sum x.
- boomerang: tau=40+605 e3/a; p=-4+7a+e3/a^2; s=-9d(x)+40d(a beta)+10a d(x)+26 beta d(a); delta=-51 Sum(a beta)-12 Sum x.
Constraints hold identically. Exact quotient < -4.07 on both components (both sign methods, same intervals). Maxima about -4.0742 and -4.0792. 60-point check against A2: 2.3e-10.
One formula for both components: not found. Best of 20 covariant constant-coefficient features reached only -3.782 (numerical optimisation, not a no-go).

## Claim 2 (lift): HOLDS WITH CHANGES. It is J=1, not J=0.
**Metric.** With his rescalings r_a=-2, r_A=4sqrt2 I get standard Ricci 24g on N010 (his printed 12 uses the curvature convention without the 1/2) and 32g on the base flag, so 2c^2=32, c^2=16.
The base is Kaehler-Einstein and the circle's curvature is proportional to J: Sasaki-Einstein (3-Sasakian). His footnote alternative (10/3 rescaling) is also Einstein, but its base is not (Ricci 46.2,46.2,24.9x4); the lift does not apply there.

**Derivation.** g7=g6+eta^2, d eta=2kJ, alpha basic. *7 alpha=*6 alpha^eta up to sign, so d*7 alpha=0 iff d*6 alpha=0 and *6 alpha^J=0 (primitive).
Then *7 d alpha=+-*6 d alpha^eta, and the extra term is 2k *6 d alpha^J, i.e. Lambda d alpha. Kaehler identity: Lambda d alpha=d Lambda alpha -+ (d^c)*alpha=0 for primitive co-closed (1,1).
So *d*d alpha has the same eigenvalue, whatever the fibre radius. Co-closed 2-forms: his operator 3D^gamma D_[gamma Y_{alpha beta]} (eoms table, with D^alpha Y_{alpha beta}=0) is *d*d up to sign convention.

**Numerics** (lift.py, own Chevalley-Eilenberg code). Flag, primitive transverse (1,1) in the 8: lambda/16 = 3.25543735, 8, 12, 14.74456265. All four pull back to co-closed eigenforms with the same eigenvalue (residual <4e-13).
N010 in the 8: 144-16sqrt33=52.0869977 occurs once, as a J=1 triplet; the lift is its circle-invariant J3=0 member (Casimir gives J=1.000000). J=0 has only 96, 128, 192.
Termonia agrees: M1=M2=J=1 is E_7 with table label j=0 (M2=M1+3j), listing lambda_12, lambda_13. True J=0 is E_10^0, which lists neither.
**Likely source of the slip: his j=0 is not J=0.** (H0=96 at J=0 would also give 144-16sqrt33 from lambda_11/lambda_13, but his table omits those there.) The manuscript's M1=M2=J=1 is right.

**Wording we may use:** "Termonia's N^{010} is the Sasaki-Einstein circle bundle over the flag space with its Kaehler-Einstein metric, with c^2=16 in his units. A primitive, co-closed (1,1)-eigenform on
the flag space pulls back to a co-closed two-form with the same eigenvalue. So (9-sqrt33)c^2 has to appear in his list. It does, as lambda_13=144-16sqrt33 for M1=M2=J=1; the pullback is the circle-invariant member of that SU(2) triplet."

## Limits
The B1 and A2 codes rest on the same 11D equations. I did not rederive the action; A2's match to Martin-Reall's formula at the KE point is the external anchor. The exact rational quotients come from B1's algebra.
