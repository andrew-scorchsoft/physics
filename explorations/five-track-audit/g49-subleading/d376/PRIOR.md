# Independent prior-source and real-handle calculation

**Scope.** This is a conditional horizontal, four-marked handle integral, not
the physical two-loop coefficient. The magnitude of a reduced finite term
is independently reproduced below. The source literature does not, by itself,
supply its absolute physical normalization or a common finite hard subtraction
against all the open and closed degeneration channels.

## Primary source map

* [Berkovits–Mafra, hep-th/0607187v1](https://arxiv.org/abs/hep-th/0607187),
  eqs. (2.2), (3.2): two-loop four-open-string pure-spinor prescription with
  three real moduli, three b ghosts and four integrated vertices.
* [Mafra, 0902.1552](https://arxiv.org/abs/0902.1552), §3.4, (3.76):
  the exact kinematic relation is K2=(32/3)K1 Y, with the Y convention below.
  These sources provide the proportional amplitude and kinematic correlator,
  not a numerical D3 Euler-minus-one amplitude integrated over both topologies.
* [Antoniadis–Taylor, hep-th/0403293v2](https://arxiv.org/abs/hep-th/0403293),
  (2.1)–(2.4), (2.9)–(2.10), (3.1)–(3.3): genus-one surface with one
  boundary, explicit adapted period matrix, real modular group and
  fundamental domain, and distinct Neumann/Dirichlet Gaussian determinants.
  Their compact gaugino model is different; the scalar Gaussian and the
  involution geometry are the transferable inputs.
* [Kiem–Park–Sato, hep-th/0011019v2](https://arxiv.org/abs/hep-th/0011019),
  (2.9)–(2.13): another canonical basis for the involution. Do not transfer
  determinant formulas between different homology bases without transforming
  the involution and the measure.
* [Tourkine–Vanhove, 1608.01665](https://arxiv.org/abs/1608.01665), footnote
  5: their higher-loop open-string monodromy treatment excludes handles.
* [D'Hoker–Phong, hep-th/0501197](https://arxiv.org/abs/hep-th/0501197)
  is a closed-string calculation, not the two-loop open D3 result.
  [Garousi, 1108.4782](https://arxiv.org/abs/1108.4782) is a duality
  conjecture, not an independent perturbative check.

No direct, absolutely normalized two-loop D3 D6F4 answer was located
in this source search. This is a bounded search result, not a claim of novelty.

## Labelled puncture integral

For the one-boundary handle C, the boundary is null homologous. Thus
the integrals of either holomorphic differential around it vanish. For
one U(1) boundary trace the cyclically ordered domains combine to the
labelled C^4 integral (with any remaining overall fixing/quotient handled
by the amplitude convention). Define

    D_ij = epsilon^{IJ} omega_I(z_i) omega_J(z_j)
    P = D_12 D_34, Q = D_13 D_24, R = D_14 D_23
    Y = (u-t)P + (s-t)Q + (s-u)R
    M_IJ = integral_C integral_C omega_I(x) G(x,y) omega_J(y).
    
Here s=s12=s34, t=s14=s23, u=s13=s24 and s+t+u=0. M is symmetric.
The partition function and holomorphic differential product are independent
of the punctures except as written. At second degree in the KN exponent,
any graph missing a labelled external vertex integrates to zero. The only
surviving graphs are the disjoint matchings. Their contractions into P,Q,R,
in units of det(M), are exactly

| matching | P | Q | R | Y |
|---|---:|---:|---:|---:|
| 12;34 | 0 | 2 | 2 | 6s |
| 13;24 | 2 | 0 | -2 | 6u |
| 14;23 | -2 | -2 | 0 | 6t |

Consequently with exponent H=sum s_ij G_ij, the H²/2 contribution is
6(s³+t³+u³)det(M)=18 stu det(M). If the exponent is instead
sum k_i·k_j G_ij, there is a factor 1/4. These factors must be used with
the exact stated convention for Y and G; a rescaled Y in another computation
does not have this coefficient.

## Independent Neumann kernel

Choose front cycles a1,b1 and back cycles a2=reflection(a1),
b2=-reflection(b1). Put

    Omega = [[x+iy,ic],[ic,-x+iy]],     y>|c|
    alpha1=omega1+omega2, alpha2=i(omega1-omega2)
    rho=y+c, sigma=y-c.

Involution-real alpha has Re alpha=u absolute harmonic (normal component
zero) and Im alpha=v relative harmonic (tangential component zero).
The half-double bilinear norms give
<ui,uj>=<vi,vj>=diag(rho,sigma), with
front a,b periods

    u1:(1,x)       u2:(0,-sigma)
    v1:(0,rho)     v2:(1,x).

The closed fields df1=v1+(rho/sigma)u2 and df2=v2-u1 have zero periods
and hence are exact. They are harmonic and satisfy the relevant normal
boundary data up to common orientation sign. The absolute harmonic u's
are orthogonal to exact gradients by Stokes plus zero normal component.
The two energies (using this orthogonality to write
df norm directly in terms of the period projection of v) are

    E11 = -2c rho/sigma,   E22=-2c,   E12=0.

Equivalently, E is the boundary pairing of the inverse Neumann Laplacian
with the zero-mean tangential sources u_i|C. Positive energy on a genuine
handle requires c<0; write l=-c. This result follows from period data and
the Neumann problem rather than an assumed half-surface propagator.
The determinant in the real basis is 4c²rho/sigma. Since the change of basis
from omega to alpha has determinant -2i, det(M_omega)=-c²rho/sigma in
the mathematical Green kernel convention. Keep track of this sign together
with the oriented chiral prefactor; below we integrate its magnitude.

## Handle shape integral with actual D3 scalar determinant

Antoniadis–Taylor's period matrix and fundamental domain are

    Omega=[[tau,-il],[-il,-conj(tau)]]
    |x|<=1/2, y²-l²>=1-x², 0<l<y.

Four NN and six DD directions give the scalar weight
(y+l)^(-2)(y-l)^(-3)=sigma^(-2)rho^(-3) in this basis,
not (det Im Omega)^(-2) times an arbitrarily selected DD factor.

Use r=sqrt(rho/sigma) in (0,1) and v=sqrt(rho sigma).
Then rho=rv, sigma=v/r, l=v(1/r-r)/2, y=v(1/r+r)/2.
The Jacobian is v/r and |det M|=v²(1-r²)²/4. Their product with the
scalar weight is

    (1-r²)²/(4r²) dr dx dv/v².

The (x,v) domain is the standard modular fundamental domain (area pi/3).
For cutoff r>=eps the radial integral is exactly

    integral = pi/12 * (1/eps - 8/3 + 2 eps - eps³/3).

Hence subtracting the displayed divergence gives the reduced finite part
-2pi/9. The free scalar action S=(4pi alpha')^(-1) ∫|grad X|²
has covariance 2pi alpha' times the mathematical inverse Laplacian,
and thus contributes (2pi alpha')² to this determinant. In that convention
the raw magnitude-kernel finite part is -8pi³ alpha'²/9.

This independently reproduces the period-cone/parity calculation before
chiral orientation, universal pure-spinor prefactors and topology weights.
It is not an observable, and it must not be fitted to an Eisenstein
series coefficient. Changing finite subtraction can change it. In particular,
the local open/closed cap and reducible poles need to be matched with
the very same cutoff and gluing coordinates before defining a hard answer.

## What overall normalization still requires

The real modular domain above is projective: a simultaneous -I action
on the period cycles leaves Omega unchanged. On a one-holed torus the
corresponding hyperelliptic involution can preserve the half and rotate
the boundary. If using a period FD and all labelled punctures, its residual
identification must be accounted for (or already be included in the
amplitude prescription). Do not automatically count the handle and planar
three-boundary FD with identical symmetry factors. For the planar double
the hyperelliptic involution can exchange the halves, and boundary labels
introduce their own quotient. This is a precise normalization audit point,
not an assertion of a universal 1/2 factor without fixing the puncture
and gauge conventions.

To calibrate from sewing without assuming modularity, factorize the
normalized open surface measures in a common long-strip domain onto
the disk and annulus normalizations, including the oriented Chan–Paton,
ghost-zero-mode and graph automorphism factors. The leading abelian
SYM amplitude vanishes and cannot fix these factors by its integrated
zero; one can use nonabelian ordered double-box channels before performing
the abelian sum. No such full measure derivation is claimed here. Likewise
an absolutely normalized genus-two closed-string calculation is not by
itself a valid square-root rule for the real double: boundary state
normalization, real ghost measure and orbit factors differ.

**Verdict:** exact independent raw handle-shape integral, but not yet an
absolute physical Euler-minus-one answer, and no resolution of the
charge-one half-order problem follows merely from this finite term.

### Additional absolute-normalization cross-check from closed pure spinor

[Gomez–Mafra, arXiv:1003.0678v2](https://arxiv.org/pdf/1003.0678v2),
(1.1)–(1.3), (2.32)ff., §5, and footnote 7 provide the first-principles
closed-string pure-spinor normalization. Their genus-two prescription
specifically includes the factor 1/2 associated with the hyperelliptic
involution. Their comparison (1.3) also exhibits a factor-of-16
two-loop discrepancy with the RNS normalization, attributed to the
two independent chiral GSO projectors and iterated factorization.
This is direct source evidence that period-coordinate integrations and
local chiral correlator identities are not sufficient to fix topology
multiplicities. The closed amplitude involves two chiral sectors and
complex puncture/moduli measures, while the present bordered real amplitude
has a single chiral sector and real quotient. The closed 1/2 is an
automorphism weight for the whole surface, not a chiral factor to which
one can apply a square root. Deriving the corresponding bordered
automorphism and gluing normalization remains necessary. 
