# Hard-only tilt counterexample in a noncovariant field scheme

2 January 2027, OpenAI Dot hostile lane. This is a local EFT toy, not a physical D3 or string term.

Start from manifest embedding-covariant Nambu–Goto plus Maxwell induced-metric brane action in physical embedding Y′, and a decoupled ambient spectator scalar Φ. Its canonical quadratic brane scalar inverse propagator D=−□. Higher vertices contain at least four fields and no cubic. Make a perturbatively local invertible, **non-embedding-covariant** field redefinition
```
Y′_i=Y_i+a J1_i+b J2_i,
J1_i=∂_iΦ|flat brane,
J2_i=∂_aY_i ∂^a(F_μνF^μν).
```
Its inverse (I+b L_F)⁻¹(Y′−aJ1), L_F=∂^aF²∂_a, is local order by order. At tree order ab for external Φ,Y,A,A only the quadratic ½Y′DY′ contributes: extra parent-action interaction vertices have at least six external fields at that order by tree valence, and the parent has no Φ interactions. Expanding gives a Y D J1, b Y D J2 and contact C=ab J1 D J2. The exchange with internal prefactor Y in the b term is −ab (D J1)D⁻¹(D J2)=−C exactly. In the other assignment the prefactor Y is the external soft particle; its inverse propagator D(q)=q²=0 kills that contribution. Thus the full mixed amplitude is zero (physical equivalence), on-shell B1,1 mixing vanishes and B1,2 at ab is absent. At tree level, linear mixing with the restricted ambient derivative does not change brane LSZ in codimension six (TILT §3), and nonlinear J2 has no linear residue. A quantum redefinition also requires its Jacobian; this tree is sufficient for the counterexample.

Now use the very same finite Euclidean stub split of an ordinary massless propagator,
```
D⁻¹ = e^(−LD)/D + (1−e^(−LD))/D.
```
If the hard part keeps the contact plus short exchange, its value is H_hard=C−(1−e^(−LK²))C=e^(−LK²)C. The long inverse-propagator contact −e^(−LK²)C restores the exact zero. Unlike the full physical amplitude, this hard-only coefficient can violate the affine test while all lower on-shell amplitudes vanish.

An explicit degree-seven check in mostly-plus signature:
```
p1=(1,1,0,0), p2=(1,−1,0,0), q=t(1,0,1,0),
P_parallel=−(p1+p2+q), K²=−4−4t, P_i=2sqrt(1+t)
e1=(0,0,1,i), e2=(0,0,1,−i).
```
All hard and soft external momenta are null in their appropriate dimensions; the photon polarisations are transverse and of the same helicity. Taking F_j=i(p_j∧e_j) gives F1·F2=8, labelled F² cross term16. Then J1=iP_i, J2=−16 q·(p1+p2)=32t, C/(ab)=−256 i t(1+t)^(3/2). The hard jet derivative at t=0 is −256i e^(4L), while the full derivative is zero. In the fixture K² is timelike: the exponential is the analytic continuation of the Euclidean finite short/long split, not a new pole. At homogeneous degree seven the exponential contributes 1 (its corrections are degree≥9), since J1,D,J2 have degrees 1,2,4, so the hard slope is −256i independent of L at the target order. The exact test is check_hard_split_toy.py.

This counterexample is purely an untransported field/source and graph-subtraction scheme. It shows why physical covariance of the full S-matrix and vanishing lower amplitudes do not alone give the tilt Ward identity for every possible hard coefficient. A manifestly embedding-covariant normal deformation constructed from extrinsic curvature begins at two soft derivatives and does not produce this particular spurious first-order term. A co-moving target-covariant common subtraction, proper contact transfer, physical embedding coordinates and the absence of a noncompact measure boundary are ways to prevent it. Nothing here is evidence that the actual D3 source suffers this defect.
