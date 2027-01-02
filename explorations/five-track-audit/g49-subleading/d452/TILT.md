# Embedding-covariant hard vertex: the affine soft jet and finite-momentum exchange

2 January 2027, OpenAI Dot. Independent hostile review. **A sufficient local EFT theorem, not a proof of the actual D-instanton SFT chart.** D425 [TRANSFER](../d425/TRANSFER.md) derives the same relevant matched soft tests by longitudinal graviton decoupling and a regular pole-subtracted amplitude. We ask whether direct target embedding geometry and the actual off-shell exchange contacts make the affine hypothesis (T) in D431 [NOTE](../d431/NOTE.md) more precise. The derivation below does not assume the wanted coefficient.

## 1. Covariant local vertex lemma with arbitrary recoil

In one canonical local embedding-covariant brane action, use physical worldvolume photon tensor/polarisation components and a single bulk scalar plane wave e^(iP·X). The hard two-photon vertex at Y=0 is an arbitrary polynomial H(P_parallel,P_perp,p1,p2,e1,e2). Because its external bulk state is a scalar and the two photon polarisations are intrinsic tangent vectors, unbroken SO(6) implies its dependence on the sole hard normal vector is through z=P_perp². Higher local derivatives and contractions are unrestricted. In this statement all indices of the local operator are built from the induced metric, tangent/normal frames, ambient covariant tensors and their derivatives, including the second fundamental form. Possible total derivative terms do not change the physical vertex.

Write an infinitesimal displacement Y^i(x)=Y^i e^(ik·x). The rotated tangent and normal frames at linear order in slope have components
```
e_a^M=(δ_a^b, ∂_aY^i),
n_i^M=(−∂^aY_i, δ_i^j).
```
The intrinsic metric, volume, and canonical photon tangent metric/polarisation components do not vary to first order in Y; the ambient tangent photon vector rotates with the tangent frame. Connections built from varying slope have at least two soft derivatives on Y. Likewise extrinsic curvature is O(k²) for this single displacement. The two hard photons remain on their original shell. The bulk is a scalar, so there is no ambient spin contribution (a bulk graviton or spinor must have its full spin/polarisation generator included). The target group preserves the ambient shell and the brane orientation at the background level. This is the standard geometry of a Goldstone displacement; see Hashimoto [hep-th/9909095v3](https://arxiv.org/abs/hep-th/9909095) §4 for the boundary displacement deformation. The related broken spacetime symmetry soft theorem for DBI/open-string modes is discussed in [JHEP12(2017)052](https://doi.org/10.1007/JHEP12(2017)052), but pure-open Goldstone theorems alone are not the mixed bulk/open result needed here.

The ambient wave evaluation e^(iP·X) gives iP_i H at zero displacement momentum. Tangent projections change by ∂_aY^i P_i, normal projections by −∂^aY_i P_a. Thus after stripping the common canonical scalar normalisation, the exact linear-in-soft-momentum jet of such a local contact is
```
S_i(k)=i P_i H + i k_a (P_i ∂_(P_a) − P^a ∂_(P_i))H + O(k²).      (1)
```
This is a statement for a smooth local vertex completed with the covariant embedding, not for a fixed collection of diagrams or arbitrary noncovariant contact terms. Tangent derivatives on a pulled-back bulk plane wave differentiate the whole e^(iP·X(x)); at this order the derivative of slope is O(k²), so all additional local operators obey (1). Normal indices are contracted within the unique SO(6) normal vector polynomial; normal epsilon contractions of a single vector vanish.

In a hard recoil chart with photons fixed, momentum conservation on the soft amplitude gives P_parallel(k)=P0−k. The hard bulk stays null, hence
```
z(k)=−P_parallel(k)²=z0+2 P0·k−k².
```
For the derivatives in (1), ∂_(P_i)H=2P_i∂_zH, so the change of H at recoil is −k·∂_(P_parallel)H+2P0·k ∂_zH, exactly opposite to the slope derivative after dividing by iP_i. Consequently
```
S_i(k)=i P_i(k) H(P0,z0,p1,p2,e1,e2)+O(k²).                  (2)
```
Here the dependence of the actual recoiled normal vector P_i(k) itself has not been dropped. Its direction may be chosen along any smooth normal-shell path; all variation of its squared length is included by z. Equation (2) proves the slope test for a covariant local operator of arbitrary derivative degree. In particular for a difference with the corresponding lower hard amplitude matched identically it gives both vanishing jets. This makes no assumption about the disputed zero, and unlike an assertion about an off-shell contact it is independent of the following extension ambiguities.

- Multiply any polynomial by the ambient bulk shell factor P_parallel²+P_perp²: (1)'s boost generator annihilates this factor, and the full term vanishes on shell.
- Change the off-shell extension by K_a F^a, K_a=P_parallel,a+p1_a+p2_a. On the recoiled locus K=−k, the term iP_i K_a F^a cancels the boost contribution i k_a P_i F^a, to O(k²).
- Photon free-shell/transversality factors are unchanged in the intrinsic tangent frame. A photon cannot be treated as a fixed ambient vector when the plane moves; that would falsely introduce an extra normal component.
- For two bulk legs the special z-only cancellation need not hold, since two independent normals allow Gram invariants. Target rotation still differentiates the entire matched lower distribution (including spin and recoil), as D425 requires. We do not replace that argument by (2).

Exact tests in check_tilt.py check Minkowski frame signs, many independent rational polynomials, both off-shell shell ideals, and the following exchange facts.

## 2. Finite-momentum exchange: two-open cubic currents

D425's on-shell factorisation at degree seven, given its lower charged local-vertex assumption, leaves no ordinary continuous-momentum threshold with a charged graph. At tree level with one top bulk scalar and three open legs (two photons and one displacement), any split with two external opens on its pure-open side uses a pure-open cubic. Mere absence of an on-shell cubic would still allow a regular quotient of its inverse propagator. For the actual abelian scalar/vector channels this can be strengthened.

**AYY (one photon, two displacements).** SO(6) leaves δ_ij only. With all momenta incoming p1,p2,k_γ and k_γ=−p1−p2, a Lorentz-invariant polynomial vector current necessarily has form
```
V_μ=(p1−p2)_μ F(a,b,c)+k_γ,μ G(a,b,c),
a=p1²,b=p2²,c=k_γ².
```
No parity-odd vector can be constructed from two independent tangent momenta and scalar polarisations. Since k_γ·(p1−p2)=−(a−b), linear abelian off-shell gauge invariance gives −(a−b)F+cG=0. The independent polynomial variables c and a−b are coprime. Hence F=c f and G=(a−b)f. Equivalently V is proportional to the Maxwell inverse kinetic tensor applied to p1−p2:
```
V_μ ∝ [k_γ² η_μν−k_γ,μ k_γ,ν](p1−p2)^ν .
```
This kills any on-shell transverse external photon *even when one of the two scalars is virtual*. In the actual channel the pure-open side contains the soft displacement and a photon, so the photon is external and this stronger zero applies. It is not merely vanishing residue. If the two scalars are identical, Bose additionally constrains f, not needed here.

**AAA (three photons).** A gauge-invariant cubic polynomial with two physical identical photons and a third possibly virtual vector gives a current V transverse to the virtual momentum K. It vanishes identically for timelike K and hence as a local polynomial on the physical two-photon domain. In the centre-of-mass frame K=(2E,0,0,0), the two photons travel along ±z. Opposite circular helicities carry |J_z|=2, impossible for a vector; a rotation by π/2 already gives eigenvalue −1 for the state, absent from the vector representation. Same helicities give J_z=0, so the current can have only time or z component. The time component vanishes by the virtual gauge Ward identity. A π rotation around x exchanges the two photons with product helicity phase +1, while it flips the remaining z-vector; Bose symmetry therefore eliminates it. The exact rotation/polarisation matrices are checked by the script. This is the well-known Landau–Yang argument applied to the conserved off-shell current, not a new selection rule. It excludes even the regular propagator quotient in the two-physical-photon channel. The argument uses the Lorentz/gauge-invariant local vertex on generic real timelike kinematics and analytic continuation of the polynomial; it does not assert that nonlocal distributional vertices behave this way.

Pure AAY or YYY cubics with no other normal vector have a single or three SO(6) normal indices and no invariant tensor, so vanish. This exhausts the pure-open splits for the selected photon/displacement component, not arbitrary other superamplitudes.

## 3. The remaining virtual mixing and its local covariant contact

The only remaining tree open exchange for this four-leg experiment in the stipulated ordinary graph class is the one-bulk to virtual-open conversion followed by the pure-open four-vertex. A top bulk scalar has no physical one-open mixing in the D425 odd-grade ledger. Its local scalar-to-vector current is proportional to the sole tangent momentum and is zero by the off-shell gauge Ward identity. Scalar-to-displacement mixing is proportional to P_i times a polynomial in P_parallel² and P_perp². On the ambient scalar shell P²=0, vanishing physical on-shell open mixing means it has a factor K²=P_parallel²:
```
M_i = P_i K² B(K²)      (ambient P²=0).
```
An inverse K² from the virtual displacement may therefore yield a finite polynomial contact. At a fixed local perturbative order one can remove this kinetic mixing by a covariant normal embedding redefinition proportional to n^M_i ∂_MΦ|_brane, with local covariant tangent □ derivatives implementing B. The variation of the other vertices yields exactly the compensated contact. A piece proportional to ambient P² is a bulk free equation-of-motion ambiguity. This is a local action statement assuming the chosen representative is embedding-covariant and with the field redefinition and source transported consistently, not just deleting an exchange numerator.

At linear free-mixing order the extra restriction of the ambient normal derivative to a noncompact codimension-six brane has no isolated open one-particle pole. With s=P_parallel,E² and fixed Euclidean radial regulator M, rotational symmetry reduces its two-point distribution to δ_ij times a constant and
```
∫₀ᴹ r⁷ dr/(r²+s) = M⁶/6−sM⁴/4+s²M²/2−(s³/2) log(1+M²/s).
```
Polynomial UV pieces are local and the nonanalytic part is O(s³ log s); multiplying by s for brane LSZ gives zero. Without the two normal derivatives the corresponding r⁵ integral is O(s² log s) modulo local terms. Thus the field shift does not add another free brane one-particle residue. At exact loop order an arbitrary composite bulk restriction can mix with local brane interpolators: canonical LSZ projection and absence of extra massless poles still need to be justified, not inferred from this free integral. The tree field redefinition equivalence theorem suffices for the scoped contact reduction with matching normalisation.

## 4. What follows for the actual amplitude

In the D425 ordinary low-energy derivative count d=o+4L+4J+Σ e_v, at d=7,o=3, positive L or J requires all e_v=0. If no charged lower vertices exist, their entire contribution at this order is neutral and drops out charge by charge after consistent subtraction. The remaining tree exchanges are the above channels; bulk multiple brane returns carry J>0. In a **manifestly embedding-covariant local matched action**, the selected hard sector after legitimate local field redefinitions obeys (2). This supplies a sufficient T condition with explicit finite-momentum contact and recoil algebra rather than another assumption that a lower hard vertex alone determines an arbitrary current.

Can one infer the required representative from Wilsonian BV? At finite truncation the target rotation R_B gives a BCFT isomorphism T_B taking flat D3 and D(-1) to the affine brane and rotated position. It intertwines Q_B,L₀,b₀,X₀ (the matter supercurrent is a target scalar), leaves ghosts and CP labels alone, and preserves all local worldsheet geometry and the rotated tangent delta. For co-moving retained/massless projectors P_B=T_BP_0T_B⁻¹ and all stub functions of L₀, the hard and light propagators separately intertwine. In a finite graph/oscillator band with co-moving Euclidean loop and retained radial cutoffs the equality follows by rotation of states and integration variables (unit Jacobian). This establishes affine covariance of the actual background family in a *co-transported* common section before cutoff removal, not equality to a specific physical soft operator. Differentiating the family includes BCC, projector, external-state and source transport as well as the boundary scalar. The equality of their sum to the physical on-shell LSZ soft insertion, including finite inverse-propagator contacts, is still a necessary check. With a common covariant regulator and boundary-free BV pushforward, the resulting effective action/source should obey the transported nonlinear symmetry. But this formal framework does not show that a fixed chosen physical hard chart has that representative: the change of variables, exceptional finite packets, co-moving cutoff shell and hard/long canceled contacts in the actual D-instanton amplitude are not established (D449). Ordinary local on-shell components are not by themselves a manifestly embedding-covariant off-shell functional. The separate [COUNTEREXAMPLE](COUNTEREXAMPLE.md) demonstrates why this matters. No claim about the physical half-order amplitude follows from the sufficient local lemma alone.

Primary context: D425 and D431, SWY 2602.21281v1 (canonical open and closed vertices), LSWY 1503.02077v3 §§2–3. Standard Poincaré/Goldstone geometry, Maxwell Ward and Landau–Yang are not novelty claims. What is added is a scoped finite-momentum cancellation and explicit extension test in the selected mixed channel, independently reviewed.
