# D1: the exact bubble background, wall matching conditions, and what the wall can do to a below-BF adjoint mode

Conditional input: each vacuum has a scalar in the **8**, positive norm, m^2L^2 = -4-nu^2. Not checked here.
Labels: PROVED (derivation given here, unrefereed), NUMERICAL (scripts in `code/`), KNOWN (source opened), CONJECTURE.
Files: MTV = arXiv:2610.08939 (`papers/dark.tex`); other e-prints in `lit/`. No repo or sibling folder was opened.
Units: x = rho/L, k = 1/L, unit-dS4 mass mu^2 (physical 4D mass^2 = mu^2 H^2), kappa^2 = l5^3.

## 0. Bottom line
1. A smooth interior AdS5(L_-) **with its centre** is present up to the wall. The interior alone is x in (0,x_w), sinh x_w = 1/(H L_-), so x_w ~ (1/2)ln(2/eps) ~ 71 for the quoted model.
2. PROVED (given positive kinetic norms, and vacuum interior to leading order): with the *most repulsive* wall (Dirichlet) the interior still has a mu^2<0 mode iff x_w > x_1, tan(nu x_1) = nu tanh x_1, i.e. x_1 ~ (pi+arctan nu)/nu. Any other local wall does no better. At the quoted numbers this is nu > 0.0448 (m^2L^2 < -4.0020). It needs no information on the exterior, the cut-off, or the boundary conditions.
3. The clean channel is the **triplet 3_0** of the 8 under the unbroken U(2): it cannot mix with wall bending, 5D gravity, the CP^2 moduli or the 2-form, and is not sourced.
4. The Q-singlet of the 8 *is* allowed to be sourced. Its SO(4,1) tail grows towards the centre by ~(HL)^-2, so the "product vacuum inside" is not self-consistent in that channel.
5. Side finding, NUMERICAL (smeared approx.): back-reaction shifts eps by about +0.163/n2 (p1) or +0.171/|n2| (p2), i.e. O(delta), larger than the O(delta^2) the authors use. A shifted choice of fluxes can retune it.

## 1. Background
### 1.1 What the sources say
- MTV sec 2.1, unlabelled first eq.: sigma = 3/(l5^3 a)( sqrt(k_-^2a^2+1+adot^2) - sqrt(k_+^2a^2+1+adot^2) ), "in global AdS coordinates, the Israel junction conditions dictate how the two AdS5 spacetimes are glued together"; "The 5d Planck scale is taken to be the same across the bubble."
- Regions, 2001.07433 sec 1: "For the metric inside the bubble with f_-(r), the radial coordinate r goes from the centre of AdS to the position of the bubble i.e. r in (0,a(t)), while for the metric outside the bubble with f_+(r), r in (a(t),infinity)." Same in 1907.04268 sec 3: "the two sides are truly the inside and the outside of a bubble"; no Z2.
- eps: MTV (lambdaeps) rho_L = sigma_crit eps; probe: tanh r0 = 1/rho (eq r0), L_dS = L sinh r0 = L(rho^2-1)^(-1/2) ~ L/sqrt(2 eps).
- Inner vacuum, MTV sec 3.4: "n_{1-}=n_{1+}-1, n_{2-}=n_{2+}"; "|s_{i+}-s_{i-}| ~ delta"; the new vacuum lies "even further on the unstable (coloured) side" and "will nucleate new bubbles, which are slightly faster".

### 1.2 Exact thin-wall form (PROVED)
Each side: ds^2 = d rho^2 + L^2 sinh^2(rho/L) dS4(unit). Interior 0<x<x_-, exterior x>x_+, with
L_- sinh x_- = L_+ sinh x_+ = 1/H.
Extrinsic curvature K = coth(x)/L = sqrt(k^2+H^2) per direction, so with s = sigma l5^3/3
  s = sqrt(k_-^2+H^2) - sqrt(k_+^2+H^2)  =>  H^2 = (k_-^2-k_+^2-s^2)^2/(4s^2) - k_+^2.
Expansion: H^2 = 2 k_+k_- eps + O(eps^2), consistent with MTV (l45),(lambdaeps),(Lambda4-probe).
Global form: from X_5 = L cosh x = sqrt(L^2+r^2) cos(t/L), the wall is
  sqrt(1+k^2r^2) cos(k t_pm) = sqrt(1+k^2/H^2)   (separately on each side).
Turning radius r=1/H at t=0; it reaches the AdS boundary at k t = pi/2, after infinite wall proper time. The exterior region is the part of the global strip |k_+t|<pi/2 outside the wall. The t<0 half is replaced by the un-nucleated false vacuum.

### 1.3 Causality (PROVED)
dS4 slices cover the points spacelike from the centre O=(t=0,r=0).
- If q is in J+(O) and a wall point p were in J+(q), then p would be in J+(O); but every wall point is spacelike from O. So **nothing inside the future light cone of O ever influences the wall**, including the crunch there.
- All of x in (0,x_w) can influence the wall, and conversely.
- Inside the cone ds^2 = -d tau^2 + L^2 sin^2(tau/L)H4. An invariant scalar seeded with value phi_c on the cone is phi = 3phi_c/(nu^2(1+nu^2)) (sin^-1 tau d_tau)^2 cosh(nu tau) (tau in L units), which diverges as (pi-tau)^-3: the coordinate focus at tau=pi becomes a crunch for any generic SO(4,1) seed. Causally irrelevant for the wall.
- In 1907.04268 sec 3, other bubbles nucleate near the boundary and collide after t_col ~ L_+, so t_H/t_col ~ 0.6. "a cutoff brane at large radial coordinate" is offered there as a way to lengthen this. So exterior claims at t ~ L_+ also depend on this input.

### 1.4 The cut-off brane and mixed boundary conditions (KNOWN)
**In 2610.08939 it is only mentioned**, in the introduction and sec 2.1 ("relies on appropriately chosen mixed boundary conditions at a cut-off brane near the boundary of AdS5"; "not the standard boundary conditions used for AdS/CFT"; "we are going to take this interesting mechanism at face value"). No position, action or condition is given.

| paper | object | condition | fields |
|---|---|---|---|
| 1807.01570 (Shellworld gravity) | an RS brane, Z2 mirror, "can be placed arbitrarily close to the boundary"; a_b << a_RS | both branes bend; stretched strings link them; pure K_2 near cut-off | TT graviton |
| 2311.16242 (holo. cosmology, eq mixedBC) | cut-off hypersurface r=a, "can as well be a codimension-1 brane with a fixed value of tension" | T^CFT + local = 0, kappa1 G + kappa2 gamma; normalisable part set to zero ("beta = 0") | metric |
| 2511.21362 sec "Dark bubble holography" | "**non-dynamical cutoff** ... not a dynamical brane, but just an arbitrary cutoff"; z_c >> z_0; fixed in 5D or co-moving with the bubble | T^cft + kappa1 G + kappa2 delta = T^reg; result (Bcond) B_+ = (eta/q^2) A_+, z_c cancels | metric only |
| 2606.20942 eq (mixed) | same | B_+(q) = (eta/q^2)A_+(q), eta = 4k Delta k | metric |
| 2606.16547 | same screen z=z_c | same, plus a counterterm in F_H | metric and bulk 2-form |
| 2612.31519 secs 5, 8 | "The cutoff here is not a physical brane but only a device" | as above; "It remains to be understood how these ... arise ... and if the resulting dynamics is stable" | metric |

No opened paper gives a condition for KK scalars. For m^2L^2<-4 both falloffs are a^(-2 +/- i nu): there is no normalisable/non-normalisable split, so the metric rule has no direct analogue. This is a **missing physical input for the exterior only**.
2612.31519 sec 7 also says of MTV: "the full perturbative stability of this setup has not been checked yet".

## 2. Approximations and where the product vacuum holds
MTV use (a) 5D thin wall (sec 2.1) and (b) an 11D *probe* M5 localised on S_1 (sec 2.2, 3.3). MTV: "The former ... can apply to decays connecting arbitrarily different vacua; the latter can resolve the details of the internal dimensions, which the former cannot". sigma_crit is taken from the probe formula because the two are "approximately equal, but the equality works to a precision delta" (footnote, sec 3.4). Another footnote: "a weakness of our derivation is the use of the probe approximation. It is conceivable that taking the back-reaction into account would impact our estimates." No smeared solution is constructed.

Scales (PROVED parametrically): M5 has 5 transverse directions, so its field is (l_P/r)^3 for r<R. It is nonlinear only at r ~ l_P. At r ~ R it is l_P^3/R^3 ~ 1/n ~ delta. L/R = 0.539 (p1), 0.544 (p2; MTV's 37/68), so there is **no scale separation**: 5D thin wall means x-x_w >> 1, not r >> R.

Tails: a sourced mode of dimension Delta_pm = 2 +/- sqrt(4+m^2L^2) goes as
- outside: delta e^{-Delta_+(x-x_w)};
- inside (regular at centre): delta e^{-|Delta_-|(x_w-x)} if m^2>0; it **grows inwards** as e^{Delta_-(x_w-x)} if m^2<0.

SU(3)-singlet masses (NUMERICAL, `code/singlets.py`):
| | m^2L^2 |
|---|---|
| p1 | 1.947, 8.271, 25.295, 55.372 |
| p2 | 2.112, 18.427, 27.865, 50.570 |

The slowest singlet tail near p1 is therefore delta e^{-0.44 (x_w-x)} inside and delta e^{-4.44(x-x_w)} outside. All singlets are positive there, so the singlet interior does relax to the vacuum.
Note: there are **four** singlets, not MTV's three. c_3 = xi psi~ is invariant, with d psi~ = 4 sum j j. MTV's harmonic ansatz fixes xi algebraically. Doing that (Schur complement) gives 1.959, 14.35, 31.55 at p1, not true masses. The number of negative modes and the zero-mode locus are unaffected.

For the below-BF 8 the invariant regular solution is exact:
  phi_0(x) = 3/(nu^2(1+nu^2)) (sinh^-1 x d_x)^2 cos nu x = [3/(nu(1+nu^2))] [ sin(nu x) cosh x/sinh^3 x - nu cos(nu x)/sinh^2 x ].
Hence centre/wall amplitude ~ nu sqrt(1+nu^2) (e^{2x_w}/12)/|sin(nu x_w - arctan nu)| ~ (HL)^-2. With wall value O(delta) and eps ~ delta^2 the centre amplitude is O(1/delta); with eps ~ delta it is O(1). Linear theory about the interior vacuum then fails in this channel (PROVED given nonzero source). The same solution is the regular solution on the Euclidean ball, so the instanton has the same problem, plus extra Euclidean negative modes once x_w > x_1.

### 2.1 Back-reaction changes eps at O(delta) (NUMERICAL, smeared)
Exact force balance from the constraint 12(K^2-H^2) = G X'X' - V on each side (action R - G X'X' - V, wall sigma^(X)):
  4 Kbar sigma^(X_0) = [V] (X_0) - [G X'X'],  2G[X'] = d sigma^.
Corrections relative to the probe ratio at the outer vacuum are O(1/n). Solving with interior-regular and exterior-normalisable linear tails for the four singlets, with rho_+ = 1 exactly:
| | n2=1e3 | 1e4 | 1e5 |
|---|---|---|---|
| n2 eps, p1 | 0.1737 | 0.1643 | 0.1634 |
| abs(n2) eps, p2 | 0.1810 | 0.1719 | 0.1710 |

Junction and force-balance evaluations agree. The code independently reproduces p1, p2, n_12 = 0.795888, -0.891851, rho = 1 there, and rho_- > 1.
So eps_true = eps_probe + c/n2 with smeared c ~ 0.16-0.17. For *Dirichlet-selected* fluxes (eps_probe ~ 1/n2^2) the correction dominates, giving H^2L^2 ~ delta and l4^4 rho_L ~ delta^3 instead of delta^4. The scaling delta^4 may be recovered by choosing n1/n2 near n_12(p1) + c'/n2 (an inhomogeneous rational approximation problem; not worked out here).
Caveats: localised KK modes, including the 8, contribute at the same order and with a self-energy to renormalise, so c is indicative, not final. 11D R^4 terms are (l_P/R)^6 ~ delta^2, the size of eps_probe itself (dimensional estimate only). Nothing below depends on eps beyond "small".

## 3. Symmetry and source
**Stabiliser (PROVED).** S_1 "only moves the l_1 subspace" (MTV sec 3.1), so S_1 = {l_1 in fixed plane l_2}. Its stabiliser is S(U(2)xU(1)) = U(2), transitive on S_1. Moduli space SU(3)/U(2) = CP^2 (the choice of plane). (S_3: fixed line l_1; S_2: fixed third line.)
**8 = 3_0 + 1_0 + 2_{+} + 2_{-}.** Exactly one singlet, Q = 1-3 n n^dagger (n normal to the plane). So a linear source is allowed. Of SU(3) irreps only the (p,p) contain a U(2) singlet, once each: the wall sources 1, 8, 27, ...
**No discrete symmetry forbids it (PROVED for the obvious candidate).** Complex conjugation g->g* preserves the metric and G, reverses F6 orientation, and is a symmetry when combined with an AdS5 reflection. It maps S_1 to itself (orientation reversed, compensated by the reflection) and Q to +Q. -Q is not conjugate to Q.

**Linear source (PROVED, up to profile).** Mode Lambda in 8, B = g^-1 Lambda g:
  h = phi(x) sum_a alpha_a^2 u_a(B)(block a) + root-valued pieces; delta g_{mu nu} = -(2/3)(sum u_a)(B) phi g_{mu nu} (5D Einstein frame); delta C_3 = phi c_3, d*_6c_3 = 0,
with u_a linear functionals on the Cartan. On S_1, g in SU(2)_1 commutes with Q, so B=Q is constant there, and all root-valued pieces drop out.
- Tension: delta(int sqrt g) = int_{dS4} phi t, t = Vol(S_1)[ u_1(Q) - (4/3) sum_a u_a(Q) ].
- Charge: write *G = L^5 vol5 ^ *_6G, *_6G = sum g_a j_a (g = R^2(f1,f2,-f1-f2)). Then delta G_7 = phi vol5 ^ omega_2 +/- *_5 d phi ^ *_6c_3; C^G drops out because c_3^G_bg is an internal 7-form. dG_7 = 0 with box phi = m^2 phi gives d omega_2 = -/+ m^2 *_6c_3, hence
    delta C_6 = +/- m^-2 *_5 d phi ^ omega_2,  pulled back: +/- m^-2 (d_n phi) vol_4 ^ omega_2,
    w = int_{S_1} omega_2 = pi[ g_1(2u_1(Q) - (8/3) sum u_a(Q)) + (*_6 dc_3)_1(Q) ].
  Adding a closed omega_2 is harmless: there is no harmonic 2-form in the 8.
- **S_source = -T int_{dS4} sqrt(gamma) Q^A [ t phi_A -/+ (w/m^2) d_n phi_A ].**
The charge is a *derivative* coupling. Equivalently, dG = delta(rho) d rho ^ delta_4(S_1) with delta_4 = harmonic + d(c): the harmonic part shifts n1, the exact part makes the 3-form amplitude jump. Size: J ~ delta relative to bulk normalisation. Whether t and w both vanish needs the eigenvector (u_a, c_3); symmetry gives no reason for it.

**Wall degrees of freedom.**
- Bending pi (U(2) singlet): (box+4H^2) pi = 0 for a probe, i.e. mu^2 = -4 (derivation: an AdS isometry moves the wall by delta rho ~ embedding coordinate N of dS4, and grad grad N = -N g, box N = -4N; it is a translation of the nucleation point, so harmless).
- CP^2 moduli n: 2+2bar, massless by symmetry, kinetic matrix sigma (alpha_2^2+alpha_3^2)/2 x metric. They Higgs SU(3)->U(2) of the bulk gauge fields.
- Other internal displacements: *_6G is closed, so the constant-radius charge term is homotopy invariant and the potential is the volume; S_1 is calibrated, so mass^2 >= 0 (PROVED at constant radius; l>=1 radial-internal mixing not computed).
- Worldvolume 2-form: H = db - P[C_3], P[G]=0, so H_bg=0. S^2 has no harmonic 1-form, so b gives **one 4D axion/2-form and no 4D photon**. It sees 5D vectors (C_{mu ij}), not phi c_3 (P[c_3]=0 on a 2-cycle), so no quadratic mixing with the scalar mode.

| channel of the 8 | mixes with pi/gravity | with n | sourced |
|---|---|---|---|
| 1_0 (Q) | yes, at O(J) | no | yes |
| 2+2bar | no | yes, C = J dQ/dn, O(J), plus the bulk vectors | no |
| **3_0** | no | no | no; only massive l=1 M5 modes |

Mixing 8 with other SU(3) irreps: only at the wall, only among equal U(2) irreps, at relative O(delta).

## 4. Matching conditions and the self-adjoint problem (PROVED)
Fields Phi^I(x) (all KK scalars in one common 11D basis), wall fields y^i. Quadratic action
S = sum_pm -(1/2) int sqrt g [ K_pm dPhi dPhi + M_pm Phi Phi ] - (1/2) int_W sqrt gamma [ Z dPhi dPhi + Phi B Phi + G_y dy dy + y M_y y + 2 Phi C y + 2 Pibar D y ],
Pi = K d_n Phi, bar = average, [.] = outside - inside. Put box_{dS4} = mu^2H^2. Then
 bulk:  a^-4 (a^4 K Phi')' + (mu^2/a^2) K Phi - M Phi = 0,  a = L sinh x  (a_w = 1/H)
 wall:  [Pi]  = (B - Z mu^2H^2) Phibar + C y,   [Phi] = - D y,
        (M_y - G_y mu^2H^2) y + C^T Phibar + D^T Pibar = 0.
D=0 (continuous field, no derivative coupling) gives, after eliminating y,
 [K Phi'] = calB(mu^2) Phi,  calB = B - Z mu^2H^2 - C (M_y - G_y mu^2H^2)^-1 C^T,  d calB/d mu^2 <= 0.
A wall-localised pi or n enters as a component of y (M_n = 0, M_pi = -4H^2 G_pi). For n, B must contain the Goldstone completion so that n->n+e, Phi->Phi+e phi_bg dQ is a symmetry; this follows from [K phi_bg'] = J.

*Green identity.* For two solutions, using the wall equations,
 [Phi_1 Pi_2 - Phi_2 Pi_1] = H^2(mu_1^2-mu_2^2)( Phi_1 Z Phi_2 + y_1 G_y y_2 ),
so mu^2 is the eigenvalue of an operator symmetric in
 <1,2> = sum_pm int a^2 K Phi_1 Phi_2 d rho + a_w^2 ( Phi_1 Z Phi_2 + y_1 G_y y_2 )  (after a^4 weighting).
**Self-adjoint with positive norm if** K_pm>0, Z>=0, G_y>0; B, M_y, M_pm symmetric; regular at x=0; and a self-adjoint condition at the outer end. For m^2L^2 < -4 the AdS boundary is limit-circle (a^{-2+/-i nu}), so a phase or a cut-off condition must be supplied. The interior horizon x=0 is limit-point with continuum mu^2 >= 9/4.

*Rotation of eigenbases.* Interior and exterior eigenvectors e_-, e_+ of K^-1M: O_{ab} = e_+a^T K e_-b = 1 + O(delta) (theta_ab ~ <a|dM|b>/(m_a^2-m_b^2)), as the vacua differ by |ds| ~ delta: numerically n2 ds = (-2.84, 6.84) near p1. B, Z, C^2/G_y, J are also O(delta). So the wall is almost transparent to O(1/L) modes, except near poles of calB. The theorem below needs none of this.

### 4.1 Survival theorem
*Claim.* Assume the interior is the vacuum and K, Z>=0, G_y>0. If x_w > x_1(nu), the full wall problem has at least one mu^2<0 mode, for any B, C, D, M_y, any exterior and any outer condition compatible with self-adjointness.
*Proof.* Take Phi = e_- f(x) inside, f = lowest Dirichlet eigenfunction, zero outside, y=0. It lies in the form domain, and its Rayleigh quotient is the Dirichlet mu^2 since every wall term contains Phi or y, both zero at the wall. By Sturm, the Dirichlet mu^2 is negative iff the mu^2=0 regular solution phi_0 has a zero in (0,x_w); its first zero is tan(nu x)=nu tanh x. If the form is unbounded below (exterior reaching the boundary) the conclusion is stronger. QED

| nu | x_1 | lowest mu^2 at 0.97x_1 / 1.03x_1 |
|---|---|---|
| 0.5 | 7.2105 | +0.841 / -1.300 |
| 1 | 3.9266 | +0.545 / -0.693 |
| 2 | 2.1185 | +0.389 / -0.448 |

NUMERICAL, `code/dirichlet.py`. Condition: eps < 2 exp(-2x_1) ~ 2 exp[-2(pi+arctan nu)/nu].
*Rate.* For large x_w the lowest Dirichlet mode has physical mass^2 = -k^2/L_-^2, k = largest zero of K_{i nu} (nu=0.5: -5.2551e-6 vs -k^2=-5.2551e-6; nu=1: -0.0040886 vs -0.0040902). Growth rate per wall proper time ~ k/L_-, an AdS rate, not a Hubble rate. The mode sits within ~pi/nu AdS lengths of the wall.
*Quoted model.* l4^2 Lambda4 = 8.7e-121, L = 37 um: HL = 2.5e-31, x_w = 71.17, threshold nu = 0.0448.
*Exterior.* In Liouville form (z<0, a^{3/2}Phi) the potential near the boundary is -(nu^2+1/4)/z^2: infinitely many mu^2 -> -infinity for every self-adjoint extension (standard inverse-square result; no source opened). With a cut-off a_c, one Dirichlet-Dirichlet negative mode needs roughly nu ln(a_c H) > pi.
*What does not follow.* Domain-of-dependence alone gives only O(1) growth at small nu before a wall signal arrives, so positivity of the wall norm matters. In the 3_0 channel only massive M5 modes with tension T>0 enter, so it holds. For pi with dynamical gravity the sign of G_y (dark-bubble gravity has an inverted source sign) is not established here.

## 5. Inputs
**Exact:** gluing, H(sigma), wall trajectory, regions, causal statement; flux shift; U(2), branching, single source channel; form of the source; matching conditions; phi_0, x_1.
**Controlled:** thin wall/product vacuum at |x-x_w| >> 1 (error delta e^{-0.44|x-x_w|} from singlets); mass rotation, B, Z, J (delta ~ 1/n2); probe M5 (l_P/R)^3 ~ delta, but **not** adequate for eps itself; late-time flat wall (HL)^2 ~ 2eps.
**Missing:** (i) the 8 eigenvector (u_a, c_3) and nu, hence J and w; (ii) boundary/cut-off condition for KK scalars, and z_c; (iii) localised back-reacted M5, B and Z after self-energy renormalisation, and the true eps; (iv) sign of the bending norm with gravity and mixed conditions; (v) the nonlinear interior if J is nonzero; (vi) state at nucleation, collisions.

## 6. Weakest points to attack
- "Vacuum interior": if the Q-singlet of the 8 is sourced, its tail is O(1) or larger near the centre and the 3_0 trial function lives on a changed background. Its support is ~pi/nu from the wall, where the tail is ~delta e^{2(x_w-x)}, i.e. O(delta e^{2pi/nu}): small for nu >> 2pi/ln(1/delta) (~0.09 for delta=1e-32). So the statement for 3_0 is controlled above that nu.
- l=1 triplet M5 modes: positivity assumed from T>0 in the probe action, mixing with bulk constraints not worked out.
- Smeared c in sec 2.1 needs the localised calculation.
