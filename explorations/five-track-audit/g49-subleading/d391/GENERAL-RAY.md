# D391: the joined two-dilaton disk on general rays

1 January 2027. Claude Opus 5.6. No specialist and no second agent has checked this. Script: [check_general_ray.py](check_general_ray.py) (36 s).

**Verdict: u_dd = 0 on general rays, by the criteria below. NUMERICAL, |U_0| ≤ 1e-6 on five rays and with four reference choices.** A separate analytic argument (section 3) gives
exactly 0 in one gauge that exists on every ray. This disk adds (64π/5)u_dd = 0 to E. That is not c_half = 0: other rows of the ledger are still open.

## Criteria fixed in advance

*Written before any number was computed. Not changed afterwards.*

- **Object.** Disk with w†w (singlet, h=0) and two physical dilatons p, k, both NS-NS vertices in the (0,0) picture, e=η−p⊗ℓ−ℓ⊗p (the 1/√8 is left out).
  α'=2. J is the connected integral over θ1, θ2, t. u_i is the coefficient of the separation χ in the one-mark disk.
  L0=χ²/(8π²), so completing the square gives **U = J + 4π² u1·u2**. u_dd is U at zero momentum, up to a common non-zero factor.
- **Rays.** p²=k²=0. Scale p and k by √x. The four invariants p∥², k∥², c∥=p∥·k∥, c⊥=p⊥·k⊥ are chosen independently. At least four rays with
  c∥≠c⊥ and (c∥)², (c⊥)² ≠ p∥²k∥², and the reciprocal ray as a control. At least two different references ℓ.
- **What is subtracted.** Only the D3-normal-scalar tree, through 4π² u1·u2, with no adjustable coefficient. Any other pole or direction-dependent term is reported, not removed.
- **Method.** Exact Wick integrand. Sector decomposition of every collision. Each singular power is integrated by analytic continuation with exact moments.
  The D(-1) edges have L0=0, so they get a small exponent δ_i=η_i x, also in u_i; the answer must not depend on η_i. J is evaluated on a circle in complex x and U_(-1), U_0 are
  read off as Laurent coefficients by Cauchy's formula. No fit.
- **Accuracy.** U_0 must change by less than 1e-6 between two quadrature orders and between two circle radii.
- **Zero:** |U_0|<1e-5 on every ray and in every reference, and |U_(-1)|<1e-6. (For scale, the fixed-cut artefact is 7π²/12=5.8.)
- **Non-zero:** |U_0|>1e-3 on some ray, stable to 1e-6, and seen with a second reference.
- **Inconclusive:** anything else, including a failed accuracy test or a dependence on η_i.
- **Integrand test.** Changing ℓ must change the integrand by a total derivative, point by point, at generic finite momenta, to 1e-6.

## 1. Integrand, checked against the source

- **Vertex.** e_MN (i∂X+(α'/2)p·ψψ)^M (i∂̄X+(α'/2)p·ψ̃ψ̃)^N e^(ipX): Agmon et al. [2205.00609v1](https://arxiv.org/abs/2205.00609v1) (A.28) and (A.30), which use α'=1.
- **Propagators.** SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) (A.38) fixes the excited-twist term α'/(4z^(3/2)), and (A.40) the factor ½ for ψψ. Both match.
- **Exponentials.** With r_D=|sinh(ζ₁₃/2)/sinh(ζ₁₄/2)| and r_N the same with tanh(ζ/4), they are (2cos²(θ₁/2))^(p∥²) (2cos²(θ₂/2))^(k∥²) r_N^(2c∥) r_D^(2c⊥).
  On a reciprocal ray c∥=c⊥ and only the product r_N r_D appears. REVIEW-JOINED's formula is right there.
- **Ward identity.** Replacing e by p⊗d gives ∂_ζ of the amplitude with that half removed. This holds point by point at generic complex momenta to 1e-16, for the full 1,263-term integrand.
- **Closed tachyon.** The double-pole numerator is 1−p·k (α'=2), as the pole's cancellation needs.

**Did the special ray hide errors? Yes, it can.** If I swap c∥ and c⊥ in the exponentials only, the reciprocal ray still gives 0. A general ray gives U_(-1)=0.0234 and U_0=0.319.

## 2. Result

p∥²=P, k∥²=K. "Own" means ℓ=Dp/(p·Dp); "mutual" means ℓ_p=k/(p·k); "tangent" means ℓ has no normal part; "random" is a generic null ℓ. η=(2.5, 2.7).

| P, K, c∥, c⊥ | reference | J alone | U_(-1) | U_0 |
|---|---|---|---:|---:|
| 1, .7, .837, .837 (reciprocal) | own | 0.706/x + 9.626 | 1e-9 | 2e-8 |
| 1, .7, .520, .492 | own | 0.416/x + 5.665 | 1e-9 | 3e-8 |
| same | mutual | −0.957/x − 5.2 | <1e-7 | 2e-7 |
| same | tangent | 1.167/x + 11.651 (all from the D(-1) regulator) | <1e-7 | 5e-7 |
| same | random | 0.346/x + 5.509 | <1e-7 | 1e-7 |
| 1, .3, −.439, −.504 | own | 0.103/x − 1.383 | 1e-9 | 6e-8 |
| .5, 1, .189, .229 | own | 0.135/x + 2.071 | <1e-7 | 1e-7 |
| 1, 1, 0, −.825 | own | −0.891/x − 11.319 | 6e-9 | 1e-7 |

- Orders n=12 and n=13 and two circle radii agree to better than 1e-6 on every ray (worst change 9e-7, worst |U_0| 1e-6, both at n=13 on the second row). So does a second η on ray 2 (own and random).
- The script reruns four rays at n=11 and 12. It runs the two other references only at n=10, where |U_0| is 1e-5, so the smaller numbers for those rows come from longer runs.
- The remaining constant has no visible dependence on direction, reference or η. Nothing but 4π²u₁·u₂ was subtracted, so no p·k pole and no (p+k)∥² pole is left over.

**What failed on the way.** My first runs missed my own 1e-6 accuracy test. In double precision the power-law weights amplified rounding to about 1e-4 in U_0. I changed the arithmetic to 80-bit
and split the sectors near their singular ends. The criteria, subtraction and method stayed the same. At n=14 and above, rounding again reaches about 1e-6.

## 3. Why it is zero: an analytic argument

Every ray with p∥²≠0 allows a null ℓ with no normal part. Use it for both marks, with finite parts at the D(-1) edges. The steps below are free-field contractions plus analytic continuation.

1. **D3 scalar.** Near the D3 edge a mark becomes an open scalar with coefficient tr(eD)p_a−4(p∥e)_a = **4p∥²ℓ_a**. It vanishes here identically. So there is no 1/p∥² pole, each u_i is O(p), and the tree 4π²u₁·u₂ goes to 0.
2. **Auxiliary partner.** A term −4p∥²(ℓ∥·ψ)(p⊥·ψ) remains at the D3 edge. Its p∥² cancels the pole and leaves a finite contact. One contact gives O(p²).
   Two give (ℓ_p·ℓ_k)(p⊥·k⊥)∫dt cosh(t/2)/sinh²(t/2), whose finite part is 0.
3. **Photons.** The tangent weight-one bosonic coefficient is zero. Weight-one operators have zero one-point function in the w†w singlet, so there is no (p+k)∥² pole.
4. **Disconnected part.** The one-mark constant integrand is (tr_DD e+cosθ tr_ND e)/(4 sin²θ), with zero finite part. The rest is O(p²).
5. **Connected part at zero momentum.** Write S_N=½coth(ζ/2), S_D=1/(2sinh(ζ/2)). The DD, ND and mixed kernels are ½∇²|S_N|², ½∇²|S_D|² and ½∇²Re(S_D S̄_N).
   No circle round ζ=0 leaves a constant. The mixed kernel has an edge term −cosh(t/2)/(4sinh²(t/2)), again with zero finite part. The mixed coefficient depends on direction, so this is a real test.
6. **Bulk exchange.** The p·k pole has residue h_MN=O(p²) in the one-point function of step 4. Its θ-integral has zero finite part, so pole times residue is O(p²).

Hence u_dd=0 in this gauge. CONDITIONAL as a physical statement: it takes finite parts at the D(-1) edges and uses [EXCEPTIONAL-J2](../d390/EXCEPTIONAL-J2.md)'s wall argument. The numbers in section 2, not
the argument, show that other references agree.

## 4. The trees

| Channel | Finding | Label |
|---|---|---|
| D3 scalar + D(-1) χ | the only surviving tree; cancels the whole 1/x pole and the constant in J | NUMERICAL, and section 3 |
| D3 photon | no pole at h=0 for w†w | derived, section 3 |
| D(-1) translation (L0=0) | shifts J and u₁·u₂ oppositely; U independent of η | NUMERICAL |
| bulk exchange, p·k | residue integrates to zero | derived; no leftover seen |

The tree is a coordinate effect. With finite-part edges **u = −(i/2π)ℓ⊥+O(p)**. This is exactly the shift of the D3 under the diffeomorphism ξ=2πiℓe^(ipX) contained in e. It supports the coefficient 4π².

## 5. Cross term: pure D(-1) disk times D3 displacement

One mark sits on the pure disk with phase e^(ip·χ), the other on the W² disk. With N=πκ²y the χ integral gives **+2N(p⊥·ℓ_k+k⊥·ℓ_p)**. The pure pair has −2Nλ, λ=ℓ_p·k+ℓ_k·p, from Agmon (2.65). So the
cross term cancels the normal part of λ exactly. The magnitude is derived. The sign uses e>0 stretching the string metric, which D=y∂_y shrinks at fixed Einstein metric.

It has integer grade (y¹) and R drops out. In the tangent gauge both factors are O(p) and O(k), so their product vanishes with any power of h or R attached. No √y term comes from this source. CONDITIONAL on the same
change of reference being allowed in the other diagrams.

## 6. What this does to earlier notes

- [REVIEW-JOINED](REVIEW-JOINED.md): u_dd=0 confirmed. Its condition "general rays" is met, and its ill-conditioned fits are no longer needed.
- Its open question 2 gets a simple route: in the tangent gauge the D3 displacement is absent in the W⁴ and W⁶ disks too. I did not compute those disks.

**Strongest objection.** The zero barely tests the fermions. Multiplying the fermion current by 0 or 2 changes J but still gives U_0=0 to about 1e-5 (n=10). So the fermion coefficient rests on the source and the tachyon check.
The D(-1)-edge prescription and the picture-changing walls are inherited, not recomputed. I calculated only the all-raised chain, with h=0 and the w†w singlet.

**Best next calculation.** The W⁴ disk with two dilatons in the tangent gauge, including its w exchange. There the trees are fewest.

**Leaves open.** Is the tangent gauge consistent in every charge-one diagram at once, including the annulus and the pure pair? If so, all D3 recoil terms can be dropped from the ledger together.
