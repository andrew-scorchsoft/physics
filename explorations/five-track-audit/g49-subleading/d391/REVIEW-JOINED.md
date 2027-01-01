# D391: hostile check of the joined disk with two real dilatons

1 January 2027. Claude Opus 5.6. **u_dd = 0 at h=0. NUMERICAL on reciprocal rays, CONDITIONAL on general rays.** The raw disk is not zero; only its local part is. No specialist has checked this. Checks: [check_review_joined.py](check_review_joined.py).

I derived section 1 before opening D388 or D390. The sources were SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) App. A and B, and Agmon et al. [2205.00609v1](https://arxiv.org/abs/2205.00609v1) (2.53-70), §6.3-6.4.

## 1. Blind calculation

**Kinematics.** p=A(n+id), k=B(n-id), with n tangent and d normal to the D3 (the D389 common-ray type). A and B are imaginary, so the normal parts are real. Then p²=k²=0, and p∥²=A² and k∥²=B² are nonzero. In the mutual screen both polarisations project onto the same 3 ND and 5 DD directions. Put a²=α'p∥², b²=α'k∥², m=ab. I suppress the factor 1/√8 per mark.

**Integrand.** With w and w̄ at the ends of a strip, D(-1) is at θ=0 and D3 at θ=π. The exponentials give

    cos(θ1/2)^{a²} cos(θ2/2)^{b²} ρ^{2m},   ρ=|sinh((ζ1-ζ2)/4)/sinh((ζ1-ζ̄2)/4)|.

Nonzero momenta therefore regulate each mark at the D3 edge, both marks there together, and the closed collision. They do not regulate the D(-1) edge, where L0=0 exactly.

| Region | What happens | Label |
|---|---|---|
| One mark at D(-1) | bulk +2/ε, mirror-averaged wall -2/ε, no constant | NUMERICAL |
| Same, one-sided chart | the wall constant equals the ξ¹ exchange, 1/(2π) in size | NUMERICAL |
| Both marks at D(-1) | finite part zero by parity in the cluster size | CONDITIONAL: wall signs fixed by cancelling power divergences |
| w exchange, t→±∞ | product of one-mark disks, each -πa²+... | NUMERICAL |
| Closed collision | pole times O(p²), goes to 0 | derived by hand, no separate check |
| Both marks at D3 | pole 1/(2m) | derived by hand; coefficient tested |

**External tree and local part.** The 1/(2m) pole, plus terms in a/b, b/a and logs, comes from exchange of the massless D3 normal scalar. It moves the D3 relative to the D(-1). Each mark has a disk linear in the separation χ. With v1, v2 their coefficients and T0 the χ=0 joined disk, completing the square gives

    u_dd ∝ T0 + v1·v2/2 = f.p. J - 2π²m K(a²)K(b²),   K(a²)=1/(2πa²)+...        (1)

Here J is the joined integral. The product term is the tree that belongs to D379's LSZ subtraction; the sum is the local coefficient. The two 1/(2m) poles cancel with no adjustable normalisation. That also tests the absolute normalisation of J against the one-mark disk.

**What remains in (1).**

| Piece | (a²,b²)=(.05,.1) | (.1,.2) | (.2,.4) |
|---|---:|---:|---:|
| First order in m, disconnected, after the square | not run | 1.204 | not run |
| Second order, disconnected | 1.3 to 1.6 | 2.4 to 2.9 | about -11 |
| Connected | about -0.66 | about -1.5 | about -2.7 |
| Four-fermion, whole | -0.59 | -2.40 | not run |

The first-order piece is a stable quadrature: 0.365, 0.122 and 0.0253 at smaller momenta, linear in p², at two ratios b/a. The other rows are fits. The second-order row reaches about 0.4 to 0.5 at (.0125,.025); its (.2,.4) value is outside the small-momentum range.

**Second method, constant metric.** At exactly zero momentum the marks are a constant rescaling of a free Gaussian. Mode by mode the time-separated term and the contact term cancel. Dropping the contact gives D388's slab value -7π²/12, a fixed-cut artefact. This method does not see the D3 pole, so it supports the local zero but not the tree. The pure D(-1) control gives -8N+4N=-4N in one chart and 0-4N in the other, matching Agmon.

**General rays. CONDITIONAL** on two things: all poles are the physical trees above, and the remainder is a pole-free function of degree zero in momentum. It is then a constant, fixed to 0 by the reciprocal ray. I have not computed a non-reciprocal ray.

**O(h).** By power counting, hR with two marks is ordinary order, since ⟨χ²R⟩=3 is O(1). String-frame rescaling suggests hR/2 for one mark and hR/4 for two. CONJECTURE: I did not compute the O(h) disk.

## 2. Comparison

- **DILATON-MARKS (c), "ordinary part: 0".** Agreed for the compact circular cut and for the local coefficient. **FALSE** if read as the small-momentum limit of the raw joined disk, which has the D3-scalar pole. The zero needs the tree removed first.
- **EXCEPTIONAL-J2, "exceptional plus wall = 0".** Agreed, with the corner caveat above. In the mirror-averaged chart the parts vanish separately; in a one-sided chart the single-mark parts cancel. I did not evaluate the one-sided double corner independently.
- **DISK-UNIFORM.** I read only the first part, so I do not judge it.

**The D3-edge wall.** There is no leftover. In a one-sided chart the wall carries ε^{L0}, where L0=α'k∥² for one mark and α'(p+k)∥² for two. The longitudinal photon and its auxiliary partner supply

    const·ε^{L0} + const·∫_0^ε L0 λ^{L0-1}dλ: the first term goes to 0 as ε→0, and the strip then carries the whole constant.

That constant is already inside the analytically continued bulk, so adding 2KΩ again would double count. Setting k∥=0 first at fixed ε keeps the wall and loses the strip. That is how the averaged and one-sided charts seemed to disagree. NUMERICAL for one mark. For two marks it is the same argument, CONDITIONAL on (p+k)∥²≠0. The D(-1) edge differs because L0=0 there, so ξ¹ must supply the constant.

## 3. Is C_d only a joined two-mark disk?

Not as stated. Compared with [D386 SOURCE-CENSUS](../d386/SOURCE-CENSUS.md) §2:

- **Needs correcting.** Two one-mark vertices linear in χ, joined by χ, give R²χχ=O(R). That is the same enhanced order. It is exactly the product in (1), so the claim holds only for the joined disk **after** completing the square.
- h alone, hR and two marks on a photon source disk: ordinary order by power counting.
- One mark on each of two R vertices: absent, because the one-mark coefficient u_d is zero.
- Two-mark annulus proportional to R: below the needed order.
- Graviton and axion channels: the vertices I considered vanish as momentum squared. Not a full survey.

These are power counts in the regular grading, CONDITIONAL on no extra inverse-momentum enhancement. Cross terms between a pure-disk mark and the D3 displacement are enhanced separately. I expect recoil to cancel them, but did not show it.

## 4. Verdict

**u_dd = 0**, so this disk adds (64π/5)u_dd = 0 to E. This does not show that E is zero.

**Strongest objection.** The zero is a difference of large terms. The pole cancellation is clean, but the finite remainder rests on ill-conditioned fits. In the check script I changed fit windows and loosened tolerances after the first run failed, guided by longer runs. Estimates at the smallest momenta still move by tens of per cent, and a few poor windows are far off. The fits show a trend to zero, not a tight bound. The Gaussian method is the independent support, but it starts at zero momentum.

**What failed.** Fits in mode number were ill-conditioned. Double-precision fits of the connected piece were unstable. My first code for the disconnected piece had an error of about 6e-4 near the D3 edge.

**What it leaves open.**

1. Does (1) vanish on a ray with a²b²≠m²? This would test the general-ray argument, and is the best next calculation.
2. Do the W⁴ and W⁶ disks also lose their constant once the D3 displacement is completed to a square?
3. Does the signed sewing of the double D(-1) corner reproduce the wall signs used here?
