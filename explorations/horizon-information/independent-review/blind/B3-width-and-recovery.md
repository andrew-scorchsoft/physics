# Blind solution B3: trapped width and recovery from field readings

Solved from the question alone. Nobody else has checked these proofs.

## Problem A

**All solutions.** With tau = e^{-HT}/H (falling towards the future), they form a three-dimensional space:

R = [alpha + beta X + gamma (X^2 - tau^2)] / (H tau).

**A1. A rectangle admits such an R if and only if its proper width at the final time is below two Hubble radii:**

e^{H Tf} (X+ - X-) < 2/H, strictly. Ti and position do not matter.

*Proof.* Let P be the bracket. R > 0 means P > 0. Decrease along both future null directions means

alpha + beta X + gamma(X^2 + tau^2) + tau |beta + 2 gamma X| < 0.

Subtracting P > 0 gives 2 gamma tau^2 < 0, so gamma < 0. Scale gamma to -1, and write P = rho - x^2 + tau^2 with x = X - c. The two conditions become

x^2 - tau^2 < rho < (tau - |x|)^2.

These clash if |x| >= tau, so |x| < tau everywhere; then rho = 0 works. The tightest time is Tf. QED.

The shape is never used: for **any** set K in this chart, R exists if and only if some c has |X - c| < tau throughout K.

**A2. Meaning.** Embed dS2 as Y.Y = 1/H^2 in R^{1,2}. Solutions are the linear functions R = a.Y, with |grad R|^2 = a.a - H^2 R^2. The choice rho = 0 is a null vector a. Then R is the scale factor of a *contracting* flat slicing. The set |X - c| < tau is where that contracting chart overlaps the expanding one: the static patch of the comoving observer at c. Its edge is that observer's event horizon, at proper distance 1/H, so the rectangle must fit inside one observer's cosmological horizon, whose diameter is 2/H.

This follows immediately from textbook de Sitter geometry. I did not search for an earlier statement.

**A3. Other shapes.**

- *Non-comoving ends that are timelike or null:* no change. X - tau and X + tau are monotone along such ends, so the top edge still decides.
- *Spacelike ends:* use the general criterion, sup_K(X - tau) < inf_K(X + tau) for compact K.
- *Other slicings:* the number changes. For the two top corners the invariant statement is H^2 Y1.Y2 > -1: their futures still meet. On a flat slice this gives D < 2/H. On a geodesic (static or time-symmetric) slice the limit is pi/H. On a global slice at conformal time s >= 0 it is (pi - 2s)/(H cos s).
- *Outside the expanding chart* the criterion changes. In global dS2, R proportional to -sinh(Ht) is trapped on the whole contracting half, so the full circle is allowed for t < 0.

## Problem B

I take M-hat to be a field supplied on the square. If it is given only at p, replace eta by a constant.

**Reduction.** The equation is phi_uv + z_u phi_v + z_v phi_u = 0; s drops out. For psi = R phi, psi_uv = (R_uv/R) psi = M_uv psi. So R(p)phi(p) equals R phi at (0,-h) plus (-h,0) minus (-h,-h), plus the integral of R_uv phi.

**B1. The best worst-case error is, up to constants depending on B,**

inf over h in [h0,1] of (delta/h + eta h) ~ **max{ delta, sqrt(delta eta), eta h0 }**.

*Upper bound.*

1. On v = -h use a ramp from 0 to 1 over the last width w before u = 0. Use zero data on the other side. The field vanishes for u < -w, so phi(p) = R(0,-h)/R(p) + O(wh). Take w = min(h, delta).
2. Along u = 0, y = R/R(p) solves y'' - 2 s_v y' = M_vv y, with y(0) = 1 and y'(0) = z_v. For two candidates, (e^{-2s}(y1 y2' - y2 y1'))' = e^{-2s} y1 y2 (Delta M_vv). Dividing by y1^2 and integrating gives |Delta z_v| <= C(|Delta y(-h)|/h + eta h).
3. This holds for every h <= 1, because y1 > 0. Any consistent candidate achieves the rate. Swap for z_u.

*Lower bound.* Take s = 0, M-hat = 0, R1 = 1, R2 = 1 + a(v), a(0) = 0, |a''| <= c eta. Both have R_uv = 0, so for all data the readings differ by exactly a(-h)[phi(0,-h) - phi(-h,-h)].

- a = c eta v chi(v/h0), supported in |v| < h0: invisible to every experiment. Error at least c eta h0.
- a = c sqrt(delta eta) v chi(v/L), L = sqrt(delta/eta) <= 1: readings differ by at most delta. Error at least c sqrt(delta eta).
- a = c delta v if delta >= eta: error at least c delta.

The adversary answers identically in both worlds, so adaptivity does not help. QED.

**Two experiments suffice, and one never does**, even with delta = eta = 0. With R = 1 + a u + b v and any fixed data, phi(p) is continuous in (a,b). Two opposite points of a small circle in (a,b) give the same reading, so the error is at least a constant.

**B2.** Assume the traces match at the corner. Constant data carry no information, so only variation counts, and |f(0) - f(-h)| <= min(2, h^{1-1/q}). Noise is amplified by h^{-(1-1/q)}; the M term is not:

error ~ inf over h of (delta h^{-(2-1/q)} + eta h) ~ **max{ delta, delta^{q/(3q-1)} eta^{(2q-1)/(3q-1)}, eta h0 }**.

For q = 1 this is sqrt(delta eta), unchanged; for q = infinity, delta^{1/3} eta^{2/3}.

*Upper bound:* ramps of width c_B h and height of order h^{1-1/q}. The interior term is at most C c_B h^2 A(|Delta z| h + eta), with A the height, and is absorbed for small c_B. *Lower bound:* the same a(v), with L = (delta/eta)^{q/(3q-1)}. A free jump at the corner would restore the B1 rate.

**B3. Known type?** Yes. Recovering a first derivative from noisy values given a second-derivative bound is classical numerical differentiation. The rate sqrt(delta eta) is the Landau-Hadamard-Kolmogorov inequality read as a modulus of continuity. Such bounds are standard in optimal recovery (from memory, not looked up). Only the reduction, with its exactly invisible perturbations, is specific here.

**What the experimenter already knows.** The sharp pulse just measures R(0,-h)/R(p), the 1/R amplitude law. Someone who can set calibrated data over whole symmetry spheres, knowing u, v and s, could measure the spheres' areas and difference them. They must also already have M. If M were known *with derivatives*, commuting them gives eps^{ca} z_c(M_ab + K h_ab) = -eps^{ca} nabla_c M_ab, with K the curvature of h. This fixes z with no experiment unless M + Kh is degenerate. Problem A is that degenerate case.

## Checks and confidence

Numerics agree: linear-programme feasibility stops at width 2/H (three cases); a Goursat solver confirms the pulse limit and the invisible perturbation (difference 3e-10); a linear programme reproduces the rates for q = 1, 2, infinity.

A1, A2: very high. A3: high. B1, B2: high, given my readings of M-hat and the corner. B3: high on type; novelty not searched.
