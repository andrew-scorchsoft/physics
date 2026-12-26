# Proofs for T04-01

Status: PROVED by hand, AI-written, not reviewed by a specialist. Every statement is also tested in `scripts/verify.py`.

## Setting

x = p^2 >= 0 is Euclidean momentum squared in d dimensions and G(x) > 0 is the Euclidean two-point function of one field component. The "diffusion operator" is its inverse, F = 1/G. The return probability and spectral dimension are

P(s) = C int_0^inf x^{d/2-1} e^{-sF(x)} dx, and d_s(s) = -2 dlnP/dlns = 2s <F>,

where <.> is the average with weight x^{d/2-1} e^{-sF}. We only use scales s at which P is finite just below s as well, so differentiation is allowed. If P is infinite the usual definition gives no number (see "Where it stops").

**Positive** means G(x) = c + int dmu(m)/(x + m), with c >= 0, m = mass squared >= 0 and mu a positive measure. A massless pole of weight Z0 is a point mass of mu at m = 0. It's allowed but not needed.

## Theorem 1 (bound and identity)

**Lemma (known: Dvali, Folkerts, Germani 1006.0984, eq. 15).** If G is positive then xG(x) never decreases.
*Proof.* (xG)' = c + int m dmu/(x+m)^2 >= 0. QED

**Theorem.** Let G > 0 be differentiable, with F = 1/G non-decreasing. Then

**d_s(s) - d = 2s < F^2 (xG)' >**.

So if xG never decreases, d_s(s) >= d at every s. For a density with c = 0,

d_s(s) - d = 2s < F(x)^2 int m dmu(m)/(x+m)^2 >.

*Proof.* Integrate P by parts:

int x^{d/2-1} e^{-sF} dx = (2/d) s int x^{d/2} F' e^{-sF} dx.

The boundary terms vanish. At 0 this is clear. At infinity, F is non-decreasing, so x^{d/2} e^{-sF(x)} is at most a constant times int_{x/2}^x y^{d/2-1} e^{-sF(y)} dy, which tends to 0 because P is finite. Hence d = 2s <xF'>, and d_s - d = 2s <F - xF'>. Finally F - xF' = F^2 (G + xG') = F^2 (xG)'. QED

**Equality** at a single s forces (xG)' = 0 everywhere, so G = Z/x: one free massless particle.

For signed densities, G > 0 and x^{d/2}e^{-sF} -> 0 are enough for the identity. F needn't be monotonic.

**Consequence.** If d_s(s) < d at any one scale, then (xG)' < 0 somewhere, so mu has a negative part or no such representation exists.

## Theorem 2 (how much ghost you need)

Let c = 0, let mu be a signed measure of finite total variation M, and let G > 0. Let Z0 > 0 be the massless pole weight and W = mu(total).

**(a)** If W > 0 then d_s -> d as s -> 0 and as s -> infinity, and

**int_{-inf}^{inf} (d_s - d) dln s = d ln(W/Z0)** (improper integral).

**(b)** If d_s does not tend to d as s -> 0, then W = 0. The negative weight exactly cancels all the positive weight, including the graviton's own.

*Proof.* Put Q(s) = s^{d/2} P(s) = C int_0^inf y^{d/2-1} exp(-y/h(y/s)) dy, with h(x) = xG(x). Then d_s - d = -2 dlnQ/dln s. By dominated convergence h(x) -> W as x -> infinity and h(x) -> Z0 as x -> 0. Also 0 < h <= M, so the integrand is at most y^{d/2-1} e^{-y/M}. Hence Q(0+) = C Gamma(d/2) W^{d/2} and Q(infinity) = C Gamma(d/2) Z0^{d/2}. The integral is 2 ln[Q(0+)/Q(infinity)]. The same domination, with y/h e^{-y/h} <= e^{-y/(2h)}, gives d_s -> d at both ends. This proves (a). In (b), h > 0 gives W >= 0, and (a) excludes W > 0. QED

W = 0 is the "superconvergence" relation known for gluons. The link to dimension is what's added here.

## Theorem 3 (Lorentz symmetry broken, positivity kept)

Suppose G depends on energy and spatial momentum separately, and for (almost) every k it's positive in energy: G(w^2, k) = c_k + int dmu_k(E)/(w^2 + E), mu_k >= 0. Let P(s) = int dw d^Dk e^{-s/G}. Then **d_s(s) >= 1 at every scale**. If instead G is invariant under rotations and boosts of n of the dimensions and positive for each value of the other momenta, d_s(s) >= n.

*Proof.* At fixed k, the proof of theorem 1 with d = 1 (or n) gives 2s int dw F e^{-sF} >= int dw e^{-sF}. Integrate over k. QED

**Sharp.** Horava-Lifshitz modes, G = 1/(w^2 + k^{2z}), have a single positive pole at every k and d_s = 1 + D/z (0902.3657). In D = 3, z = 3 gives exactly 2, and z -> infinity approaches 1.

## Theorem 4 (any background)

Let Delta be any non-negative self-adjoint operator with heat trace P_0(t) = int e^{-t lambda} dN(lambda), finite for t > 0, or an average of such traces over an ensemble of geometries. Let d_0(t) be its spectral dimension, and suppose d_0(t) >= kappa for all t. For positive G, replace Delta by F(Delta) = 1/G(Delta). Then **d_s(s) >= kappa for every s** at which the dressed trace is finite.

*Proof.* First, F' is completely monotone. If mu is a finite sum of point masses, G has poles with positive residues and decreases between them, so its zeros -n_j interlace the poles. Thus F = a + bx - sum r_j/(x+n_j), with b >= 0 and r_j > 0, whose derivative is completely monotone. Limits preserve this. (It's the standard fact that the reciprocal of a Stieltjes function is a complete Bernstein function.) As F >= 0, e^{-sF} is completely monotone too, so e^{-sF(lambda)} = int nu_s(dt) e^{-t lambda} with nu_s >= 0. Then

int lambda s F'(lambda) e^{-sF} dN = int nu_s(dt) t int lambda e^{-t lambda} dN >= (kappa/2) int nu_s(dt) P_0(t) = (kappa/2) P(s).

By the lemma F >= lambda F', so 2s int F e^{-sF} dN >= kappa P(s). QED

In words: positive quantum corrections can't take you below the lowest dimension the geometry already had. A drop has to be in the geometry itself.

## Theorem 5 (the other meaning of positive probability)

Suppose e^{-s psi(p)} is the characteristic function of a true probability distribution on R^d for every s, with psi real: a random walk with stationary, independent, symmetric steps. No rotation or Lorentz symmetry is assumed. Then for every whole number n

**P(s/n^2) >= n^d P(s)**,

so the average of d_s over ln s, across any window from s/n^2 to s, is at least d. A plateau below d that spans a factor of 4 or more in s is impossible.

*Proof.* By the Levy-Khintchine formula psi(p) = p.Ap + int (1 - cos p.y) nu(dy). Since |sin nv| <= n|sin v|, 1 - cos nu <= n^2 (1 - cos u), so psi(np) <= n^2 psi(p). Then P(s/n^2) = int e^{-s psi(p)/n^2} dp = n^d int e^{-s psi(np)/n^2} dp >= n^d int e^{-s psi(p)} dp. QED

Whether d_s(s) >= d holds at every single s for such walks is open. When psi is a Bernstein function of p^2 it does, by the proof of theorem 1 (F concave, F(0) >= 0).

## Remark (two other definitions)

For a positive density in d >= 3 the same is true of two other measures of dimension, because each mass contributes a slope at least as large as the massless one.

- **Correlation at distance r.** A field of mass m has G_m(r) proportional to (m/r)^v K_v(mr), v = (d-2)/2, and -dlnG_m/dln r = mr K_{v+1}(mr)/K_v(mr) >= 2v = d - 2. So 2 - dlnG/dln r >= d.
- **"Unruh dimension"** of 1605.08015, eq. 4.7, read at zero acceleration: the rate is int dmu(m) (E^2-m)^{(d-3)/2}, taken over m < E^2, whose log slope is at least d - 3. So D_U >= d.

## Where it stops

- **P infinite.** If G falls no faster than 1/ln x, for example with a positive contact term c > 0, P diverges and no dimension is defined. Subtracting the constant changes the propagator, and the theorem then applies to the new one.
- **A momentum cut-off L** adds a boundary term, and d_s -> 0 as s -> 0. That's a lattice artefact, not a flow.
- **Curved momentum space** or a changed momentum measure (1311.3135) changes x^{d/2-1}, so theorem 1 doesn't apply.
- **Gauge fields.** Charged and gauge-dependent fields needn't have positive densities even in a perfectly unitary theory. For them d_s < d is not evidence of an inconsistency.
