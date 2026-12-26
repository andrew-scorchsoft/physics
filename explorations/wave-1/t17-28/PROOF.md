# Proof: no edge graviton if the local energy adds up in every shape of box

Status: **PROVED**, under the hypotheses below. AI wrote it and a second AI refereed it. No specialist has reviewed it. The referee's corrections of 2026-12-26 are included and listed in LOG.md.

## Setting

Spacetime has coordinates `(x, y)`. The four `x` directions are flat, with metric `eta = diag(-1,1,1,1)`. The `y` directions are anything: one flat direction with a wall at `y = 0`, several directions, a slab, or a fixed warped space. The state space carries a unitary representation `U` of the 4D Poincaré group acting on `x` only. The wall may break every symmetry involving `y`.

**(H1) Edge particle.** There is a normalisable, discrete family of massless one-particle states `|p,h>` with one helicity `h`, normalised by `<p'|p> = 2E (2 pi)^3 delta^3(p'-p)`. Extra labels or copies change nothing.

**(H2) Covariant local tensor.** For each `y`, `T^{mu nu}(x,y)`, with `mu, nu` along the wall, transforms as a 4D tensor field under `U`. Its vacuum value is subtracted. Its matrix elements between smooth wave packets are tempered distributions in `(x,y)`. Terms sitting on the wall, such as `delta(y) t^{mu nu}(x)`, are included and must be covariant too.

**(H3) The local energy adds up, whatever the shape of the box.** Use wave packets that are smooth in momentum, with compact support away from zero momentum. Take cut-offs `f(x/R)`, with `f` smooth, of compact support and equal to 1 near 0, and `chi_L(y)`, smooth, of compact support and equal to 1 (or to the fixed warp weight in `H`) on a region that grows to cover all depths as `L` grows. Then

`H_{R,L} := int d^3x dy f(x/R) chi_L(y) T^00(0,x,y)`

satisfies `<psi'|H_{R,L}|psi> -> <psi'|P^0|psi>` for every pair of such packets, in at least one of these senses:

- (a) `R` and `L` tend to infinity independently, with no relation between them;
- (b) `L` tends to infinity first, then `R`;
- (c) along `L = cR` for every `c` in some open interval, with the same limit for every such `c`.

One fixed shape, such as `L = R` alone, is **not** enough. A counterexample is given below. The transverse derivative order `N` in step 3 is assumed bounded uniformly in `L`. This is automatic for tempered dependence on a flat `y` with `chi_L(y) = chi(y/L)`.

Not assumed: a gap, locality, conservation of `T`, convergence of `int dy T`, or continuity as `p' -> p`.

**Theorem.** Under H1 to H3, `|h| <= 1`. For a conserved charge `Q` with a covariant current `J^mu(x,y)` whose local charge adds up in the same sense, a particle with `Q` non-zero has `|h| <= 1/2`.

## Step 1. Work at one cut-off in depth

Put `T_L^{mu nu}(x) = int dy chi_L(y) T^{mu nu}(x,y)`. For finite `L` this always exists, and it is a 4D tensor field. By the nuclear theorem and translation symmetry it has a kernel `K_L^{mu nu}(p',p) = <p',h|T_L^{mu nu}(0)|p,h>`, a distribution on pairs of non-zero null momenta that is covariant up to helicity phases. We never need to take `L` to infinity inside `K`.

## Step 2. Nothing at non-parallel momenta

Pairs with `p'` not parallel to `p` form an open set. For each value of `s = -2 p.p' > 0` they are a single Lorentz orbit, containing the pair `p = (E, E n)`, `p' = (E, -E n)`. The subgroup fixing that pair is rotation by `theta` about `n`. The state `|p,h>` has angular momentum `h` along `n`, and `|p',h>` has `-h`. So covariance multiplies the matrix element by a phase of weight `2h`, which `T^{mu nu}` must match.

A 4-vector has weights `0, 0, +1, -1` about `n`, so a two-index tensor has weights from `-2` to `2`. If `2|h| > 2`, the only invariant is zero. A covariant distribution on these orbits is fixed by an invariant vector-valued distribution in `s`, so `K_L = 0` there as a distribution, not just at typical points. For a current the bound is `2|h| > 1`.

*Independent count with spinors.* Write `p = lambda lambda~`. The combined weight "p minus p'" is `+1` for `lambda`, `-1` for `lambda'`, `-1` for `lambda~` and `+1` for `lambda~'`. The invariants `<lambda lambda'>` and `[lambda~ lambda~']` have weight 0. The kernel needs `4h`, and `T^{mu nu}` has two undotted and two dotted spinor slots, so it can supply at most 4. For a current there are only two slots.

This covers one helicity at a time. An entry flipping `+h` to `-h` can be non-zero, but it doesn't contribute to the energy of a state of pure helicity.

## Step 3. Parallel momenta can't rescue it

What is left of `K_L` is supported where `p'` is parallel to `p`. Continuity isn't assumed, so we have to deal with it.

Covariance under a transitive action on `p` makes `K_L(.,p)` a distribution in `p'` for every `p`, varying smoothly with `p`. Take `p = E n`. Use light-front coordinates `p'^+` and `p'_perp` about `n`, and light-front phases, for which a boost `B` along `n` adds no phase. A distribution supported on the ray has the form

`K_L^{ab}(p', p_0) = sum over |alpha| <= N of g_alpha^{ab}(p'^+) d^alpha delta^2(p'_perp)`.

Let `B` rescale `p^+` by `kappa` and leave `p_perp` alone. The ordinary dilation `p -> kappa p` agrees with `B` on the ray and also rescales `p'_perp`. So

`K_L^{ab}(kappa p', kappa p_0) = kappa^{w(a)+w(b)} sum kappa^{-2-|alpha|} g_alpha^{ab}(p'^+) d^alpha delta^2(p'_perp)`,

with `w(+) = 1`, `w(-) = -1`, `w(perp) = 0`. The `-2` comes from the two-dimensional delta function. `T^00` is a combination of `T^{++}`, `T^{+-}`, `T^{-+}` and `T^{--}`. Hence `K_L^00` is a finite sum of pieces `K_d` homogeneous of degree `d` under dilations, with **every `d <= 0`**. The energy needs `2E^2 (2 pi)^3 delta^3(q)`, smeared from a kernel of degree `d = 2`.

To see that the cut-offs can't hide the mismatch, let `(D_kappa psi)(p) = kappa psi(kappa p)`, which is unitary. Let `a_d(R,L)` be the contribution of `K_d` to `<psi'|H_{R,L}|psi>`. Changing variables gives

`<D_kappa psi'|H_{kappa R,L}|D_kappa psi> = sum over d of kappa^{1-d} a_d(R,L)`.

The box on the left has a different shape from the one on the right, which is why H3 must hold for more than one shape. By H3 the left side tends to `kappa^{-1} e`, where `e = <psi'|P^0|psi>`. In case (c), put `L = c_0 R` with `c_0` inside the interval and keep `kappa` close enough to 1 that `c_0/kappa` stays inside it. Choose finitely many such numbers `kappa_i` and `c_i` with `sum c_i kappa_i^{1-d} = 0` for each `d <= 0` that occurs and `sum c_i kappa_i^{-1} = 1`. That is possible because different powers are linearly independent on any open interval. The same combination of right sides is zero for every `R` and `L`, so `e = 0`. This holds even if the separate `a_d` diverge. Taking `psi' = psi` contradicts `P^0 > 0`. So `|h| <= 1`.

For a charge, `J^0` has weights `+1` or `-1`, so `d <= -1`, while the charge needs `d = 1`. The same argument gives `|h| <= 1/2`. QED.

*Why step 3 is needed.* `K^00 = (E'-E)^2 delta^2(p'_perp)` has degree 0 and gives a finite total independent of the spherical cut-off. That total is `1/(4 pi E)`. It isn't zero, but it isn't the energy. `verify.py`, check D, confirms it.

## What steps 1 and 2 say without H3

For `|h| > 1`, the matrix elements of `T^{mu nu}` vanish at every point and every depth between two packets whose momentum supports contain no parallel pair. This doesn't say that the energy density vanishes in a given packet, because any packet overlaps itself. The counterexample below has non-zero energy density at almost every depth. More generally, a covariant local operator of Lorentz type `(A,B)` is blind to helicity `h` in this sense unless `A + B >= 2|h|`. For `h = 2` it needs at least the spin content of a four-index tensor such as Bel-Robinson's.

## When H3 is guaranteed

Suppose there are `C, n`, independent of both `R` and `L`, such that

1. `|<phi|H_{R,L}|phi>| <= C <phi|(1+H)^n|phi>` for all large `R` and `L`, chosen independently; and
2. `<phi'|H_{R,L}|phi> -> <phi'|H|phi>` as `R` and `L` grow independently, for `phi, phi'` in a set dense for the norm `||(1+H)^{n/2} phi||`.

Then H3(a) holds on all wave packets in H1. Bound 1 polarises to `|<phi'|H_{R,L}|phi>| <= C' ||(1+H)^{n/2} phi'|| ||(1+H)^{n/2} phi||`. Approximate both packets by states from the dense set, and the limit passes across. If 1 and 2 hold only along `L = cR`, for every `c` in an open interval and with one common limit, the same argument gives H3(c). We have not shown that every local theory has a tensor obeying these conditions.

*Averaging over time.* H3 is stated at time zero. If the density is also averaged over a time `tau`, then `tau` is another box length. Step 3 goes through with `H_{kappa R, L, kappa tau}` on the left, so `tau` may be independent or a fixed multiple of `R`, as long as `L` can still vary against both.

## Why one shape of box isn't enough

An earlier version of this page let `L` be tied to `R` in conditions 1 and 2. That was **false**. The referee found this exact counterexample.

Take one coordinate `y` and a free massless particle of any helicity, with wavefunction `a(p)`. Let `n` run over the null vectors `(1, unit vector)` and set

`T^{mu nu}(x,y) = k(y) int d^2n n^mu n^nu |phi0(n.x, n)|^2`, `T^{y nu} = 0`, with `phi0(u,n) = int_0^infinity w dw a(wn) e^{iwu}`.

Read it as a quadratic form, defined by polarisation.

- *H2 holds.* Replacing `n` by `lambda n` multiplies `phi0` by `lambda^{-2}`, so the factors are `lambda^2` from the measure, `lambda^2` from `n n` and `lambda^{-4}` from `|phi0|^2`. They cancel, so the result is a 4D tensor. The helicity phase depends only on the direction of `n` and drops out. The tensor is conserved because `n.n = 0`.
- *It lives at parallel momenta only,* so step 2 says nothing about it.
- *Along the wall it sees the energy.* `int du |phi0|^2 = 2 pi int w^2 |a|^2 dw` by Parseval, and integrating that over directions gives a fixed multiple of `<P^0>`. Each piece is spread over a whole plane, which adds a factor `R^2`.
- *In depth, choose* `k = -d^2/dy^2 (1+y^2)^{-1/2}`. Two integrations by parts give `int dy chi(y/L) k(y) = c_chi/L^2` to leading order, with `c_chi = 2 int_0^infinity (-chi'(t)) t^{-2} dt > 0` for a decreasing `chi`.

So the box total is a constant times `(R/L)^2 <P^0>`. With `L = R` and one overall constant, it converges to the exact energy on every packet and is bounded by a constant times `H`, even for helicity two. For `L/R = 1/2, 1, 2` it gives 4, 1 and 1/4 times the energy, so H3 fails in all three senses and the theorem isn't contradicted. `verify.py`, check G, and the referee's check R2 confirm the numbers. In fairness, we don't claim this tensor is a local quantum field, and it may well not be. Locality isn't among our hypotheses.

## Why "integrate across the wall first" isn't a valid lemma

**An exact example (from the referee).** Take a free 5D scalar `Phi` with potential `V(z) = (2z^2-1)/(1+z^2)^2`. Put `u = (pi(1+z^2))^{-1/2}`. Then `u'' = Vu` and `int u^2 dz = 1`, so `u` is a normalisable massless edge mode. Since `u > 0`, `-d_z^2 + V` is non-negative, so the theory is unitary with energy bounded below. `V` vanishes far away, so the bulk is gapless. Add to the usual tensor

`v (d^M d^N - eta^{MN} box)( c(z) :Phi^2: )`, with `c(z) = pi(1+z^2)`.

The addition is local, identically conserved and a 4D tensor at each depth. Between edge states `c :Phi^2:` has matrix element `2 c u^2 = 2`, so the added 00 element is `-2v|q|^2` at every depth, where `q = p'-p`. The integral over `z` therefore diverges for every non-zero `q`. In fairness, an improvement term that grows with depth is artificial, and the usual tensor without it is fine. The next example has constant coefficients.

**A first-order example: the gapless trap.**

Let a massless scalar `phi` live on a flat wall in 5D and source a massless bulk scalar through `g phi^2 Phi` on the wall. To first order in `g`,

`<p'|Phi(0,z)|p>` is proportional to `g e^{-k|z|}/(2k)`, with `k^2 = q^2 = -2 p.p'` and `q = p'-p`.

Compare `T` with `T' = T + v(d^M d^N - eta^{MN} box) Phi`. The extra term is conserved identically, local and covariant. Its 00 part is `(sum of d_i^2 + d_z^2) Phi`, a pure surface term. Near the forward direction `k = |q_perp|`. Integrating over `z` first gives `-|q|^2/q_perp^2`, which isn't integrable over the two components of `q_perp`. With Gaussian cut-offs of size `R` along the wall and `L` in depth, the extra total is, up to a common factor `g v`,

`-1 - int_0^infinity k dk e^{-k^2/2} int dz e^{-z^2/2r^2} e^{-k|z|}/(2k)`, with `r = L/R`,

which behaves as `-log r`. So `T'` gives no definite total energy, while `T` does at this order. For edge states of one non-zero helicity, `Phi` has zero matrix element by step 2 (a scalar has weight 0), so this trap doesn't arise there.

*Limits of this second example.* The coupling `phi^2 Phi` is cubic, so its energy is unbounded below unless more terms are added, and nothing keeps `phi` massless beyond this order. It shows what can go wrong. It isn't a complete unitary theory.
