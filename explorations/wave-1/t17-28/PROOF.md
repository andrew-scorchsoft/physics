# Proof: no edge graviton if the local energy adds up

Status: **PROVED**, under the hypotheses below. AI wrote and checked it. No specialist has reviewed it.

## Setting

Spacetime has coordinates `(x, y)`. The four `x` directions are flat, with metric `eta = diag(-1,1,1,1)`. The `y` directions are anything: one flat direction with a wall at `y = 0`, several directions, a slab, or a fixed warped space. The state space carries a unitary representation `U` of the 4D Poincaré group acting on `x` only. The wall may break every symmetry involving `y`.

**(H1) Edge particle.** There is a normalisable, discrete family of massless one-particle states `|p,h>` with one helicity `h`, normalised by `<p'|p> = 2E (2 pi)^3 delta^3(p'-p)`. Extra labels or copies change nothing.

**(H2) Covariant local tensor.** For each `y`, `T^{mu nu}(x,y)`, with `mu, nu` along the wall, transforms as a 4D tensor field under `U`. Its vacuum value is subtracted. Its matrix elements between smooth wave packets are tempered distributions in `(x,y)`. Terms sitting on the wall, such as `delta(y) t^{mu nu}(x)`, are included and must be covariant too.

**(H3) The local energy adds up.** Use wave packets that are smooth in momentum, with compact support away from zero momentum. Take cut-offs `f(x/R)`, with `f` smooth, of compact support and equal to 1 near 0, and `chi_L(y)`, which tends to 1 (or to the fixed warp weight in `H`) as `L` grows. Then

`H_{R,L} := int d^3x dy f(x/R) chi_L(y) T^00(0,x,y)`

satisfies `<psi'|H_{R,L}|psi> -> <psi'|P^0|psi>`, either jointly in `R, L` or with `L` taken to infinity first. The transverse derivative order `N` in step 3 is assumed bounded uniformly in `L`. This is automatic for tempered dependence on a flat `y` with `chi_L(y) = chi(y/L)`.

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

By H3 the left side tends to `kappa^{-1} e`, where `e = <psi'|P^0|psi>`. Choose finitely many numbers `kappa_i` and `c_i` with `sum c_i kappa_i^{1-d} = 0` for each `d <= 0` that occurs and `sum c_i kappa_i^{-1} = 1`. That is possible because different powers are linearly independent. The same combination of right sides is zero for every `R` and `L`, so `e = 0`. This holds even if the separate `a_d` diverge. Taking `psi' = psi` contradicts `P^0 > 0`. So `|h| <= 1`.

For a charge, `J^0` has weights `+1` or `-1`, so `d <= -1`, while the charge needs `d = 1`. The same argument gives `|h| <= 1/2`. QED.

*Why step 3 is needed.* `K^00 = (E'-E)^2 delta^2(p'_perp)` has degree 0 and gives a finite total independent of the spherical cut-off. That total is `1/(4 pi E)`. It isn't zero, but it isn't the energy. `verify.py`, check D, confirms it.

## What steps 1 and 2 say without H3

For `|h| > 1`, in every state made of non-parallel momenta, the matrix elements of `T^{mu nu}` vanish at every point and every depth. More generally, a covariant local operator of Lorentz type `(A,B)` is blind to helicity `h` in this sense unless `A + B >= 2|h|`. For `h = 2` it needs at least the spin content of a four-index tensor such as Bel-Robinson's.

## When H3 is guaranteed

Suppose `H_R` (with `L` tied to `R`, and time smearing allowed) obeys

1. `|<phi|H_R|phi>| <= C <phi|(1+H)^n|phi>` with `C, n` independent of `R`; and
2. `<phi'|H_R|phi> -> <phi'|H|phi>` for `phi, phi'` in a set dense for the norm `||(1+H)^{n/2} phi||`.

Then H3 holds on all wave packets in H1. Bound 1 polarises to `|<phi'|H_R|phi>| <= C' ||(1+H)^{n/2} phi'|| ||(1+H)^{n/2} phi||`. Approximate both packets by states from the dense set, and the limit passes across. We have not shown that every local theory has a tensor obeying bound 1.

## Why H3 can't just be dropped: a gapless trap

Let a massless scalar `phi` live on a flat wall in 5D and source a massless bulk scalar through `g phi^2 Phi` on the wall. To first order in `g`,

`<p'|Phi(0,z)|p>` is proportional to `g e^{-k|z|}/(2k)`, with `k^2 = q^2 = -2 p.p'` and `q = p'-p`.

Compare `T` with `T' = T + v(d^M d^N - eta^{MN} box) Phi`. The extra term is conserved identically, local and covariant. Its 00 part is `(sum of d_i^2 + d_z^2) Phi`, a pure surface term. Near the forward direction `k = |q_perp|`. Integrating over `z` first gives `-|q|^2/q_perp^2`, which isn't integrable over the two components of `q_perp`. With Gaussian cut-offs of size `R` along the wall and `L` in depth, the extra total is, up to a common factor `g v`,

`-1 - int_0^infinity k dk e^{-k^2/2} int dz e^{-z^2/2r^2} e^{-k|z|}/(2k)`, with `r = L/R`,

which behaves as `-log r`. So `T'` gives no definite total energy, while `T` does at this order. For edge states of one non-zero helicity, `Phi` has zero matrix element by step 2 (a scalar has weight 0), so this trap doesn't arise there.
