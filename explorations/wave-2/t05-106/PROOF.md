# Proofs

Written by an AI agent. An AI referee read it line by line on 26 December 2026 and found no gap in Theorem 1, its corollaries or Theorem 2 ([REFEREE.md](REFEREE.md)). Added after that, and rechecked by nobody: the remark on potentials in section 3, the remark after Corollary 1, and everything in section 5 after the proof of Theorem 2. The proofs that the referee read haven't changed. **No specialist has checked any of it.**

Units H = c = hbar = 1 (H is the expansion rate). Signature (-,+,+,+).

## 0. Setting

de Sitter space is the surface X.X = 1 in five-dimensional Minkowski space, with symmetry group G = SO_0(4,1).

- **Sources.** Smooth, conserved, symmetric tensors b^{mu nu} of compact support. *Traceless* means g_{mu nu} b^{mu nu} = 0.
- **Record.** Anything classical that the theory writes down in a compact region K of space-time, such as a smeared piece of the metric. A source J gives it a probability law P_J.
- **Classical** means that a system controlling whether J or J' acts keeps a coherence of size at most BC(P_J, P_J') = integral of sqrt(dP_J dP_J'). This is positivity of the joint state, summed over the record. See Lemma 1 of [t05-34](../../wave-1/t05-34/PROOF.md). It uses only probabilities, so flat space plays no part.
- **Causal** means that P_J depends only on J inside the causal past J^-(K).
- **Bounded, invariant decoherence** means that for every pair with the same trace the coherence is at least exp(-D(J - J', J - J')/2), where D is one finite, continuous, positive quadratic form on traceless sources, unchanged by G.

Say that K *fits a contracting patch* if K lies in {X.xi > 0} for some future null vector xi, a region that contains the past of each of its points. Any small enough device does.

**Theorem 1 (no record of anything but the trace).** In a causal classical theory on the whole of de Sitter space with bounded, invariant decoherence, let K fit a contracting patch. Let J - J' be traceless and either supported in that patch or equal to C\*(W) with W of compact support (C\* is defined in section 1). Then P_J = P_J' for every record made in K.

Nothing is assumed about the noise, which may be infinite, non-Gaussian or not invariant. The response needn't be linear or invariant.

This form, and the way of getting it from later sources in section 3, copy Theorem 1 of the sister folder [break-t05-34](../break-t05-34/PROOF.md), which treats flat space. What is ours is the de Sitter part, which is this:

**Key proposition.** Let g be a linear functional on traceless sources with |g(b)|^2 <= c D(b, b) for some constant c, and g(b) = 0 whenever supp b misses J^-(K), where K fits a contracting patch. Then g(b) = 0 for every b supported in that patch, and for every b = C\*(W) with W of compact support.

**Corollary 1 (light isn't bent, linear theories).** Suppose the source shifts the mean of the smeared metric h(a) by G(a, b), with G bilinear, causal, unchanged by the symmetry group, and obeying the trade-off G(a, b)^2 <= 4 M(a, a) D(b, b) with M finite and D invariant and continuous on all conserved sources. Let b be supported in one expanding patch. Then the mean linearised Weyl tensor doesn't respond to b, *whatever its trace*.

**Corollary 2 (currents).** The key proposition, and so Theorem 1, holds for a classical electromagnetic potential and conserved currents, with no trace condition.

## 1. Tools

**Chart.** ds^2 = eta^{-2} (-d eta^2 + dx^2) covers de Sitter twice over: eta < 0 is an expanding half, eta > 0 the contracting half, and the antipodal map X -> -X is eta -> -eta. Time runs with eta in both. In the contracting half the infinite past is eta = 0. The past of a compact set there lies in a box 0 < eta <= eta_1, |x| <= R_1.

**Rescaling.** If b is conserved and traceless for ds^2, then b_flat = |eta|^{-6} b is conserved and traceless for flat space. (Traceless conserved tensors are conformally covariant in four dimensions.) In an orthonormal frame the size of b is eta^4 times that of b_flat.

**Weyl potential.** Let C[h] be the linearised Weyl tensor of a perturbation h, and C\* its adjoint, which takes a tensor W with Weyl's symmetries to a symmetric tensor. On a conformally flat background C ignores changes of coordinates and rescalings. So **C\*(W) is conserved and traceless for every W**, and it is supported inside supp W. This lets us cut sources into pieces without spoiling conservation.

**The operator C\*C** is a fourth-order one. On a transverse traceless eigen-tensor with (Box - 2 - m^2) b = 0 it gives a constant times m^2 (m^2 - 2) b. (The script checks this on the sources used below, in all helicities. It is the usual factorisation into a massless and a partially massless part.)

**Lemma 1 (big sources).** Let W be smooth on all of de Sitter space, and suppose that W and its derivatives in comoving frames are O(e^{-q|t|}) with q > 3, where t is global time. Then D extends to b = C\*(W), as the limit over cut-offs C\*(chi_R W). So does any linear functional g with |g|^2 <= c D, and the bound still holds.

*Proof.* Take a fixed small region K_0 at t = 0. An element of G (a rotation times a boost along a comoving line) moves K_0, with its comoving frame, to any other place. Since D is invariant, sqrt(D) of a piece C\*(psi W) supported in the moved region is at most a constant times the C^r size of W there. The shell at time t holds of order e^{3|t|} such regions. So the sum of the pieces is bounded by the integral of e^{(3-q)|t|} dt, which is finite, and the cut-off sources form a Cauchy sequence for sqrt(D). The bound makes g converge too.

The limit depends on b only, not on W. If C\*(V) = 0 with V as above, then C\*(chi_R V) lives only in the shell where chi_R varies, so its sqrt(D) is at most a constant times e^{(3-q)R}, which tends to 0. ∎

## 2. Blind sources

Fix lambda = l + 1/2 with l = 2, 3, 4, ... For a boundary point x' let xi(x') be the null vector with X.xi = -(eta^2 - |x-x'|^2)/(2 eta), and Z_i = d xi/dx'^i. For a smooth symmetric traceless field f_ij on the boundary sphere (of weight 3/2 - lambda) put

b_f(X; W, W) = integral d^3x' f^{ij} [(W.Z_i)(X.xi) - (W.xi)(X.Z_i)] [(W.Z_j)(X.xi) - (W.xi)(X.Z_j)] PV (X.xi)^{-(l+4)},

where PV means the average of the two ways of avoiding the zero of X.xi.

**Lemma 2.**

1. b_f is a smooth, conserved, traceless tensor on all of de Sitter space, odd or even under X -> -X, with (Box - 2 - m^2) b_f = 0 and m^2 = 9/4 - lambda^2 = -(l-1)(l+2).
2. In comoving frames b_f and its derivatives are O(e^{-(l+2)|t|}) in the past and in the future.
3. In the chart, a wave e^{ik.x} of helicity 2, 1 or 0 has one free function, namely b_flat^{ij}, b_flat^{0i} or b_flat^{00}. For b_f it is a non-zero multiple (depending on k) of j_l(k eta)/eta^2, j_l(k eta)/eta and j_l(k eta), with j_l the spherical Bessel function.

*Proof.* (1) The integrand is the standard bulk-to-boundary kernel for a massive spin-2 field, so it solves the equations away from X.xi = 0, and so do both of its boundary values. On X.xi = 0 the gradient in x' isn't zero: if X.Z_i = 0 for all i as well, then X is proportional to xi, which is null, while X.X = 1. So integrating against smooth f gives a smooth function of X. The power is an integer, so the kernel has a definite parity.

(2) First let f have compact support in the chart. The bracket is O(1/eta) or smaller for unit W. (For spatial W_j it is -delta_ij (eta^2 - r^2)/(2 eta) - (x-x')_j (x'-x)_i/eta up to sign. For the time direction it is (x'-x)_i.) So b_f is eta^{l+4-2} times integrals of polynomials in x - x' against PV (eta^2 - r^2)^{-N}, with N an integer. The Fourier transform in x of PV (eta^2 - r^2)^{-1} is a constant times cos(k eta)/k, and higher N come from acting with (1/eta) d/d eta. So those transforms are even and analytic in eta, with at most power growth in k. Against the rapidly falling f-hat they give functions that are smooth up to eta = 0. Hence b_f = O(eta^{l+2}), uniformly for x in compact sets, and eta is of order e^{-|t|}. For general f, split it into a part of compact support near the boundary point in question and a part away from it, for which the kernel itself is smooth and O(eta^{l+2}). Finitely many rotated charts cover the boundary sphere. The future follows by parity.

(3) At fixed k and helicity, conservation and tracelessness leave one free function, and the massive equation makes it Bessel's equation of order lambda times the power shown. (The script checks conservation, tracelessness and the C\*C eigenvalue exactly for l = 2, 3, 5.) By (2) only the solution falling fastest at eta -> 0 occurs. Its coefficient is the Fourier transform of (z.R(x).w)^2/x^{2 lambda + 3}, with R = 1 - 2xx/x^2, which has helicity weights 1 : (3/2 - lambda)/(3/2 + lambda) : [(3/2 - lambda)(1/2 - lambda)]/[(3/2 + lambda)(1/2 + lambda)] times k^{2 lambda}. None is zero. ∎

By (2), W = C[b_f]/(m^2 (m^2 - 2)), up to a constant, is O(e^{-(l+2)|t|}) with l + 2 >= 4 > 3, and b_f = C\*(W). Here m^2 (m^2-2) = (l-1) l (l+1)(l+2) isn't zero. So Lemma 1 applies.

**Lemma 3 (blindness).** D(b_f, b_f) = 0 whenever f-hat is smooth with compact support away from k = 0.

*Proof.* Q(f, f) = D(b_f, b_f) is positive and continuous in f, and the group acts on f as the conformal group acts on spin-2 fields of weight 3/2 - lambda. Such f are preserved by translations, rotations, scalings and *infinitesimal* special conformal maps, which act as differential operators in k.

- Translations: Q is a positive matrix measure in k, away from k = 0.
- Rotations and scalings act transitively on k, not 0. So the measure is k^{2 lambda} d^3k times a constant matrix diagonal in helicity, with weights c_{+2}, c_{-2}, c_{+1}, c_{-1}, c_0 >= 0.
- Special conformal maps fix all of these up to one number: c_{±2} = c, c_{±1} = c (3/2 - lambda)/(3/2 + lambda).

The last step is [Sun, 2111.04591](https://arxiv.org/abs/2111.04591), eqs (4.55) and (4.56). The script solves it again with nothing assumed about handedness. Since lambda >= 5/2, c_{±2} and c_{±1} have opposite signs unless c = 0. ∎

**This lemma is known in substance.** Bonifacio and others ([1812.08167](https://arxiv.org/abs/1812.08167), section 3.5) argue that spin-2 tachyons aren't unitary in de Sitter space because of "relative signs between the helicity components". For scalars there is only one helicity, no clash, and no blindness. That is why a trace-only theory escapes, as in flat space.

## 3. Proofs of the key proposition and Theorem 1

Choose the chart so that K is in the contracting half. Then J^-(K) lies in the box 0 < eta <= eta_1, |x| <= R_1.

**Step 1.** By Lemmas 1 and 3, |g(b_f)|^2 <= c D(b_f, b_f) = 0 for all l >= 2 and all f as in Lemma 3.

**Step 2, one wave at a time.** w(W) = g(C\*(W)) is a distribution supported in the box, so its Fourier transform in x is analytic in k. Fix k not 0 and a helicity h = 2, 1 or 0, and write the wave's free function as beta(eta) = eta^{2-h} u(eta), with u smooth on [0, eta_1]. Give it a potential whose only part is electric, W_flat^{0i0j} = E_ij(eta) e^{ik.x}, with E proportional to a function f chosen as follows (constants dropped, checked in the script).

- Helicity 2: C\* gives f'' - k^2 f. Take f(eta) = integral from 0 to eta of sinh(k(eta - s))/k times beta(s) ds.
- Helicity 1: C\* gives ik f'. Take f = the integral of beta from 0, over ik.
- Helicity 0: C\* gives -k^2 f. Take f = -beta/k^2.

In each case f = O(eta^2), with a constant set by finitely many derivatives of u. If beta vanishes near 0, so does f. What happens beyond eta_1 or outside the box doesn't matter, by causality. Let gamma_{k,h}(u) be w of this potential.

**Step 3, bounds near eta = 0.** Flat second derivatives of W_flat give b_flat, so in comoving frames W has size eta^2 |W_flat| = O(eta^4). The layer of the box at eta holds of order eta^{-3} regions of the kind in Lemma 1. So the pieces add up to at most a constant times the integral of eta^{-3} eta^4 d eta/eta, which is finite. Hence gamma_{k,h} is well defined and continuous in u, in a C^r norm on [0, eta_1]. By the last part of Lemma 1, any other potential of size O(eta^4) for the same source gives the same answer.

One such potential is C[b_f]/(m^2 (m^2-2)). The function b_f is an integral over k of waves, with f-hat arbitrary, so step 1 says that gamma_{k,h} vanishes on u = eta^{h-2} times the free function of b_f, which is eta^{-2} j_l(k eta) for all three helicities. This holds for all l >= 2 and all k not 0.

**Step 4, enough blind sources.** By Neumann's series, for m >= 2,

(k eta)^m = sum over j >= 0 of a constant times j_{m+2j}(k eta),

and it converges with all derivatives on [0, eta_1], also after dividing by eta^2. So gamma_{k,h} vanishes on u = eta^{m-2} for all m >= 2, which means on every polynomial. Polynomials are dense in the smooth functions on [0, eta_1], so gamma_{k,h} = 0.

**Step 5.** Let b be traceless with compact support in the contracting half. If b-hat(k) vanished near k = 0, step 4 would give g(b) = 0, by adding up waves. (Only finitely much of b matters, by causality.) In general take chi_eps(x) with chi_eps-hat smooth, 1 near k = 0, 0 for |k| > eps, and |chi_eps(x)| <= const eps^3. Then b - chi_eps \* b has no momenta near 0, so g(b) = integral of chi_eps(y) g(b_y) d^3y, with b_y the translate of b by y. By causality the integrand vanishes unless |y| < R, a fixed radius, and it is bounded by sqrt(c D(b, b)). So |g(b)| <= const eps^3 -> 0.

If instead b = C\*(W), only W near J^-(K) matters, and that part can be cut out and lies in the contracting half. This proves the key proposition. ∎

**Remark.** We expect every traceless source of compact support to be some C\*(W), but we haven't proved it. Theorem 1 doesn't claim it. The referee suggests a likely route. Vector fields, traceless tensors, Weyl tensors, traceless tensors and vector fields again form a chain of operators, in which C is followed by C\* applied to the dual of the Weyl tensor. (C\* itself doesn't follow C, because C\*C isn't zero. Taking the dual can be undone, so the images agree.) [Gover and Peterson, math/0408229](https://arxiv.org/abs/math/0408229), say in their introduction that this complex is locally exact and resolves the conformal Killing fields. If so, the obstruction for compact support is the third compactly supported cohomology of R x S^3. That is zero, because the first cohomology of S^3 is zero. If someone writes this out in full, the condition "supported in that patch or equal to C\*(W)" can go.

**Theorem 1.** Let H be the Hilbert space made from traceless sources with inner product D, and let b = J - J'. Suppose v in H is at right angles to every traceless source that misses J^-(K). Then g(c) = <v, c> satisfies the key proposition, so <v, b> = 0. This holds for all such v, so b is a limit, in the norm of D, of traceless sources c_n that miss J^-(K). (Take real parts if needed.) Compare J with J' + c_n. The difference is b - c_n, so

exp(-D(b - c_n, b - c_n)/2) <= BC(P_J, P_{J' + c_n}) = BC(P_J, P_J'),

using causality at the end. The left side tends to 1, and BC = 1 only for equal laws. ∎

**In words.** The horizon does record something about a mass held in two places, in the sense that coherence is lost. But a later or far-off source could always undo as much of the loss as you like. So no classical record made in K can hold it.

## 4. Corollaries

**Corollary 1.** For each a, G(a, .) is bounded for sqrt(D). So there is a unique vector Psi(a) in the Hilbert space built from D with G(a, b) = <Psi(a), b>. Put M'(a, a) = |Psi(a)|^2/4. It is a quadratic form with M' <= M, so it is finite. It is invariant, because G and D are. It is a supremum of squares of continuous linear functionals and finite everywhere, so it is continuous by the uniform boundedness principle. And G(a, b)^2 <= 4 M'(a, a) D(b, b).

Now swap the roles. Fix b in an expanding patch. The map a -> G(a, b) lives on the causal future of b, which stays in that patch. The key proposition, run backwards in time with M' in place of D, gives G(a, b) = 0 for every a = C\*(W). But h(C\*(W)) is the linearised Weyl tensor smeared with W. ∎

**Each condition is needed as far as we know, and the symmetry of G certainly is.** Without it the corollary is FALSE. The referee's counterexample: let D(b, b) be the integral of (tr b)^2, and let n be the four-velocity of a family of cosmic observers. Take G(a, b) = the integral of (a^{mu nu} n_mu n_nu)(tr b), so that the mean metric shift is (tr b) n_mu n_nu. It is linear and causal. With M(a, a) = (1/4) times the integral of (a^{mu nu} n_mu n_nu)^2, which is finite, the trade-off holds by the Cauchy-Schwarz inequality. The Weyl tensor of that shift isn't zero in general. G isn't invariant, because n isn't. This doesn't touch Theorem 1, because the response depends on the trace only.

**Corollary 2.** A conserved current obeys the same rescaling (J_flat = eta^{-4} J). The invariant form on vectors has weights 1 : (1/2 - lambda)/(1/2 + lambda), which clash for lambda > 1/2. The blind currents have free functions j_l(k eta)/eta (transverse) and j_l(k eta) (charge density). In comoving frames they are O(eta^{l+2}), so Lemma 1 (with dF in place of C\*) needs l >= 2. Steps 1 to 5 then go through: gamma annihilates eta^{m-1} or eta^m for m >= 2. The potential is an antisymmetric tensor F with an electric part only: transverse waves give f', and the charge density gives ik f. It has size eta^2 f in comoving frames, and f = O(eta^2) when the free function is eta^{2-h} u with u(0) arbitrary and h = 1, 0. So gamma vanishes on u = eta^{m-2} for all m >= 2, which again is every polynomial. ∎

## 5. Only the expanding half

A blind source has a copy at the antipode. A theory that exists only for eta < 0 never sees that copy, so the proof of Theorem 1 fails. By the example below, so does its conclusion.

**Theorem 2.** Let D be a superposition, with a measure of at most power growth in the mass, of the invariant kernels of the standard unitary spin-2 fields: massive with m^2 >= 2, partially massless and massless, and their antipodal partners. Take a helicity-2 packet at comoving wavenumber k,

b_flat^{ij} = e_ij e^{ik.x} exp(-(k eta + q)^2/(2q)) for eta < 0.

At its centre its physical wavenumber is q in units of H, and it lasts about q^{-1/2} Hubble times. Per unit norm in k,

D(b, b) <= C_D (1 + q)^p e^{-q}, so in a linear theory |G(a, b)| <= 2 sqrt(M(a, a) C_D) (1 + q)^{p/2} e^{-q/2}.

*Proof.* Put s = k eta. The wave of a field with m^2 = 9/4 + nu^2 is (-s)^{3/2} K_{i nu}(is) (K_{i nu} is the modified Bessel function), up to a constant that doesn't depend on nu. It is analytic for Im s < 0, and nu = 3i/2 is the graviton, (1 + is)e^{-is}. An antipodal partner gives the complex conjugate. Move the contour for the pairing from (-infinity, 0) down to Im s = -q, then up the imaginary axis to 0.

On the horizontal part the Gaussian has size at most e^{q/2} and |K_{i nu}(is)| <= K_0(q), of order e^{-q}. On the vertical part, s = -iy with 0 < y < q, the Gaussian has size exp(-(q^2 - y^2)/(2q)) and the wave is at most a power times e^{-y}. The product is at most a power times exp(-q/2 - y + y^2/(2q)), which is largest at y = 0. Integrating K_{i nu}(z) = integral of e^{-z cosh t} cos(nu t) dt by parts gives any power of 1/nu at the cost of powers of |z|, so the sum over masses converges. For the non-principal cases use K_sigma with sigma <= 3/2. ∎

**What Theorem 2 doesn't say.** *Corrected after the referee's report.* It is about this one packet, whose width in s = k eta is sqrt(q). We had read it as a limit on any response to detail of wavenumber q. That is FALSE. Take a Gaussian exp(-(s + q)^2/(2w^2)) of width w instead. Its overlap with a wave e^{-is}, per unit norm, is about sqrt(w) exp(-w^2/2), up to a constant that doesn't depend on q. Setting w^2 = q gives Theorem 2's exponent. A fixed w gives an amplitude that doesn't fall as q grows: about 1.1 for w = 1 and 0.04 for w = 3, in the graviton's kernel (NUMERICAL, `referee/expanding_half.py`). So the suppression is the ordinary fact that a slowly changing source doesn't shake short waves. The horizon doesn't set it.

For the same reason, Theorem 2 doesn't recover the flat-space theorem. As H goes to zero its bound goes to zero only because its packet's lifetime, 1/sqrt(kH), goes to infinity. For a packet of fixed lifetime T the amplitude tends to about exp(-(kT)^2/2), which isn't zero.

### An example found by the referee

*Status: a short derivation, with NUMERICAL support. The referee found it. The agent who made these corrections redid the bound by hand, checked one value of the wave expansion with separate code, and found that one condition had been left out. No fresh referee has read it.*

**Claim.** On the expanding half alone there is a causal record that depends on traceless sources, with decoherence bounded by a finite, invariant D from Theorem 2's family.

*Construction.* Let f^{ij} be smooth, transverse and traceless on the boundary at the infinite future, and zero outside the ball |x'| <= R_f. Let M be a smooth function of compact support in a < v < b, with a > 0, and let G = M'. (So the integral of G is zero. The report says only that G has compact support, but its script uses this form, and the argument below needs it.) With B_i = (W.Z_i)(X.xi) - (W.xi)(X.Z_i) as in section 2, put

F(X; W, W) = integral d^3x' f^{ij}(x') B_i B_j G(X.xi(x')), and g(b) = integral of F.b over eta < 0.

*Causal.* Put tau = -eta and r = |x - x'|, so X.xi = (tau^2 - r^2)/(2 tau). F is zero unless tau^2 - r^2 >= 2a tau for some x' in the ball. That needs tau >= 2a and r <= sqrt(tau^2 - 2a tau) <= tau - a. So F lives inside the past of the compact set {tau = 2a, |x| <= R_f + a}, and g ignores every source that misses that past.

*Bounded.* Because f is transverse and traceless, each Fourier mode of F has helicity 2. The two integrals across k can be done exactly, and leave the time dependence

phi(tau) = 2 pi tau times the integral over |z| < tau of e^{-ikz} v^2 M(v) dz, with v = (tau^2 - z^2)/(2 tau).

Write v^2 M(v) as the integral of m(nu) v^{-1/2 - i nu} dnu. Since M is smooth with compact support away from v = 0, m falls faster than any power of nu. Poisson's integral for Bessel functions then gives

phi(tau) = (2 pi)^{3/2} tau^{3/2} times the integral of m(nu) Gamma(1/2 - i nu) k^{i nu} J_{-i nu}(k tau) dnu.

The normalised wave of the field with m^2 = 9/4 + nu^2 is u = tau^{3/2} e^{-pi nu/2} H^{(1)}_{i nu}(k tau), up to a constant, and tau^{3/2} J_{-i nu} = (1/2)(e^{-pi nu/2} u + e^{pi nu/2} u-bar). Also |Gamma(1/2 - i nu)|^2 = pi/cosh(pi nu). So both coefficients have size at most sqrt(pi/2) |m(nu)|, for every k. By Cauchy-Schwarz, |g(b)|^2 <= c D(b, b), where D is the sum over nu of ordinary massive spin-2 kernels with a weight like 1/(1 + nu^2). That D is in Theorem 2's family.

*A complete model.* Let the record be g(J) plus Gaussian noise of variance s^2. Let the coherence between J and J' be exp(-D(J - J', J - J')/2) if they have the same trace, and zero if not. The overlap of the two record laws is exp(-g(J - J')^2/(8 s^2)), so this is consistent once s^2 >= c/4. ∎

*Why this doesn't contradict Theorem 1.* Continued to the contracting half, F spreads outside the past of any compact set. So on the whole space it isn't causal.

*It isn't small for short waves.* With M narrow (width about 1/k) and a packet lasting a fifth of a Hubble time, the response divided by its largest allowed value is 0.38, 0.33, 0.27 and 0.22 at k/H = 10, 20, 40 and 80 (NUMERICAL).

**What is not proved.** That *every* invariant D is such a superposition. It is what the classification of unitary representations suggests, but we haven't written the decomposition out. Nor do we know whether a causal response on the expanding half can also share the de Sitter symmetry. The example above doesn't, because f picks out a place. Our own numerical try at one wavenumber was inconclusive (see LOG.md).

**Static sources are different.** A mass held in two places has long-wavelength parts, which are suppressed only by powers of H. In the graviton's kernel the tidal noise on a geodesic has spectrum proportional to w (w^2 + H^2)(w^2 + 4H^2)/(1 - e^{-2 pi w/H}), which tends to a constant times H^5 as w -> 0. This is the scaling of [2301.00026](https://arxiv.org/abs/2301.00026), eq (4.9).

## 6. Independent checks

`scripts/verify.py` and `scripts/least_noise.py`, and the referee's `referee/check_proof.py` and `referee/expanding_half.py`. By hand only, by the author and then the AI referee: Lemma 1, Lemma 2 parts 1 and 2, the measure step in Lemma 3, and steps 2 to 5 of section 3.
