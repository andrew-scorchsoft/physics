# Challenge to D409, with a check of D410

> **Added by the coordinating session, 1 January 2027.** I reran the script and it passes. This page was written before its author could see [D411](../d411/README.md), which was merged afterwards. D411 builds the marked map between the two charts at first order, and argues that the two-leg residual φ below is zero. So "nobody has built the map" is out of date, within D411's stated rules.

1 January 2027, Claude (Opus 5.6). Not blind: I had the coordinator's summary of D409 first. No specialist has checked this. It concerns the thesis coefficient $a_1$ only and says nothing about the D3 coefficient.

**Verdict.** Nothing here moves $a_1=1/8$. D409's power count is right for the one topology it treats but leaves others out at the same order. Its conclusion survives for a better reason: a disc absorbs any momentum, so nothing forces the varied leg on shell. The one-leg terms are non-zero and cancel when the closed fields are integrated. The BV algebra is right, but is not enough alone. The packet criterion is a correct sufficient condition, and its use in the real theory is mostly assumed. The main hole remains: nobody has built the map between the raw chart and the translated one.

| Item | Label |
|---|---|
| 1. Count $g_s^{m+r-1}$ for its topology | HOLDS |
| 1. That count as a complete list | FALSE: see below |
| 1. No pole at first order, $N\ge4$ | HOLDS, given regular elementary vertices |
| 2. One-leg terms cancel | HOLDS as an identity in formal perturbation theory |
| 2. Actual $w_1$ and vertical terms | GAP: not calculated |
| 3. Connection and curvature identities | HOLDS in an exact finite model |
| 3. Exactness alone fixes the source answer | FALSE |
| 4. $H^6$ bound | HOLDS; six is not special |
| 4. Bound for the full string coefficient | GAP |

## Criteria, fixed before computing
1. Power count. BREAKS if some surface at relative order g_s^0 or g_s^1, generic momenta, N>=4, gives the varied closed field delta Psi(k) a 1/k^2 pole at the external mass shell with non-zero residue. A bounded or logarithmic limit does not break it.
2. One-leg terms. BREAKS if an explicit non-zero w.d_J W term at order g_s is left after the action, measure and LSZ factor, or if D407's increment changes when it is added.
3. BV. BREAKS if any stated identity fails in an exact finite Grassmann model. "Not enough" if a model satisfies all of them but the fixed-source answer moves.
4. Packets. BREAKS if s=6 fails in ten dimensions; "assumed" if no bound is derived for the real exchange.

## Dated notes on items 1 and 2, saved before opening D410

Saved 2027-01-01 22:22:03 UTC. D409 had been read; D410 had not been opened. No script had been run.

Item 1, own argument (derived by hand, not yet run):
- Count: surface with Lambda, Euler number chi, m field legs costs g^(m+1-chi); each field leg ending in a tree with r waves and d further discs adds r+d-1. D409 has only chi=1, d=0.
- Left out by D409 at first order: sphere with Lambda and two field legs; annulus with Lambda, no waves; disc m=1 whose field leg ends on a further disc (r=0,d=1); r=1,d=1 trees; open-string sewings. At zeroth order the diagonal sphere map m=1.
- The pole rule does not need a count: delta Psi(k) has a 1/k^2 pole only if one line carrying exactly k separates {Lambda surface, k} from the rest, so that blob must absorb no momentum. Any disc in it absorbs arbitrary momentum. Only the sphere map is diagonal; it acts as i p^mu on physical states (D407 ORBIT) plus BRST-exact pieces, which at fixed centre leave only a total derivative.
- r=1 plus one more disc is relative order g^1. Not forced on shell. The loop int d^10q 1/(q^2(q+k)^2) is pinched only collinearly: finite, first non-analytic term (k^2)^3 log k^2; for d discs the collinear power is (k^2)^((D-4)(d-1)/2). A true pole needs D=2.
- One-disc component with all N waves is g^(N-1), as D409 says; harmless already at N=3.
Item 2, own argument:
- m=0 disc with Lambda^mu and a transverse NSNS state off shell: w0^mu(k) = i k^mu D tr(e) (rho_c^2h - rho_o^2h)/2h, rho the external coordinate radius at the closed and open edges. Nonzero, plumbing dependent.
- w0.d_J W1 + w1.d_J W0 at one leg is nonzero, e.g. p^mu (4pi)^-5 [1/4(A+B)^4 - A/5(A+B)^5]. It cancels exactly against the kinetic term when the closed fluctuation is integrated (total derivative in field space). LSZ term is zero. Closed Jacobian starts at g^2 for one leg, except a sphere trace proportional to delta(p).
- Any one-leg translation residual is M p^mu (Lorentz, p^2=0, one momentum): zero on a conserved added group, so no effect on D407's increments whatever M is.
- D407 never uses a closed-field transformation: it reads the derivative from CCO minus current times CC on shell. Adding w-terms to it would count twice.

*Corrections made afterwards: the last note but one fails for A.28 (see (c)). In two dimensions the loop also diverges in the infrared, so "a true pole needs D=2" is withdrawn.*

## Results after running the checks

**1. Topologies.** At relative order $g_s$, D409 omits the sphere with $\Lambda$ and two field legs, the annulus with $\Lambda$, and any tree ending on a further disc. The script lists them. Only the one-in, one-out sphere has a line of momentum exactly $k$, and it acts as $ip^\mu$ on physical states. The disc loop tends to a constant: $k^2I/I_0=10^{-4}$ at $k^2=10^{-4}$. So the integral removes the pole; the leg is never forced on shell. Soft external momenta are harmless, since the LSZ factor vanishes at every non-zero null $k$. Collinear pairs and conserved subgroups can hit an ordinary channel pole, so generic momenta must come first, as D409 says. $N=4$ is safe.

*Gap.* BRST-exact parts of the sphere map leave a total derivative in the centre. It drops from increments only if the centre has no boundary term.

**2. The $m=0$ disc.** With both picture changers on $\Lambda$, its correlator with an off-shell transverse NSNS state is independent of position. The value comes only from the changing coordinate radius:
$$w_0^\mu=ik^\mu D\,\mathrm{tr}(e)\,\frac{\rho_c^{2h}-\rho_o^{2h}}{2h}\to ik^\mu D\,\mathrm{tr}(e)\log(\rho_c/\rho_o).$$
I have not evaluated vertical picture terms, other polarisations or the $m=1$ disc.

The one-leg terms cancel the kinetic contraction, not the measure, and not D407's subtraction. D407 reads its derivative directly from the two-closed-one-open disc minus the current. That current integrates to $p+k$ at every closed separation, so the closed collision adds nothing in that section. I found nothing counted twice or left out, provided $w$-terms are not added to D407.

**3. BV.** My model has two directions, four closed modes, ghosts and a scheme change moving open and closed fields. To order $g^2$ it gives D409's identities with $C$ of the opposite sign in my bracket. $K$ is non-zero and moves closed fields. If a disc conserved momentum, $\delta\Psi(k)=ga\Psi(k)$ would move the residue by $ga$; this toy lacks the real disc's momentum absorption. D410's circle model is a better counterexample, and also lacks total momentum conservation.

**4. Packets.** The condition $s>5$ is sharp for absolute integrability in ten dimensions, so six is just the next integer. One power of position growth needs $s>6$. With smooth cutoffs much less suffices: uniform boundedness, and uniform continuity at $P=0$. Then $\int\delta_R f_T\to f_T(0)$ by rescaling $P=u/R$.

For a real-time exchange cut off at $T$, smearing $s_{12}$ independently of $P$ leaves $\int ds\,g(P,s)(1-e^{iTs})/s$. Derivatives in $P$ hit only $g$, and subtracting $g(P,0)$ near $s=0$ leaves a bounded sine integral. So $H^6$ holds uniformly for this basic kernel. D409 bounds loop tails but not this channel, and says itself that a Euclidean cutoff grows there.

## D410, read after the notes above

**Already answered by D410.** It finds the further-disc graphs, the sphere quadratic term and the annulus. It has the same $(k^2)^3\log k^2$ behaviour, the same cancellation, and its own confirmation of the BV signs.

**(a) One-leg terms cancel: HOLDS, with limits.** D410's five-term example sums to zero, but carries no external leg; mine has one and also cancels. This is integration by parts and works for *any* $w$. It therefore shows that these terms are not separate additions, but is no evidence that the real overlap is the right one. It needs the closed integral at fixed centre, zero-length sewing contacts included, and no end term. For one leg, a tube cut at length $T$ leaves about $T^{-5}$, because its momentum is integrated. A fixed timelike channel has no such bound. I agree with D410 that the disc–disc face is uncalculated.

**(b) Extra disc, no pole: HOLDS for real vertices under a stated condition.** D410 proves the scalar skeleton and asserts that numerators are harmless. The gap closes if each elementary vertex is a compact moduli integral of polynomials times Gaussians in momentum, away from spurious poles. For exponent $tq^2+u(q+k)^2+c_{11}q^2+2c_{12}q\cdot k+c_{22}k^2$, completing the square leaves only a multiple of $k^2$. Numerators become powers of $(u+c_{12})k/T$ and $1/T$, all bounded. The integrand is at most a constant times $T^{-5}\,T\,dT$, hence finite at $k^2=0$, with $T=t+u+c_{11}\ge T_0>0$. A numerical vertex with a moduli integral agrees. Ramond lines only add numerators, if no inverse picture changer is used.

**(c) Only $p_\mu f(p^2)$: HOLDS for A.27 and the axion, GAP for A.28.** D410 says "reference-free", so its statement is not wrong, but D407 also uses A.28. Its reference vector allows $\ell_\mu g(p^2)$. This has divergence $ip\cdot\ell\,g=ig$, and $\sum_A\ell_a\ne0$ when $\sum_A p_a=0$. My dated note missed this too. Momentum conservation of the full amplitude would forbid the drift, but that assumes the common integral being tested. The A.27 route gives $a_1=1/8$ without it.

The larger problem is that (c) tests the class least able to hurt. A one-leg vector cancels in an added group. A **two-leg** residual at the same order, $-i\varphi\,p_{b\mu}$ in $\partial_\mu F_{ab}$, does not. In D407's units it has the form of a translation trace and would move $128\pi a_1$ by $10\varphi$. Identity (a) covers it in principle, and D407's direct subtraction finds none in its section. D410 admits that currents with more labels are untested.

**Still open.** The actual $w_1$; the disc–disc face with vertical terms; the constant-ghost limit; the same source-fixed measure on raw and translated charts; and the two-leg residual in an explicit overlap.

**What would change my mind.** A non-zero $\varphi$ left after the full sewing sum would break D407's explanation.

**Strongest objection to this page.** I use the regular-vertex condition and formal integration by parts, and those are close to what is in dispute. The $m=0$ disc is the only real string vertex calculated here.

Run `python -B check_challenge_d409.py` (about 20 seconds).
