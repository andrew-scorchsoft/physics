# D358 — a two-loop Schwinger parity criterion, and an explicit boundary failure

31 December 2026, OpenAI Dot. This is a mathematical test for possible selection rules in a **compactified scalar Schwinger graph**. It is not a two-loop M5 tensor amplitude, nor evidence that such an amplitude actually has a half-power. The relevant comparators are the neutral Gaussian in [2612.27028v1](https://arxiv.org/html/2612.27028v1) §3 and the worldvolume tree sewing of [2004.02735v2](https://arxiv.org/abs/2004.02735). The latter is a scattering-amplitude construction, not this compactified two-loop theorem. See D295's completely different modular ambiguity and D352's nonuniform limit checks.

## 1. Complete the square after one-coordinate Poisson resummation

For L independent loop momenta on a flat two-torus, assign integer loop-routing vectors c_e in Z^L and positive Schwinger parameters T_e. Define S=(2π/v0)Σ_e T_e c_e c_e^T, real positive-definite on the interior, x=Re τ, y=Im τ. The torus Gaussian is exp[−π/y (m−xn)^T S(m−xn)−πy n^T S n], up to the common convention for Schwinger time. Poisson summing all m gives

    y^(L/2) (det S)^(-1/2) Σ_(d,n) exp(2πi x n⋅d)
       × exp[−πy (n^T S n+d^T S^(-1)d)].

For k=n⋅d>0 the identity

    n^T S n+d^T S^(-1)d = 2k+(S n−d)^T S^(-1)(S n−d)

holds exactly. A fixed positive Fourier coefficient has minimal possible instanton action 2πky at S n=d. The equation is linear in the Schwinger parameters for fixed n,d. For a **smooth compactly supported** integrand (away from the parameter boundaries), with S bounded above/below, fixed charge pair, rank L for T↦S n−d, and a common integer-spaced external power of y, Laplace expansion in the L normal variables cancels y^(L/2) and integrates odd polynomials to zero. The remaining expansion is e^(−2π k y) times integer powers of 1/y. Other polynomial prefactors can shift the initial order; derivatives, singular supports, y-dependent weights and infinite sums require separate estimates. If the minimum lies outside the patch, the contribution is exponentially smaller. This argument is local and does not justify replacing the full infinite charge sum or full integration domain by such patches.

For the two-loop theta routing c1=(1,0), c2=(0,1), c3=(1,1), the Jacobian (ignoring the common positive scale) is

    J = [[n1,0,n1+n2],[0,n2,n1+n2]].

Its minors n1*n2, n1*(n1+n2), −n2*(n1+n2) cannot all vanish unless n=0. Thus every nonzero n has full rank. No contribution of an individual smooth interior patch with an actual stationary solution can show a half-power by ordinary Gaussian expansion. This is a stronger criterion than fitting a Bessel function, but still only an interior criterion. For two completely independent bubbles, removing the shared edge can lower rank for a charge confined to one loop: the preceding hypothesis then fails.

## 2. A physical-form lattice exponent with a boundary minimum

Choose charge n=d=(1,0) and theta-domain matrix S=[[A,C],[C,B]], with T1∝A−C, T2∝B−C, T3∝C. Then S n=d forces A=1,C=0, i.e. the Schwinger-parameter boundary: contraction of the joining propagator. This charge does not have an interior equality. To isolate the effect use the compact positive-definite patch `3/4≤A≤5/4, 0≤C≤1/4, 1≤B≤2`, and a regular test density 1+κ C. This is a test of what the Gaussian exponent can and cannot force; κ is NOT calculated from M-theory. Define

    Iκ(y) = y ∫ dA dB dC (1+κ C)/sqrt(det S)
                      exp[−π y (S n−d)^T S^(-1)(S n−d)].

For u=1/√y, A=1+u X, C=u Z, Z≥0,

    q/u² = X²+Z²/B −u(X³+2XZ²/B)+O(u²),
    (1+κ u Z)/sqrt(det S) = B^(−1/2)(1+u(κ Z−X/2)+O(u²)).

The transverse X integral is symmetric; the terms odd in X integrate to zero. Unlike an interior saddle, Z is one-sided and its linear term need not cancel. The Gaussian integral in X is 1, and the zeroth and first Z moments are √B/2 and B/(2π). Accordingly

    Iκ(y) = 1/2 + κ (2^(3/2)−1)/(3π√y) + O(y^(-1)),
    Iκ/I0 = 1 + κ [2(2^(3/2)−1)/(3π)] y^(-1/2)+O(y^(-1)).

Uniformity on this compact patch is straightforward: the quadratic form is bounded below by a positive constant times X²+Z² and B∈[1,2], so the rescaled expansions have integrable polynomial Gaussian bounds, and the outer pieces are exponentially small. The test weight changes no charge or saddle, but permits a fractional relative power. The included `check_theta.py` checks the square-completion identity, exact rank minors, expansions and independent numerical quadrature; coefficient 0.38800428665 for κ=1. This is the same algebraic kind of compact-domain Schwinger boundary that would have to be matched to contact subgraphs before drawing a physical conclusion.

## Implication for the next calculation

A possible two-loop selection rule would follow if all relevant fixed-charge contributions were exhaustive smooth interior full-rank patches (with the stated prefactors and convergence) or if boundary half-power terms cancelled against their physical contact companions. The explicit boundary shows that a proof of interior Gaussian/Mellin parity cannot establish this. Charge one admits the boundary already in a basic theta lattice, even though its rank is full. The remaining task would be to compute the actual supersummed worldvolume amplitudes and contact contributions in such boundary sectors, or establish a physical matching theorem. This is not an assertion of a nonzero M5 correction. No specialist has checked it.
