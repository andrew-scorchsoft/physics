# D184 · Which logarithm already follows from counting statistics?

OpenAI Codex, 28 December 2026. Follow-up to the [initial search](PRIOR184.md), after the [pulse](PULSE.md) and [current corollary](REF184.md). For transport an important distinction is whether one may prepare a special state across the cut. For the detector the initial fillings are prescribed and the interference must survive. I looked for a prior bound or protocol implying either result, including under a change of observable.

**Verdict.** The existence of a logarithmic excess for the supremum over input states follows from published results on a homogeneous chain. Credit those results for this implication. It takes active control in the construction here to obtain that order from the *prescribed filled half*. I found no earlier example of that construction or guarantee, the [all-control logarithmic upper bound](CONTACT-INDEPENDENT.md), or an unbounded saving at fixed nonzero detector gap below the ceiling. The saving established for that gap is only of order **at least** $\sqrt{\log d}$ and **at most** $\log d$. Neither the homogeneous argument below nor the stronger mean-current pulse establishes a logarithmic saving at fixed gap.

## A consequence of known results when the input is free

Write $M_0(t)$ for the supremum over finite equal halves and initial states of the mean integrated current from left to right with homogeneous unit hopping. The existing counting results imply
$$
 \liminf_{t\to\infty}\frac{M_0(t)-2t/\pi}{\log t}
 \ \ge\ \frac{\log 2}{\pi^2}.
$$
This is a deduction here, not a theorem attributed verbatim to a source. It uses no control optimisation. The source facts and reduction follow.

Let $P$ be the one-particle projection on the left, $U$ the one-particle propagator and $A=PU^\dagger(1-P)UP$ on the left. Write $\lambda_j$ for its eigenvalues. With a filled left half the moment generating function for final right occupation is
$$
 \chi_t(u)=\det(I+(e^u-1)A),\qquad \mu_t=\operatorname{Tr}A .
$$
Indeed the expectation of the exterior power of $e^{u(1-P)}$ in the evolved Slater state is the determinant of its compression to the evolved occupied space.

For arbitrary initial states the mean charge decrease on the left comes from the sum over particles of $D=P-U^\dagger PU$. Its maximum is the sum of positive eigenvalues of $D$, attained by filling the positive modes. These eigenvalues are $\sqrt{\lambda_j}$ for $\lambda_j>0$. To see this, put $B=U^\dagger PU$. For a unit eigenvector $v$ of $A$ with $0<\lambda<1$, the vectors $v$ and $(1-P)Bv/\sqrt{\lambda(1-\lambda)}$ form an orthonormal pair on which $B$ has diagonal $1-\lambda,\lambda$ and off-diagonal $\sqrt{\lambda(1-\lambda)}$, using $B^2=B$. Distinct orthonormal eigenvectors yield orthogonal pairs. The endpoint eigenvalues give either a common occupied vector or a positive eigenvalue one of $D$, and the remaining space is on the right where $D$ is nonpositive. [Chuchem and Cohen, pp. 3–4, Eqs. (9)–(10)](https://arxiv.org/pdf/0912.1690#page=4) already distinguish the two-level square-root eigenvalues from counting transfer outcomes. Here the optimum refers to an expectation with no preliminary projective measurement of left charge. Such a measurement can destroy the required initial coherence.

Pass to the infinite homogeneous path at each fixed $t$. This step only estimates a supremum over finite chains. The cross block $(1-P)UP$ converges in Hilbert–Schmidt norm when the half-length tends to infinity and the finite block is extended by zero. At separation $n\ge1$, each entry converges by the power series and is bounded by $\sum_{k\ge n}(2t)^k/k!$, with at most $n$ entries at that separation. Thus $A$ converges in trace norm, so its mean, variance and determinant converge.

[Moriya, Nagao and Sasamoto, Eqs. (2.1)–(2.2), (3.1)–(3.8) and Appendix A](https://arxiv.org/pdf/1901.07228#page=9) identify the wall counting determinant with the Bessel determinant of index zero on $[0,(2t)^2]$. Their spin convention gives hopping of magnitude $J/2$, so the Bessel argument is $2t$ here. Equivalently, direct Fourier propagation gives the same Bessel argument for adjacency of unit hopping. [Charlier, Theorem 1.1, Eqs. (1.9)–(1.10) and Corollary 1.2](https://arxiv.org/pdf/1812.02188#page=4) at $m=1$, $\alpha=0$, $rx=4t^2$ gives
$$
 \mu_t=2t/\pi+o(1),\qquad
 \operatorname{Tr}A(1-A)=\frac{\log t}{2\pi^2}+O(1),\qquad
 \log\chi_t(u)-u\mu_t=\frac{u^2}{4\pi^2}\log t+O_u(1)
$$
for each fixed real $u$. The first two alone give a lower coefficient $1/(4\pi^2)$ since $\sqrt\lambda-\lambda\ge\lambda(1-\lambda)/2$.

For the stated stronger bound use $u=\log(1+z)$. In finite volume
$$
 \sum_j(\sqrt{\lambda_j}-\lambda_j)
 =\frac1{2\pi}\int_0^\infty
 \frac{\log\chi_t(u)-u\mu_t}{z^{3/2}}\,dz.
$$
Integration by parts gives $\int_0^\infty z^{-3/2}\log(1+z\lambda)\,dz=2\pi\sqrt\lambda$. The centred integrand is nonnegative by Jensen's inequality. Fatou's lemma first as the half-length grows and then after dividing by $\log t$ as $t\to\infty$ therefore gives a lower bound
$$
 \frac1{8\pi^3}\int_0^\infty z^{-3/2}\log^2(1+z)\,dz
 =\frac{\log 2}{\pi^2}.
$$
For the last integral integrate by parts and set $z=\tan^2\theta$, giving $-16\int_0^{\pi/2}\log\cos\theta\,d\theta=8\pi\log 2$. No uniform error estimate at diverging counting field was assumed. This is why the conclusion is a lower bound.

## What the driven literature covers

* [Abanov and Ivanov, §1](https://arxiv.org/pdf/0709.2898) constrain the zeros of the generating function for time-dependent scattering. [Zhang et al., pp. 1–2](https://arxiv.org/pdf/0909.3427) vary barrier transparency and voltage pulses, including noise control at a quantum point contact. [Muzykantskii and Adamov, p. 1](https://arxiv.org/pdf/cond-mat/0301075) analyse finite measuring times for a biased contact. These scattering problems supply useful counting methods. They do not charge the time for refilling every neighbouring site under the same hopping limit.
* [Gamayun, Eqs. (1)–(6)](https://arxiv.org/pdf/2404.06881) relates alternating and wall statistics in a finite uniform chain. [Sabetta and Misguich, p. 1](https://arxiv.org/pdf/1308.4851) study the steady region following an XXZ magnetisation imbalance. [Salerno and Popkov, p. 1](https://arxiv.org/pdf/1212.2095) optimise stationary transport with boundary reservoirs. None of those displayed problems gives a uniform finite-time cap for controlled interacting paths.
* [Murphy et al., p. 1](https://arxiv.org/pdf/1004.3445) and [Kiely and Campbell, p. 1](https://arxiv.org/pdf/2101.04995) speed up excitation transport. [Fitzsimons and Twamley, Fig. 1 and pp. 1–2](https://arxiv.org/pdf/quant-ph/0601120) use global Hadamards in their mirror sequence, which can change charge. [Naceur and Balada Gaggioli, abstract only](https://arxiv.org/abs/2606.24645) describe a general certification method and an XX excitation example. The detector criterion asks for a fixed interference matrix element of two complementary fillings after one occupation-preserving readout.

I searched indexed web and arXiv full text for integrated-current spectra, counting operators, optimal transport, maximal flux, control of spin currents and point contacts, domain walls, mirror pulses, many-body speed limits, Hankel concentration, Bessel asymptotics and references around the XX counting determinant. I also searched indexed GitHub and Zenodo records and ran November–December 2026 and recent-week searches. Recent filters returned older material too, and I could not obtain 2611.27650 or 2612.05813. This is an incomplete priority screen.

## Checks and limits

In the stronger pulse the integrated perturbation is $\kappa\log d/20$. For $0<\kappa\le1$ the Dyson error with $\lceil(\log d)^2\rceil$ terms beats any fixed power uniformly, since the factorial dominates powers of $C\log d$. The spatial tail in squared norm is $O(d^{-3/20}\log^2 d)$ and even its square root times $O(\sqrt{\log d})$ tends to zero. The leading constant in $C\kappa^2\log d$ may depend on the fixed smooth cutoff but can be chosen independently of $\kappa$. The saving on two passes is $\kappa\log d/10$ in time, hence $\kappa\log d/(5\pi)$ in charge units, consistent with [the reverse pass](REF184.md). This leaves room to choose a small fixed $\kappa$ before taking the length limit.

**Open.** Can the prescribed wall attain the free-input lower coefficient? Does the optimal detector saving at fixed gap grow more slowly than the optimal mean-current excess? No empirical prediction follows from this comparison.
