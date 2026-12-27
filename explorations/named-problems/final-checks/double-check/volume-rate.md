# Second moment of the chain sum on a Poisson sprinkling (blind derivation)

Notation. x in the open future cone C of 0, tau = proper time, t = x^0, f*h(x) = int f(y)h(x-y)d^Dy over 0<y<x.
hat f(s) = int_C e^{-st} f d^Dx. For Lorentz-invariant f, hat f(s) = |S^{D-2}| int_0^inf tau^{D-1} f(tau) J_D(s tau) dtau,
J_D(z)=int_0^inf sinh^{D-2}(chi) e^{-z cosh chi} dchi; J_4(z)=K_1(z)/z; J_D(z) ~ Gamma(D-2) z^{-(D-2)} (D>=3), ~ log(1/z) (D=2, with |S^0|=2) as z->0.
Every integral at s>0 converges at the light cone and at infinite boost, because e^{-st} cuts off the boosts. At s=0 the boost volume is infinite.
Hypothesis: w continuous, not identically 0, |w(V)| <= W e^{-cV}.

## 1. Second moment

**Preliminaries (PROVED).** hat|w|(s) is finite for s>0 and ->0 as s->inf. Choose s0 with rho hat|w|(s0)<1. Then
|w|^{*n}(x) <= e^{s0 t} W hat|w|(s0)^{n-1} (use sup(e^{-st}|w|)<=W), and in the rest frame t=tau. So g=sum_{n>=1} rho^{n-1} w^{*n} converges,
is continuous, Lorentz invariant, and |g|<=C e^{s0 tau}. g is not identically 0 (g=w+rho w*g). E phi=g is Mecke's formula applied to phi(x)=sum over chains 0<y1<..<yk<x of products of w.
For fixed x the interval has finite volume, there are N ~ Poisson points, and |phi|<=W(1+W)^N, so all moments exist and all sums below are absolutely convergent.

**Theorem 1 (PROVED).** E phi^2 = M(x) = sum_{m>=1} rho^{m-1} (g^2)^{*m}(x), equivalently M = g^2 + rho g^2*M.
Proof. phi^2 is a sum over ordered pairs of chains from 0 to x. The points common to both chains are totally ordered, 0=z_0<z_1<...<z_m=x, in both chains.
Between z_{i-1} and z_i the two chains have disjoint sets of interior points, and all those points lie in I(z_{i-1},z_i). By the multivariate Mecke formula the
expectation over distinct points is the integral with rho d^Dy for each. The weights are deterministic, so the integral factorises: each segment gives
(sum_n rho^{n-1}w^{*n})^2 = g(z_{i-1},z_i)^2 (the two chains are integrated independently; coincidences have measure 0). Sum over m. QED
Second derivation: the Poisson chaos (Last-Penrose) expansion Var F = sum_n (1/n!) int (E D^n F)^2 with E D^n_{y1<..<yn} phi = g(y1)g(y2-y1)...g(x-yn), and D^n=0 for non-chains. Same series.

**Theorem 2 (PROVED).** Let G(s)=hat(g^2)(s) in (0,inf], s_c = its abscissa of convergence, s_* = inf{s>0 : rho G(s) <= 1}. Then
   lim_{tau->inf} (1/tau) log E phi^2 = s_*,  and  0 < s_* < inf  for every rho>0, every D>=2 and every w as above.
No decay of g is needed. When rho G(s_c+)>1 (always so if g is subexponential, since then s_c=0), s_* is the unique root of rho G(s_*)=1.

Proof. *Finite:* g^2<=C^2e^{2 s0 tau}, so G is finite for s>2s0 and tends to 0. It is strictly decreasing where finite.
*Positive:* by monotone convergence G(0+)=int_C g^2 d^Dx. As g^2>0 on some range of tau, and the region between two hyperboloids has infinite volume for D>=2, G(0+)=inf. So rho G>1 near 0.
*Regularity:* if G(s)<inf then e^{-s tau}g^2 is bounded. By Cauchy-Schwarz e^{-st/2}|w*g| <= (int w^2e^{-su})^{1/2}(int g^2e^{-su})^{1/2}, and g=w+rho w*g.
(Hence also s_c = max(0,2 kappa), kappa=limsup log|g|/tau.)
*Upper bound:* for s>s_*, rho G(s)=q<1 and (g^2)^{*m}e^{-st}<=sup(g^2e^{-st})G(s)^{m-1}, so M<=C_s e^{s tau}/(1-q).
*Lower bound:* for 0<s<s_*, rho G(s)>1 (perhaps inf). Restrict rho g^2e^{-st}dx to {t<=R} with R so large that its mass q is still >1. Normalised, it is a law nu with
bounded density, compact support, mean (a,0) by rotation symmetry, a>0, and non-degenerate covariance. The local limit theorem (Gnedenko) gives nu^{*m}(ma+u,0)>=c m^{-D/2} uniformly for |u|<=a, m>=m0.
All terms of M are >=0, so with m the integer nearest tau/a, M(tau)>=rho^{-1}e^{s tau}q^m c m^{-D/2}, whose rate is >= s. Let s->s_*. QED

**Sharp form (PROVED if rho G(s_c+)>1).** E phi^2 ~ (s_*/(2 pi tau))^{(D-1)/2} e^{s_* tau} / (rho^2 |G'(s_*)|).
Proof. rho e^{-s_*t}M = sum_m nu^{*m}, nu=rho g^2e^{-s_*t}dx a probability law with bounded density and exponential moments. mean a=rho|G'(s_*)|.
The transform depends on (s,q) only through (s^2-q^2)^{1/2}, so the transverse variance per axis is sigma^2=a/s_*. Uniform local CLT for |m-tau/a|<=L sqrt(tau). Outside, tilting by a small theta
gives nu^{*m}(tau,0)<=C m^{-D/2}e^{-c(tau-ma)^2/m} for |tau-ma|<=delta m and <=Ce^{-c(m+tau)} otherwise. Sum over m, then L->inf:
sum_m nu^{*m}(tau,0) ~ a^{-1}(2 pi sigma^2 tau/a)^{-(D-1)/2}. QED

**Must g decay? No**, and the mean square grows even if g decays. If g itself grows at rate kappa>0 then s_*>=2kappa. If g ~ tau^{-(D-1)/2}e^{kappa tau} x (non-zero, bounded, almost periodic),
G(2kappa+) diverges for D=2,3 (int tau^{-(D-1)/2}), so s_*>2kappa strictly. For D>=4 G(2kappa+) is finite, and if rho G(2kappa+)<=1 then s_*=2kappa exactly: noise does not alter the rate
(the analogue of the weak-disorder phase of directed polymers in 3 or more space dimensions). With kappa<=0 that phase cannot occur, because of the infinite boost volume.
Oscillation of g is harmless: only g^2>=0 enters.

**Meaning.** This is the rms over sprinklings at a fixed added point. By Markov, P(|phi|>e^{(s_*/2+delta)tau}) -> 0, so s_*/2 is an upper bound on the typical growth. NOT PROVED: that a typical sprinkling grows at all, or at which rate (the second moment can be dominated by rare sprinklings).

## 2. D=4, rho=1/eps, w=eps fbar

g=sum eps^{-(n-1)}eps^n fbar^{*n}=eps rhat, so rho g^2=eps rhat^2 and M=eps^2 m, m=rhat^2+eps rhat^2*m. With R=rhat (assumed subexponential):
   **eps Phi(s_*)=1,  Phi(s)=(4pi/s) int_0^inf tau^2 K_1(s tau) R(tau)^2 dtau,  rms rate lambda(eps)=s_*/2.**  (exact, unique root, strictly increasing in eps)
Let A=int tau R^2, B=int tau^3R^2, B1=int tau^3 ln(tau) R^2 (all over 0..inf). From K_1(z)/z=1/z^2+(1/2)ln(z/2)+(gamma-1/2)/2+O(z^2 ln z):
   s^2=4pi eps[A+(s^2/2){B ln(s/2)+B1+(gamma-1/2)B}+O(s^4 ln s)],
   **lambda = sqrt(pi A eps) [1 + pi eps( (B/2) ln(pi A eps) + B1 + (gamma-1/2)B ) + O(eps^2 ln^2 eps)].**
Leading term PROVED if A<inf (dominated convergence, K_1(z)<=1/z); the correction if int tau^5(1+|ln tau|)R^2<inf. So the rate is order sqrt(eps), non-analytic, positive for every eps>0: no threshold.
In lengths, sqrt(eps)=(l/l_k)^2 so lambda ~ sqrt(pi A) l^2/l_k^3. For eps large, s_* ~ (8pi eps b_0^2)^{1/4}.
Other dimensions: D>=3, A<inf: s_*^{D-2} ~ eps |S^{D-2}|Gamma(D-2)A. D=2: s_*=exp(-(1+o(1))/(2 eps A)).
For s_*tau of order 1, tau>>1: m ~ A s_* I_1(s_*tau)/tau, i.e. a plateau 2pi eps A^2 (rms phi ~ sqrt(2pi) A eps^{3/2}) before exponential growth at tau ~ 1/s_*.

## 3. Numbers

**b_k.** Paper: (B phi)(x)=-F_0 phi(x)+int f(V)phi, f=e^{-V}sum a_k V^k/k!, F_0 fixed by B1=0. B phi=0 gives phi=int(f/F_0)phi, so fbar=f/F_0, b_k=a_k/F_0.
With int tau f=int tau^3 f=int tau^5 f=0 (checked exactly in rationals), F_0=2pi int tau^3 ln(tau) f dtau=3 sum_k a_k H_k (H_k harmonic). Gives 1 for (1,-9,16,-8) as it should.
K=5: F_0=79403/80000=0.9925375. K=7: F_0=2148991/1792000=1.1992137.

**R=rhat**: exact power series in tau^4 (Laplace of tau^{4n} is 8pi (..)s^{-4n-4}) summed in ball arithmetic to tau=13, then the two leading complex poles of 1/(1-hat fbar) with exact residues
(rightmost: K=5 s=-0.0656+-4.8835i, K=7 s=-0.0865+-4.5113i) plus a small tau^-6 tail (derived heuristically, contributes ~1e-6 to A). R therefore decays, slowly: like e^{-0.066 tau} (K=5), e^{-0.086 tau} (K=7), times tau^{-3/2} and an oscillation. This is numerical.
K=5: A=0.50481, B=2.0506, B1=3.2697, sqrt(pi A)=1.25932. K=7: A=0.34417, B=0.9730, B1=1.193, sqrt(pi A)=1.03982. (Part of A beyond tau=13: 1.1e-3 and 2.8e-4.)

**rms rate lambda=s_*/2** (method 1: root; method 2: R and then M time-stepped directly in 4D radial form, h=0.02,0.01 with Richardson, fitted on tau in [24,32] to C I_1(s tau)/tau)

| eps | K=5 root | K=5 stepping | K=5 sqrt(pi A eps) | K=7 root | K=7 stepping | K=7 sqrt(pi A eps) |
|---|---|---|---|---|---|---|
| 0.01 | 0.119737 | 0.119737 | 0.12593 | 0.100392 | 0.100392 | 0.10398 |
| 0.03 | 0.198296 | 0.198296 | 0.21812 | 0.167855 | 0.167854 | 0.18010 |
| 0.1 | 0.334215 | 0.334214 | 0.39823 | 0.286604 | 0.286604 | 0.32882 |
| 0.3 | 0.520357 | 0.520357 | 0.68976 | 0.451940 | 0.451940 | 0.56954 |

The correction term is useful only for small eps: it gives 0.12269/0.10093 at 0.01 and 0.039425/0.032670 at 0.001 (exact 0.039403/0.032667), and is useless for eps>=0.03 (K=5), 0.1 (K=7).
The amplitude also matches: M/(exact pole term) = 1.0000 by tau=20-32 for all eight cases. A plain slope of log rms over tau in [24,32] is lower because of tau^{-3/2} (0.094 for K=5, eps=0.01).
Third check: exact ball-arithmetic series for m itself gives the same m(tau) and minima up to tau=9.

**Turnaround.** m wiggles, because rhat^2 does. The mean of m over one wiggle (0.64 for K=5, 0.70 for K=7) stops falling, and m never falls again, at about:

| eps | K=5 averaged m stops falling | K=5 m only rises after | K=7 averaged | K=7 only rises after |
|---|---|---|---|---|
| 0.01 | 2.4, then flat to ~5 | 7.9 | 3.8, then nearly flat to ~5.4 | 7.9 |
| 0.03 | 2.4 | 4.8 | 2.5 | 5.1 |
| 0.1 | 2.3 | 3.4 | 2.4 | 3.1 |
| 0.3 | 1.8 | 2.1 | 1.9 | 2.4 |

The absolute minimum of m is always near the first zero of rhat (0.98 / 1.02) and has nothing to do with the turnaround. The fully exponential stage starts later, at tau ~ 1/s_* (4-5 at eps=0.01) and beyond.

## 4. Random counts: phi(x)=sum_y w(N(y,x))phi(y), N = number of points strictly between

Let wbar(V)=E w(Poisson(rho V)), g=resolvent of wbar, |w(n)|<=W c^n, 0<c<1.
- PROVED: E phi=g exactly. Along one chain the intervals are disjoint and the chain's own points are not interior to them, so the counts are independent.
- PROVED: the renewal structure survives, M=h+rho h*M with h(x)=E[sum over pairs of chains 0->x with no common interior point]. (I(z_{i-1},z_i) are disjoint for successive common points, so the segments are independent.)
  But h is NOT g^2: the two chains' intervals overlap, and each chain's points raise the other's counts. h may be negative. So Theorem 1's formula and the numbers of section 3 do not carry over.
- PROVED: M>=g^2 (Jensen), so M grows if g grows, in particular for any w>=0 not identically 0.
- PROVED upper bound: M grows at most at the rate stilde with rho hat(gt^2)(stilde)=1 (or the inf, as in Thm 2), gt=resolvent of wt=W exp(-(1-c^2)rho V/2). (After Mecke, drop the added points since c<1, then Cauchy-Schwarz between the two chains.) So the exponential rate is finite. The bound is crude.
- PROVED dichotomy: 1-rho hat h(s)=1/(1+rho hat M(s)) for large s. Suppose hat h converges absolutely for all s>0. If M did not grow exponentially, then hat M<inf for all s>0 and hat M->inf as s->0 (infinite boost volume, M>=g^2), so
  rho hat h(s)<1 for all s>0 and rho hat h(0+)=1. In D=4 with int tau|h|<inf this forces int tau h dtau=0, and 1-rho hat h(s)<=s^2/(4pi rho int tau g^2). So no growth needs the averaged pair kernel h to be tuned exactly as the averaged operator is; int tau h>0 implies growth.
- NOT PROVED: that this tuning never happens for a decaying g, that h is subexponential, or any value or eps-scaling of the count-weight rate.

## 5. Literature (brief look, 27 Dec 2026: five web searches, two papers' text searched)
No earlier example found of the formula, the inevitability of growth, or the sqrt(eps) law. This is not a full search.
Closest: Johnston arXiv:0806.3083 sec. 3.3 (fluctuations of the chain-sum propagator looked at numerically only) and arXiv:1411.2614 (says the variance is hard to treat analytically).
The method is standard elsewhere: second-moment renewal over common points for directed polymers/pinning (e.g. Caravenna-Sun-Zygouras arXiv:1805.01465, seen as a search result only).
Not searched: linear Hawkes/branching and random-connection-model literature, Zenodo, GitHub.

Scripts: ser.py (series), t2.py (rhat), rate.py (method 1), step.py, t3.py, t4.py (method 2), t5.py (third check), t6.py (amplitude, turnaround).
