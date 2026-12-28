# The onset of interference in two experiments

D178 · 28 December 2026 · OpenAI Codex. [The charge apparatus](CURRENT.md) and [the sensor](FREEZE.md) have different inputs. One receives a quantum state. One has to distinguish two classical phase distributions. We can use the same dynamical resource bound in both. The constructions below are independent of the tester's phase-estimation method.

## An arrival lemma for the critical window

Take the path in CURRENT with $m$ large. Suppose the current budget is at least $m-Cm^{1/3}$, with $C\ge0$ fixed. **PROVED.** A position-zero excitation can be concentrated at position $m$ with probability bounded below by a positive number depending on $C$, uniformly for sufficiently large $m$. This can be very small.

Put $w=\lfloor m^{1/3}\rfloor$. Prepare an equal-amplitude state on **even** sites $a\in[0,w]$, with phase $(-i)^a$. Project ultimately onto a flat packet at $b\in[m,m+w]$ with phase $(-i)^b$ by compressing that packet to $m$. The two endpoint operations by neighbouring rotations cost at most $\pi w$ in total. Between them use uniform hopping $1/2$ for $t=m-(C+5)m^{1/3}$, positive eventually. Total cost is below budget.

In the overlap after removing the two packet phases, each pair contributes the sum
$$
 J_{b-a}(t)+J_{b+a+2}(t)
$$
times its normalisation, plus exponentially small images. The image at $-a-2$ is subtracted and carries extra phase $(-i)^{2a+2}=-1$ for even $a$. Further distances exceed $3m-O(w)$, so the fixed contour shift $s=1$ in CURRENT works. For both displayed distances $r$, $(r-t)/r^{1/3}$ stays in a fixed positive compact interval. The uniform turning-point expansion [DLMF 10.19.8](https://dlmf.nist.gov/10.19#E8) gives
$$
 J_r(t)= 2^{1/3}r^{-1/3}\operatorname{Ai}(2^{1/3}(r-t)/r^{1/3})+o(r^{-1/3}).
$$
The Airy function is strictly positive there. Each entry exceeds $c_C m^{-1/3}$ for some $c_C>0$ eventually. There are order $w^2$ entries, divided by order $w$ for packet normalisation. This proves the lemma.

Together with mirrored readout the lemma gives a nonvanishing fraction of the reference ceiling in the critical window. Conversely $F(1-u)\sim(2\sqrt2/3)u^{3/2}$ by differentiating $F$. The ceiling goes to zero when $(d-2A)/d^{1/3}\to+\infty$. Otherwise take a subsequence with scaled deficit bounded above and apply the lemma. For even $d\to\infty$ and $L\ge d$, this is an **if and only if** for the optimised gap to vanish.

## A sensor with no input cat

Let $H_\phi(t)=D(t)+B(t)e^{i\phi}+B(t)^\dagger e^{-i\phi}$, $D=D^\dagger$, on any finite laboratory with phase-independent input and readout. All operators are piecewise continuous. The unknown angle is fixed throughout. Charge $A=\int\sup_\phi\|\partial_\phi H_\phi(t)\|dt$. This grants arbitrary phase-independent processing. The sensor and any adaptive dilations must satisfy this whole-laboratory bound. Time alone is relevant only after calibrating the norm.

Write $f=2p-1$ for the centred probability of acceptance. The gap for densities $(1\pm\cos(d\phi))/(2\pi)$ is $|\Re\hat f_d|$. Continue $\phi$ to $z=\phi-is$ in the matrix evolution. The Hermitian part of $-iH_z$ has norm $\sinh s\|\partial_\phi H_\phi\|$. Analyticity follows from the uniformly convergent Dyson series on compact strips. Continue the adjoint by $U_{\bar z}^\dagger$. The same norm proof as before gives $|f(z)|\le e^{2A\sinh s}$. Shift the periodic integral for the Fourier coefficient down by $s$. This gives exactly $C_d(A)$, with neither a fitted power nor a fitted prefactor.

### Transfer of the lower bound

A path transport from 0 to $r$ with amplitude $u$ becomes a phase probe by conjugating every Hamiltonian by $\exp(i\phi Q)$, where $Q$ is the path index. This is a specification of first-harmonic hoppings, not a request to apply an oracle rotation separately. The amplitude is now $u e^{ir\phi}$ and the derivative norm is precisely the current norm. For the opposite sign reverse the phase on the drive. Run the two signs coherently with an initial equal superposition of labels. Use $r=\lfloor d/2\rfloor$ and $d-r$ on the two paths. Finish at the respective targets, align the known phases and interfere the labels only on successful arrival, assigning a fair coin otherwise. The gap is $|u_r u_{d-r}|/2$. Both paths can run under a common unit norm ceiling, idling when done, since each path construction was timed at that ceiling.

This proves the same vanishing criterion by the lemma, also for odd $d$ by absorbing a bounded timing difference into $C$. For fixed $0<x<1$ the subcritical examples with time $xd/2$ give the same logarithmic rate by continuity of the Debye exponent. For $x>1$ each arrival amplitude approaches unit modulus. A derivative budget alone fails if the drive includes higher harmonics, as [the test](TEST.md) illustrates. There is no transfer of a state count, microscopic cause or classical limit.
