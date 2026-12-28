# Independent calculation for D119

**What would kill the proposed scale?** A local simulator with vanishing full divergence at every positive constant times the fourth root of the pair count would rule out a persistent CHSH gap there. Test the simulator on all axes together first. Conversely, a lower bound has to survive averaging over all spin sectors and all the noise. An operator norm witness confined to rare sectors cannot establish this.

## Model

Use $n$ standard maximally entangled qubit pairs, and absorb known local basis changes of Bob's halves into his POVMs. Alice measures $J_a=\sum_{k=1}^n a\cdot\boldsymbol\sigma_k/2$ and reports $m+Z$, where $Z\sim N(0,\sigma^2)$ is independent. Adding $n/2$ converts this to a noisy number of up spins. Write $\tau=2^{-n}\operatorname{Tr}$. All divergences below use nats.

## PROVED — One local model works for every setting

Decompose Alice's space into spin $j$ irreducibles with multiplicity $d_j$. Put $p_j=(2j+1)d_j/2^n$. The trace of total spin squared gives $\mathbb E j(j+1)=3n/4$, since cross terms have zero trace. For an axis $a$, the exact law can be obtained by drawing $j\sim p_j$, drawing $m$ uniformly from its $2j+1$ values and using on Bob's side the transpose of
$|j,m;a\rangle\langle j,m;a|\otimes I_{d_j}/d_j$
in that block. This follows directly from the maximally entangled trace identity.

The local model shares $j\sim p_j$ and a uniform unit vector $u$. Bob uses the same prescription with the highest weight vector along $u$ in place of the vector along $a$. Alice returns $(j+1)a\cdot u+Z$ for positive $j$, and just $Z$ for $j=0$. Set $r=a\cdot u$. Averaging Bob's state over azimuth at fixed $r$ removes every off-diagonal entry in the $a$ basis before transposition. The weights of the diagonal are the probabilities of
$$
 m+j\mid j,r \sim \operatorname{Bin}(2j,(1+r)/2).
$$
Indeed the highest weight vector is the tensor power of $2j$ identical spinors in the symmetric representation. Since $r$ is uniform on $[-1,1]$, integration gives the exact uniform law of $m$ and
$$
 (1+r)/2\mid j,m \sim \operatorname{Beta}(j+m+1,j-m+1).
$$
Thus both laws can be compared at fixed $j,m$, with identical Bob response there. Only the local law adds a random shift $U=((j+1)r-m)/\sigma$ to Alice's standardised noise for $j>0$. This comparison uses $m$ only in the analysis. The actual shared variable is independent of the settings.

Here is a bound retaining the cancellation from the conditional mean of $U$. Put $s=(j+1)/(2\sigma^2)$. Differentiating the beta density times $1-r^2$ and integrating by parts gives
$$
 \mathbb E[U h(U)]=s\,\mathbb E[(1-r^2)h'(U)].
$$
Hence $\mathbb E U=0$, $\mathbb E U^2\le s$ and $\mathbb E e^{tU}\le e^{st^2/2}$ by taking $h=e^{tU}$ and integrating the logarithmic derivative and repeating for $-U$ when $t<0$. For standard normal density $g$, let $q=\mathbb E g(\cdot-U)$. Convexity gives $D(g\Vert q)\le s/2$, sufficient for $s\ge1/2$. If $s\le1/2$ then $f=q/g\ge e^{-s/2}$ by Jensen, so Taylor's theorem yields
$$
 D(g\Vert q)\le \tfrac12 e^s\mathbb E_g (f-1)^2
 =\tfrac12 e^s(\mathbb E e^{UV}-1)\le
 \tfrac12 e^s((1-s^2)^{-1/2}-1)\le s^2,
$$
where $V$ is an independent copy of $U$. For the penultimate step first integrate over $V$, then use $e^{sU^2/2}=\mathbb E_{G}e^{\sqrt{s}GU}$ with independent standard normal $G$ and the same moment bound again. The last inequality follows by rationalising the difference. Therefore, with $P$ the exact law and $L$ the single local model, data processing gives
$$
 \sup_{a,y} D(P_{a,y}\Vert L_{a,y})
 \le \frac{\mathbb E[(j+1)^2\mathbf{1}_{j>0}]}{4\sigma^4}
 \le \frac{3n/4+(1+\sqrt{1+3n})/2}{4\sigma^4}.
$$
The final step uses concavity of the square root on $1+4j(j+1)$. This holds for arbitrary Bob measurements $y$, continuous outcomes and arbitrary distributions of the settings.

A simpler bound at small noise uses the alternative local output $jr+Z$. Conditional on $j,r$, the variance of $m$ is $j(1-r^2)/2$. Comparing shifted Gaussians before forgetting $r$ bounds KL by $\mathbb E j/(6\sigma^2)\le(\sqrt{1+3n}-1)/(12\sigma^2)$. Choose whichever simulator gives the stronger global bound.

## PROVED — A sharper asymptotic bound at large fixed multiples

One can spend part of Alice's detector variance on the uncertainty of the coherent direction. Fix $0<\rho<1$ and on blocks with $0<s\le\rho$ and $j>0$ use the local output
$$
 (j+1)r+\sigma\sqrt{1-W}\,G,\qquad W=s(1-r^2),
$$
with independent standard normal $G$. For zero spin still use the exact noise. In a fixed nonzero block conditional on $m$, let $g_v$ denote the centred Gaussian density of variance $v$ and interpolate
$$
 q_t(x)=\mathbb E g_{1-t^2W}(x-tU),\qquad 0\le t\le1.
$$
Write $H=g_{1-t^2W}(x-tU)$, with primes on $H$ denoting spatial derivatives. At fixed $j,m$, $W$ is a function of $U$ with derivative $\dot W=-r/\sigma$. By the Gaussian heat equation and the beta integration identity above,
$$
 \partial_t q_t=\mathbb E[-UH'-tWH'']
 =\tfrac12 t^2\mathbb E[W\dot W H'''].
$$
Indeed $\partial_U H'=-tH''-t^2\dot W H'''/2$. Since all variances lie in $[1-\rho,1]$, differentiation under the integral is valid and the third spatial derivatives are bounded by a constant depending only on $\rho$. Thus $\|q_1-g\|_\infty=O_\rho(1/\sigma)$ uniformly in $j,m$ in the selected blocks. Also Jensen gives
$$
 q_1(x)\ge (2\pi)^{-1/2}\exp[-(x^2+\rho)/(2(1-\rho))].
$$
Together with $q_1\le(2\pi(1-\rho))^{-1/2}$ this dominates $|\log(g/q_1)|$ by $C_\rho(1+x^2)$. Uniform convergence on every compact interval and the integrable Gaussian tails give $D(g\Vert q_1)=o_\rho(1)$ uniformly as $\sigma\to\infty$.

Use the simpler $jr+Z$ model on the remaining blocks. For $\sigma=c n^{1/4}$ with fixed $c>0$ this gives
$$
 \limsup_{n\to\infty}\sup_{a,y} D(P_{a,y}\Vert L_{a,y})
 \le \frac{1}{6c^2}\int_{2\rho c^2}^{\infty} x\,8\sqrt{2/\pi}\, x^2 e^{-2x^2}\,dx .
$$
To see the limiting density directly, the probability of magnetisation $m=j$ equals $\sum_{k\ge j}p_k/(2k+1)$ on the allowed lattice. Subtract the corresponding equation for $j+1$ to get
$$
 p_j=\frac{(2j+1)^2}{n/2+j+1}\,2^{-n}\binom n{n/2+j}.
$$
Stirling's formula on compact intervals of $x=j/\sqrt n$ gives $\sqrt n\,p_j\to 8\sqrt{2/\pi}\,x^2e^{-2x^2}$ uniformly there. The bounded second moments give uniform integrability of $j/\sqrt n$. The remaining blocks start at $j+1>2\rho\sigma^2$, yielding the integral above.

Take the infimum over local laws before sending $\rho\uparrow1$. Evaluation gives
$$
 \limsup_{n\to\infty}\inf_L\sup_{a,y}D(P_{a,y}\Vert L_{a,y})
 \le \frac{\sqrt{2/\pi}}{6c^2}(1+8c^4)e^{-8c^4}.
$$
This is a fixed-$c$ asymptotic statement. The finite-$n$ bound above remains useful for growing $c$.

## PROVED — Two axes suffice at small fixed multiples of the same scale

Let $w(v)=\operatorname{sgn}\cos v$, choosing either sign at zeros. Use perpendicular axes $z,x$ and bin the reported count with $w(t\,\cdot+\alpha)$ or $w(t\,\cdot+\beta)$ respectively. Start with the noiseless involutions $A=w(tJ_z+\alpha)$ and $B=w(tJ_x+\beta)$. Bob measures the transposes of the signs of $A+B$ and $A-B$ (choose $+1$ on either kernel). The ideal CHSH score is
$$
 S_0=\tau(|A+B|+|A-B|)
     =2\tau\sqrt{I+|[A,B]|/2}
     \ge 2+\tfrac{\sqrt2-1}2\tau|[A,B]|^2 .
$$
Indeed $(A\pm B)^2=2I\pm\{A,B\}$, and $\{A,B\}^2+|[A,B]|^2=4I$. Use the chord of $\sqrt{1+u}$ on $[0,1]$ followed by $u\ge u^2$.

Average over independent uniform phases on the circle. Parseval's identity for this matrix-valued function gives
$$
 \mathbb E_{\alpha,\beta}\tau|[A,B]|^2
 =\sum_{k,l}|\widehat w_k|^2|\widehat w_l|^2
 \tau|[e^{iktJ_z},e^{iltJ_x}]|^2.
$$
Each summand is nonnegative. The four terms with $|k|=|l|=1$ have Fourier moduli $2/\pi$. For each of these terms the trace factor equals
$$
 2\big[1-(1-2\sin^4(t/2))^n\big].
$$
To verify it, put $U=e^{iktJ_z}$ and $V=e^{iltJ_x}$. The trace factor is $2-2\operatorname{Re}\tau(U^\dagger V^\dagger U V)$. The latter normalised trace is a product of $n$ identical one-qubit traces. Conjugating the Pauli $x$ matrix by a $z$ rotation gives overlap $\cos t$ with the original, so each one-qubit trace is $\cos^2(t/2)+\sin^2(t/2)\cos t$.

Keep Bob's ideal measurements. For a fixed shift $tZ$ the fraction of uniform phases flipping the sign is at most $|tZ|/\pi$. A flip changes a correlator by at most two even with phase-dependent Bob, since his conditional mean lies in $[-1,1]$. For $t>0$ the mean noisy score therefore obeys
$$
 \mathbb E_{\alpha,\beta} S_\sigma \ge
 2+(\sqrt2-1)(8/\pi^2)^2[1-(1-2\sin^4(t/2))^n]
 -\frac{8\sqrt{2/\pi}}{\pi}t\sigma.
$$
Some fixed pair of phases attains at least that score. In the limit one can retain all harmonics. Take $t=2n^{-1/4}$ and $\sigma\le c n^{1/4}$. For each fixed odd pair $k,l$ the same one-qubit calculation gives trace factor
$$
 2[1-(1-2\sin^2(kt/2)\sin^2(lt/2))^n]
 \longrightarrow 2(1-e^{-2k^2l^2})\ge 2(1-e^{-2}).
$$
The even Fourier coefficients vanish, and $\sum_k|\widehat w_k|^2=1$. Fatou's lemma now gives
$$
 \liminf_n\sup_{\alpha,\beta}(S_\sigma-2)\ge
 (\sqrt2-1)(1-e^{-2})-16\sqrt{2/\pi}\,c/\pi .
$$
The right side exceeds $0.033$ at $c=0.08$. This needs neither a spin-sector label at Alice nor postselection. For the uniform four setting pairs a CHSH gap $\delta>0$ forces KL from the full law to any local law to be at least $\delta^2/32$ nats by applying Pinsker to the signed product of the binned answers, whose expectation gap is at least $\delta/4$.

### Even the phases can stay fixed

In fact the asymptotic bound holds for $\alpha=\beta=0$. Under the normalised trace the distribution of $tJ_z$ modulo $2\pi$ tends weakly to uniform, since each fixed nonzero Fourier coefficient $\cos(kt/2)^n$ tends to zero. The same holds for $x$. Thus the probability of a sign flip for a given shift differs from the uniform answer by $o(1)$ uniformly in the shift. Indeed the flip set consists of a bounded number of arcs and endpoints, and weak convergence to uniform gives uniform convergence of arc probabilities by bracketing on an arbitrarily fine fixed grid.

For the ideal commutator replace $w$ by any of its Fejér polynomials $w_M$, which satisfy $|w_M|\le1$ and converge in circle $L^2$. Under the trace the squared error on each axis tends at fixed $M$ to the corresponding circle integral by weak convergence, since the integrand is bounded and discontinuous at only finitely many points. The normalised Hilbert–Schmidt norm of the change in the commutator is bounded by twice the sum of the two error norms by the triangle inequality.

At fixed $M$ expand the squared commutator norm. Cross terms between distinct frequency pairs $(k,l)$ and $(k',l')$ vanish in the limit. Each of their four traces is the $n$th power of a normalised one-qubit trace
$$
 1-\tfrac18 t^2((k-k')^2+(l-l')^2)+O_M(t^3).
$$
This expansion follows by multiplying the four exponentials through second order, using zero trace of each Pauli matrix and of products of distinct Pauli matrices. As $nt^2\to\infty$, only the diagonal terms survive. They obey the preceding odd-frequency bound with total weight $(\sum_k|\widehat w_{M,k}|^2)^2\to1$. Taking $M\to\infty$ recovers the bound with no phase optimisation.

## What remains open

The fourth-root scale separates a fixed nonzero violation at sufficiently small constant multiples from vanishing divergence whenever $\sigma/n^{1/4}\to\infty$. These estimates leave the optimum gap at general fixed multiples undetermined. Can the exponentially small upper envelope at large fixed multiples be attained, or is there a finite multiple above which the limiting divergence vanishes? No independent check of this write-up is included.
