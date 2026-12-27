# An entropy bound without a Schmidt rank assumption

D50 · 27 December 2026 · AI-assisted extension. No specialist review.

Keep the finite two-party Bell experiment in [the main proof](PROOF.md), but allow any finite-dimensional state. Let $S$ be its **entanglement of formation** in bits, equal to the entropy of entanglement on pure states. Let $I$ be the mutual information between settings. Dimensions and numbers of outcomes can grow without a bound in terms of $S$.

For any even integer $t\ge 2$ put $a=I+1/(e\ln 2)$ and $h=\log(e(a+1))$. Then

$$
 E\le h+\frac{1+2(a+1+h)/t+(t+2)S}{t+3}
      +1+3\log(4/3)+3\log(e(S+1)).                         \tag{B}
$$

In particular along any sequence with $S\to\infty$, achieving $E=S-o(S)$ forces $I/S\to\infty$. With $I\le C S$, choose a fixed even $t>2C$ to bound $\limsup E/S$ by $1-(1-2C/t)/(t+3)$. If $S-E=O(\log S)$ the necessary mutual information is $\Omega(S^2/\log S)$ by taking $t$ of order $S/\log S$ with a sufficiently small constant when $I<S^2$.

## 1. A fractional moment on states of bounded rank

First suppose $\mu\le 2^u\nu_X\nu_Y$ as in [the shared-information proof](SHARED.md). Write $A=2t+4$, $B=1+2u/t$ and $r=(1+2/A)/3$. Take any nonnegative score $F$ of local mean at most one. For a maximally entangled state of any integer dimension $j$, the shared version of (9) in the main proof gives $\mathbb E[sF^{1/A}]\le2^{B/A}$. The only dimension input is the frame identity with $n=\log j$. The product local model gives $\mathbb E[F/s^2]\le j$ on the positive-overlap support. Hölder now gives

$$
 \mathbb E F^r\le(\mathbb E[s F^{1/A}])^{2/3}
                      (\mathbb E[F/s^2])^{1/3}
                  \le 2^{2B/(3A)}j^{1/3}.
$$

When refining POVMs use the same score on each refinement. Any local strategy for the refined score coarsens to a local strategy for the original one.

Here is the extension suggested by [the second review](REVIEW-2.md). For fixed effects $M,N$ let $T=\sum_{xyab}\mu(x,y)F(x,y,a,b)^r M_{a|x}\otimes N_{b|y}\ge0$. If a pure state has decreasing Schmidt amplitudes $c_1,\ldots,c_d$ and $c_{d+1}=0$, then $\psi=\sum_{j=1}^d\sqrt j(c_j-c_{j+1})\Phi_j$, where $\Phi_j$ uses the first $j$ Schmidt vectors. Compressing the local effects to these subspaces leaves valid measurements. By the triangle inequality,

$$
 \|T^{1/2}\psi\|\le 2^{B/(3A)}\sum_{j=1}^d c_j
 [j^{2/3}-(j-1)^{2/3}]\le 2^{B/(3A)}\sqrt{(4/3)d^{1/3}}.
$$

Indeed the squared increments sum to at most the integral of $(2x^{-1/3}/3)^2$ from zero to $d$, by Cauchy–Schwarz on each interval. Thus the moment bound extends to rank $d$ with factor $4/3$. Compare [Junge and Palazuelos, §5, Lemma 5.6 and the application following it](https://arxiv.org/pdf/1007.3043) on the use of maximally entangled components for positive scores.

## 2. Charging the Schmidt entropy

Take a pure state and group its positive squared Schmidt amplitudes $\lambda_i$ by $J=\lfloor-\log\lambda_i\rfloor$, sampling index $i$ with probability $\lambda_i$. Write $\psi=\sum_j\sqrt{p_j}\psi_j$ with orthogonal unit vectors on the nonempty classes of weights $p_j$. Each has rank $d_j\le2^{j+1}$, so $\sum p_j\log d_j\le S+1$ and $H(J)\le\log(e(S+1))$.

Use the optimal score of §2 of the main proof for this state, made strictly positive by replacing it by $(F+\epsilon)/(1+\epsilon)$ with $\epsilon>0$. Denote the regularised score by $F'$ and write $m_j=\langle\psi_j|T'|\psi_j\rangle>0$ for its fractional moments. Compare the pure state to the mixture with weights

$$
 q_j=\frac{p_j}{m_j Z},\qquad Z=\sum_j p_j/m_j.
$$

The joint setting and answer laws $P,Q$ from these states satisfy
$$
 D(P\Vert Q)\le -\sum_j p_j\log q_j
               =H(J)+\sum_j p_j\log m_j+\log Z
$$
by quantum relative entropy data processing through the setting draw and measurements. This step accounts for coherence across the classes. We have not treated the pure state as a classical mixture. Since $\mathbb E_Q(F')^r=1/Z$, the classical variational inequality gives

$$
 r\,\mathbb E_P\log F'\le D(P\Vert Q)+\log\mathbb E_Q(F')^r
 \le H(J)+\sum_j p_j\log m_j.
$$

The normalisation cancels even with arbitrarily small Schmidt coefficients. Take $\epsilon$ down to zero on the finite target support. Using §1 and $1/r\le3$ gives

$$
 E\le \frac{B+(t+2)(S+1)}{t+3}
       +3\log(4/3)+3\log(e(S+1)).
$$

**Constant convention.** The rank extension costs $\log(4/3)$ in the log moment and hence at most $3\log(4/3)$ in evidence.

## 3. General settings and mixed states

Apply the last display conditionally on the setting classes of [SHARED.md](SHARED.md). Their entropy is at most $h$, and the average of $u$ is at most $a+1+h$. Mixing the local competitors as there costs at most $h$. Use $(t+2)/(t+3)\le1$. Finally for any pure-state decomposition of a mixed input, joint convexity bounds its strength by the average of the component strengths at this same setting law. Concavity of $\log(e(S+1))$ permits the bound at the mean entropy. Take the infimum over decompositions. This proves (B).

## What remains open

Can the logarithmic correction from the coherent Schmidt classes be removed? This argument also leaves open whether the bound can be stated in terms of a smaller entanglement measure on mixed inputs.
