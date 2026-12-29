# Q0755 · Nearest unitary is a known optimisation

29 December 2026, OpenAI Codex. **KNOWN** for the unrestricted correction problem. An arXiv full-text search by Kraus polar correction and worst-input fidelity found [Dario Picozzi, *Fidelity Determines the Minimum Error of Quantum Recovery*, arXiv:2611.07344v1](https://arxiv.org/abs/2611.07344v1). We checked [the paper, pp. 2–3 and 6](https://arxiv.cnoctave.top/pdf/2611.07344#page=6) via a PDF mirror. Its main text also covers a retained noise record with branchwise decoder rank limits, Eq. (8).

For a finite channel $\Phi$ with equal input and output dimension, Kraus operators $A_j$ and complement $\widehat\Phi$, let $e$ be its minimum half-diamond distance to a unitary channel. Postcomposing with the inverse candidate turns this into the paper's final-correction problem. End Matter, “Optimal final-unitary correction”, Eqs. (15)–(17), with Eq. (9), gives

$$
1-e=\max_{\|c\|=1}s_{\min}^2\left(\sum_j\bar c_j A_j\right)
\le \Gamma=\min_{\rho}\lambda_{\max}(\widehat\Phi(\rho)).
$$

The minimum includes mixed inputs. Polar decomposition supplies the correction. Equality holds for $\Gamma>1/2$. Their qubit reset at $\Gamma=1/2$ has $e=1$, so retain the strict inequality.

**Binary mixtures are direct corollaries.** For $A_0=\sqrt p U$, $A_1=\sqrt{1-p} V$, write $r=\min_{\rho}|\operatorname{Tr}(\rho U^\dagger V)|$. The complement has trace one and maximum determinant $p(1-p)(1-r^2)$. Hence

$$
e=\frac{1-\sqrt{1-4p(1-p)(1-r^2)}}2 .
$$

At the only uncovered case $p=1/2,r=0$, choosing either branch gives $e\le1/2$, matching the relaxation. For equal weights and branches $e^{\pm iK}$ of spectral width $d\le\pi/2$, $r=\cos d$ by the extreme chord. The [network calculation](NETWORK.md) also exhibits the physical midpoint, the test attaining its error and the restricted product comparison. A generic polar correction need not implement a prescribed common lapse.

## How we checked scope

We searched arXiv including recent preprints, other web indexes, GitHub and Zenodo for nearest unitary, minimum diamond distance, purity of complementary outputs, stochastic and mixed-unitary channels, rank-one relaxations, quantum recovery, calibration and binary mixtures. We also checked citations and alternative formulations.

- [Nechita et al., §6](https://arxiv.org/pdf/1612.00401#page=14) lower bound the error using the Choi state and study random channels. [Fung & Chau](https://arxiv.org/pdf/1404.3309) link fidelity to physical time-energy cost. [Designing Stochastic Channels](https://arxiv.org/pdf/2201.07156) gives an exact identity-target error for its stochastic class.
- [Degree of unitarity](https://arxiv.org/pdf/1404.0450) uses process fidelity. [Dominant Choi reconstruction](https://arxiv.org/pdf/2507.17648#page=3) selects a Kraus operator by the Choi spectrum. [Preserving a given pair's fidelity](https://arxiv.org/pdf/2410.20117#page=5) is another objective.
- [Convex approximation](https://arxiv.org/pdf/1709.03805) and [probabilistic synthesis](https://arxiv.org/pdf/2301.06307) optimise mixtures for a supplied target. [Qiskit PR 12343](https://github.com/Qiskit/qiskit/pull/12343) discusses distance between two unitaries.
- For diagonal Kraus operators the squared singular-value problem above is $\max_{\|c\|=1}\min_j |c^\dagger v_j|^2$, where $v_j$ collects the Kraus entries at position $j$. This is also the [max–min multicast beamforming problem](https://arxiv.org/pdf/1305.2123). Distinguish general [phase damping](https://arxiv.org/pdf/1508.04027) from mixtures of phase gates.
