# A trimer can pass every fixed-sector gap test and still source the wrong field

This stress test for D274 asks which measurement could distinguish two reciprocal scalar models after dressing. The single-clock and exchange failures leave a stronger question. Would *every* internal clock, the whole dimer sector and the trimer's binding energy suffice?

**Kill test.** Reject the example if the trimer loses binding or stability, the exterior flux disagrees with the energy derivative, or the two models can be distinguished by a dimer measurement or a transition within a fixed trimer at weak ambient field. The comparison holds at each fixed setting of the pair interaction.

**FALSE in the model below.** Those data do not suffice. A common shift of all trimer levels is invisible to their differences. Even the undressed matter laws can agree on a neighbourhood of zero local field. This is an engineered static counterexample, with no claim of novelty.

## Fix the exterior independently

Give a rigid spherical shell of radius $R$ uniform scalar value $h$. The field at infinity is $u$, and its energy density is $\kappa|\nabla\phi|^2/2$, with $\kappa>0$. Fix $R,\kappa$ and the units of $u$ in both models. Minimising gives
$$
 \phi(r)=u+(h-u)R/r,\qquad
 E_{\rm ext}=\tfrac12 k(h-u)^2,\qquad
 Q_{\rm flux}=-4\pi\kappa r^2\partial_r\phi=k(h-u),
 \quad k=4\pi\kappa R .
$$
The formulas follow by radial integration. This is the standard [sphere calculation, §2.5, example 1](https://www.damtp.cam.ac.uk/user/hsr1000/electromagnetism_lectures.pdf). The matter on the shell is free to choose $h$. For any matter energy $V(h)$, stationarity gives $-V'(h)=Q_{\rm flux}=-dE_{\min}/du$. This also fixes the sign of the passive response. One cannot recalibrate the exterior for a trimer.

## Two stable matter laws

Use one occupied shell per isolated cluster of $n=1,2,3$ constituents. Separated fragments define the threshold at infinite separation. This models rest energies in fixed sectors and supplies no microscopic fusion dynamics. No stability against arbitrary mode-changing breakup is inferred for excited levels at small g. If needed restrict to $4\epsilon<g\le m/10$. Then even the largest excitation costs $2n\epsilon$, less than either relevant separation energy for its sector. Set
$$
 E_n=n[m+\epsilon(1-\cos(p-\theta))]-g {n\choose 2},
 \quad p=0,\pm 2\pi/3,\quad
 0<\epsilon<m/40,\quad 0\le g\le m/10 .
$$
Here $p$ labels three travelling modes on a ring and $\theta$ is a twist. At $\theta=0$ the two moving modes have equal energy and opposite currents $-\partial_\theta E_n=n\epsilon\sin p$. With matching mode labels the dimer and trimer separation energies are $g$ and $2g$ for the channels $2\to1+1$ and $3\to2+1$. In particular the ground states bind for $g>0$.

Choose a common $\lambda>0$, define $a_n=\lambda E_n/k$, $d_n=\eta\lambda g\,\mathbf1_{n=3}/k$, and let $\chi(x)$ be smooth, equal to one on $[2.5,3.3]$ and zero outside $(2.3,3.5)$. Compare $\eta=0$ with a sufficiently small nonzero $\eta$. The local matter energy is
$$
 V_n(h)=E_n+\tfrac A2
 \left[h-a_n-d_n\chi\!\left(\frac{kh}{\lambda m}\right)\right]^2-\tfrac k2 h^2,
 \qquad A>k.
$$
These are fixed constitutive laws for the entire range of $g$. The reference law deliberately implements universal response. The competitor tests uniqueness. Both laws agree exactly for all $n$ near $h=0$, including every bare weak-field derivative. For $n\le2$ they agree at every $h$.

**Stability.** At $\eta=0$, $V_n''=A-k>0$. The change in this curvature is uniformly $O(|\eta|)$ since it has compact support and the parameters range over bounded sets. Thus each matter law remains strictly convex and coercive, even before adding the field energy. For positive matter energies one can take $A>2k$ and $\lambda^2\max E_n<k$. Completing the square at $\eta=0$ gives minimum $E_n-A\lambda^2 E_n^2/[2k(A-k)]>0$, which persists at small $|\eta|$. A positive scalar kinetic term preserves linear stability in each fixed sector.

## What the field sees

The trimer has $2.7\le E_3/m\le3.15$. Its minimum therefore lies on the plateau for small $|\eta|,|u|$. Strict convexity makes the stationary point unique. Direct minimisation gives
$$
 h_* = a_n+d_n+ku/A,\qquad
 E_{\min,n}(u)=E_n-(\lambda E_n+kd_n)u
     +\tfrac k2(1-k/A)u^2 .
$$
The two laws give exactly the same isolated dressed energies at zero ambient field, for every $g,p,\theta$. At weak $u$ they agree on every transition within fixed $n,g$, on the twist currents and on the ambient susceptibility. Current reversal leaves the monopole unchanged. The independently normalised flux at $u=0$ gives
$$
 Q_1=\lambda E_1,\qquad Q_2=\lambda E_2,\qquad
 Q_3=\lambda E_3+\eta\lambda g .
$$
For the ground states, $Q_2-2Q_1=-\lambda g$ but
$$
 Q_3-Q_2-Q_1=(-2+\eta)\lambda g .
$$
The extra charge vanishes as binding disappears. Both signs of the error are possible with positive total charges. The same freedom affects bulk composition. In the limit of negligible mutual dressing, $N$ well separated trimers add $N\eta\lambda g$ to the reference monopole. No exact addition rule is assumed at finite density.

The explicit occupation switch is optional. Set $d_n=\eta\lambda g/k$ for **every** occupied shell. The monomer and dimer have $E_n/m\le2.1$, so both minima stay outside the support of $\chi$ at small $u$. All the weak-field conclusions survive. This variant sacrifices agreement at arbitrary imposed local field for the lower sectors. It uses one common nonlinear field law and still assumes a chosen constitutive dependence on $E_n$.

## Scope and a discriminator

The distinction between pair and triple sensitivity has a physical precedent. [Braaten, Kang and Platter, Eq. (1b)](https://publications.lib.chalmers.se/records/fulltext/local_139634.pdf) use an independent three-body parameter for zero-range bosons. Their trimer energy scales as its square, consistent with the factor of two in the derivative. That relation does not imply either shell law here.

The construction uses smooth constitutive functions and a fixed shell size. It does not match the local field of a dressed trimer, the work of changing $g$ at nonzero $u$, or forces between separated trimers and a probe. A dissociation measurement in a varied ambient field crosses the missing sector boundary. Specifically $\partial_u(E_{\min,2}+E_{\min,1}-E_{\min,3})|_0=(-2+\eta)\lambda g$. This is equivalent to measuring the missing charge difference.

**What remains open.** Which independent microscopic constraint ties the relative energy origins of the bound and separated sectors as the ambient field changes? The model leaves open a theory fixing that coupling before any sector is selected. It rules out inferring it solely from the matched data above.
