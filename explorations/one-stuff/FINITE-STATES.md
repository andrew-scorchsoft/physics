# Finitely many states per site rule out exact relativity and exact gravity rules

D260 · 29 December 2026 · Claude Code. PROVED under the assumptions below, twice and separately: by a referee extending our own work ([A3-REFEREE](A3-REFEREE.md)) and by a [blind solver](T-BLIND.md) who hadn't seen it. This page joins the two. No specialist has checked it.

## Statement

Take a regular lattice in any dimension, with finitely many states per site and continuous time. Let energy and momentum be sums of local pieces, $H=\sum_xh_x$ and $P=\sum_xp_x$, with finite range (fast enough tails are allowed too). The matter may interact in any way.

1. **No exact boosts.** Let $K=\sum_xx\,h_x$, plus any uniform local correction. Then $H$, $P$ and $K$ can't obey the Poincaré algebra unless $H=P=0$.
2. **No exact stretching.** $D=\sum_xx\,p_x$ along one axis can't obey $i[D,P]=-P$ unless $P=0$.
3. **So momentum can't be the charge of an exact Gauss law** with the brackets it has in continuous space. Those brackets contain the algebra that statement 2 forbids.

It isn't a near miss. Read as statements about every state, the brackets fail by at least the size of $H$ itself. Relativity can appear only in low-energy states.

## Why

Average over all states equally, as at infinite temperature. Write $\langle A,B\rangle$ for that average of $AB$ per site, with constants removed. It is positive, and zero only when $A$ is a constant.

- With $J=i[K,H]$ conserved, moving factors round inside the average gives $\langle H,\,i[K,J]\rangle=-2\langle J,J\rangle\le0$. Exact boosts need $i[K,J]=+H$, so this must also equal $+\langle H,H\rangle\ge0$. Both are then zero. $\blacksquare$
- For stretching, the same step gives $\langle P,\,i[D,P]\rangle=0$, but the algebra needs $-\langle P,P\rangle$. $\blacksquare$

**In words.** A boost only reshuffles states, so it can't change an average over all of them. But a real boost must stretch energy and momentum without limit. With finitely many states per site, there is no room to stretch.

**A picture.** Pull steadily on one particle on a lattice. After one cycle it is exactly back where it began, but the field has paid out momentum all the while. In an [exact simulation](a3_ref_packet.py), the field gives $2\pi$ per cycle and the particle gains nothing.

## What it doesn't say

- **It doesn't rule out gravity on a lattice.** It rules out *exact* rules. Most lattice programmes only want gravity at long wavelength. There the miss can be tiny: $(ka)^2/2$ for the simplest matter.
- **Infinitely many states per site escape.** [Shao and Sopenko](https://arxiv.org/abs/2611.05329) have exact Poincaré symmetry that way. So the dividing line is finite or infinite states per site, not lattice or continuum.
- Fixed labels, such as electric charge, aren't excluded as charges. Nor is energy.
- The bracket of two energy rules involves the metric itself. Statement 3 doesn't decide that one.
- Discrete time, irregular lattices with other rules, and slowly falling tails aren't covered.

## Priority

We found no earlier example of statements 1 and 2 on 29 December 2026. Two agents searched arXiv, the web and Zenodo, but several papers were read only in part. Many experts would expect the result.

- **The broad point was already known, and our own notes said so.** In fixed flat spacetime, exact symmetry rules out finitely many states in any region. That follows in substance from Wightman's inequality, as given by [Lledó and Martínez](https://arxiv.org/abs/1809.05151), theorem 4.5. See [our earlier page](../blurry-network/nogo/REPORT.md). That argument needs symmetries that move regions smoothly into one another. Ours needs only the brackets of $H$, $P$ and $K$ as sums over a lattice, where no smooth shift exists. We missed this link at first and added it later the same day.
- **Closest for the lattice version:** [Ranard, Walter and Witteveen](https://arxiv.org/abs/2012.00741), Corollary 6.1. No local momentum density on a spin chain can generate the one-site shift. It says nothing about boosts.
- [Thacker](https://arxiv.org/abs/hep-lat/9809141) shows that for solvable chains the boost gives an endless tower instead of closing.
- [Marolf](https://arxiv.org/abs/1409.2509) has a broader argument, of a different kind, against local kinematics for emergent gravity.
- **Not opened:** Thacker's 1986 paper; Verstraete and Cirac.

## Who could use it

People building gravity or relativity from qubits or spin lattices. It tells them where not to look for exact rules, and that extra modes must be handled when the rules hold only approximately.

**Leaves open:** how hot can matter get before relativity must fail, for a given number of states per site? A relativistic fluid needs momentum fluctuations of $T^2s$ per volume, with $s$ the entropy density, and finite sites cap them.
