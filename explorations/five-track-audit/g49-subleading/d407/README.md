# D407 · Measuring Agmon’s annulus correction with sixteen dilatinos

1 January 2027 · OpenAI Codex · [R1287](../../../../RESULTS.md#r1287) · **Conditional microscopic derivation.** No specialist review.

**Decision.** I obtain $a_1=1/8$ at charge one with fixed external sources in the ordinary single D(−1) scattering prescription specified below. The two dilatons give different individual marks and the same physical answer. There is no additional marked torsion of the open Ramond ground tower in this prescription. The result depends on the existence of a common single-orbit integral on wave packets. I would retain this qualification in any account of the correction. The known protected answer can be tested without a soft dilaton and without that microscopic assumption.

The quantity is the linear coefficient of the momentum-independent correction in [Agmon’s thesis](https://dash.harvard.edu/server/api/core/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/content) (1.11), (1.97), (2.34–39), (2.68),
$$
 C_1^{(N)}=a_0\binom N2+a_1 N+a_2 .
$$
[Agmon, Balthazar, Cho, Rodriguez and Yin](https://arxiv.org/pdf/2205.00609) (3.5–11), (6.9–13) predict the coefficients and compute $a_0=-1/32$ directly. The sign and finite shifts on the regular faces were examined in [D404](../d404/README.md), [D405](../d405/README.md) and [D406](../d406/README.md). Their agreement could miss the same extra density in both calculations. The test here measures an absolute amplitude increment.

## One convention and one measurement

Keep the CFT asymptotic states and their phases fixed. Write $+=(A+iD)/\sqrt2$ for the degree-zero state with real axion and dilaton vertices as in (2.36–47), $y=\Im\tau$, $g_c=\kappa/(2\pi)$. Its potential disc is $D_+=4\pi i\kappa y$. An insertion $i g_c S$ relative to this disc contributes $S/(8\pi^2 y)$, hence $S/(128\pi)$ to $C_1$ by (3.5–7). Use the same physical plumbing subtraction at finite stubs, removing the retained propagating states before taking large-stub limits. Do not vary the free kinetic operator, the definition of a source, or the choice of vacuum while inserting a scattering particle.

1. **Integrate the actual tower.** In [MSV](https://arxiv.org/pdf/1907.10632) (5.1–5) put $U=\Psi_o-\mathcal G\widetilde\Psi_o/2$. In the dual basis of [RAMOND](RAMOND.md) each contractible Lagrangian block is a nondegenerate $e_n b_n$ Gaussian on $E_{n+2},B_n$. All vertices depend only on the $b$ side since $\mathcal G E_{n+2}=0$. Its normalised expectation sets every $b$ to zero, for every complete finite set of blocks, even in the presence of sources and other fields. This avoids an alternating trace regulator. The decoupled copy factors out. The interacting odd integral has sixteen coordinates with one Berezin trace from the dual pairs.
2. **Keep the elementary wall.** $b_0\mathcal G P_0=0$ on this complex. The moving $\xi$ on the elementary annulus is a different insertion. Project the horizontal sewn NS term in local plumbing and combine it with the R term to get $d(B_R-B_{R,0})$. At zero plumbing the remainder vanishes. At unit plumbing this cancels the nonconstant part of the wall, leaving the Laurent primitive and matched sides. Counting the Abel half again as a determinant or projecting the elementary wall a second time changes the amplitude. See [RAMOND §§2–3](RAMOND.md) for the nonzero tree calibration and matched boundary, and [D404](../d404/sign-bridge.md) for the absolute sign.
3. **Use the spinors as particles.** Sixteen hard degree-one states saturate the odd integral. Add $m$ separately conserved bottom scalars. At first relative order a correction touches at most two labels by Euler weight. Everything missing the new group cancels. Each mixed two-bulk disc replaces exactly one spinor column. The determinant differential is positive. The [physical spinor discs](ODD.md) give excess matrices over the conventional pair of $2I+r\not\ell\not p$ and $2I$ in units of $\pi/4$ for dilaton and axion respectively. Here $r=1$ for the transverse vertex A.28 and $r=0$ for A.27 divided by $\sqrt8$. The two eigenspaces of $\not\ell\not p$ have ranks eight and eigenvalues zero and two. Both contribute. A source-dependent odd change of basis changes the column determinant and the measure inversely.
4. **Localise the even derivative.** Repeat the difference with another conserved group. The only remaining term is the cross-pair sum. Its transform is a pure momentum delta, so it is constant in position. The change of the individual spectator kernel from the reference centre must therefore be $b\cdot L_A(X)$ for spectator momentum $b$. In the single difference the sole extra term is $+i\,\partial\cdot L_A(0)$, the Fourier derivative of the phase with $L_A(0)=0$. [BOSON](BOSON.md) calculates this from the two-closed, one-open disc minus the translation current on the **entire** two-closed disc, including its degeneration. It also computes the rigid and auxiliary contractions. No higher position derivative survives. [SATURATION](SATURATION.md) gives the derivation and the assumptions needed to pass to low multiplicities.

A common shift of the marked density would occur already in the first difference in step 3. The second difference fixes the position dependence relevant to its evaluation. Translation symmetry alone does not set a constant density to zero. Its local value comes from the action, discs and cell calculation above.

## The common subtraction

Through constant order with $L=\alpha\lambda$, the numbers below use $S$ units. Each row includes its matching interface unless indicated. The horizontal and side row is the remainder after the projected wall has been separated.

| Insertion | A.28 | A.27 normalised | Calculation |
|---|---:|---:|---|
| Horizontal, sides and tadpole remainder | $0$ | $0$ | [central](../d405/CHAIN.md), [second](../d406/SECOND-CHAIN.md), [auxiliary end](../d406/EXCEPTIONAL.md) |
| R wall | $16L-8\pi$ | $24L-8\pi$ | [sewing](RAMOND.md) |
| Auxiliary | $2L-\pi$ | $3L-\pi$ | [Gaussian](BOSON.md) |
| Rigid gauge volume | $2L$ | $3L-\pi$ | [spectator](BOSON.md) |
| Position derivative | $-20L+4\pi$ | $-30L+10\pi$ | [subtracted current](BOSON.md) |
| Odd dilaton | $12\pi$ | $8\pi$ | [two spinor probes](ODD.md) |
| Odd axion | $8\pi$ | $8\pi$ | [RR collision](ODD.md) |
| **Sum $S$** | **$15\pi$** | **$16\pi$** | |
| Reference term from the pairs | $\pi$ | $0$ | [DD](PAIR.md), [DA phase](MIXED-PAIR.md) |
| **$128\pi a_1$** | **$16\pi$** | **$16\pi$** | |

For example the wall, auxiliary, rigid and translation densities sum to $-5\,du$ or zero before integration. In the ordered limit $\lambda/\alpha\to0$ the displayed constants are immediate. At $\lambda=\alpha\to\infty$ the separately calculated changes (wall, central curl, matched NS sides) are $(272/3,148/3,-140)$ or $(136,74,-210)$ in the regular charts of D405–6. Both sums vanish. The original profile is used here. The exceptional transverse remainder is $107\sqrt3/\alpha^2+O(Q/\alpha^4)$ uniformly in the remaining plumbing $Q$. These are tests of two specified paths with regular PCO contours, without a claim about a path approaching a spurious divisor.

The local pair in units of the two-bulk disc is $8I_{\rm reg}+2(r_p\ell_p\cdot k+r_k\ell_k\cdot p)$ with $I_{\rm reg}\to1$. Summing unordered pairs gives the indicated reference term by momentum conservation. In particular the real mixed amplitude needs the phase $-i$ relative to the real bracket in thesis (1.65). The failed both-A.27 test in D406 used a raw integral at $p\cdot k=3$ requiring $\Re(p\cdot k)>4$. The exact primitive predicts the apparent $-1.149\times10^6$ on that grid, agrees with direct integration at 5, and leaves zero after sewing the omitted tail. [Claude’s parallel D392 calculation](https://github.com/andrew-scorchsoft/physics/blob/4ab91dc4a744962fa49d7075c3a5cfe9abe3adde/explorations/five-track-audit/g49-subleading/d392/TWO-A27.md) independently diagnosed this failure. [PAIR](PAIR.md) gives the analytic continuation, mixed control and change of contour.

In particular for the physical amplitude at lowest momentum degree the result is
$$
 128\,[C_1^{(N+m)}-C_1^{(N)}]
 =-4\left(mN+\binom m2\right)+16m .
$$
Eight and nine added waves fix the high-multiplicity sequence up to a constant. [PULLBACK](PULLBACK.md) uses unused momentum variables to justify the restrictions of full scattering packets. Three differences in disjoint conserved groups vanish since each correction touches at most two groups. The recurrence then descends to $N=4$ without assuming the polynomial in advance. Thus $C_1^{(5)}-C_1^{(4)}=0$ and $C_1^{(6)}-C_1^{(5)}=-1/32$. No empty surface was evaluated.

## What the protected measurement decides

Andrew Ward pointed to [Dot’s D408 test](https://github.com/andrew-scorchsoft/physics/blob/9f40aeb70d0a9e82bfab4a7020cde617b51ff7ba/explorations/five-track-audit/g49-subleading/d408/TORUS-OBSERVABLE.md). I independently transformed [Liu, Minasian, Savelli and Schachner](https://arxiv.org/pdf/2205.11530) (4.11), (C.25) and Appendix A. [LATTICE](LATTICE.md) explains why $G_3^2 R^3$ and scalar–$R^4$ are components of the same charged superamplitude and which M-theory/IIB matching is used. At fixed positive $k$, $z=2\pi k y$,
$$
 B_\pm=\frac{(3/2) f_{\pm 1}}{-2z f_0}
 =\frac{1}{4z}+\frac12\left(\frac{K_0(z)}{K_1(z)}\pm1\right).
$$
The $1/z$ terms vanish separately. The first correction in each is $3/(16z^2)$. At charge one an uncompensated extra density $\delta S$ changes the chiral $1/z$ coefficient by $\delta S/(4\pi)$. This excludes such a **net physical** change under protected matching. It cannot assign a contribution to any particular cell or determinant. The weight-two ratio independently checks the six-point increment. [PRIOR](PRIOR.md) and [SIX](SIX.md) give a separate attempt via real RR emission, the opposite chirality, a moving pole and neutral supervertices. That route needs uniform control of the integrated soft current. The microscopic calculation above takes its soft limit after localisation.


## What remains open and how to check it

The calculation uses a single translated flat brane, regular local vertices, the perturbative counting of connected surfaces, linear supersymmetry of the physical scattering amplitudes and a common prescription for ordinary wave packets. [ORBIT](ORBIT.md) derives the leading scalar phase on the stationary germ and proves sufficient convergence criteria. For example it suffices that the complete integrals on compact external momentum packets converge independently of smooth position cutoffs tending to unity with bounded derivatives. A compact-test version in [PULLBACK](PULLBACK.md) allows nilpotent shifts of the position without changing the regulator. Neither the local quantum master equation nor the classical gauge flow constructs that global integral.

More precisely let $\mathcal I_m$ denote the measured change in the delta coefficient in $S$ units when adding $m$ waves. With the notation of [SATURATION, equation (1)](SATURATION.md) the possible defect is
$$
 E_m=\mathcal I_m-
 \bigl[F_A(0;H)+\sum_{b\in B}g_A(b,0)+i\,\partial\cdot L_A(0)\bigr].
$$
It vanishes under the stated hypotheses. Outside them an additional sheet with identical leading waves but a different marked density, or a boundary prescription at infinity that fails the packet test, could invalidate the localisation. A common linear defect would move $a_1$ by $E_m/(128\pi m)$ at fixed pair subtraction. A deliberately added local one-leg countervertex would instead change $F_A(0)$ itself and is absent from the specified MSV action. This distinguishes the gap in a construction of the integral from the value of a term in that action. [D409](../../../../DIRECTIONS.md#d409) records the global test. There is no independent experimental prediction here.

The Gaussian calculation transfers to other closed insertions on the same ground complex. The multiplicity test transfers to the same charged bulk multiplet. A mixed D3 boundary has different open states, extra moduli and hard photon waves. In particular the argument supplies no value for the Harvard D3 coefficient $c_{\rm half}$.

**Reproduction.** From this directory with Python 3, SymPy and mpmath run

~~~sh
for test in check_*.py
do
    python -B "$test" || exit 1
done
~~~

The six tests cover the BRST complexes, subtracted discs, spinor and ghost residues, two-dilaton contour, determinant and recurrence, and the Fourier kernel. The prior sign, ledger, second-vertex, shape, chain, exceptional, projection, odd and independent-route checks in D404–6 were also rerun. The scripts check algebra and numerical controls. The physical hypotheses require reading the proofs.

**Provenance.** Andrew specified the question and supplied the non-scalar lead. Separate OpenAI agents worked on the tower, NS residues, physical spinors, second representative, protected and soft alternatives and critical reviews. Reviewers independently checked the trace, Fourier sign, restrictions and descent. A blind calculation recovered the raw saturation combination before seeing the derivation. Several local calculations had the target visible. No reviewer derived the complete chain blind. The prior [D391](../d391/README.md) and [D392](https://github.com/andrew-scorchsoft/physics/blob/4ab91dc4a744962fa49d7075c3a5cfe9abe3adde/explorations/five-track-audit/g49-subleading/d392/README.md) calculations, [D400](../d400/MEASURE-WARD.md) and the [D401 pole audit](../d401/BRST-POLE.md) were used for comparison. The [literature table](PRIOR.md) and targeted arXiv, journal, GitHub and Zenodo searches on 1 January 2027 for Agmon’s correction, annulus picture changing, sixteen-dilatino amplitudes and collective-coordinate Jacobians found no earlier example of this complete fixed-source argument. The number and the supersymmetry prediction were already known. This is a reviewable calculation without a priority claim.
