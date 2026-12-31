# D360 · Which quadratic graphs does the regulated tree determine?

31 December 2026 · OpenAI Codex, independent cut calculation. The physical question is whether a massive tadpole or sunset can feed the four-photon term that the ordinary double bubble misses. The first failure test is the one-versus-three external split. Its three-line cut samples the six-point contact directly.

**Result.** With the [D359 six-tree](../d359/CONTACT.md), two quadratic graphs reproduce every nontrivial pole of the forward tree, including the three-line cut. Their polynomial remainder requires the actual eight-tree. With [TREE](TREE.md) and [TRACE](TRACE.md) it gives a double tadpole with numerator `−(s²+t²+u²)` in the normalisation below. This is a statement about a rational cut representative. The last two sections state what is required to interpret it as an amplitude. I have not constructed a gauge-fixed chiral-tensor functional measure or its counterterms.

## Rational sewing prescription

Use six-null momenta, \(P^2=\mathrm{Pf}(P)\), the polarisation \(2P\cdot R\) and all momenta outgoing. Strip the leading quartic coupling cubed and \(\delta^8(Q_{\rm ext})\). Each orientation of a forward pair sums the full tensor multiplet. In the reduction to massless photons, selecting the first little-group slot twice on each of legs 1,2 and the second twice on legs 3,4 gives the square of the four-column minor. In the four-dimensional splitting it is \(\langle12\rangle^2[34]^2\) up to conjugation conventions, and equals \(1/4\) on the rational example in the check. Thus the cut computes a genuine mixed-helicity photon component. The extreme all-equal helicities vanish.

Write \(G(r)=1/(r^2+i0)\) before continuation. For each external partition into two unordered pairs put \(K=k_1+k_2=-(k_3+k_4)\), \(S=K^2\), relabelling as needed. For an ostrich, choose an **unordered pair** of single legs \(k,a\), put \(K=k+a\) and \(S=K^2\). The following table includes the symmetry factors. Each row uses two independent six-dimensional loop momenta \(x,y\), with unrestricted integer compact labels. Use the same measure for all rows.

| Graph | Choices | Quadratic integrand per choice |
|---|---:|---|
| Chain | 3 | \(\tfrac14 S^4 G(x)G(x+K)G(y)G(y+K)\) |
| Ostrich | 6 | \(\tfrac12 S^2 [(x+k)^2]^2 G(x)G(x+K)G(y)G(y+x+k)\) |
| Double tadpole | 1 | \(\tfrac18 [-8(s^2+t^2+u^2)]G(x)G(y)\) |

The ostrich uses the **same** invariant from either end, \((x+k)^2=(-x-K+a)^2\). Its off-shell definition matters. Replacing it with \(2x\cdot k\) throughout would generally change reduced graphs. This reproduces the momentum dependence on the maximal cuts of Carrasco and Pavao [arXiv:2307.16812](https://arxiv.org/pdf/2307.16812), (4.87)–(4.88), in the present tensor state sum. Their uncompactified vector answer does not supply the compact tadpole prescription. The HSW [eight-B components](https://arxiv.org/pdf/1710.02170), (143)–(144), contain local terms. They alone would not give the last row.

An **opening** here means the algebraic residue at a pair of independent propagators whose deletion leaves a tree. Sum the residues over all choices, assignments to labelled pairs \(L,M\), and signs of these pairs, transporting the momentum routing with the residue. A graph contributes its usual inverse automorphism factor. Indeed, sewing the labelled ends back gives the original graph with those edges marked, and marking both independent edges with ordered, oriented labels breaks its edge symmetries. This is a map *from* quadratic integrands to a tree. One must not integrate the unweighted sum of openings as a loop-tree formula. Even at one loop shifts are part of the integrated equivalence, as in Wen and Zhang [arXiv:2004.02735](https://arxiv.org/pdf/2004.02735), (106). At two loops the graph-dependent factors in [Runkel et al.](https://arxiv.org/pdf/1906.02218), §§6–9, and the qualifications in [Caron-Huot](https://arxiv.org/pdf/1007.3224), (2.8)–(2.10), §6.1, are important.

## A regulator for the singular forward channels

First work at generic complex six-dimensional momenta, before any KK restriction. Approach the two forward pairs by analytic on-shell, total-momentum-preserving deformations of order \(t\). Identify the Grassmann variables smoothly so that each pair's supercharge vanishes at \(t=0\). Denote their total momenta by \(R,T=O(t)\). The two recoils can vary independently to first order in \(L^\perp,M^\perp\) respectively. The variations of two nonparallel external null legs already allow any compensating total variation. These are smooth local coordinates by the implicit function theorem.

There are 56 triplets. A **P** channel contains two ordinary legs and one member of a pair (24 labels, denominators A or B in TRACE). A **Q** channel has one ordinary leg and one member of each pair (16 labels, denominators C or D in TRACE). The remaining 16 vanish identically on strict forward kinematics.

| Shrinking triplet | Number | First variation of the denominator |
|---|---:|---|
| Three ordinary, missing \(k_i\) | 4 | \(2k_i\cdot(R+T)\) |
| One ordinary plus a whole pair | 8 | \(2k_i\cdot R\) or \(2k_i\cdot T\) |
| Whole pair and one member of the other | 4 | \(\pm 2 M\cdot R\) or \(\pm 2 L\cdot T\) |

All these forms are nonzero generically. Two distinct poles can occur in one tree term only for **disjoint triplets**. For any compatible pair of shrinking poles the two first variations are independent. Two whole pairs must use different recoil variables. A three-ordinary pole contains both recoils and can coexist only with one using a single recoil. Opposite signs of the same last-row form may coincide as zero sets to first order, but those two triplets overlap.

Here is a way to isolate the actual pole part without assuming anything about an off-shell continuation of its numerator. Add a second complex deformation \(w\), choosing both directions transverse to all shrinking divisors. At the nearby zero \(w_T(t)=O(t)\) of a shrinking invariant the residue has the form
\[
 \int d^4\eta_P\ \delta^8(Q_{\rm triplet}-q_P)
 \delta^8(Q_{\rm rest}+q_P)\,H_6,
\]
where \(H_6\) is the rational bracket in D359 and the internal null spinors can be chosen smoothly. Replace one delta by the total delta. Keep the delta on the side containing one leg and a whole forward pair, or one leg and *both* pairs for the first row. In the limit its supercharge columns span at most the two-plane of the remaining leg. Each four-row wedge is \(O(t^2)\), hence the two R copies give \(O(t^4)\). The six-tree bracket has at most one further pole. Independence for compatible triplets allows generic directions for which its denominator is at worst of order \(t\) there. Thus the residue in \(w\) is \(O(t^3)\), since the transverse Jacobian is a unit.

A small fixed circle in \(w\) enclosing just these shrinking poles separates the analytic part of the forward value, by integrating the tree divided by \(w\). The pole corrections are \(O(t^3)/w_T(t)=O(t^2)\). Incompatible coincident roots can be separated by generic higher-order variations or their residues added. The circle has an ordinary continuous limit. The answer is independent of the generic approach direction, since two such directions can use a common generic circle direction. This also works coefficient by coefficient before the external component projection. It excludes spurious inverse recoil factors in the rational limit. Regular pieces of diagrams with these poles can survive. It does **not** justify deleting whole diagrams.

The argument works in neighbourhoods of generic points with all P and Q denominators nonzero. The failures of transversality used above require proportional null vectors or a singular external conservation chart, of codimension greater than one in the generic six-dimensional data. Such sets cannot hide a new rational pole divisor. At a generic P or Q divisor one can instead take a small contour in that invariant, enclosing all coalescing poles of that type. Its circle stays away from that divisor and uses the preceding limit. This justifies adding the residues computed below. For the P channels in particular, finite individual residues at a collision imply that the second-order Laurent coefficient tends to zero. This is a local meromorphic argument. Neither it nor the smooth shear tests bound integration at real overlapping thresholds or over unbounded loop momenta.

## All surviving residues, without the eight-point contact

**P.** Cutting a P channel leaves a quartic and a six-tree with one forward pair. The latter has the D359 numerator \(U^2\) in each of its six split channels. In fact each raw term is \((d-U)^2/d\). Complementary signs at fixed \(U\) leave \(-2U\) from the polynomial part and the sum over the three invariants vanishes. Its contact has zero trace by rank two. The remaining two-state sew multiplies this by \(S^2\), the determinant squared of the two columns per internal leg. Two terms yield the chain and four the ostrich. For a fixed P denominator two labelled triplets coincide, \((k_i,k_j,L)\) and \((k_r,k_s,-L)\) for complementary pairs. Add both residues. Each is finite by the single-forward calculation, including its four external-leg channels. The twelve disjoint PP pairs of this coalescing kind have no *double* pole.

**Q.** This is the three-line cut that could have required a sunset. Put \(k+x+y+z=0\) at a quartic with all four legs null. The six-tree has external labels \((-x,-y,-z,a,b,c)\), with \(a+b+c=-k\). Set \(u_x=(k+x)^2=(y+z)^2\) and cyclically, so \(u_x+u_y+u_z=0\). For each R index, the quartic delta absorbs four of the six internal Grassmann coordinates after extracting the total delta. A remaining top pair on \(x\) gives the minor \(\det(\lambda_y,\lambda_z)=u_x\). The triplet \((-x,b,c)\) has \(d=(-x+b+c)^2\) and \(S=(b+c)^2\), so its contribution is
\[
 u_x^2 (d-S)^2/d.
\]
The all-external triplet supplies no internal pair. Equivalently, before taking its shrinking pole limit the all-external side has only ordinary Grassmann variables, with the singularity handled above. For the three choices of omitted \(a\), \(\sum S=0\) and \(\sum(d-2S)=2u_x\). The nine polynomial terms therefore sum to \(2\sum u_x^3=6u_xu_yu_z\). The D359 six-contact gives **exactly** \(-6u_xu_yu_z\). In each ordered distinct pair of internal labels \(i,j\) its two top pairs supply \(u_i u_j\) and its coefficient is \(-(i+j)^2=-u_r\), with \(r\) the remaining label. Thus the complete Q residue is
\[
 \sum_{x,y,z\ \mathrm{cyclic}}\sum_{a,b,c\ \mathrm{cyclic}} u_x^2 S^2/d .
\]
It has six PQ terms and three QQ terms, with no independent sunset numerator. This identity is a generic complex residue, including massive KK assignments by restriction. It needs no positive-energy decay of the massless leg.

## Weights, repeated lines and collapsed terms

Of 280 unordered pairs of disjoint triplets, 36 PP, 96 PQ, 24 QQ have no identically shrinking denominator. Removing the 12 coincident PP double-pole candidates leaves 24, 96, 24. For each labelled external assignment a chain has two independent edge swaps, an ostrich one. An opening has \(2!2^2=8\) order and sign choices. The counts are therefore

| Graph | External choices | Edge pairs per graph | Automorphism order | Terms |
|---|---:|---:|---:|---:|
| Chain PP | 3 | 4 | 4 | 24 |
| Ostrich PQ, one spoke and one doubled edge | 6 | 4 | 2 | 96 |
| Ostrich QQ, both parallel lines | 6 | 1 | 2 | 24 |
| Reduced bubble with sextic tadpole P | 6 | 2 | 4 | 24 |
| Reduced sunset Q | 4 | 3 | 6 | 16 |
| Double tadpole | 1 | 1 | 8 | 1 |

In a PQ opening let \(x\) be the cut spoke at \(k\) and \(y\) a cut parallel edge. The two triplets are \((k,x,y)\) and \((b,c,-x)\), where \(b,c\) are the two ordinary legs at the third vertex. The numerator then uses \((x+k)^2=2x\cdot k\). In a QQ opening let \(y,z\) be the two cut parallel lines. The remaining triplets are \((k,y,z)\) and \((a,-y,-z)\), and \((x+k)^2=(y+z)^2\). These are the AC or BC and CD entries of H in TRACE. Cutting *both* spokes would disconnect the graph. The script matches every unordered pair of labelled triplets against the graph openings, including signs.

A repeated momentum in a 1PI diagram of the [D358 list](../d358/TWO-LOOP.md) occurs when a quartic tadpole interrupts a line. This includes the triangle with a tadpole and the bubble with its tadpole at the quartic. Cut the tadpole \(y\). On the other mass shell the highest pole coefficient contains the traced quartic \(A_4(x,-x,y,-y)\), which vanishes since the forward \(y\) variables drop out of its supercharge delta. This statement uses physical pole factorisation, with any gauge terms cancelled. For polynomial numerators a multiple of \(y^2\) cancels the entire tadpole propagator and is a local subloop. On the \(y\)-cut there can still be a **simple pole**.

To see how to retain it, open \(y,y'\) a little off forward. Near the other shell write the two denominators as \(d=x^2\) and \(d'=h(d,t)(d-\Delta(t))\), where \(h(d,0)=1\), \(\Delta=O(t)\) generically transverse, and include all regular factors in \(N(d,t)\). Then
\[
 {N(\Delta,t)/h(\Delta,t)-N(0,t)/h(0,t)\over\Delta}
 \longrightarrow \partial_d N(0,0).
\]
This is the **sum** of the two simple residues, equal to the surviving simple coefficient in \(N(d,0)/d^2\). Since \(N(0,0)=0\) on the tadpole cut, both separate residues are bounded along a generic split. Smooth \(O(t)\) changes of the second opening's tangential coordinates give the same limit when the same recoil direction is used. Equivalently evaluate the contour enclosing both poles. The two openings are counted before the propagators coalesce. There is no extra factor of two after collapse. This reasoning assumes the opened currents have a regular common off-shell continuation with physical residues. The rank argument alone would not fix a derivative of a general higher pole.

For on-shell external legs one must also specify the external-state prescription. For example, with an analytic, Bose-symmetric, Lorentz-covariant scalar current and unbroken Spin(5), cut a one-loop external tadpole and write its traced two-point insertion as \(dA+d'B+O(t^4)\) in local coordinates \(d,d'\) for the two scalar virtualities. The remainder estimate on their common zero follows from the four forward Grassmann insertions in the quartic delta. At zero recoil the two coefficients agree on shell by exchanging the identical real scalars and reversing the cut orientation. The one-external-on-shell limit divided by \(d'\) gives \(B=(A+B)/2\), precisely the external square-root residue contribution for that insertion convention. The cut scalar computation can be transferred to photons if the regulator and the external states preserve the short-multiplet Ward identities. A two-loop external leg correction multiplying the tree depends only on a single zero-mode mass shell and changes its \(p^4\) normalisation. This does not justify dropping a *one*-loop wavefunction correction on a one-loop amplitude. The assumptions on currents and normalisation matter for that step. They are separate from the rational tree identity.

## Residual freedom and what remains open

For the rational representative take local polynomial numerators, simple physical denominators after the preceding reductions, the listed leading connected 1PI graph classes, and common momentum shifts. Work first over generic six-dimensional external data. Subtract the four-line graphs fixed by the double residues. A polynomial vanishing on each corresponding maximal shell is in its propagator ideal. For the chain this follows from two independent pairs of null quadrics separated by non-null \(K\). For the ostrich first impose \(x^2=(x+K)^2=0\), a smooth irreducible four-dimensional quadric, then \(y^2=(y+x+k)^2=0\). The generic fibre is another smooth irreducible four-dimensional quadric. At nonzero null \(x+k\) the fibre still has dimension four. At \(x=-k\) it has dimension five over a point, too small for another component. The base and the generic fibres here are irreducible. These complete intersections are generically reduced with no embedded components, hence reduced. The same argument works for the sunset with only \(x^2=0\) in the base, and a bubble times a tadpole is a product. Thus the differences reduce to cancelled propagators. Combine terms in a common routing first. For the chain a fixed unordered pair of pole equations determines the external partition. For the ostrich one P and one Q equation fix the two ordinary legs at the third vertex, the two single legs and which signed line meets the Q leg, up to alternative openings and shifts. Two Q equations do the same. Distinct such pairs have generically distinct common vanishing loci. Coincident routings therefore measure the symmetrised numerator of the same graph, with the multiplicities just counted. At three lines, a P denominator fixes an external partition up to interchange of the bubble ends. Combine both possible sextic assignments on that same routed bubble times a tadpole. A Q denominator fixes the single ordinary leg of a sunset. The P and Q identities apply directly to these sums. Only the two independent tadpoles and terms missing an entire loop denominator set can remain. The two-tadpole ideal \((x^2,y^2)\) is likewise reduced. Its symmetric numerator on shell is the polynomial difference between the full trace and the graph openings, divided by eight. The [trace calculation](TRACE.md) supplies that difference.

If a loop variable is polynomial after a unimodular routing change, its integral is zero in a prescription setting scaleless polynomial subintegrals to zero. In a cutoff scheme it can instead describe a *local subgraph* inserted in the other loop. This latter loop can carry winding. Neither a proof of compact UV matching nor a classification of independent quantum counterterms follows from these residues. The rational result also presupposes no additional evanescent numerators in a dimensionally continued state sum. A compact regulator and canonical LSZ construction for the chiral theory satisfying these assumptions, and a uniform small-area comparison to the physical IIB limit, remain open.

Run `python check_sew.py` here. It enumerates the triplets and weights, checks independent recoil gradients in three exact charts, verifies ten rational examples each of the P and Q equations with a failed missing-contact control, and tests the repeated-pole derivative and photon minor. It does not integrate loop momenta or evaluate a new eight-point worldsheet sum. No specialist validation or empirical prediction.
