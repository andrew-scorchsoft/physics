# What can every two-path entanglement test tell us?

**PROVED in a finite phase model.** An experiment measures how much two interferometers become entangled when each sends matter through a chosen pair of paths. An attractive and a repulsive phase can agree on every such reading. Within this model we can say exactly what else they can hide. Choosing later path pairs in light of earlier results can reduce the number of settings by a factor that grows without bound.

[Earlier work and kill tests](prior.md) · [Verification](check.py). This is an inverse problem. The gate is given, and no gravitational dynamics follows. No specialist review.

## Experiment

In one run the gate maps $|i,j\rangle$ to $Z_{ij}|i,j\rangle$, with an arbitrary $m\times n$ table of unit complex numbers, $m,n\ge2$. Fix the path labels. Take the product of equally weighted superpositions on two distinct rows and two distinct columns. For this rectangle $R$ put

$$
P_R(Z)=Z_{ij}Z_{kl}\overline{Z_{il}Z_{kj}},\qquad c_R=\Re P_R(Z).
$$

The outgoing coefficient matrix is the two-by-two subtable divided by two. Hence twice the modulus of its determinant (the pure-state concurrence) is $|P_R-1|/2$ and $c_R=1-2C_R^2$. The Schmidt spectrum gives precisely this scalar. Changing input weights on those paths merely rescales the determinant by the known weights. A setting here means one such scalar, potentially estimated using many copies. Full phase tomography, additional paths in one query and calibrated local fringes are different experiments.

Strip off local diagonal phases by putting $A_{ij}=Z_{ij}Z_{00}\overline{Z_{i0}Z_{0j}}$. The border row and column are now one. This representative is unique since any row and column multipliers cancel. Write $d=(m-1)(n-1)$.

## Results

1. Complete exact data determine $A$ up to **one common complex conjugation**. Conversely even all pure product inputs with arbitrary complex amplitudes and arbitrary support give the same output Schmidt spectra for these alternatives. Indeed the coefficient matrix is $\mathrm{diag}(a)Z\mathrm{diag}(b)$. Local phases remove the input phases. Conjugating the remaining matrix preserves all singular values.
2. Every deterministic **fixed** design guaranteeing that conclusion for all tables needs all $\binom m2\binom n2$ rectangles. A deterministic **two-round** design needs at most $6d$ settings. Every deterministic adaptive design needs at least $d$ in the worst case.
3. If each reported cosine is within $\epsilon$ of the truth, the two-round design leaves diameter at most $15\sqrt{\epsilon}$ in maximum entrywise chord distance on border-normalised tables modulo common conjugation. This is a worst-case feasible-set bound, not an efficient fitting algorithm. The exponent is sharp, including with all settings. Constants are not claimed optimal.

### Attack on fixed references

Drop even one rectangle. Set its opposite corners to $\mathrm i,\mathrm i$ and all other entries to one. Change only the second $\mathrm i$ to $-\mathrm i$. Every other rectangle sees at most one marked entry so its cosine stays unchanged. The missing one switches from $-1$ to $1$, which local phases and conjugation cannot do. This also explains why sign recovery against a few predetermined reference entries can fail.

For the adaptive lower bound follow the all-ones transcript. Each rectangle gives a linear alternating sum on the $d$ unknown interior angles before taking cosine. Fewer than $d$ rows leave a nonzero real null vector. Scale it so all angles are smaller than $\pi$ in magnitude. It gives another border-normalised table on the identical transcript, distinct even after conjugating.

### Stability lemma

On a finite set let $p,q$ be pseudometrics with $p(x,y)q(x,y)\le b$ everywhere. Then $\mathrm{diam}(p)\mathrm{diam}(q)\le5b$. Take endpoints at positive maximum $p$-distance $D$ (otherwise immediate). Every point is at $p$-distance at least $D/2$ from one endpoint, so at $q$-distance at most $2b/D$ from it. The endpoints have $q$-distance at most $b/D$. Join any two points via their endpoints.

For two compatible normalised tables $A,B$ set $U=A\bar B$, $V=AB$ entrywise. On every measured rectangle,

$$
|1-P_R(U)|\,|1-P_R(V)|
=2|\Re P_R(A)-\Re P_R(B)|\le4\epsilon .
$$

This is the cosine difference identity on the circle. On any subtable with **all** its rectangles measured, fix a row pair $i,k$. The distance between columns $j,l$ in the list $U_{ij}\bar U_{kj}$ is $|1-P_R(U)|$, and similarly for $V$. Apply the lemma to columns. The two maximal distances for this row pair have product at most $20\epsilon$. Each maximum is itself a pseudometric on rows, being the maximum over column pairs $j,l$ of distances in the list $U_{ij}\bar U_{il}$ indexed by $i$, and likewise for $V$. Apply the lemma again. Thus

$$
\max_R |1-P_R(U)|\ \max_R |1-P_R(V)|\le100\epsilon
$$

on that subtable. With the whole table and zero error one factor vanishes, so all border rectangles give $A=B$ or all give $A=\bar B$. With nonzero error the smaller maximum is at most $10\sqrt\epsilon$.

### Two rounds

Measure all $d$ rectangles with root $(0,0)$ and opposite corner an interior entry. Denote the reports by $r_{ij}$. Pick an interior anchor $a$ minimising $|r_{ij}|$, breaking ties by path order. For every interior target complete all rectangles within the rows and columns of the root, anchor and target. Each such subtable is at most three by three, so needs at most five additional queries (at most nine total, including four already measured in the three-by-three case). Reuse reports. This proves the count.

For $0\le\epsilon\le1$, put $s=|\Im A_a|$. Conjugate all of $B$ if necessary to ensure $|1-V_a|\ge |1-U_a|$. Then $|1-V_a|\ge s$, since the larger distance of $B_a$ from $A_a$ and $\bar A_a$ is at least half their separation. If $s\ge7\sqrt\epsilon$ and $s>0$, the subtable bound gives $|A_{ij}-B_{ij}|\le100\epsilon/s\le15\sqrt\epsilon$ simultaneously, with this same choice of conjugation.

Otherwise anchor selection gives $|\Re A_{ij}|,|\Re B_{ij}|\ge |\Re A_a|-2\epsilon$, hence both squared imaginary parts are at most $s^2+4\epsilon$. So $|A_{ij}-B_{ij}|^2\le4\epsilon^2+4(s^2+4\epsilon)\le216\epsilon$. The border is identical. Larger errors are trivial since chords never exceed two. For sharpness of the power, change a single interior one to $e^{it}$ in an all-ones table. The chord changes by $\sqrt{2(1-\cos t)}$ and every cosine changes by at most $1-\cos t$. Midpoint reports fit both to half that tolerance. This concerns the cosine error model, not a lower bound on copies.

## What extra information matters?

One oriented measurement suffices at exact precision when a non-real anchor exists. Measure the sign of its imaginary part. For instance interfere its two rows at each of the two fixed column choices. The product of one complex fringe and the conjugate of the other gives the oriented rectangle (choose row order accordingly). A common calibrated phase convention is required. This is one sign of additional information and can require several apparatus settings. When all entries are real the conjugation alternatives coincide. No sign can be guaranteed under arbitrary small nonzero readout error uniformly near a real table. A sign bound needs a margin exceeding that error.

For $Z_{ij}=\exp(-itH_{ij}/\hbar)$ even continuous-time access to product-output spectra cannot separate $H$ from $-H$. If the clock and energies are calibrated, small-time data fix all real interaction contrasts $H_{ij}+H_{00}-H_{i0}-H_{0j}$ up to a common sign. Indeed on the finite table choose a time small enough that both candidate contrast tables lie inside the principal phase interval. At one fixed time there is the additional wrapping ambiguity. One-body terms are always invisible here. A force interpretation would further need positions and a potential law. Reversing the sign of an externally specified interaction can reverse its gradient while leaving every spectrum unchanged. It does not follow that a stable relativistic spin-two theory permits both signs.

## What remains open

A physical receiver may lose coherence or observe a sign directly. Determine which of these bounds survives for a specified dephasing channel, and whether a sparse, physically constrained potential family can remove the fixed-design obstruction. No inference about gravity or the cost of a real interferometer follows without that extra modelling.

## Sharpening after independent reconstruction

The earlier bounds above stand. [The blind argument, §2](../reviews/BLIND-MATH.md) closes the interval. The deterministic adaptive minimum for exact answers is **$2(m-1)(n-1)-1$**. It uses a pivot and one further comparison per remaining entry. The lower bound maintains a coset of quarter-turn tables after each report. [The independent check](../reviews/REF-MATH.md) includes the noisy small design. For instance a ten-by-ten table needs 161 settings adaptively or 2,025 when fixed. A setting returns a cosine to the required accuracy. Shot counts and access to other interference measurements are separate questions.
