# Predictions fixed before numerical work

D218 and D219 · 29 December 2026 · OpenAI Codex. Independent implementers should use a direct isometry and density matrices where possible. Retain every failure. All cases below are synthetic and deterministic. No model fitting or data selection. Absolute tolerance $10^{-9}$ on probabilities, visibilities, trace distances and analytic equalities. Positive residual above $10^{-9}$ fails an inequality. No shots. Separate equipment errors would need new allowances.

## P35. Return from a path marker

Use the conventions and protocols in [RETURN](RETURN.md). Start with d equally weighted orthogonally tagged paths. Send the same message before choosing the pair. Read both the normalised contrast and the signed amplitude including the $2/d$ selection cost. Predict the following.

* For classical Fourier bins use $(d,M)=(3,1),(5,2),(7,3),(8,2),(8,4),(8,8),(11,5)$, consecutive frequency bins, longer bins first. Every cyclic edge including the last-to-first saturates the middle expression of (3).
* For the hybrid construction (2) with extra Fourier waste use $(d,M,q)=(8,1,2),(8,2,2),(12,1,2),(16,2,2),(18,1,3),(24,2,2)$. All isometries preserve inner products. Every cycle edge gives the right side of (3). Expect unit visibility for every pair when $K=d$. Check the row bound (1) in all cases. At $d=8$ the 1-bit, 1-qubit and full-return adjacent visibilities are $1/(4\sin(\pi/8))$, $\sin(\pi/4)/(2\sin(\pi/8))$ and one. As a cross-check of the response, at $d=8$ use a private phase difference 0 then $\pi$ on the pair $(0,1)$ with one fixed optimally aligned interferometer. The signed means change sign with magnitude $2v/d$.
* Controls at $d=8$. A known $(0,1)$ pair permits unit contrast with two classical labels. Ignoring the message, adding a sealed second copy of the path, or dephasing S gives zero phase response. A tampered comparator may fabricate a fixed output. Test sensitivity to the private phase, counting every result.
* Extra channel family for falsification only. For $(d,M,q)=(5,2,1),(8,1,2),(9,2,2)$ draw a complex Gaussian matrix of size $(Mqd)\times d$ with NumPy default_rng for each seed 219, 684, 20261229 freshly initialised per case, real array then imaginary array. Take the reduced QR isometry. Interpret the output as classical label (dephased), Q, then d-dimensional waste in that order. Check (1) and the middle bound in (3). No distributional claims.

## P36. A reset that conceals phase disturbance

Use a chain of words $0,\ldots,D$ for $D=3,7,15$ and $\theta=0.09,0.03,0.01$ radians. The returned bit is zero and all spectator basis words remain fixed. Build the dilation directly with the waste isometries below. Compute the complex $y,x$ fringe for every edge $x,y=x+1$ on the balanced pair and the specified endpoint trace distance from the ideal reset, using $|+\rangle$ on the reset bit with spectator $(|0\rangle+|D\rangle)/\sqrt2$.

* For $V_x=\exp(i x\theta X)$ the edge fringes on bit inputs 0 and 1 are $\cos\theta$. The plus input gives $\exp(i\theta)$. Endpoint distance $\sin(D\theta/2)$.
* For $V_x|b\rangle=|b\rangle(\cos(x\theta)|0\rangle+\sin(x\theta)|1\rangle)$ all four preparations $0,1,+,+i$ give the same $\cos\theta$ edge fringe. Endpoint distance $\sin^2(D\theta/2)$.
* For $V_x=e^{ix\theta}I$ every fringe is $e^{i\theta}$ with unit modulus. Endpoint distance $\sin(D\theta/2)$. The ideal control gives every fringe one and distance zero. Deleting the last edge and assigning the last word phase −1 alone passes the remaining tests with unit endpoint distance.
* For the graph of all single-bit flips on three spectator bits, the rank of the anchored difference map for Hermitian qubit fields with probes $0,1,+,+i$ on each edge is 28. With only $0,1$ the rank is 14. Count singular values above $10^{-8}$. These numerical examples test the constructions, not optimality of the general theorems.

## P35 extension fixed in the same commit

A checker derived an additional hybrid protocol while planning the freeze. Test $(d,M,q)=(6,1,2),(10,2,2),(15,1,3),(21,2,3)$. For $d=qN$ partition frequencies $0,\ldots,N-1$ into Mq bins in lexicographic order $(m,a)$ of sizes differing by at most one, longer first. Let
$$
 w_{ia}(c)=q^{-1/2}\exp(2\pi i ac/q)\exp(2\pi i cNi/d),\quad c=0,\ldots,q-1.
$$
For each k in bin $(m,a)$ use the Kraus operator sending path label i to $\sqrt{q/d}\exp(2\pi i ki/d)w_{ia}$ with classical outcome m. Predict trace preservation, (1) and equality on all edges at the middle bound of (3). Same tolerances.
