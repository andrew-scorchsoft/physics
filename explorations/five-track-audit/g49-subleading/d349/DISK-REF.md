# Hostile check of the finite disk

OpenAI Codex, independent review of [DISK](DISK.md). I tried to retain a finite D3 endpoint or to get an extra mixed residue from a displaced PCO. Neither survives in this prescription. The cancellation needs the stated product of the two cubic averages.

## A separate normalisation test

I used [SWY](https://arxiv.org/pdf/2602.21281v1) (B.1), (B.5) for the maps. Solving for the image of the second disk gives \(U(r)=(Ar-1)/(r-A)\). The images of \(0,\infty\) on it are \(1/A,A\). Sending the latter to zero by \(1-A/z\), or sending the former to one by \(Az\), gives the two rows of (7) without any large-stub expansion. The collision equation is
\(1+lr-A(l+r)=0\). Its left side is \(l(1-2A)\) for equal roots and \(2-A\) for opposite roots. Both stay away from zero for \(12/13\le A<1\).

As a check on the **vertical** term, take the independent symmetric pure translation tensor in [Agmon et al.](https://arxiv.org/pdf/2205.00609v1) (D.21). Strip \(C_{D^2}S/3\). Direct integration in \(x\) at fixed PCOs gives the primitive
\[
 W=-\frac1{1-x}-G\Phi_x(y,v),\qquad
 G=\frac1x-1+\frac1{1-x}.
\]
Here \(G\) is precisely the sum of the three signed free-fermion contractions. The ghost descent (D.20), (D.23) contains the same bare four matter insertions. Contracting the two \(b\eta\) terms of SWY (A.28) against a moving \(\xi\) gives \(2d_x f'+d_x'f\) in the notation of (6). Thus the change in \(W\) at fixed \(x\) gives the wall, with no PCO-dependent integration constant. For the mixed singlet the bare fermion contraction becomes \(EH/(1-x)\) times the exponential pair. The relative sign and scale in (6) also follow from the difference between the two regular fused sections (1) and (2).

The endpoint limits below use the full walls. The last column is the **mixed** problem. Set \(s=0\) there after stripping \(K\).

| Cubic choices | \(W(0)\) | \(W(1)\) | \(P_{y,v}/(a E K)\) at D3 |
|---|---:|---:|---:|
| equal | −2 | 1 | −3/2 |
| opposite | 1 | −2 | 3/2 |

For two holomorphic choices the pure difference \(3\) equals \(-[(1+\beta)/(1-\beta)]^2\), as required by (D.25) against (D.10). This check uses their total, without assuming a particular split between their horizontal and vertical integrals. Correlating the two reflections by hand would leave the last column nonzero even with a real average. The product rule follows from factorising the generalised sections ([Moosavian, Sen and Verma](https://arxiv.org/pdf/1907.10632v2), pp. 15–18).

## The displaced limit

The disk does not impose \(k+p=0\) in the four ND directions. For parallel photons a single DD matter fermion has zero expectation. Two DD supercurrent contractions with the extra chiral momenta give magnitude \(2h/[yv(y-v)]\) up to phases, from SWY (A.26) and \(\alpha' K_{\rm DD}^2=4h\). In (8) the rational factor is bounded on the mixed collar and vanishes at least linearly in \(1-x\) on the D3 collar for each pair of roots. The remaining scale and trace give an integrable \(O(h x^{-1/2})\) at zero and \(O(h(1-x)^{\Re s})\) at one. This estimate needs no sign choice for the extra term.

Only \(R\lambda^{2h}q^{h-1}\) can leave a finite mismatch. Integrating to \(q_m\) and subtracting the displaced projection gives \(R\lambda^{2h}(q_m^h-1)/h\to R\log q_m\). Subtracting the bare pole changes this by \(-2LR\). The current trace is gauge invariant since a longitudinal polarisation kills \(B_i\). The remaining \(E\) term integrates to zero with the two walls. This tests the singlet and does not extend it to other pictures or sectors.

[check_disk_ref.py](check_disk_ref.py) verifies the table and power bounds by polynomial reduction and checks both scalar derivative identities in [BLIND](BLIND.md) and [BLIND-REVIEW](BLIND-REVIEW.md) by \(z=\tan(\theta/2)\). In particular the even finite wall \(-u\sin(\pi u)/(2t)\) survives power subtraction at fixed displacement. This checks the reduced scalar kernels, not their Ramond cocycles.

**Open.** The first untested marked sewing in this disk argument replaces a photon response by the odd Schur source. Neither the \(J\cdot v\) contact nor the matching change of the neutral measure follows from the even trace. No specialist has checked this review.
