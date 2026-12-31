# Independent check of the displaced DD picture section

OpenAI Codex, 31 December 2026. This tests whether a wrong contour or sign can imitate a finite mixed scalar source. I tried reversing the order of the contour and plumbing limits first. **Conditional pass** in the stated ordered convention. The opposite order gives a false finite term. No specialist check.

## The sign and a real prescription

[SWY v1](https://arxiv.org/pdf/2602.21281v1) (A.28–31), (B.1–4) gives the ordered cubic −1/4 and propagator −2/C. Their product is +1/(2C). [Agmon et al.](https://arxiv.org/pdf/2205.00609) (D.20) has the positive ∂ξ insertion. Holding the order fixed and integrating that insertion from central to DD gives sewn minus central. This is a convention check only. Do not use their displayed (D.24) as an independent calibration. With (D.14), (D.16), (D.19), the moving PCO has central value p₁ₛ and sewn value p₂ₜ, yet the displayed ξ difference in (D.24) runs p₁ₛ minus p₂ₜ. The two printed positions even agree through order α⁻². A translation of the full conventions or a clarification of the labels would be needed. Their (D.10) uses a different ghost normalisation. I used SWY for both vertices and the propagator. [MSV](https://arxiv.org/pdf/1907.10632) §2 permits a weighted section and (2.8) sews the real punctures with negative plumbing product. In this NS channel the sewing operator is the identity. A PCO in the pure component is part of that component's vertex.

Subtract the old averaged section after the first move. The second has stationary PCO at zero, so only D′(0)=ZT enters. With F,Z,T,Y as in [CELL](CELL.md), define J as **minus** the oriented change, omitting the common matter correction 1+O(q²). The end-minus-start contraction uses −1/Y+(1/Z+1/T)/2 and gives

    J = [2i/(Z−T)] [−ZT/(4Y)+(Z+T)/8]
      = [(2αB+(B²+a²)q)u−2α−Bq] / [4a(2αu+q)].

The normalised contour integral of J du/u encircling both poles is B/(4a)+(B²+a²)q/(8αa). A fixed admissible radius has this property for sufficiently small q. The finite change −B/(4a) cancels +B/(4a) from the sew in reduced units. A contour shrunk first, with radius below q/(2α), gives −α/(2aq)−B/(4a) for J. Even the finite sign reverses. The missed pole at u=−q/(2α) maps to the mixed puncture Y=0. This is not the prescribed pure-side contour. The common O(q²) term changes neither finite part.

One can avoid the complex contour here. Take a=1/4, B=±1/4, α=10 and average the two real boundary choices u=±6/5. Both lie beyond the pure unit patch, before the map's pole, and below the modulus of the two closed preimages. Choose small closed patches. Each placement separately has lim J=(B−1/u)/(4a), half of the pure ghost factor. The two real points therefore give exactly the same limit B/(4a). This explicitly realises a nonzero comparison using ordinary weighted sections. It establishes no global cyclic orientation, spin cocycle or extension to all other vertices.

## Slope, light channel and quantum checks

For the derivative of the angular integral take P=(3−5cos θ)/sin θ and d=cos²(θ/2)−log sin(θ/2). Integrate P′d by parts. The endpoint product has no finite constant, and −Pd′=4−5cos θ/2−1/(1−cos θ). The last term integrates to a cotangent with zero finite part. Thus I′(0)=4π. Direct cutoff quadrature agrees. SWY's translation conversion (2.11) and the labelled pair in [D313](../d313/SCALAR.md) yield 1/(8π). Independent Gaussian and merged-open quadratures give the phase coefficients −1/2 and −1/3 and merged contribution +1. With [LSWY](https://arxiv.org/pdf/1503.02077) §§3.2–3.3 and the tree calibration of [D313](../d313/RF2.md) both protected targets require 1/(8π). This checks the NSNS slope conditional on that source comparison. It gives neither the RR slope nor a constant.

For the NS screen the ordered pairings (14)(23) and (13)(24) have opposite signs. Their mean is proportional to (k−Rk) with reflected trace −2, killing the tangential D3 current at arbitrary parallel virtuality. The transverse current survives. With an additional phase exp(iK·χ), the ratio in CELL §3 is explicitly −i(d k⊥²+K·k⊥) exp[−(d k⊥+K)²/(4r₀)]/(2r₀ k⊥²). A fixed K can leave a pole. The RR one-open trace has only Clifford ranks 2,4,6. No result here removes the displaced light channel.

In [QUANTUM](QUANTUM.md) §4 the pure overlap passes the power test. The spin weights split 8+8 with SWY (2.21). The isolated dual PCO coefficient follows from −c/u², u³ and the η reorder, conditional on the stated convention. The heavy compensator only cancels b₀(1−P)δΨ. In §6 the distinction between the MSV (1.14) transformation and the quantum sewing terms (5.5) is essential. [Sen](https://arxiv.org/pdf/1508.02481) (4.26) assumes physical external legs and a global parameter. It does not supply the reduced quantum Ward divergence on the retained mixed module. I find no justification for setting that residual to zero.

Run [check_wall.py](check_wall.py). It checks the two windings and two real sections, slope, radial moments, traces and rank. Open issues include cyclic orientation, the complete finite-momentum subtraction and source/measure transport.
