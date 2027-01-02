# Final read of the changed passages: M5 mixed-cut manuscript

2 January 2027. Claude agent, fresh reader. Read: the manuscript, section 4 of C-BLIND.md, the scripts, and the two papers cited for the tensor action. The other reports were not read. No specialist has checked this.

**Verdict: PASS WITHIN STATED SCOPE, after edits 1 to 4 below.** I found no counterexample. Edit 1 corrects a sentence that says more than its script tests. The gap it leaves for the tensor is filled by a new script, [c_final_tensor_loop.py](c_final_tensor_loop.py).

## 1. Dimension count (section 5): holds

- **Count.** PROVED. The two-tensor vertex carries `p1 p2` and two loop derivatives, and the metric vertex carries two. Scalars: 4+2. Fermions: 3+1, plus 2 from propagator numerators. Tensor: 2+0, plus 4 from two propagators of numerator degree two. Each total is six.
- **Why `A`, `B` can be polynomial.** PROVED. On the cut, `f1 = l^2+m^2` and `f2-f1 = 2 l.P + P^2`, which is linear in `l`. What is left is an irreducible quadric, so a polynomial that vanishes on the cut lies in the ideal. Any stray `1/s` is harmless: each tadpole still has a factor `m^2`, and dimension six then allows at most `s^2`. Only an inverse mass is dangerous.
- **Normal graviton momentum.** PROVED. Expanding `h(X)` gives `h (k.phi)^n` times a vertex. With no other field the term is the trace of `h`, which is zero. With `H1 H2` it is a tadpole, `(eps:K) s m^2 log m^2`, two powers of `s` in total. The spin connection linear in `k_perp` also contracts to the trace of `h`.
- **Massless-leg bubbles.** These need a cubic vertex with one external tensor and two loop fields. In static gauge with the kappa gauge `Gamma_012345 theta = theta` there is none. The possible terms `H theta Gamma_mn d theta` and `d phi^i theta Gamma_i d theta` have an even number of worldvolume gamma matrices and vanish by chirality. This is simpler than the field-redefinition argument in the text (edit 2).
- **External-leg diagrams.** Attaching `h` leaves tangent momentum `-p2`, which is null. The loop is a massless self-energy with no `s`. The statement is right.

## 2. "What this assumes"

- **Inverse-mass counterexample: correct.** The script gives a shift `-4 s^2` in its units.
- **`c_recheck_offshell.py` does not use the cut in its loops.** It integrates off-shell numerators after the Feynman shift. The fermion sign is computed, not chosen: the raw ratio is +12. But it computes **two stress insertions**, `<T_uu T_vv>`. Replacing the four-point vertex by `T_uu` is what the cut argument supplies, so for the tensor this was not a test of the mixed loop. The manuscript does not say so. Its separate `F^4` check is massless only.
- **Is the replacement exact off shell?** In the Aganagic–Park–Popescu–Schwarz action, yes for scalars and fermions with this external pair. Both couple through the same `dL1/dG_mn`, with `delta G = d phi d phi - 2 theta Gamma d theta`. `L3` drops out because `p1^u^p2^u = 0`. The fermion kinetic term has two units (one from the Wess–Zumino term) and the coupling one, which is the usual half of the co-metric variation. I derived this by hand and nobody has refereed it. For the tensor the vertex is not `T_uu`, so I computed it.
- **New check, NUMERICAL (exact algebra).** The script uses the quartic term of `L1`, its metric vertex and the non-covariant propagator, off shell, with the scalar normalised from the same `L1`. It gives **13** at total `s^3 log m^2` and **45** at total `s^4/m^2`, sign included. The lower orders depend on the preferred direction, as off-shell terms may, but never reach `s^3`.
- **Papers.** Equation 17 of hep-th/9611065 is the quadratic action, as stated. "Interacts through `H-tilde`" is right including theta. Equation 33 has `L1` and `L3` in terms of `H-tilde` shifted by a theta bilinear. Equation 39 gives the Wess–Zumino term as `-(1/4) H-tilde (d5 B - 2 b)` plus terms independent of `B`. The only bare `d5 B` is the free term. The limit to state is that the paper's action is for flat eleven-dimensional space.
- **Honesty.** Once the "two stress insertions" point is stated, what remains assumed is clear.

## 3. Higher loops (section 7): holds, with one qualifier

`T_3^{-L}` has mass dimension `-4L` and `s^3 V^{3-2L}` has `+4L`. At fixed `y` the Einstein-frame tension is constant, so the power is `V_E^{3-2L}`, and it is odd. Logarithms of the area can appear from ultraviolet subdivergences, and from massless modes at two loops and beyond, but they multiply a non-zero power. Power divergences are different: with a cutoff tied to the Planck length they change the power of `V`. Those terms are higher-derivative operators, which the text already lists as omitted. Edit 3 says this.

## 4. Section 6

The arithmetic is right: the term linear in `y` gives `pi^2 alpha'^2 s^2/24`, and the modes give `pi sigma_{-1}`. Equation 3.25 of arXiv:2612.31208 and equation 3.11 of arXiv:1503.02077 say what is claimed. C-BLIND section 4 does contain the absolute comparison, but only with `f_1`. It does not mention the disc amplitude. "Obtained this" is slightly too broad (edit 4). "Part linear in `y`" should refer to the mode sum, since the ratio itself does not depend on `y` there.

## 5. Abstract, section 8, references, maths

- The abstract and section 8 agree with the body. I found no overclaim.
- References 12 and 13 match their arXiv records. Titles and authors of the others match the first pages or arXiv records.
- All relative links resolve. Every script in section 9 exits with 0.
- Maths: delimiters are balanced. I could not render the page on GitHub, so this was a static check. One inline `*` is a risk (edit 5).

## Replacement text

**Edit 1 (needed). Section 5, replace the paragraph that begins "What this assumes."**

> **What this assumes.** The loop numerators must be polynomial in momenta and Kaluza–Klein masses. An inverse mass would spoil the argument: $s^2(\ell^2+m^2)/m^2$ vanishes on the cut but shifts the coefficient of $s^2\log m^2$. We have not done the full loop calculation in an action coupled to the supergravity background, so this stays an assumption, with three pieces of support. First, loops of scalars, massive fermions and a massive vector with *two stress insertions*, integrated off shell without using the cut, give weights 5, 12 and 13, which sum to 30, and 5, 20 and 45, which sum to 70, at the next order ([c_recheck_offshell.py](../precursor-review-20270102/c_recheck_offshell.py)). This does not test the replacement of the four-point vertex by a stress insertion. Second, in the action of [Aganagic, Park, Popescu and Schwarz](https://arxiv.org/abs/hep-th/9701166) (equations 33 and 39, for a flat eleven-dimensional background), with its preferred direction along the torus, the tensor interacts only through the five-dimensional dual field strength $\widetilde H$, including its fermion couplings. With the quadratic action of [Perry and Schwarz](https://arxiv.org/abs/hep-th/9611065), equation 17, the two-point function of $\widetilde H$ is a polynomial divided by $\ell^2+m^2$ ([c_recheck_rest.py](../precursor-review-20270102/c_recheck_rest.py)). Third, the tensor bubble with the quartic and metric vertices of that action, off shell and normalised to a scalar in the same action, again gives 13 and 45 ([c_final_tensor_loop.py](../precursor-review-20270102/c_final_tensor_loop.py)).

Add `python -B c_final_tensor_loop.py` to the commands in section 9.

**Edit 2 (recommended). Section 5, replace "The leading action around a flat brane has none, after field redefinitions ... interactions vanish)."**

> The leading action around a flat brane has none in static gauge with the fermion gauge $\Gamma_{012345}\theta=\theta$: the candidate cubic terms contain an even number of worldvolume gamma matrices and vanish by chirality.

In the same paragraph, change "What remains at order $s^2$ is" to "What remains at order $(\epsilon:K)s^2$ is".

**Edit 3 (recommended). Section 7, replace "and that power is never zero. So no finite loop order of the minimal theory supplies an area-independent coefficient."**

> and that power is never zero. Logarithms of the area may multiply it, and we assume power divergences are subtracted, since with a Planck-scale cutoff they amount to higher-derivative operators. So no finite loop order of the minimal theory supplies an area-independent coefficient.

**Edit 4 (needed, small). Section 6.** Replace "The part linear in $y$, relative to the classical term, is" with "The part of the mode sum linear in $y$ gives". Replace "Two separate derivations in the review obtained this, one of them without sight of this manuscript ([C-BLIND](../precursor-review-20270102/C-BLIND.md), section 4), and" with:

> Two separate derivations in the review obtained the absolute ratio. One was made without sight of this manuscript and compared it with $f_1$ only ([C-BLIND](../precursor-review-20270102/C-BLIND.md), section 4). In both,

**Edit 5 (cosmetic). Section 6.** Replace `\pm *\mathcal F_{\mu\nu}` with `\pm{\star\mathcal F}_{\mu\nu}`, so that the asterisk can't be read as Markdown.

## Still open

- The fermion loop with the mixed vertex rests on the hand argument in section 2 above. No script runs it from the action.
- Coupling the fermions to a curved background, the chiral-tensor measure and omitted charged states stay as assumptions. The manuscript says so.
