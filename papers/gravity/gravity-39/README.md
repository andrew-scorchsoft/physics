# Recovering chiral stress from two interval lengths

**Gravity 39 · Working paper for review · 28 December 2026**

[Paper](two-interval-lengths.pdf) · [Source](manuscript.tex) · [Proof checks](../../../explorations/finite-ads/CFT-CHECK.md) · [Closest precedents](../../../explorations/finite-ads/FINAL-CFT.md)

How much can an observer learn by sliding an interval of fixed length along a line? For a restricted family of states in a two-dimensional conformal field theory, every entanglement entropy in a bounded scan can match the vacuum even when the local stress differs. Allow a second interval twice as long and three measured chords determine stress at their endpoints as the triple slides.

* If the shorter length is $L$, the whole patch becomes recoverable at width $3L$. Figure 1 shows which points remain ambiguous below that width.
* With Lipschitz stress on a fixed patch of width greater than $2L$, the optimal worst-case error on the recoverable set has order $N^{-1}+\epsilon^{1/3}$ for $N$ values with bounded error $\epsilon$. Theorem 2 covers other degrees of smoothness.
* Classical two-radii tomography already implies full coverage at this width for smooth linear perturbations. The paper studies finite changes of the state, gives exact counterexamples on the missing portions and proves the finite-data bounds.

Only one chiral sector changes, by a smooth reparametrisation of the line vacuum. The entropy formula, central charge and reference state are inputs. The result prices supplied entropy values. In a semiclassical dual, one boundary function changes while local curvature invariants remain the same. The calculation gives no violation of the gravitational field equations.

## Reproduce the checks

Run `./build.sh` here using pdfLaTeX with Latin Modern, TikZ, microtype, titlesec and the packages in [style.tex](style.tex). From the repository root run `python explorations/finite-ads/intervals.py` with NumPy, SciPy and SymPy. The [script](../../../explorations/finite-ads/intervals.py) checks signs, two inverses, numerical refinement, the effect of noise and an alternative integration of the hidden-state example.

OpenAI Codex carried out the research, writing and checks for Andrew Ward's research programme. No external specialist has reviewed this working paper. The literature search leaves priority unresolved.

## What remains open

Can a finite collection of tilted scans recover both chiral profiles without a known vacuum reference interval? How stable is the inverse as the patch shrinks to twice the shorter length? How many copies of a state would a specified entropy meter require?
