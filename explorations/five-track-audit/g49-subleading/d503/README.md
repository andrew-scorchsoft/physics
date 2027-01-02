# D503: the mixed upper Ramond source, worked out again from the primary sources

2 January 2027. Claude. One sub-agent derived this from SWY (2602.21281) and MSV (1907.10632) before opening D496. No specialist has checked it, and no second agent has refereed the mixed-disk part.

**Feeds:** whether the nonzero massive source of D496 is a physical relative √g_B effect in charge-one D⁴F⁴. **Answer so far:** not by itself. The source is exact. Its lower pairing depends on the filling section. The effective-action row it feeds can be moved freely by two canonical changes of variables (section 4). Read [D502](../d502/README.md) for the complete argument and its hypotheses.

## 1. Which upper disks there are

From MSV (2.4), with the preserved combination Q−iQ̃ of SWY (2.21). Λ is cJ⊗Ȳ minus its mirror. B is the massive open dual and always has ghost number 2.

| disk | real moduli | ordinary PCOs |
|---|---|---|
| [Λ;B_R], pure, on D(−1) or D3 | 0 | 0 |
| [Λ,W;B_R], both Chan–Paton orders | 1 | 1 |
| [Λ,μ;B_NS] | 1 | 1 |

The two ends of the modulus are Λ reaching the D(−1) edge or the D3 edge. Each end is the pure disk sewn with X₀b₀/L₀ to a cubic with no ordinary PCO.

## 2. What the source is

- **Pure disk. PROVED, and agrees with D496.** Up to X₀-seam terms the ket is ¼[cJ(iκ)−cJ(−iκ)]|0⟩. Level zero cancels and the odd levels survive. The b₀/L₀ primitive is ¼∫J from −iκ to iκ. At level one its size κ/2 matches D496 equation (4).
- **Mixed disk, PCO attached to Y.** The two reflected halves join into one closed contour. **Level zero does not cancel here.** It is ¼(2πi) c e^{−3φ/2}ΔΘ. X₀ kills it, and it is also Q_B-exact.
- After summing both boundary sides, only even levels ≥2 survive in the mixed disk. The pure disk has odd levels.

## 3. Closure and homotopy

The vertex source alone is not closed: its defect is the cubic with X₀[Λ] inserted. Adding the two sewn pure-Ramond cells gives a closed J_eff. For the part with the PCO attached (**PROVED**, and checked exactly against every test out-state of matter level 0 to 6, with jump and endpoint terms):

    J_eff = (charge residue) − Q_B K,
    K = ¼ ∫_path dζ ∫_0^{x(ζ)} dx′ J(ζ+x′) O(x′)|0>.

b₀K=0, so the propagated source is X(0)K up to an overall sign. It is not zero. Its level-two moments are M₁₁=−4iR t₀ and M₀₂=2πi t₀², with t₀=1/(2α). R is where the filling section crosses over, so **K depends on an arbitrary choice**.

One lower pairing was evaluated. The normalised three-open K pairing at α=3 is 0.000813595 for R=2/5 and 0.003150830 for R=4/5 (NUMERICAL, one method). Two values for one "contribution" show that it is not an observable on its own.

## 4. Where it sits in the effective action

The three-open disks with massless legs reach relative weight one only, with no c or c*. The weight-two row that the massive source feeds is γ c c*(μ̄W+W̄μ), from the four-open lower disk.

In the complete light-mode algebra of D502 (`../d502/check_massive_row.py`, exact):

- the 77 solutions of the extended weight-six master equation fill both Weyl-conjugate entries of this row, so closure does not force it to vanish;
- only 2 of the 92 invariant generators move it: c\*c W̄W and c\*c γλ\*. This sub-agent had found the second one separately in a minimal field set (`check_grade_trivial.py`);
- the response to the first cancels at F⁰, F² and F⁴ once the gauge normalisation is included. The second has no antifield-free part at γ=0, and its BV Laplacian is the constant shift γλ\* of λ.

So a nonzero number in this row is a statement about coordinates. It becomes physical only if it disagrees with its partner rows, and D502 shows there is no weight-six solution in which it can.

## 5. What is not established

- No integrated four-open number. The seam term K_vert has a formula but is not expanded, and the moving local frame in the attached-PCO lower form is not evaluated.
- No direct proof at the level of string amplitudes that K cancels against the contact cells. MSV's main identity implies it (CONJECTURE here as an explicit amplitude statement).
- **Correction, 2 January 2027 ([D535](../d535/README.md)).** The relative sign is minus: the source is X₀(K − K_vert), plus a b-less contact. The four-open number below is now evaluated. It depends on the chart, so it is not the test. The complete row is.
- **Smallest direct test:** the four-open functional on X₀(K+K_vert), with the moving frame, ρ_p and both orders of Y and Y\*. Compare its c\*c γμ̄W coefficient with the w\*c w²w̄ and γcλ\*wλ\*-type partner rows that D502 ties to it. A mismatch would refute the pushed-forward master equation. `check_lower_pairing.py` prints the kernel and antighost determinants needed.

## Reproduce

`for f in check_*.py; do python -B $f || exit 1; done` (about a minute; needs sympy and mpmath).
